//! The surface mesh of a thin solid that is swept (MD-24): its far face
//! carries the image of the triangles of its start face, and its side
//! faces are strips of quadrilaterals, one per rim edge and layer, each
//! cut by a diagonal.
//!
//! [`crate::assembly_wall`] meshes every face of an assembly freely. A
//! swept solid needs more: the cells of its sweep are the columns over the
//! dual polygons of the start face, so the face opposite must show the
//! same triangles, moved through the thickness (along the normal of a
//! plate, along the radius of a tube wall), and its side faces must show
//! the layers. [`sweep_walls`] takes the free mesh and, solid by solid,
//!
//! 1. keeps the triangles of the start side (the master),
//! 2. replaces the triangles of the far side by their image and those of
//!    the side faces by the strips,
//! 3. zips the free faces that end on a changed line (the far rim, an
//!    upright edge of a side face) to the new points: their points on the
//!    line move to the nearest new point, and where the line now has more
//!    points their triangles are fanned.
//!
//! A solid whose side faces are the start side of another (the hole wall
//! of a baffle on the outside of a tube) comes first, and the other takes
//! that side as its master. What cannot be built is left as it was, with
//! the reason: the solid then keeps free triangles and polyhedral cells.
//! Design and candidates: `research/thin-swept-prisms.md`.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};

use mesh_core::geometry::Vec3;
use mesh_geometry::patches::closest_point;
use mesh_step::assembly::{Assembly, Side};
use mesh_step::cad::CadSurface;
use mesh_step::step::StepBrep;
use mesh_step::sweep::{Shape, Sweep};

use crate::assembly_wall::{AssemblyWall, WallCheck};
use crate::neighbours::KdTree;
use crate::remesh::Stretch;

/// How the points of a start face move to the far face.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Motion {
    /// From end 0 to end 1: `thickness` along the unit `normal`.
    Plate { normal: Vec3, thickness: f64 },
    /// End 0 is the cylinder of radius `inner` about `axis` (a unit
    /// vector) through `origin`, end 1 the one of radius `outer`.
    Tube {
        origin: Vec3,
        axis: Vec3,
        inner: f64,
        outer: f64,
    },
}

impl Motion {
    /// The way from end 0 to end 1.
    pub fn thickness(&self) -> f64 {
        match *self {
            Motion::Plate { thickness, .. } => thickness,
            Motion::Tube { inner, outer, .. } => outer - inner,
        }
    }

    /// `p` of the end `master` moved the part `s` (0 to 1) of the way to
    /// the other end.
    fn at(&self, p: Vec3, master: usize, s: f64) -> Vec3 {
        match *self {
            Motion::Plate { normal, thickness } => {
                let sign = if master == 0 { 1.0 } else { -1.0 };
                p + normal * (sign * s * thickness)
            }
            Motion::Tube {
                origin,
                axis,
                inner,
                outer,
            } => {
                let d = p - origin;
                let along = axis * d.dot(axis);
                let radial = d - along;
                let r = radial.length();
                if r <= 0.0 {
                    return p;
                }
                let (from, to) = if master == 0 {
                    (inner, outer)
                } else {
                    (outer, inner)
                };
                origin + along + radial * ((from + s * (to - from)) / r)
            }
        }
    }
}

/// A solid to sweep: its motion and its faces (numbers of the joined
/// model, each a class of its own in the wall, see
/// [`crate::assembly_wall::assembly_wall_in_parts`]).
#[derive(Clone, Debug, PartialEq)]
pub struct SweepAsk {
    pub body: usize,
    pub motion: Motion,
    /// The faces of its two ends.
    pub ends: [Vec<usize>; 2],
    /// The faces the sweep runs along.
    pub sides: Vec<usize>,
    /// Cells across, at least 1.
    pub layers: usize,
}

impl SweepAsk {
    /// The ask for `body` of `model`, swept as `sweep` says
    /// ([`mesh_step::sweep::sweep`]), in the faces of the joined model
    /// `assembly`: a joined face takes the role of the face of the body it
    /// is a piece of.
    pub fn of(
        model: &StepBrep,
        assembly: &Assembly,
        body: usize,
        sweep: &Sweep,
        layers: usize,
    ) -> Result<Self, String> {
        let [x, y, z] = sweep.direction;
        let direction = Vec3::new(x, y, z);
        let motion = match sweep.shape {
            Shape::Plate => Motion::Plate {
                normal: direction,
                thickness: sweep.thickness,
            },
            Shape::Tube => {
                let inner = sweep.from.first().and_then(|&f| match model.faces.get(f) {
                    Some(face) => match &face.surface {
                        CadSurface::Cylinder { radius, .. } => Some(*radius),
                        _ => None,
                    },
                    None => None,
                });
                let Some(inner) = inner else {
                    return Err("the bore of the tube wall is no cylinder".to_string());
                };
                let [ox, oy, oz] = sweep.origin;
                Motion::Tube {
                    origin: Vec3::new(ox, oy, oz),
                    axis: direction,
                    inner,
                    outer: inner + sweep.thickness,
                }
            }
        };
        let mut ends: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
        let mut sides: Vec<usize> = Vec::new();
        for (f, sources) in assembly.source.iter().enumerate() {
            for s in sources {
                if model.faces.get(*s).is_none_or(|face| face.body != body) {
                    continue;
                }
                let list = if sweep.from.contains(s) {
                    &mut ends[0]
                } else if sweep.to.contains(s) {
                    &mut ends[1]
                } else if sweep.sides.contains(s) {
                    &mut sides
                } else {
                    return Err(format!("face {s} of the body has no part in its sweep"));
                };
                if !list.contains(&f) {
                    list.push(f);
                }
            }
        }
        Ok(Self {
            body,
            motion,
            ends,
            sides,
            layers,
        })
    }
}

/// The rows of a sweep are at most this many times as tall as the middle
/// edge of the rim of its start face is long.
///
/// A row is one quadrilateral per rim edge on the sides of the solid,
/// cut into two triangles that the neighbour's cells stand on. With the
/// three rows of a thin plate along a thick solid these are needles (a
/// block of 40 mm with rim edges of 0.8 mm: 13 mm by 0.8 mm), and the
/// cells on them, the solid's and its neighbours', have steep faces.
/// Measured on that block between its two tubes and fluids, faces above
/// 70 degrees in the whole mesh: 1,555 at 3, 226 at 2, 81 at 1.5, 93 at
/// 1.25, 219 at 1 (research/thin-swept-prisms.md).
pub const ROW_ASPECT: f64 = 1.5;

/// The rows a solid of the thickness `thickness` needs so that none is
/// taller than [`ROW_ASPECT`] times the median of `rim`, the lengths of
/// the rim edges of its start face (0 without a rim).
pub fn rows_for(thickness: f64, rim: impl Iterator<Item = f64>) -> usize {
    let mut lengths: Vec<f64> = rim.filter(|x| x.is_finite() && *x > 0.0).collect();
    if lengths.is_empty() {
        return 0;
    }
    lengths.sort_by(f64::total_cmp);
    let median = lengths[lengths.len() / 2];
    let rows = (thickness / (ROW_ASPECT * median)).ceil();
    if rows.is_finite() && rows > 0.0 {
        // a sweep of more rows than this is no thin solid's
        rows.min(10_000.0) as usize
    } else {
        0
    }
}

/// The surface of a swept solid as built.
#[derive(Clone, Debug, PartialEq)]
pub struct Swept {
    pub body: usize,
    /// The end whose triangles were kept (0 or 1).
    pub master: usize,
    pub layers: usize,
    /// For every vertex of the master its image on the far face.
    pub far: BTreeMap<usize, usize>,
    /// For every vertex on the rim of the master its column of vertices
    /// up the side faces: itself, one per layer, the last its image.
    pub columns: BTreeMap<usize, Vec<usize>>,
    /// The triangles of the master (vertices as in the wall).
    pub master_triangles: Vec<[usize; 3]>,
    /// The rim edges of the master, each as its triangle runs along it.
    pub rim: Vec<[usize; 2]>,
    /// Points of free faces moved onto the new points of a line.
    pub moved: usize,
    /// Triangles of free faces fanned where a line got more points.
    pub fanned: usize,
    /// Edges of free faces flipped beside the zip to open small angles.
    pub flipped: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Role {
    End(usize),
    Side,
}

fn key(a: usize, b: usize) -> (usize, usize) {
    if a < b { (a, b) } else { (b, a) }
}

fn normal_of(vertices: &[Vec3], t: [usize; 3]) -> Vec3 {
    let [a, b, c] = t.map(|v| vertices[v]);
    (b - a).cross(c - a)
}

fn centre_of(vertices: &[Vec3], t: [usize; 3]) -> Vec3 {
    let [a, b, c] = t.map(|v| vertices[v]);
    (a + b + c) / 3.0
}

/// The triangles of some classes, to ask which of them a point lies on.
struct Finder {
    tree: KdTree,
    triangles: Vec<usize>,
}

impl Finder {
    fn new(vertices: &[Vec3], all: &[[usize; 3]], triangles: Vec<usize>) -> Self {
        let centres: Vec<Vec3> = triangles
            .iter()
            .map(|&t| centre_of(vertices, all[t]))
            .collect();
        Self {
            tree: KdTree::new(&centres),
            triangles,
        }
    }

    /// The triangle closest to `q` (a number of the whole mesh).
    fn closest(&self, vertices: &[Vec3], all: &[[usize; 3]], q: Vec3) -> Option<usize> {
        let mut best: Option<(f64, usize)> = None;
        for (_, i) in self.tree.nearest_to(q, 16) {
            let t = self.triangles[i];
            let d = (closest_point(q, all[t].map(|v| vertices[v])) - q).length();
            if best.is_none_or(|(b, _)| d < b) {
                best = Some((d, t));
            }
        }
        best.map(|(_, t)| t)
    }
}

/// The smallest angle of the triangle `t` (radians; 0 for a needle).
fn least_angle(vertices: &[Vec3], t: [usize; 3]) -> f64 {
    let p = t.map(|v| vertices[v]);
    let mut least = f64::INFINITY;
    for k in 0..3 {
        let (u, w) = (p[(k + 1) % 3] - p[k], p[(k + 2) % 3] - p[k]);
        let scale = u.length() * w.length();
        if scale <= 0.0 {
            return 0.0;
        }
        least = least.min((u.dot(w) / scale).clamp(-1.0, 1.0).acos());
    }
    least
}

/// Flip edges round the triangles `seeds` where that opens the smallest
/// angle of the two triangles of an edge (Lawson's flip with the angle
/// test). Only an edge inside one class with exactly two triangles, of
/// faces that are not `closed`, and only where the two triangles lie in
/// one plane within 10 degrees, so the surface stays where it is. The
/// number of flips.
fn relax(
    vertices: &[Vec3],
    triangles: &mut [[usize; 3]],
    class: &[usize],
    seeds: &[usize],
    closed: &dyn Fn(usize) -> bool,
) -> usize {
    let mut at: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (t, tri) in triangles.iter().enumerate() {
        for k in 0..3 {
            at.entry(key(tri[k], tri[(k + 1) % 3])).or_default().push(t);
        }
    }
    let mut queue: VecDeque<usize> = seeds.iter().copied().collect();
    let mut flips = 0usize;
    // every flip opens an angle, so this ends; the bound is for safety
    let mut budget = 20 * seeds.len() + 100;
    while let Some(t) = queue.pop_front() {
        if budget == 0 {
            break;
        }
        budget -= 1;
        for k in 0..3 {
            let tri = triangles[t];
            let (a, b, c) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
            let Some(pair) = at.get(&key(a, b)) else {
                continue;
            };
            let &[t1, t2] = pair.as_slice() else {
                continue;
            };
            let u = if t1 == t { t2 } else { t1 };
            if u == t || class[u] != class[t] || closed(class[t]) {
                continue;
            }
            let other = triangles[u];
            let Some(&d) = other.iter().find(|&&v| v != a && v != b) else {
                continue;
            };
            // the neighbour runs along the edge the other way round
            let along = (0..3).any(|i| other[i] == b && other[(i + 1) % 3] == a);
            if !along || d == c || at.contains_key(&key(c, d)) {
                continue;
            }
            let (n1, n2) = (normal_of(vertices, tri), normal_of(vertices, other));
            if n1.dot(n2) < 0.985 * n1.length() * n2.length() {
                continue;
            }
            // [a, b, c] and [b, a, d] become [a, d, c] and [d, b, c]
            let (new1, new2) = ([a, d, c], [d, b, c]);
            let (m1, m2) = (normal_of(vertices, new1), normal_of(vertices, new2));
            if m1.dot(n1) <= 0.0 || m2.dot(n1) <= 0.0 {
                continue;
            }
            let was = least_angle(vertices, tri).min(least_angle(vertices, other));
            let now = least_angle(vertices, new1).min(least_angle(vertices, new2));
            if now <= was + 1e-9 {
                continue;
            }
            for (e, from, to) in [(key(b, c), t, u), (key(a, d), u, t)] {
                if let Some(list) = at.get_mut(&e) {
                    for x in list.iter_mut() {
                        if *x == from {
                            *x = to;
                        }
                    }
                }
            }
            at.remove(&key(a, b));
            at.insert(key(c, d), vec![t, u]);
            triangles[t] = new1;
            triangles[u] = new2;
            flips += 1;
            queue.push_back(t);
            queue.push_back(u);
            break;
        }
    }
    flips
}

/// Whether the mesh `now` is as sound as `before`: no new open edge or
/// double triangle, every body and space as closed, and no volume off by
/// more than a twentieth (the far face of a tube wall takes the points of
/// its start face, so its chords change, and with them the volume of a
/// thin wall by a few percent on a coarse mesh; a patch that is turned
/// over changes it by far more).
fn sound(before: &WallCheck, now: &WallCheck) -> Result<(), String> {
    if now.open_edges > before.open_edges {
        return Err(format!("{} open edges", now.open_edges));
    }
    if now.double_triangles > before.double_triangles {
        return Err(format!("{} double triangles", now.double_triangles));
    }
    if (now.unclosed.iter().zip(&before.unclosed)).any(|(n, b)| n > b) {
        return Err("a body or a space is no longer closed".to_string());
    }
    let volumes = (now.body_volume.iter().zip(&before.body_volume))
        .chain(now.space_volume.iter().zip(&before.space_volume));
    for (n, b) in volumes {
        if (n - b).abs() > 0.05 * b.abs() {
            return Err(format!("a volume changed from {b:.6e} to {n:.6e}"));
        }
    }
    Ok(())
}

/// The share of the way from the start radius of a tube wall to its far
/// radius its start end is meshed for ([`start_stretch`]).
pub const START_SHARE: f64 = 0.35;

/// The order the solids of `asks` are swept in: a solid whose side faces
/// lie in the ends of others goes first.
fn order_of(asks: &[SweepAsk]) -> Vec<usize> {
    let sides_of_others = |i: usize| {
        let ends: HashSet<usize> = asks[i].ends.iter().flatten().copied().collect();
        (asks.iter().enumerate())
            .filter(|&(j, _)| j != i)
            .flat_map(|(_, a)| a.sides.iter())
            .filter(|f| ends.contains(f))
            .count()
    };
    let mut order: Vec<usize> = (0..asks.len()).collect();
    order.sort_by_key(|&i| (sides_of_others(i), i));
    order
}

/// The end a solid is swept from (its start end, the master), given the
/// faces of the solids swept before it (`frozen`), or why it cannot be
/// swept after them.
fn start_end(ask: &SweepAsk, frozen: &HashSet<usize>) -> Result<usize, String> {
    if ask.sides.iter().any(|f| frozen.contains(f)) {
        return Err(
            "one of its side faces is an end of a part that was swept before it".to_string(),
        );
    }
    let held = |e: usize| ask.ends[e].iter().any(|f| frozen.contains(f));
    match (held(0), held(1)) {
        (true, true) => Err("both of its ends carry faces of parts swept before it".to_string()),
        (false, true) => Ok(1),
        (true, false) => Ok(0),
        // the end that is cut into more faces holds the lines the other
        // end gets with the image (the rims of contacts)
        (false, false) => Ok(usize::from(ask.ends[1].len() > ask.ends[0].len())),
    }
}

/// The measure of length the faces of the start end of every tube wall of
/// `asks` are to be meshed in (by the number of the face), so that the
/// squeeze of the sweep is shared between its two ends.
///
/// The far end of a tube wall is its start end pressed together (or drawn
/// apart) round the axis by the ratio of the two radii. A start end with
/// triangles of even shape gives a far end whose triangles are that much
/// narrower round the axis than along it, and the median dual cells over
/// such triangles have faces that stand askew. Meshed evenly for a radius
/// between the two, the start end is a little too wide and the far end a
/// little too narrow: `share` 0 is the start radius (no stretch, the
/// answer is empty), 1 the far radius, 0.5 the middle. The start end of a
/// solid is found as [`sweep_walls`] finds it, taking every solid before
/// it as swept.
///
/// The remesher answers a stretch only in part (its edges may be 4/5 to
/// 4/3 of their target, and a mesh inside that band is left alone):
/// measured on the tubes of a heat exchanger and on a pipe, 55 to 80 % of
/// what is asked. [`START_SHARE`] is set with that in mind; see
/// `research/thin-swept-prisms.md` for the benchmark.
pub fn start_stretch(asks: &[SweepAsk], share: f64) -> HashMap<usize, Stretch> {
    let mut out = HashMap::new();
    let mut frozen: HashSet<usize> = HashSet::new();
    for i in order_of(asks) {
        let ask = &asks[i];
        let Ok(master) = start_end(ask, &frozen) else {
            continue;
        };
        frozen.extend(ask.ends.iter().flatten().chain(&ask.sides).copied());
        let Motion::Tube {
            axis, inner, outer, ..
        } = ask.motion
        else {
            continue;
        };
        let (from, to) = if master == 0 {
            (inner, outer)
        } else {
            (outer, inner)
        };
        let across = (from + share * (to - from)) / from;
        if !(across > 0.0 && across.is_finite()) || (across - 1.0).abs() < 1e-9 {
            continue;
        }
        // only shorter edges: where the start end should be wider round
        // the axis, it is made shorter along it by as much (its chord
        // error and its size limit hold for the edges round the axis)
        let (along, across) = if across < 1.0 {
            (1.0 / across, 1.0)
        } else {
            (1.0, across)
        };
        for &f in &ask.ends[master] {
            out.insert(
                f,
                Stretch {
                    axis,
                    along,
                    across,
                },
            );
        }
    }
    out
}

/// Give the far face of every solid of `asks` the image of its start face
/// and its side faces their strips (see the module). The answer has, per
/// ask, what was built or why the solid was left as it was. The vertices
/// of the wall are renumbered.
pub fn sweep_walls(wall: &mut AssemblyWall, asks: &[SweepAsk]) -> Vec<Result<Swept, String>> {
    let order = order_of(asks);
    let mut frozen: HashSet<usize> = HashSet::new();
    let mut before = wall.check();
    let mut out: Vec<Result<Swept, String>> =
        asks.iter().map(|_| Err("not tried".to_string())).collect();
    for i in order {
        let ask = &asks[i];
        let attempt = |turned: bool| {
            let mut trial = wall.clone();
            let swept = sweep_one(&mut trial, ask, &frozen, turned)?;
            let now = trial.check();
            sound(&before, &now)
                .map_err(|why| format!("the surface with its sweep is not sound: {why}"))?;
            Ok((trial, swept, now))
        };
        // a plate that is refused from one of its two free ends is tried
        // from the other; where that is refused too, the first reason
        // stands
        let tried: Result<_, String> = attempt(false).or_else(|why| attempt(true).map_err(|_| why));
        out[i] = tried.map(|(trial, swept, now)| {
            *wall = trial;
            before = now;
            frozen.extend(ask.ends.iter().flatten().chain(&ask.sides).copied());
            swept
        });
    }
    // drop the points nothing uses any more
    let mut number = vec![usize::MAX; wall.vertices.len()];
    let mut kept: Vec<Vec3> = Vec::new();
    for t in &mut wall.triangles {
        for v in t.iter_mut() {
            if number[*v] == usize::MAX {
                number[*v] = kept.len();
                kept.push(wall.vertices[*v]);
            }
            *v = number[*v];
        }
    }
    wall.vertices = kept;
    for swept in out.iter_mut().flatten() {
        let renumber = |v: usize| number.get(v).copied().unwrap_or(usize::MAX);
        swept.columns = (swept.columns.iter())
            .map(|(&v, column)| (renumber(v), column.iter().map(|&c| renumber(c)).collect()))
            .collect();
        swept.far = (swept.far.iter())
            .map(|(&v, &f)| (renumber(v), renumber(f)))
            .collect();
        for t in &mut swept.master_triangles {
            *t = t.map(renumber);
        }
        for e in &mut swept.rim {
            *e = e.map(renumber);
        }
    }
    // areas and edge lengths as they are now
    for class in &mut wall.classes {
        class.area = 0.0;
    }
    let (mut short, mut long) = (f64::INFINITY, 0.0f64);
    for (t, &c) in wall.triangles.iter().zip(&wall.class) {
        if let Some(class) = wall.classes.get_mut(c) {
            class.area += normal_of(&wall.vertices, *t).length() / 2.0;
        }
        for k in 0..3 {
            let e = (wall.vertices[t[k]] - wall.vertices[t[(k + 1) % 3]]).length();
            short = short.min(e);
            long = long.max(e);
        }
    }
    if short.is_finite() {
        wall.stats.min_edge = short;
        wall.stats.max_edge = long;
    }
    out
}

/// How far beyond the longest edge that ends on it a point of a
/// neighbour may lie from the nearest point of the sweep, as a share of
/// that edge. Where the two rims of a plate are meshed alike but for one
/// point, that point lies exactly one edge from the twin of its
/// neighbour, and rounding decides which of the two is longer.
const REACH_ROOM: f64 = 1e-6;

/// The role of every class of the wall in the sweep of `ask`: all its
/// faces in one role, or none.
fn roles(wall: &AssemblyWall, ask: &SweepAsk) -> Result<Vec<Option<Role>>, String> {
    let mut role_of_face: HashMap<usize, Role> = HashMap::new();
    for (e, faces) in ask.ends.iter().enumerate() {
        for &f in faces {
            role_of_face.insert(f, Role::End(e));
        }
    }
    for &f in &ask.sides {
        role_of_face.insert(f, Role::Side);
    }
    let mut role: Vec<Option<Role>> = Vec::with_capacity(wall.classes.len());
    for class in &wall.classes {
        let mut found: Option<Option<Role>> = None;
        for f in &class.faces {
            let r = role_of_face.get(f).copied();
            if found.is_some_and(|x| x != r) {
                return Err(
                    "its faces are not meshed apart from their neighbours (one class per face)"
                        .to_string(),
                );
            }
            found = Some(r);
        }
        role.push(found.flatten());
    }
    Ok(role)
}

/// Whether a point of a neighbour `distance` from the nearest point of
/// the sweep can be moved onto it, `reach` being the longest of its edges
/// that end on the replaced face.
fn within_reach(distance: f64, reach: f64) -> bool {
    distance <= reach * (1.0 + REACH_ROOM)
}

/// The end a free plate starts from, given the points on the rims of its
/// two ends: `first`, or the other end where that has more than a tenth
/// more points. Two ends meshed alike differ by a few points, and then
/// nothing is gained by a change.
fn finer_end(points: [usize; 2], first: usize) -> usize {
    let other = 1 - first;
    if 10 * points[other] > 11 * points[first] {
        other
    } else {
        first
    }
}

/// The number of points on the rim of the end `end` of a solid whose
/// classes have the roles `role`.
fn rim_points(wall: &AssemblyWall, role: &[Option<Role>], end: usize) -> usize {
    let mut uses: HashMap<(usize, usize), usize> = HashMap::new();
    for (tri, &c) in wall.triangles.iter().zip(&wall.class) {
        if role.get(c).copied().flatten() == Some(Role::End(end)) {
            for k in 0..3 {
                *uses.entry(key(tri[k], tri[(k + 1) % 3])).or_default() += 1;
            }
        }
    }
    let points: BTreeSet<usize> = (uses.iter())
        .filter(|&(_, &n)| n == 1)
        .flat_map(|(&(a, b), _)| [a, b])
        .collect();
    points.len()
}

fn sweep_one(
    wall: &mut AssemblyWall,
    ask: &SweepAsk,
    frozen: &HashSet<usize>,
    turned: bool,
) -> Result<Swept, String> {
    if ask.layers == 0 {
        return Err("no layers asked".to_string());
    }
    let role = roles(wall, ask)?;
    let mut master = start_end(ask, frozen)?;
    // a plate whose two ends are free and alike is swept from the end
    // with clearly more points on its rim: the free faces beside the far
    // end follow the sweep, and they follow a finer rim point by point,
    // a coarser one only by giving up points of their own
    let free = !(ask.ends.iter().flatten()).any(|f| frozen.contains(f));
    let either = free
        && ask.ends[0].len() == ask.ends[1].len()
        && matches!(ask.motion, Motion::Plate { .. });
    if either {
        master = finer_end([0, 1].map(|e| rim_points(wall, &role, e)), master);
    }
    // the second try of such a plate starts from its other end: the free
    // faces beside the far end have to take the points of the sweep, and
    // where one of them folds over that on one side of the plate, the
    // faces of the other side may take them
    if turned {
        if !either {
            return Err("it has one end to start from".to_string());
        }
        master = 1 - master;
    }
    let far = 1 - master;
    // +1 where the normals of a class point out of this solid
    let me = Side::Body(ask.body);
    let outward: Vec<f64> = (wall.classes.iter())
        .map(|c| if c.behind == me { 1.0 } else { -1.0 })
        .collect();

    // the master: its triangles, its rim
    let tm: Vec<usize> = (0..wall.triangles.len())
        .filter(|&t| role[wall.class[t]] == Some(Role::End(master)))
        .collect();
    if tm.is_empty() {
        return Err("its start face has no triangles".to_string());
    }
    let mut uses: HashMap<(usize, usize), usize> = HashMap::new();
    for &t in &tm {
        let tri = wall.triangles[t];
        for k in 0..3 {
            *uses.entry(key(tri[k], tri[(k + 1) % 3])).or_default() += 1;
        }
    }
    if uses.values().any(|&c| c > 2) {
        return Err("three triangles of its start face meet in an edge".to_string());
    }
    // rim edges, each with its triangle
    let mut rim: Vec<([usize; 2], usize)> = Vec::new();
    for &t in &tm {
        let tri = wall.triangles[t];
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            if uses[&key(a, b)] == 1 {
                rim.push(([a, b], t));
            }
        }
    }
    let rim_vertices: BTreeSet<usize> = rim.iter().flat_map(|(e, _)| *e).collect();
    // as many rows as asked, and more where the solid is thick beside
    // the edges of its rim
    let n = ask.layers.max(rows_for(
        ask.motion.thickness(),
        rim.iter()
            .map(|(e, _)| (wall.vertices[e[0]] - wall.vertices[e[1]]).length()),
    ));
    let master_triangles: Vec<[usize; 3]> = tm.iter().map(|&t| wall.triangles[t]).collect();

    // what is replaced, and where its classes lie
    let old: Vec<usize> = (0..wall.triangles.len())
        .filter(|&t| matches!(role[wall.class[t]], Some(r) if r != Role::End(master)))
        .collect();
    let of_role = |want: Role| -> Vec<usize> {
        (old.iter().copied())
            .filter(|&t| role[wall.class[t]] == Some(want))
            .collect()
    };
    let far_old = of_role(Role::End(far));
    let side_old = of_role(Role::Side);
    if far_old.is_empty() || (side_old.is_empty() && !rim.is_empty()) {
        return Err("its far face or its side faces have no triangles".to_string());
    }
    let far_finder = Finder::new(&wall.vertices, &wall.triangles, far_old);
    let side_finder = Finder::new(&wall.vertices, &wall.triangles, side_old);
    let mut old_area: BTreeMap<usize, f64> = BTreeMap::new();
    for &t in &old {
        *old_area.entry(wall.class[t]).or_default() +=
            normal_of(&wall.vertices, wall.triangles[t]).length() / 2.0;
    }

    // the image of every master point, and the columns up the rim
    let mut far_of: BTreeMap<usize, usize> = BTreeMap::new();
    let mut columns: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let master_vertices: BTreeSet<usize> = (tm.iter()).flat_map(|&t| wall.triangles[t]).collect();
    for &v in &master_vertices {
        let between = if rim_vertices.contains(&v) {
            1..n
        } else {
            n..n
        };
        let mut column = vec![v];
        for k in between.chain(std::iter::once(n)) {
            column.push(wall.vertices.len());
            let p = ask.motion.at(wall.vertices[v], master, k as f64 / n as f64);
            wall.vertices.push(p);
        }
        far_of.insert(v, column[column.len() - 1]);
        if rim_vertices.contains(&v) {
            columns.insert(v, column);
        }
    }

    // the far face: the image of the master, class by class
    let mut built: Vec<([usize; 3], usize)> = Vec::new();
    let mut votes: BTreeMap<usize, BTreeMap<usize, f64>> = BTreeMap::new();
    let mut images: Vec<([usize; 3], usize)> = Vec::new();
    for &t in &tm {
        let tri = wall.triangles[t];
        let image = tri.map(|v| far_of[&v]);
        let q = centre_of(&wall.vertices, image);
        let Some(found) = far_finder.closest(&wall.vertices, &wall.triangles, q) else {
            return Err("its far face has no triangles".to_string());
        };
        let area = normal_of(&wall.vertices, image).length() / 2.0;
        *votes
            .entry(wall.class[t])
            .or_default()
            .entry(wall.class[found])
            .or_default() += area;
        images.push((image, t));
    }
    let mut far_class: HashMap<usize, usize> = HashMap::new();
    for (&from, to) in &votes {
        let total: f64 = to.values().sum();
        let mut best: Vec<(usize, f64)> = to.iter().map(|(&c, &a)| (c, a)).collect();
        best.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        let Some(&(class, share)) = best.first() else {
            continue;
        };
        if share < 0.9 * total {
            return Err(
                "the face opposite is cut by a line (the rim of a contact) its start face has not"
                    .to_string(),
            );
        }
        far_class.insert(from, class);
    }
    let mut new_area: BTreeMap<usize, f64> = BTreeMap::new();
    for &(image, t) in &images {
        let from = wall.class[t];
        let class = far_class[&from];
        // the image turns as the master does; see the module's notes on
        // which way a class looks
        let tri = if outward[from] == outward[class] {
            [image[0], image[2], image[1]]
        } else {
            image
        };
        *new_area.entry(class).or_default() += normal_of(&wall.vertices, tri).length() / 2.0;
        built.push((tri, class));
    }

    // the side faces: a strip of quadrilaterals per rim edge
    for &([a, b], t) in &rim {
        let from = wall.class[t];
        let mut class: Option<usize> = None;
        let mut quads: Vec<[usize; 4]> = Vec::with_capacity(n);
        for k in 0..n {
            let quad = [
                columns[&a][k],
                columns[&b][k],
                columns[&b][k + 1],
                columns[&a][k + 1],
            ];
            let q = quad
                .iter()
                .fold(Vec3::new(0.0, 0.0, 0.0), |s, &v| s + wall.vertices[v])
                / 4.0;
            let Some(found) = side_finder.closest(&wall.vertices, &wall.triangles, q) else {
                return Err("its side faces have no triangles".to_string());
            };
            let c = wall.class[found];
            if class.is_some_and(|x| x != c) {
                return Err(
                    "another part touches one of its side faces over a part of the thickness only"
                        .to_string(),
                );
            }
            class = Some(c);
            quads.push(quad);
        }
        let Some(class) = class else { continue };
        for [p, q, r, s] in quads {
            for tri in [[p, q, r], [p, r, s]] {
                let tri = if outward[from] == outward[class] {
                    [tri[0], tri[2], tri[1]]
                } else {
                    tri
                };
                *new_area.entry(class).or_default() +=
                    normal_of(&wall.vertices, tri).length() / 2.0;
                built.push((tri, class));
            }
        }
    }
    // every face that is replaced is covered again
    for (class, &was) in &old_area {
        let now = new_area.get(class).copied().unwrap_or(0.0);
        if (now - was).abs() > 0.02 * was {
            return Err(format!(
                "a face of it is not covered by the sweep (area {now:.4e} for {was:.4e}): its two ends differ, or a side face does not reach from end to end"
            ));
        }
    }

    // out with the old triangles
    let gone: HashSet<usize> = old.iter().copied().collect();
    let mut removed_edges: HashSet<(usize, usize)> = HashSet::new();
    for &t in &old {
        let tri = wall.triangles[t];
        for k in 0..3 {
            removed_edges.insert(key(tri[k], tri[(k + 1) % 3]));
        }
    }
    let mut new_edges: HashSet<(usize, usize)> = HashSet::new();
    for (tri, _) in &built {
        for k in 0..3 {
            new_edges.insert(key(tri[k], tri[(k + 1) % 3]));
        }
    }
    let mut triangles: Vec<[usize; 3]> = Vec::new();
    let mut class: Vec<usize> = Vec::new();
    for t in 0..wall.triangles.len() {
        if !gone.contains(&t) {
            triangles.push(wall.triangles[t]);
            class.push(wall.class[t]);
        }
    }
    let stays = triangles.len();

    // the zip: free faces that ended on a replaced face still hold its
    // old points along the line they shared
    let hangs = |e: (usize, usize)| removed_edges.contains(&e) && !new_edges.contains(&e);
    let mut targets: Vec<usize> = Vec::new();
    for v in &rim_vertices {
        targets.extend(columns[v].iter().copied());
    }
    let target_set: HashSet<usize> = targets.iter().copied().collect();
    let mut hanging: BTreeMap<usize, f64> = BTreeMap::new();
    for tri in &triangles[..stays] {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            if hangs(key(a, b)) {
                let length = (wall.vertices[a] - wall.vertices[b]).length();
                for v in [a, b] {
                    if !target_set.contains(&v) {
                        let reach = hanging.entry(v).or_insert(0.0);
                        *reach = reach.max(length);
                    }
                }
            }
        }
    }
    let target_points: Vec<Vec3> = targets.iter().map(|&v| wall.vertices[v]).collect();
    let target_tree = KdTree::new(&target_points);
    let mut snap: HashMap<usize, usize> = HashMap::new();
    for (&v, &reach) in &hanging {
        let Some(&(d2, i)) = target_tree.nearest_to(wall.vertices[v], 1).first() else {
            return Err("a neighbour ends on its far rim, which has no points".to_string());
        };
        // a point one edge from the twin of its neighbour is as far as its
        // reach, to rounding
        if !within_reach(d2.sqrt(), reach) {
            return Err(
                "a neighbour's point on its far rim is far from every point of the sweep"
                    .to_string(),
            );
        }
        snap.insert(v, targets[i]);
    }
    // the lines of the sweep that free faces can end on: the far rim and
    // the upright edges
    let mut line: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut link = |a: usize, b: usize| {
        line.entry(a).or_default().push(b);
        line.entry(b).or_default().push(a);
    };
    for &([a, b], _) in &rim {
        link(columns[&a][n], columns[&b][n]);
    }
    for v in &rim_vertices {
        for k in 0..n {
            link(columns[v][k], columns[v][k + 1]);
        }
    }
    let path = |from: usize, to: usize| -> Option<Vec<usize>> {
        // breadth first, a few steps only: the two ends were neighbours
        let mut came: HashMap<usize, usize> = HashMap::new();
        let mut queue: VecDeque<(usize, usize)> = VecDeque::from([(from, 0)]);
        came.insert(from, from);
        while let Some((v, depth)) = queue.pop_front() {
            if v == to {
                let mut way = vec![to];
                let mut at = to;
                while at != from {
                    at = came[&at];
                    way.push(at);
                }
                way.reverse();
                return Some(way);
            }
            if depth == 24 {
                continue;
            }
            let mut next: Vec<usize> = line.get(&v).cloned().unwrap_or_default();
            next.sort_unstable();
            for w in next {
                if let std::collections::hash_map::Entry::Vacant(e) = came.entry(w) {
                    e.insert(v);
                    queue.push_back((w, depth + 1));
                }
            }
        }
        None
    };
    let closed =
        |c: usize| role[c].is_some() || wall.classes[c].faces.iter().any(|f| frozen.contains(f));
    let mut moved_points: HashSet<usize> = HashSet::new();
    let mut fanned = 0usize;
    let mut zipped: Vec<([usize; 3], usize)> = Vec::new();
    let mut untouched: Vec<bool> = vec![true; stays];
    for t in 0..stays {
        let tri = triangles[t];
        let was = normal_of(&wall.vertices, tri);
        let mut todo: Vec<([usize; 3], [bool; 3])> = Vec::new();
        // which of its edges hung on a replaced face
        let hung: [bool; 3] = std::array::from_fn(|k| hangs(key(tri[k], tri[(k + 1) % 3])));
        let now = tri.map(|v| snap.get(&v).copied().unwrap_or(v));
        if now == tri && !hung.iter().any(|&h| h) {
            continue;
        }
        untouched[t] = false;
        if closed(class[t]) {
            return Err(
                "a face beside it that is already swept would have to change with it".to_string(),
            );
        }
        for (v, w) in tri.iter().zip(&now) {
            if v != w {
                moved_points.insert(*v);
            }
        }
        if now[0] == now[1] || now[1] == now[2] || now[2] == now[0] {
            continue;
        }
        todo.push((now, hung));
        while let Some((tri, hung)) = todo.pop() {
            // the first hanging edge that is not an edge of the sweep
            let open =
                (0..3).find(|&k| hung[k] && !new_edges.contains(&key(tri[k], tri[(k + 1) % 3])));
            let Some(k) = open else {
                let turned = normal_of(&wall.vertices, tri);
                if turned.dot(was) <= 0.05 * turned.length() * was.length() {
                    return Err(
                        "a triangle beside its far rim folds when it takes the points of the sweep"
                            .to_string(),
                    );
                }
                zipped.push((tri, class[t]));
                continue;
            };
            let (a, b, x) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
            let Some(way) = path(a, b) else {
                return Err(
                    "a neighbour's edge on its far rim has no way along the points of the sweep"
                        .to_string(),
                );
            };
            fanned += 1;
            // the edges to the third point keep what they were
            let (before, after) = (hung[(k + 2) % 3], hung[(k + 1) % 3]);
            for (i, pair) in way.windows(2).enumerate() {
                let first = i == 0;
                let last = i + 2 == way.len();
                // triangle [p, q, x]: edges p-q (done), q-x, x-p
                todo.push((
                    [pair[0], pair[1], x],
                    [false, last && after, first && before],
                ));
            }
        }
    }
    let mut next_triangles: Vec<[usize; 3]> = Vec::new();
    let mut next_class: Vec<usize> = Vec::new();
    for t in 0..stays {
        if untouched[t] {
            next_triangles.push(triangles[t]);
            next_class.push(class[t]);
        }
    }
    let first_zipped = next_triangles.len();
    for (tri, c) in zipped.into_iter().chain(built) {
        next_triangles.push(tri);
        next_class.push(c);
    }
    let seeds: Vec<usize> = (first_zipped..next_triangles.len())
        .filter(|&t| !closed(next_class[t]))
        .collect();
    let flipped = relax(
        &wall.vertices,
        &mut next_triangles,
        &next_class,
        &seeds,
        &closed,
    );
    wall.triangles = next_triangles;
    wall.class = next_class;
    Ok(Swept {
        body: ask.body,
        master,
        layers: n,
        far: far_of,
        columns,
        master_triangles,
        rim: rim.iter().map(|(e, _)| *e).collect(),
        moved: moved_points.len(),
        fanned,
        flipped,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly_wall::assembly_wall_of;
    use crate::remesh::RemeshOptions;
    use mesh_step::assembly::assemble;
    use mesh_step::resolution::{Resolution, model_size};
    use mesh_step::step::read_step;
    use mesh_step::sweep::sweep;

    struct Case {
        wall: AssemblyWall,
        before: WallCheck,
        asks: Vec<SweepAsk>,
        /// The points on the rims of the two ends of every ask before
        /// the sweep.
        rims: Vec<[usize; 2]>,
        out: Vec<(String, Result<Swept, String>)>,
    }

    /// The free surface mesh of a fixture with every face a class of its
    /// own, then every solid that can be swept swept with `layers`
    /// (`only`: these bodies alone).
    fn swept_wall(file: &str, max_size: f64, layers: usize, only: &[&str]) -> Case {
        swept_wall_shared(file, max_size, layers, only, 0.0)
    }

    /// [`swept_wall`] with the start ends of the tube walls meshed for a
    /// radius between their two ([`start_stretch`] with `share`).
    fn swept_wall_shared(
        file: &str,
        max_size: f64,
        layers: usize,
        only: &[&str],
        share: f64,
    ) -> Case {
        let path = format!("{}/../../test-fixtures/{file}", env!("CARGO_MANIFEST_DIR"));
        let model = read_step(&std::fs::read(path).unwrap()).unwrap();
        let joined = assemble(&model);
        let tess = Resolution::default()
            .options(model_size(&joined.brep))
            .unwrap();
        let opts = RemeshOptions {
            max_size,
            min_size: max_size / 4.0,
            tolerance: max_size / 20.0,
            complex: true,
            ..RemeshOptions::default()
        };
        let tol = model.precision.unwrap_or(0.0).max(1e-9);
        let mut names = Vec::new();
        let mut asks = Vec::new();
        for (b, body) in model.bodies.iter().enumerate() {
            if !body.solid || !(only.is_empty() || only.contains(&body.name.as_str())) {
                continue;
            }
            if let Ok(s) = sweep(&model, b, tol) {
                names.push(body.name.clone());
                asks.push(SweepAsk::of(&model, &joined, b, &s, layers).unwrap());
            }
        }
        let stretch = start_stretch(&asks, share);
        let mut wall = assembly_wall_of(&joined, &tess, opts, &|f| f, None, &|side| side, &|f| {
            crate::assembly_wall::FaceAsk {
                stretch: stretch.get(&f).copied(),
                tolerance: None,
            }
        })
        .unwrap();
        let before = wall.check();
        let rims = (asks.iter())
            .map(|ask| {
                let role = roles(&wall, ask).unwrap();
                [0, 1].map(|end| rim_points(&wall, &role, end))
            })
            .collect();
        let out = sweep_walls(&mut wall, &asks);
        Case {
            wall,
            before,
            asks,
            rims,
            out: names.into_iter().zip(out).collect(),
        }
    }

    /// What every swept surface must show: the surface as closed as
    /// before, and for every solid the image of each master triangle and
    /// the two triangles of each rim edge and layer, on points that are
    /// the master's points moved by the motion.
    fn assert_swept(case: &Case) {
        let wall = &case.wall;
        let now = wall.check();
        assert_eq!(now.open_edges, 0);
        assert_eq!(now.double_triangles, 0);
        assert!(now.unclosed.iter().all(|&u| u == 0), "{:?}", now.unclosed);
        assert_eq!(sound(&case.before, &now), Ok(()));
        let have: HashSet<[usize; 3]> = (wall.triangles.iter())
            .map(|t| {
                let mut s = *t;
                s.sort_unstable();
                s
            })
            .collect();
        let has = |mut t: [usize; 3]| {
            t.sort_unstable();
            have.contains(&t)
        };
        for (ask, (name, built)) in case.asks.iter().zip(&case.out) {
            let s = built.as_ref().unwrap_or_else(|why| panic!("{name}: {why}"));
            let n = s.layers;
            assert!(!s.master_triangles.is_empty(), "{name}");
            for t in &s.master_triangles {
                assert!(has(*t), "{name}: a master triangle is gone");
                assert!(has(t.map(|v| s.far[&v])), "{name}: no image of {t:?}");
            }
            for &[a, b] in &s.rim {
                for k in 0..n {
                    let (p, q) = (s.columns[&a][k], s.columns[&b][k]);
                    let (r, u) = (s.columns[&b][k + 1], s.columns[&a][k + 1]);
                    assert!(
                        has([p, q, r]) && has([p, r, u]),
                        "{name}: no strip at layer {k}"
                    );
                }
            }
            for (v, &f) in &s.far {
                let want = ask.motion.at(wall.vertices[*v], s.master, 1.0);
                let off = (wall.vertices[f] - want).length();
                assert!(off < 1e-12, "{name}: point {f} is {off:e} off its image");
            }
            for (v, column) in &s.columns {
                assert_eq!(column.len(), n + 1, "{name}");
                assert_eq!(column[n], s.far[v], "{name}");
                for (k, &c) in column.iter().enumerate() {
                    let want = ask
                        .motion
                        .at(wall.vertices[*v], s.master, k as f64 / n as f64);
                    let off = (wall.vertices[c] - want).length();
                    assert!(off < 1e-12, "{name}: point {c} is {off:e} off its column");
                }
            }
        }
    }

    /// Invariant (MD-24): the far face of a swept solid carries the image
    /// of its start face triangle by triangle, its side faces carry one
    /// strip of two triangles per rim edge and layer, and the surface of
    /// all bodies and spaces is as closed as the free mesh was. On the
    /// heat exchanger: the five plates go first and their hole walls
    /// (three rings of quadrilaterals) become part of the outside of the
    /// seven tubes, which therefore start from their outside (end 1) and
    /// carry the image on their bore at the exact radius of 7.5 mm; the
    /// free faces of the housing and of the tubes that end on a far rim
    /// are zipped to it. Breaks when the far face keeps its free
    /// triangles, when a strip is left out or turned inside out (the body
    /// is then not closed), when a tube starts from its bore (the hole
    /// walls of the plates would not be in its image), or when a
    /// neighbour keeps its old points on a changed line (open edges). No
    /// other test builds a swept surface on curved faces or on a part
    /// that passes through others.
    #[test]
    fn the_heat_exchanger_gets_images_and_strips_on_tubes_and_plates() {
        let case = swept_wall(
            "heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step",
            0.0055,
            3,
            &[],
        );
        assert_eq!(case.out.len(), 12);
        assert_swept(&case);
        let mut moved = 0;
        for ((ask, (name, built)), rims) in case.asks.iter().zip(&case.out).zip(&case.rims) {
            let s = built.as_ref().unwrap();
            let tube = name.starts_with("tube_") && !name.starts_with("tube_sheet");
            // a plate starts from its first end: none has a tenth more
            // points on the rim of its second at these sizes
            assert_eq!(s.master, usize::from(tube), "{name}");
            assert!(tube || 10 * rims[1] <= 11 * rims[0], "{name}: {rims:?}");
            if let Motion::Tube {
                origin,
                axis,
                inner,
                ..
            } = ask.motion
            {
                assert!(tube && (inner - 0.0075).abs() < 1e-9, "{name}: {inner}");
                // every point of the bore is on the bore
                for &f in s.far.values() {
                    let d = case.wall.vertices[f] - origin;
                    let r = (d - axis * d.dot(axis)).length();
                    assert!((r - 0.0075).abs() < 1e-12, "{name}: radius {r}");
                }
            } else {
                assert!(!tube, "{name}");
                moved += s.moved;
            }
        }
        // the plates' far rims had other points than their start rims
        assert!(moved > 500, "{moved}");
        // the mesh grows by the strips, not by more
        let (was, now) = (91_778.0, case.wall.triangles.len() as f64);
        assert!((now / was - 1.108).abs() < 0.03, "{now} triangles");
    }

    /// Invariant (MD-24): solids that touch each other with their side
    /// faces are swept in an order in which every side strip is built
    /// once, and each takes as its start the end that already carries
    /// strips of others. A duct of four plates (the walls stand between
    /// floor and roof): all four are swept, the floor and the roof from
    /// different ends, and the walls are zipped to the far rims of the
    /// plates beside them; with only the floor asked, it still starts
    /// from the end the walls stand on, which is cut into three faces. A room of six walls round a closed space is
    /// swept wall by wall with every volume kept to rounding. Breaks when
    /// the order is the order of the file (a later plate then finds its
    /// side face frozen and is left out), when a plate alone starts from
    /// its uncut end (the rims of the contacts are then missing in the
    /// image), when the zip leaves old points on a far rim (open edges),
    /// or when flat walls lose volume. The
    /// heat exchanger test has no solids that touch side to end both
    /// ways.
    #[test]
    fn plates_that_stand_on_each_other_are_swept_in_an_order_that_fits() {
        let case = swept_wall("step-assemblies/duct.step", 0.15, 3, &[]);
        assert_eq!(case.out.len(), 4);
        assert_swept(&case);
        let master = |name: &str| {
            let (_, built) = case.out.iter().find(|(n, _)| n == name).unwrap();
            built.as_ref().unwrap().master
        };
        assert_ne!(master("floor"), master("roof"));
        let now = case.wall.check();
        for (n, b) in now.body_volume.iter().zip(&case.before.body_volume) {
            assert!((n - b).abs() <= 1e-9 * b.abs().max(1.0), "{n} for {b}");
        }

        let alone = swept_wall("step-assemblies/duct.step", 0.15, 2, &["floor"]);
        assert_eq!(alone.out.len(), 1);
        assert_swept(&alone);
        let floor = alone.out[0].1.as_ref().unwrap();
        assert_eq!(floor.layers, 2);
        // it starts from the end the walls stand on: their rims are lines
        // of that end, and the image takes them to the outside
        assert_eq!(floor.master, master("floor"));
        assert_eq!(alone.asks[0].ends[floor.master].len(), 3);
        assert_eq!(alone.asks[0].ends[1 - floor.master].len(), 1);

        let room = swept_wall("step-assemblies/room.step", 0.3, 3, &[]);
        assert_eq!(room.out.len(), 6);
        assert_swept(&room);
        let now = room.wall.check();
        assert!(
            (now.space_volume[0] - 1.0).abs() < 1e-9,
            "{:?}",
            now.space_volume
        );
    }

    /// How long the edges of the start end of the solid `name` are along
    /// its axis, over how long they are round it (the means of the two
    /// parts of every edge of its start triangles).
    fn along_over_round(case: &Case, name: &str) -> f64 {
        let i = case.out.iter().position(|(n, _)| n == name).unwrap();
        let s = case.out[i].1.as_ref().unwrap();
        let Motion::Tube { origin, axis, .. } = case.asks[i].motion else {
            panic!("{name} is no tube");
        };
        let (mut along, mut round) = (0.0, 0.0);
        for t in &s.master_triangles {
            for k in 0..3 {
                let (a, b) = (case.wall.vertices[t[k]], case.wall.vertices[t[(k + 1) % 3]]);
                let radial = (a + b) * 0.5 - origin;
                let radial = radial - axis * radial.dot(axis);
                let tangent = axis.cross(radial);
                let tangent = tangent / tangent.length();
                along += (b - a).dot(axis).abs();
                round += (b - a).dot(tangent).abs();
            }
        }
        along / round
    }

    /// Invariant (MD-24): the start end of a tube wall is meshed in a
    /// measure between its two radii, so that neither end carries the
    /// whole squeeze of the sweep: `start_stretch` names the faces of the
    /// end `sweep_walls` then starts from, and no face of a plate. A pipe
    /// alone starts from its bore (8 mm, outside 10 mm) and gets shorter
    /// edges round the axis there; a tube through a plate starts from its
    /// outside (the rims of the plate are there) and gets shorter edges
    /// along the axis. With `share` 0 nothing is asked and the mesh is
    /// the free one. Breaks when the start end is guessed otherwise than
    /// the sweep takes it (the stretch then lands on the far end, which
    /// is thrown away), when the factor is turned round (the squeeze
    /// grows), or when the remesher no longer measures the edges of a
    /// group in its stretch. No other test asks for a stretch.
    #[test]
    fn the_start_end_of_a_tube_wall_is_meshed_between_its_two_radii() {
        for (file, size, tube, start, want) in [
            ("step-assemblies/pipe.step", 0.003, "pipe", 0, (1.0, 1.125)),
            (
                "step-assemblies/tube_through_plate.step",
                0.002,
                "tube",
                1,
                (1.0 / 0.9375, 1.0),
            ),
        ] {
            let free = swept_wall(file, size, 3, &[]);
            assert!(start_stretch(&free.asks, 0.0).is_empty(), "{file}");
            let case = swept_wall_shared(file, size, 3, &[], 0.5);
            assert_swept(&case);
            let asked = start_stretch(&case.asks, 0.5);
            let mut faces: Vec<usize> = asked.keys().copied().collect();
            faces.sort_unstable();
            let mut ends = Vec::new();
            for (ask, (name, built)) in case.asks.iter().zip(&case.out) {
                let s = built.as_ref().unwrap();
                if matches!(ask.motion, Motion::Tube { .. }) {
                    assert_eq!(name, tube, "{file}");
                    assert_eq!(s.master, start, "{file}");
                    ends.extend(ask.ends[s.master].iter().copied());
                }
            }
            ends.sort_unstable();
            assert_eq!(faces, ends, "{file}");
            for s in asked.values() {
                assert!((s.along - want.0).abs() < 1e-9, "{file}: {s:?}");
                assert!((s.across - want.1).abs() < 1e-9, "{file}: {s:?}");
            }
            let (was, now) = (along_over_round(&free, tube), along_over_round(&case, tube));
            eprintln!("{file}: along over round {was:.3} free, {now:.3} shared");
            if start == 0 {
                assert!(now > 1.03 * was, "{file}: {was} to {now}");
            } else {
                assert!(now < 0.99 * was, "{file}: {was} to {now}");
            }
        }
    }

    /// Invariant (MD-24): a solid that is thick beside the edges of its
    /// rim is swept in more rows than were asked, so that no row is taller
    /// than [`ROW_ASPECT`] rim edges, and in no more than that takes; a
    /// thin one keeps the rows asked. The block of the two tubes (40 mm
    /// along its bores, whose rims have edges of under 1 mm) asked with
    /// three rows gets over ten here; the floor of the duct asked with two
    /// keeps two. Breaks when the rows asked are built whatever the
    /// thickness: the sides of the block then carry quadrilaterals of
    /// 13 mm by 0.8 mm, the tubes swept from them and the fluids in the
    /// tubes stand on needles, and the mesh has 56,005 faces above 70
    /// degrees in place of 81. The end-to-end test of that mesh is a full
    /// run; this one holds the rule on the surface.
    #[test]
    fn a_thick_solid_is_swept_in_rows_no_taller_than_its_rim_edges_ask() {
        assert_eq!(
            rows_for(0.04, [0.0008; 5].into_iter().chain([0.0023; 2])),
            34
        );
        assert_eq!(rows_for(0.002, [0.002; 4].into_iter()), 1);
        assert_eq!(rows_for(0.002, std::iter::empty()), 0);
        assert_eq!(rows_for(f64::NAN, [0.002; 4].into_iter()), 0);

        let case = swept_wall(
            "step-assemblies/two_tubes_in_block.step",
            0.003,
            3,
            &["block"],
        );
        let (_, built) = &case.out[0];
        let block = built.as_ref().unwrap();
        let mut rim: Vec<f64> = (block.rim.iter())
            .map(|e| (case.wall.vertices[e[0]] - case.wall.vertices[e[1]]).length())
            .collect();
        rim.sort_by(f64::total_cmp);
        let median = rim[rim.len() / 2];
        let thickness = case.asks[0].motion.thickness();
        assert!((thickness - 0.04).abs() < 1e-9, "{thickness}");
        let n = block.layers;
        assert!(n > 10, "{n} rows");
        assert!(thickness / n as f64 <= ROW_ASPECT * median * (1.0 + 1e-9));
        assert!(thickness / (n - 1) as f64 > ROW_ASPECT * median);
        // every column has a point per row
        assert!(block.columns.values().all(|c| c.len() == n + 1));
        sound(&case.before, &case.wall.check()).unwrap();

        let thin = swept_wall("step-assemblies/duct.step", 0.15, 2, &["floor"]);
        assert_eq!(thin.out[0].1.as_ref().unwrap().layers, 2);
    }

    /// Invariant (MD-24): a free plate starts from its first end, and from
    /// its second where that has more than a tenth more points on its
    /// rim (the outlet tube sheet of the heat exchanger at default sizes:
    /// 436 points on the header side, 521 on the shell side). The free
    /// faces beside the far end are zipped to the image of the start rim:
    /// to a finer rim point by point, to a coarser one only by giving up
    /// points. Two ends meshed alike differ by a few points (a baffle:
    /// 420 and 424) and keep the first end. Breaks when the first end is
    /// taken whatever the rims hold, or when a few points more turn a
    /// plate round. The test on the heat exchanger's surface is too
    /// coarse to have such a plate (300 and 312 points).
    #[test]
    fn a_free_plate_starts_from_the_end_with_clearly_more_rim_points() {
        assert_eq!(finer_end([436, 521], 0), 1);
        assert_eq!(finer_end([516, 431], 0), 0);
        assert_eq!(finer_end([420, 424], 0), 0);
        assert_eq!(finer_end([300, 312], 0), 0);
        assert_eq!(finer_end([521, 436], 1), 0);
        assert_eq!(finer_end([100, 110], 0), 0);
        assert_eq!(finer_end([100, 111], 0), 1);
    }

    /// Invariant (MD-24): a point of a neighbour that lies exactly one
    /// edge from the nearest point of the sweep is within reach, however
    /// the two lengths round, and a point clearly beyond its longest edge
    /// is not. Where the two rims of a plate are meshed alike but for one
    /// point, that point's nearest point of the sweep is the twin of its
    /// neighbour, as far away as the edge between the two is long. Breaks
    /// when the two lengths are compared bare: at default sizes the outlet
    /// tube sheet of the heat exchanger was then refused ("a neighbour's
    /// point on its far rim is far from every point of the sweep") and
    /// built of polyhedra. No other test has such a tie: the unit test on
    /// the heat exchanger's surface is too coarse for one.
    #[test]
    fn a_point_one_edge_from_the_sweep_is_within_reach() {
        let reach = 9.603e-4_f64;
        assert!(within_reach(reach, reach));
        // the distance through a square root, the edge as measured
        let (dx, dz) = (4.1e-4_f64, 8.683_788e-4_f64);
        let edge = (dx * dx + dz * dz).sqrt();
        for bits in [edge.to_bits() - 1, edge.to_bits(), edge.to_bits() + 1] {
            assert!(within_reach(f64::from_bits(bits), edge));
        }
        assert!(!within_reach(1.001 * reach, reach));
        assert!(!within_reach(f64::NAN, reach));
    }

    /// Invariant (MD-24): a plate with two free ends that are cut into as
    /// many faces can be swept from either, and the second try of a
    /// refused sweep starts from the other end than the first; a solid
    /// with one end to start from has no second try. The south wall of
    /// the duct (one face on each end) swept from each of its ends gives
    /// a surface as sound as the free one, with the other end's triangles
    /// kept; its floor (three faces on one end, where the walls stand on
    /// it) and a wall whose end is held by a part swept before start from
    /// one end only. At default sizes the inlet tube sheet of the heat
    /// exchanger is refused from its first end ("a triangle beside its
    /// far rim folds when it takes the points of the sweep") and swept
    /// from its second. Breaks when the second try starts from the same
    /// end as the first, when a turned sweep leaves the surface open, or
    /// when an end that holds the lines of contacts is given up. The
    /// other tests sweep every plate from one end.
    #[test]
    fn a_free_plate_can_be_swept_from_its_other_end() {
        let free = swept_wall("step-assemblies/duct.step", 0.15, 3, &["none"]);
        let good = swept_wall("step-assemblies/duct.step", 0.15, 3, &["south", "floor"]);
        let ask_of = |name: &str| {
            let at = good.out.iter().position(|(n, _)| n == name).unwrap();
            &good.asks[at]
        };
        let frozen = HashSet::new();
        let south = ask_of("south");
        let mut masters = Vec::new();
        for turned in [false, true] {
            let mut wall = free.wall.clone();
            let swept = sweep_one(&mut wall, south, &frozen, turned).unwrap();
            let now = wall.check();
            assert_eq!(sound(&free.before, &now), Ok(()), "turned {turned}");
            masters.push(swept.master);
        }
        assert_eq!(masters[1], 1 - masters[0]);
        // an end that carries a face of a part swept before holds the start
        let held: HashSet<usize> = south.ends[0].iter().copied().collect();
        let mut wall = free.wall.clone();
        let why = sweep_one(&mut wall, south, &held, true).unwrap_err();
        assert_eq!(why, "it has one end to start from");
        // and so does the end that is cut into more faces
        let mut wall = free.wall.clone();
        let why = sweep_one(&mut wall, ask_of("floor"), &frozen, true).unwrap_err();
        assert_eq!(why, "it has one end to start from");
    }

    /// Invariant: a solid that cannot be given its sweep is left exactly
    /// as the free mesh had it, with the reason, and the others are still
    /// swept. A plate asked with a thickness that is not its own gets
    /// images that do not land on its far face. Breaks when a failed
    /// sweep leaves half of its triangles behind (the trial is not thrown
    /// away) or stops the solids after it. No other test asks for a sweep
    /// that cannot be built.
    #[test]
    fn a_sweep_that_does_not_fit_leaves_the_solid_as_it_was() {
        let free = swept_wall("step-assemblies/duct.step", 0.15, 3, &["none"]);
        assert!(free.out.is_empty());
        let good = swept_wall("step-assemblies/duct.step", 0.15, 3, &["floor", "south"]);
        let mut asks = good.asks.clone();
        let Motion::Plate { normal, thickness } = asks[0].motion else {
            panic!("the floor is a plate");
        };
        asks[0].motion = Motion::Plate {
            normal,
            thickness: 1.5 * thickness,
        };
        let mut wall = free.wall.clone();
        let out = sweep_walls(&mut wall, &asks);
        let why = out[0].as_ref().unwrap_err();
        assert!(
            why.contains("not sound") || why.contains("not covered"),
            "{why}"
        );
        assert!(out[1].is_ok(), "{:?}", out[1]);
        // the floor's faces hold the triangles of the free mesh
        let area = |w: &AssemblyWall, f: usize| {
            let c = w.classes.iter().position(|c| c.faces == [f]).unwrap();
            (
                w.classes[c].area,
                w.class.iter().filter(|&&x| x == c).count(),
            )
        };
        for &f in asks[0].ends.iter().flatten() {
            let (a, n) = area(&wall, f);
            let (b, m) = area(&free.wall, f);
            assert!((a - b).abs() < 1e-12 && n >= m, "face {f}: {n} for {m}");
        }
    }
}
