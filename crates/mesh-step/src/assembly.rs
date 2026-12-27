//! The bodies of a STEP assembly joined to one surface: where two bodies
//! touch, the face they share is there once, with a body on each side, and
//! the edges that lie on each other are one edge (MD-03, MD-07).
//!
//! The work is done on the CAD faces themselves, not on triangles:
//!
//! 1. **Edges.** The end points of all edges are welded. An edge is cut at
//!    every point of another body on it and where it crosses an edge of
//!    another body on the same surface. Pieces between the same two points
//!    that lie on each other become one piece.
//! 2. **Faces.** Faces of different bodies on the same plane, cylinder,
//!    cone or sphere are laid over each other in a map of that surface (the
//!    plane itself; for the round ones a map about the axis like a map of
//!    the arctic, which has no seam). The pieces are the constraints of a
//!    constrained Delaunay triangulation ([`crate::planar`]); it only
//!    serves to find the regions between them. Which faces cover a region
//!    follows from crossing their boundaries, from the outside inwards: no
//!    point is tested against a curved boundary.
//! 3. **The result** is again a B-rep ([`Assembly::brep`]): a region two
//!    solids cover is one face of the first, with the second in front of
//!    it ([`Assembly::front`]). [`crate::tessellate`] then cuts every piece
//!    once, so the triangles of two bodies meet point by point.
//!
//! [`Assembly::sides`] names what lies on either side of every face: a
//! body, a closed space between the bodies (a fluid), or the outside.
//!
//! Arrangements of curves in a plane and their overlay are textbook
//! computational geometry (de Berg, Cheong, van Kreveld, Overmars 2008,
//! chapter 2); the sorting of faces round a shared edge is the radial edge
//! idea of Weiler (1988). A sphere has no map to the plane that holds all
//! of it: its map leaves out one point, which is put where no edge is near,
//! and the faces that hold that point cover the outside of the map. Faces
//! that lie on each other on a torus or a free-form surface are not joined
//! yet; their bodies are named in [`Assembly::problems`] where the result
//! shows it.

use std::collections::{BTreeMap, BTreeSet};
use std::hash::{BuildHasherDefault, DefaultHasher};

type HashMap<K, V> = std::collections::HashMap<K, V, BuildHasherDefault<DefaultHasher>>;
type HashSet<T> = std::collections::HashSet<T, BuildHasherDefault<DefaultHasher>>;

use crate::Vec3;
use crate::cad::{CadSurface, Frame, NurbsCurve};
use crate::planar::{Cdt, NONE, P2, Refused};
use crate::step::{StepBrep, StepEdge, StepFace};
use crate::tessellate::{TessOptions, Tessellation, Welder, cut_curve, weld_tolerance};
use crate::trimmed::TrimmedFace;

/// An edge of a loop and whether the loop runs it forward.
type Run = (usize, bool);

/// The bodies of a model as one surface.
#[derive(Clone, Debug, Default)]
pub struct Assembly {
    /// The faces of all bodies, cut along each other where bodies touch. A
    /// face two solids share is here once, as a face of the first of them
    /// ([`StepFace::body`]); both bodies list it. Edges that lay on each
    /// other are one edge.
    pub brep: StepBrep,
    /// For every face of [`Assembly::brep`], the solid in front of it (on
    /// the side its normal points to) where one touches it there.
    pub front: Vec<Option<usize>>,
    /// For every face of [`Assembly::brep`], the faces of the model it is
    /// a part of: one, or one of each body at a contact.
    pub source: Vec<Vec<usize>>,
    /// For every edge of [`Assembly::brep`], the edges of the model it is a
    /// piece of (or the whole of), the lowest number first.
    pub edge_source: Vec<Vec<usize>>,
    /// What could not be joined, by body names; empty when all is well.
    pub problems: Vec<String>,
}

/// What lies on one side of a face.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Side {
    /// The solid body of this number.
    Body(usize),
    /// The closed space of this number ([`Sides::spaces`]).
    Space(usize),
    /// The open surroundings.
    Outside,
}

/// A closed space between the bodies.
#[derive(Clone, Debug, PartialEq)]
pub struct Space {
    /// Its volume (m³).
    pub volume: f64,
    /// The faces around it.
    pub faces: Vec<usize>,
    /// The solid bodies around it.
    pub bodies: Vec<usize>,
    /// The surface bodies that close it (caps over its openings).
    pub caps: Vec<usize>,
}

/// Where two solid bodies touch.
#[derive(Clone, Debug, PartialEq)]
pub struct Contact {
    pub bodies: [usize; 2],
    /// The shared faces.
    pub faces: Vec<usize>,
    /// Their area (m²), measured on the triangles.
    pub area: f64,
}

/// What lies on either side of the faces of an [`Assembly`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Sides {
    /// Behind every face (against its normal) and in front of it.
    pub of_face: Vec<[Side; 2]>,
    pub spaces: Vec<Space>,
    pub contacts: Vec<Contact>,
    /// The volume of every body (m³; 0 for a surface body), measured on
    /// the triangles.
    pub body_volume: Vec<f64>,
    pub problems: Vec<String>,
}

// ------------------------------------------------------------------ helpers

/// The box of a curve's control points (the curve lies inside it).
fn hull(c: &NurbsCurve) -> (Vec3, Vec3) {
    let first = c.points.first().copied().unwrap_or(Vec3::ZERO);
    c.points.iter().fold((first, first), |(l, h), p| {
        (
            Vec3::new(l.x.min(p.x), l.y.min(p.y), l.z.min(p.z)),
            Vec3::new(h.x.max(p.x), h.y.max(p.y), h.z.max(p.z)),
        )
    })
}

fn in_box(p: Vec3, b: &(Vec3, Vec3), by: f64) -> bool {
    let out = |x: f64, a: f64, b: f64| x < a - by || x > b + by;
    !(out(p.x, b.0.x, b.1.x) || out(p.y, b.0.y, b.1.y) || out(p.z, b.0.z, b.1.z))
}

fn boxes_meet(a: &(Vec3, Vec3), b: &(Vec3, Vec3), by: f64) -> bool {
    let apart = |a0: f64, a1: f64, b0: f64, b1: f64| a1 + by < b0 || b1 + by < a0;
    !(apart(a.0.x, a.1.x, b.0.x, b.1.x)
        || apart(a.0.y, a.1.y, b.0.y, b.1.y)
        || apart(a.0.z, a.1.z, b.0.z, b.1.z))
}

/// Whether two surfaces are the same plane, cylinder, cone or sphere, to
/// `tol` over a model of the size `reach`. Other kinds are never the same
/// here: they are not joined.
pub fn same_surface(a: &CadSurface, b: &CadSurface, tol: f64, reach: f64) -> bool {
    let parallel = |x: Vec3, y: Vec3| x.cross(y).length() * reach <= tol;
    match (a, b) {
        (CadSurface::Plane { frame: f }, CadSurface::Plane { frame: g }) => {
            parallel(f.z, g.z) && (g.origin - f.origin).dot(f.z).abs() <= tol
        }
        (
            CadSurface::Cylinder {
                frame: f,
                radius: r,
            },
            CadSurface::Cylinder {
                frame: g,
                radius: s,
            },
        ) => {
            let d = g.origin - f.origin;
            (r - s).abs() <= tol && parallel(f.z, g.z) && (d - f.z * d.dot(f.z)).length() <= tol
        }
        (
            CadSurface::Cone {
                frame: f,
                radius: r,
                semi_angle: x,
            },
            CadSurface::Cone {
                frame: g,
                radius: s,
                semi_angle: y,
            },
        ) => {
            // the same tip and the same way to widen
            let widens = |f: &Frame, angle: f64| f.z * angle.signum();
            let tip = |f: &Frame, r: f64, angle: f64| f.origin - f.z * (r / angle.tan());
            let d = tip(g, *s, *y) - tip(f, *r, *x);
            let along = d.dot(f.z);
            x.sin().abs() > 1e-6
                && y.sin().abs() > 1e-6
                && widens(f, *x).dot(widens(g, *y)) > 0.0
                && parallel(f.z, g.z)
                && (x.abs() - y.abs()).abs() * reach <= tol
                && (d - f.z * along).length() <= tol
                && (along * x.sin()).abs() <= tol
        }
        (
            CadSurface::Sphere {
                frame: f,
                radius: r,
            },
            CadSurface::Sphere {
                frame: g,
                radius: s,
            },
        ) => (r - s).abs() <= tol && (g.origin - f.origin).length() <= tol,
        _ => false,
    }
}

/// A map of a surface to the plane, without a seam: a plane's own
/// coordinates; a surface about an axis round it, with the sense of
/// rotation kept as it is seen from outside.
struct Chart {
    surface: CadSurface,
    round: Option<Round>,
    /// The faces that hold the one point a sphere's map cannot hold (the
    /// pole opposite its middle): they cover the map's outside.
    outer: BTreeSet<usize>,
}

/// How a surface about an axis is put round the middle of its map.
enum Round {
    /// The way along the axis falls from this value with the distance from
    /// the middle.
    Falling(f64),
    /// A cone that widens along its axis: the distance from the tip.
    FromTip(f64),
}

impl Chart {
    /// The map of `surface` for faces with the points `on` on their edges;
    /// `far`: of a sphere (by its middle and radius) a direction in which
    /// no edge is near, and the faces that hold the point there.
    fn new(
        surface: &CadSurface,
        on: impl Iterator<Item = Vec3>,
        far: impl Fn(Vec3, f64) -> Option<(Vec3, BTreeSet<usize>)>,
    ) -> Option<Self> {
        let mut surface = surface.clone();
        let mut outer = BTreeSet::new();
        let round = match &mut surface {
            CadSurface::Cylinder { frame, radius } => {
                let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
                for p in on {
                    let z = frame.local(p).z;
                    low = low.min(z);
                    high = high.max(z);
                }
                if low > high {
                    (low, high) = (0.0, 0.0);
                }
                Some(Round::Falling(high + (high - low).max(*radius)))
            }
            CadSurface::Cone {
                radius, semi_angle, ..
            } => {
                // the tip is the middle of the map
                let tip = -*radius / semi_angle.sin();
                Some(if *semi_angle > 0.0 {
                    Round::FromTip(tip)
                } else {
                    Round::Falling(tip)
                })
            }
            CadSurface::Sphere { frame, radius } => {
                // the one point the map cannot hold is the pole opposite its
                // middle: it lies off every edge, and the faces that hold it
                // are those of the map's outside
                let (away, holding) = far(frame.origin, *radius)?;
                outer = holding;
                let side = if away.x.abs() < 0.9 {
                    Vec3::new(1.0, 0.0, 0.0)
                } else {
                    Vec3::new(0.0, 1.0, 0.0)
                };
                *frame = Frame::from_axes(frame.origin, away * -1.0, side)?;
                Some(Round::Falling(std::f64::consts::FRAC_PI_2))
            }
            _ => None,
        };
        Some(Self {
            surface,
            round,
            outer,
        })
    }

    fn to(&self, p: Vec3) -> Option<P2> {
        let (.., (u, v)) = self.surface.locate(p, None)?;
        Some(match self.round {
            None => [u, v],
            Some(Round::Falling(top)) => {
                let r = top - v;
                [r * u.cos(), r * u.sin()]
            }
            Some(Round::FromTip(tip)) => {
                let r = v - tip;
                [r * u.cos(), -r * u.sin()]
            }
        })
    }
}

/// The directions a sphere is searched in for its far pole: spread evenly
/// (a spiral of the golden angle), the same in every run.
const FAR_DIRECTIONS: usize = 600;

/// The direction from the middle of a sphere in which the edges of `faces`
/// are farthest, and the faces (by their numbers `ids`) that hold the
/// point of the sphere there. `None` where every direction tried lies on
/// an edge.
fn far_pole(
    faces: &[TrimmedFace],
    ids: &[usize],
    edges: &[&NurbsCurve],
    centre: Vec3,
    radius: f64,
) -> Option<(Vec3, BTreeSet<usize>)> {
    let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
    let mut best: Option<(f64, Vec3)> = None;
    for k in 0..FAR_DIRECTIONS {
        let z = 1.0 - (2.0 * k as f64 + 1.0) / FAR_DIRECTIONS as f64;
        let (r, a) = ((1.0 - z * z).max(0.0).sqrt(), golden * k as f64);
        let d = Vec3::new(r * a.cos(), r * a.sin(), z);
        let p = centre + d * radius;
        let near = edges
            .iter()
            .map(|c| (c.closest(p).point - p).length())
            .fold(f64::INFINITY, f64::min);
        if best.is_none_or(|b| near > b.0) {
            best = Some((near, d));
        }
    }
    let (near, d) = best.filter(|b| b.0 > 1e-2 * radius)?;
    // a face holds the point or ends at an edge, which is `near` away
    let p = centre + d * radius;
    let holding = faces
        .iter()
        .zip(ids)
        .filter(|(f, _)| {
            f.closest(p)
                .is_some_and(|q| (q.point - p).length() < 0.5 * near)
        })
        .map(|(_, &id)| id)
        .collect();
    Some((d, holding))
}

/// Whether a curve is a straight line between its ends, to `tol`.
fn straight(c: &NurbsCurve, tol: f64) -> bool {
    let (Some(a), Some(b)) = (c.points.first(), c.points.last()) else {
        return true;
    };
    let d = *b - *a;
    let l = d.length();
    if l <= 0.0 {
        return false;
    }
    c.points
        .iter()
        .all(|p| (*p - *a).cross(d).length() <= tol * l)
}

/// Where two curves on one surface cross near the parameters `t1`, `t2`:
/// each point is moved to the other curve in turn. `None` where they run
/// along each other or do not meet.
fn crossing(c1: &NurbsCurve, c2: &NurbsCurve, t1: f64, t2: f64, tol: f64) -> Option<Vec3> {
    let (start, d1, _) = c1.eval(t1);
    let (_, d2, _) = c2.eval(t2);
    let sine = |a: Vec3, b: Vec3| a.cross(b).length() / (a.length() * b.length());
    // curves that run along each other do not cross
    if sine(d1, d2).partial_cmp(&0.02) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let mut p = start;
    for _ in 0..60 {
        let q = c2.closest(p).point;
        let next = c1.closest(q).point;
        let done = (next - q).length() <= 1e-3 * tol;
        p = next;
        if done {
            break;
        }
    }
    let q = c2.closest(p);
    let on = c1.closest(p);
    if (q.point - p).length() > tol
        || sine(on.tangent, q.tangent).partial_cmp(&0.02) != Some(std::cmp::Ordering::Greater)
    {
        return None;
    }
    Some((p + q.point) * 0.5)
}

/// The points of the model's edges, welded.
struct Vertices {
    points: Vec<Vec3>,
    welder: Welder,
}

impl Vertices {
    fn id(&mut self, p: Vec3) -> usize {
        if let Some(i) = self.welder.find(&self.points, p) {
            return i;
        }
        self.points.push(p);
        self.welder.add(self.points.len() - 1, p);
        self.points.len() - 1
    }
}

/// The pieces the edges are cut into, each once.
#[derive(Default)]
struct Pieces {
    curves: Vec<NurbsCurve>,
    ends: Vec<[usize; 2]>,
    by_ends: HashMap<(usize, usize), Vec<usize>>,
}

impl Pieces {
    /// The number of the piece `curve` between the vertices `ends`, and
    /// whether it runs as the piece of that number does: a piece that lies
    /// on an earlier one is that one.
    fn add(&mut self, curve: NurbsCurve, ends: [usize; 2], tol: f64) -> Run {
        let key = (ends[0].min(ends[1]), ends[0].max(ends[1]));
        let at = |c: &NurbsCurve, x: f64| {
            let (a, b) = c.domain();
            c.eval(a + (b - a) * x)
        };
        for &r in self.by_ends.get(&key).into_iter().flatten() {
            let other = &self.curves[r];
            let near = |c: &NurbsCurve, o: &NurbsCurve, x: f64| {
                let p = at(c, x).0;
                (o.closest(p).point - p).length() <= 2.0 * tol
            };
            let on = [0.25, 0.5, 0.75].iter().all(|&x| near(&curve, other, x))
                && near(other, &curve, 0.5);
            if !on {
                continue;
            }
            let same = if ends[0] != ends[1] {
                self.ends[r][0] == ends[0]
            } else {
                let (p, d, _) = at(&curve, 0.5);
                other.closest(p).tangent.dot(d) > 0.0
            };
            return (r, same);
        }
        self.curves.push(curve);
        self.ends.push(ends);
        let r = self.curves.len() - 1;
        self.by_ends.entry(key).or_default().push(r);
        (r, true)
    }

    fn start(&self, run: Run) -> usize {
        self.ends[run.0][usize::from(!run.1)]
    }

    fn end(&self, run: Run) -> usize {
        self.ends[run.0][usize::from(run.1)]
    }
}

/// A region between the pieces of the faces on one surface.
struct Region {
    /// The faces that cover it.
    cover: Vec<usize>,
    /// Its loops, the region to their left in the surface's map.
    loops: Vec<Vec<Run>>,
}

/// The loops of a face the other way round.
fn turned(loops: &[Vec<Run>]) -> Vec<Vec<Run>> {
    loops
        .iter()
        .map(|l| l.iter().rev().map(|&(p, fw)| (p, !fw)).collect())
        .collect()
}

/// The regions the pieces of `faces` (their loops in `loops`) cut their
/// surface into, each with the faces that cover it.
fn overlay(
    faces: &[usize],
    loops: &[Vec<Vec<Run>>],
    pieces: &Pieces,
    vertices: &[Vec3],
    chart: &Chart,
    tol: f64,
    o: &TessOptions,
) -> Result<Vec<Region>, String> {
    // the faces a piece bounds once (a seam, run twice, bounds none)
    let mut bounds: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &f in faces {
        let mut count: BTreeMap<usize, usize> = BTreeMap::new();
        for &(p, _) in loops[f].iter().flatten() {
            *count.entry(p).or_default() += 1;
        }
        for (p, n) in count {
            let of = bounds.entry(p).or_default();
            if n % 2 == 1 {
                of.push(f);
            }
        }
    }
    // every piece as a line of points in the map
    let mut points: Vec<P2> = Vec::new();
    let mut of_vertex: HashMap<usize, usize> = HashMap::default();
    let mut lines: Vec<(usize, Vec<usize>)> = Vec::new();
    let off = || "a point lies off its surface".to_string();
    for &p in bounds.keys() {
        let c = &pieces.curves[p];
        let (a, b) = c.domain();
        let closed = pieces.ends[p][0] == pieces.ends[p][1];
        let parts = if closed {
            4
        } else if straight(c, tol) {
            1
        } else {
            2
        };
        let ts = cut_curve(c, a, b, parts, o).ok_or("an edge could not be cut")?;
        let mut ids = Vec::with_capacity(ts.len());
        for (k, &t) in ts.iter().enumerate() {
            let end = if k == 0 {
                Some(pieces.ends[p][0])
            } else if k + 1 == ts.len() {
                Some(pieces.ends[p][1])
            } else {
                None
            };
            let id = match end {
                Some(v) => match of_vertex.get(&v) {
                    Some(&i) => i,
                    None => {
                        points.push(chart.to(vertices[v]).ok_or_else(off)?);
                        of_vertex.insert(v, points.len() - 1);
                        points.len() - 1
                    }
                },
                None => {
                    points.push(chart.to(c.point(t)).ok_or_else(off)?);
                    points.len() - 1
                }
            };
            ids.push(id);
        }
        lines.push((p, ids));
    }
    let (mut min, mut max) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in &points {
        for k in 0..2 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
        }
    }
    if points.len() < 3 {
        return Ok(Vec::new());
    }
    let mut cdt = Cdt::new(min, max);
    let mut number = Vec::with_capacity(points.len());
    for &p in &points {
        match cdt.insert(p) {
            Ok(i) => number.push(i),
            Err(Refused::Duplicate(_)) => {
                return Err("two edges meet where neither has a point".into());
            }
            Err(_) => return Err("a point could not be placed in the surface's map".into()),
        }
    }
    // the segments, and the piece each is of
    let mut segment: HashMap<(usize, usize), (usize, usize)> = HashMap::default();
    for (l, (_, ids)) in lines.iter().enumerate() {
        for k in 0..ids.len() - 1 {
            let (a, b) = (number[ids[k]], number[ids[k + 1]]);
            if a == b || segment.insert((a.min(b), a.max(b)), (l, k)).is_some() {
                return Err("two edges fall on each other".into());
            }
            cdt.constrain(a, b)?;
        }
    }
    // a segment that is gone was crossed by another
    if segment
        .keys()
        .any(|&(a, b)| !(cdt.has_edge(a, b) && cdt.is_constrained(a, b)))
    {
        return Err("two edges cross where neither has a point".into());
    }
    let regions = cdt.label_regions();
    let alive: Vec<usize> = (0..cdt.tris.len()).filter(|&t| cdt.alive[t]).collect();
    // the faces that cover each region: every piece crossed, from the
    // outside inwards, changes them by the faces it bounds
    let mut across: Vec<Vec<(usize, usize)>> = vec![Vec::new(); regions];
    for &t in &alive {
        for i in 0..3 {
            let [a, b] = cdt.edge(t, i);
            let n = cdt.neighbour(t, i);
            if n == NONE || !cdt.is_constrained(a, b) {
                continue;
            }
            if let Some(&(l, _)) = segment.get(&(a.min(b), a.max(b))) {
                across[cdt.region[t]].push((cdt.region[n], lines[l].0));
            }
        }
    }
    // (the outside of a sphere's map is the place round its far pole,
    // which faces may hold)
    let mut cover: Vec<Option<BTreeSet<usize>>> = vec![None; regions];
    if let Some(first) = cover.first_mut() {
        *first = Some(chart.outer.clone());
    }
    let mut stack = vec![0usize];
    while let Some(r) = stack.pop() {
        let here = cover[r].clone().unwrap_or_default();
        for &(n, p) in &across[r] {
            let mut there = here.clone();
            for &f in bounds.get(&p).into_iter().flatten() {
                if !there.remove(&f) {
                    there.insert(f);
                }
            }
            match &cover[n] {
                None => {
                    cover[n] = Some(there);
                    stack.push(n);
                }
                Some(known) if *known != there => {
                    return Err("the edges of a face do not close".into());
                }
                Some(_) => {}
            }
        }
    }
    // the loops round every covered region
    let mut out: Vec<Option<Region>> = (0..regions).map(|_| None).collect();
    let mut seen: HashSet<(usize, usize)> = HashSet::default();
    for &t in &alive {
        let r = cdt.region[t];
        let covered = cover[r].as_ref().is_some_and(|c| !c.is_empty());
        for i in 0..3 {
            let [a, b] = cdt.edge(t, i);
            if !covered || !cdt.is_constrained(a, b) || seen.contains(&(t, i)) {
                continue;
            }
            // walk the loop: at the end of an edge, turn within the region
            // to the next constrained one
            let mut walk: Vec<[usize; 2]> = Vec::new();
            let (mut tc, mut k) = (t, i);
            let mut guard = 0usize;
            loop {
                seen.insert((tc, k));
                walk.push(cdt.edge(tc, k));
                loop {
                    guard += 1;
                    if guard > 6 * cdt.tris.len() + 16 {
                        return Err("a loop round a region does not close".into());
                    }
                    let next = (k + 1) % 3;
                    let [x, y] = cdt.edge(tc, next);
                    if cdt.is_constrained(x, y) {
                        k = next;
                        break;
                    }
                    let n = cdt.neighbour(tc, next);
                    let back = (n != NONE)
                        .then(|| (0..3).find(|&j| cdt.edge(n, j) == [y, x]))
                        .flatten();
                    let Some(j) = back else {
                        return Err("a loop round a region leaves the map".into());
                    };
                    (tc, k) = (n, j);
                }
                if (tc, k) == (t, i) {
                    break;
                }
            }
            // the segments as pieces: start where a piece starts
            let of = |e: &[usize; 2]| -> Option<(usize, usize, bool)> {
                let &(l, at) = segment.get(&(e[0].min(e[1]), e[0].max(e[1])))?;
                Some((l, at, number[lines[l].1[at]] == e[0]))
            };
            let first = walk.iter().position(|e| {
                of(e).is_some_and(|(l, at, forward)| {
                    at == if forward { 0 } else { lines[l].1.len() - 2 }
                })
            });
            let Some(first) = first else {
                return Err("a loop round a region has no start".into());
            };
            walk.rotate_left(first);
            let mut runs: Vec<Run> = Vec::new();
            let mut at = 0;
            while at < walk.len() {
                let Some((l, _, forward)) = of(&walk[at]) else {
                    return Err("a loop round a region leaves its edges".into());
                };
                runs.push((lines[l].0, forward));
                at += lines[l].1.len() - 1;
            }
            if at != walk.len() {
                return Err("a loop round a region ends inside an edge".into());
            }
            let region = out[r].get_or_insert_with(|| Region {
                cover: cover[r].iter().flatten().copied().collect(),
                loops: Vec::new(),
            });
            region.loops.push(runs);
        }
    }
    Ok(out.into_iter().flatten().collect())
}

// ------------------------------------------------------------------ assemble

/// Join the bodies of `model` where they touch (see the module).
pub fn assemble(model: &StepBrep) -> Assembly {
    let (diagonal, tol) = weld_tolerance(model);
    let mut problems: Vec<String> = Vec::new();
    let body_name = |f: usize| {
        model
            .bodies
            .get(model.faces[f].body)
            .map_or("?", |b| b.name.as_str())
    };
    // 1. the vertices: the ends of the edges; a closed edge starts where
    // its curve does
    let mut vertices = Vertices {
        points: Vec::new(),
        welder: Welder::new(tol),
    };
    let closed = |e: &StepEdge| (e.ends[0] - e.ends[1]).length() <= tol;
    // (the open edges first: their ends are the points the triangles of a
    // single body have today)
    let mut ends: Vec<[usize; 2]> = model
        .edges
        .iter()
        .map(|e| {
            if closed(e) {
                [usize::MAX; 2]
            } else {
                e.ends.map(|p| vertices.id(p))
            }
        })
        .collect();
    for (e, edge) in model.edges.iter().enumerate() {
        if closed(edge) {
            ends[e] = [vertices.id(edge.curve.point(edge.curve.domain().0)); 2];
        }
    }
    // the body of every edge (edges are not shared between bodies)
    let mut edge_body = vec![usize::MAX; model.edges.len()];
    for f in &model.faces {
        for &(e, _) in f.loops.iter().flatten() {
            edge_body[e] = f.body;
        }
    }
    // 2. the faces on one plane, cylinder, cone or sphere, where more than
    // one body has a face there
    let mut group_of: Vec<usize> = (0..model.faces.len()).collect();
    let mut firsts: Vec<usize> = Vec::new();
    for (f, face) in model.faces.iter().enumerate() {
        if !matches!(
            face.surface,
            CadSurface::Plane { .. }
                | CadSurface::Cylinder { .. }
                | CadSurface::Cone { .. }
                | CadSurface::Sphere { .. }
        ) {
            continue;
        }
        let found = firsts
            .iter()
            .copied()
            .find(|&g| same_surface(&model.faces[g].surface, &face.surface, tol, diagonal));
        match found {
            Some(g) => group_of[f] = g,
            None => firsts.push(f),
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (f, &g) in group_of.iter().enumerate() {
        groups.entry(g).or_default().push(f);
    }
    groups.retain(|_, faces| {
        let first = model.faces[faces[0]].body;
        faces.iter().any(|&f| model.faces[f].body != first)
    });
    let charts: BTreeMap<usize, Chart> = groups
        .iter()
        .filter_map(|(&g, faces)| {
            let on = faces
                .iter()
                .flat_map(|&f| model.faces[f].loops.iter().flatten())
                .flat_map(|&(e, _)| model.edges[e].curve.points.iter().copied());
            let far = |centre: Vec3, radius: f64| {
                let trimmed: Vec<TrimmedFace> = (faces.iter())
                    .map(|&f| model.trimmed(&model.faces[f]).0)
                    .collect();
                let edges: BTreeSet<usize> = faces
                    .iter()
                    .flat_map(|&f| model.faces[f].loops.iter().flatten())
                    .map(|&(e, _)| e)
                    .collect();
                let curves: Vec<&NurbsCurve> =
                    edges.iter().map(|&e| &model.edges[e].curve).collect();
                far_pole(&trimmed, faces, &curves, centre, radius)
            };
            Some((g, Chart::new(&model.faces[g].surface, on, far)?))
        })
        .collect();
    // (a sphere with edges so close all over it that no point is clear of
    // them has no map: its bodies are named, not joined wrongly)
    for (g, faces) in &groups {
        if charts.contains_key(g) {
            continue;
        }
        let names: BTreeSet<&str> = faces.iter().map(|&f| body_name(f)).collect();
        problems.push(format!(
            "the faces of {} on one {} could not be laid over each other: no point of it is clear of their edges",
            names.into_iter().collect::<Vec<_>>().join(", "),
            model.faces[*g].surface.kind()
        ));
    }
    groups.retain(|g, _| charts.contains_key(g));
    // 3. where edges of different bodies cross on such a surface
    let boxes: Vec<(Vec3, Vec3)> = model.edges.iter().map(|e| hull(&e.curve)).collect();
    let fine = TessOptions {
        chord: (1e-5 * diagonal).max(tol),
        angle_deg: 2.0,
        max_edge: None,
    };
    for (g, faces) in &groups {
        let chart = &charts[g];
        let edges: BTreeSet<usize> = faces
            .iter()
            .flat_map(|&f| model.faces[f].loops.iter().flatten())
            .map(|&(e, _)| e)
            .collect();
        let lines: Vec<(usize, Vec<f64>, Vec<P2>)> = edges
            .iter()
            .filter_map(|&e| {
                let c = &model.edges[e].curve;
                let (a, b) = c.domain();
                let spans = c.knots.windows(2).filter(|w| w[1] > w[0]).count().max(1);
                let ts = cut_curve(c, a, b, spans, &fine)?;
                let ps: Option<Vec<P2>> = ts.iter().map(|&t| chart.to(c.point(t))).collect();
                Some((e, ts, ps?))
            })
            .collect();
        for (i, (e1, t1, p1)) in lines.iter().enumerate() {
            for (e2, t2, p2) in &lines[i + 1..] {
                if edge_body[*e1] == edge_body[*e2] || !boxes_meet(&boxes[*e1], &boxes[*e2], tol) {
                    continue;
                }
                let (c1, c2) = (&model.edges[*e1].curve, &model.edges[*e2].curve);
                for k in 0..p1.len() - 1 {
                    let (a, b) = (p1[k], p1[k + 1]);
                    let d1 = [b[0] - a[0], b[1] - a[1]];
                    for m in 0..p2.len() - 1 {
                        let (c, d) = (p2[m], p2[m + 1]);
                        if a[0].max(b[0]) < c[0].min(d[0])
                            || c[0].max(d[0]) < a[0].min(b[0])
                            || a[1].max(b[1]) < c[1].min(d[1])
                            || c[1].max(d[1]) < a[1].min(b[1])
                        {
                            continue;
                        }
                        let d2 = [d[0] - c[0], d[1] - c[1]];
                        let den = d1[0] * d2[1] - d1[1] * d2[0];
                        let scale = (d1[0].hypot(d1[1])) * (d2[0].hypot(d2[1]));
                        if den.abs() <= 1e-12 * scale {
                            continue;
                        }
                        let w = [c[0] - a[0], c[1] - a[1]];
                        let s = (w[0] * d2[1] - w[1] * d2[0]) / den;
                        let t = (w[0] * d1[1] - w[1] * d1[0]) / den;
                        let inside = |x: f64| (-1e-9..=1.0 + 1e-9).contains(&x);
                        if !(inside(s) && inside(t)) {
                            continue;
                        }
                        let at1 = t1[k] + (t1[k + 1] - t1[k]) * s.clamp(0.0, 1.0);
                        let at2 = t2[m] + (t2[m + 1] - t2[m]) * t.clamp(0.0, 1.0);
                        if let Some(p) = crossing(c1, c2, at1, at2, tol) {
                            vertices.id(p);
                        }
                    }
                }
            }
        }
    }
    // 4. every edge cut at the vertices on it, 5. pieces on each other one
    let mut pieces = Pieces::default();
    let mut of_edge: Vec<Vec<Run>> = Vec::with_capacity(model.edges.len());
    for (e, edge) in model.edges.iter().enumerate() {
        let c = &edge.curve;
        let (a, b) = c.domain();
        let mut cuts: Vec<(f64, usize)> = Vec::new();
        for (v, &p) in vertices.points.iter().enumerate() {
            if v == ends[e][0] || v == ends[e][1] || !in_box(p, &boxes[e], tol) {
                continue;
            }
            let cp = c.closest(p);
            let t = cp.parameter;
            let inside = (t - a).min(b - t) > 1e-9 * (b - a);
            if (cp.point - p).length() <= tol && !cp.at_end && inside {
                cuts.push((t, v));
            }
        }
        cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
        cuts.dedup_by(|x, y| x.1 == y.1 || (x.0 - y.0).abs() <= 1e-9 * (b - a));
        let mut runs = Vec::with_capacity(cuts.len() + 1);
        let mut from = (a, ends[e][0]);
        for to in cuts.into_iter().chain([(b, ends[e][1])]) {
            let whole = from.0 == a && to.0 == b;
            let part = if whole {
                Some(c.clone())
            } else {
                c.between(from.0, to.0)
            };
            match part {
                Some(part) => {
                    runs.push(pieces.add(part, [from.1, to.1], tol));
                    from = to;
                }
                // too short a part: the cut is left out
                None if to.0 < b => {}
                None => {
                    runs.push(pieces.add(c.clone(), ends[e], tol));
                    problems.push(format!(
                        "an edge of body {} could not be cut where another body meets it",
                        model
                            .bodies
                            .get(edge_body[e])
                            .map_or("?", |b| b.name.as_str())
                    ));
                }
            }
        }
        of_edge.push(runs);
    }
    // 6. the loops of the faces in pieces
    let mut loops: Vec<Vec<Vec<Run>>> = Vec::with_capacity(model.faces.len());
    for (f, face) in model.faces.iter().enumerate() {
        let mut out = Vec::with_capacity(face.loops.len());
        for l in &face.loops {
            let runs_of = |&(e, forward): &Run| -> Vec<Run> {
                if forward {
                    of_edge[e].clone()
                } else {
                    of_edge[e].iter().rev().map(|&(p, s)| (p, !s)).collect()
                }
            };
            let mut parts: Vec<Vec<Run>> = l.iter().map(runs_of).collect();
            // a closed edge among others starts where the loop enters it
            if parts.len() > 1 {
                for i in 0..parts.len() {
                    let (e, _) = l[i];
                    if ends[e][0] != ends[e][1] || parts[i].len() < 2 {
                        continue;
                    }
                    let before = &parts[(i + parts.len() - 1) % parts.len()];
                    let Some(&last) = before.last() else { continue };
                    let entry = pieces.end(last);
                    if let Some(k) = parts[i].iter().position(|&r| pieces.start(r) == entry) {
                        parts[i].rotate_left(k);
                    }
                }
            }
            let runs: Vec<Run> = parts.into_iter().flatten().collect();
            let closes = (0..runs.len())
                .all(|i| pieces.end(runs[i]) == pieces.start(runs[(i + 1) % runs.len()]));
            if !closes {
                problems.push(format!(
                    "a loop of face {f} of body {} does not close",
                    body_name(f)
                ));
            }
            out.push(runs);
        }
        loops.push(out);
    }
    // 7. the faces on one surface laid over each other
    let mut brep = StepBrep {
        unit: model.unit.clone(),
        to_metre: model.to_metre,
        precision: model.precision,
        system: model.system.clone(),
        bodies: model.bodies.clone(),
        faces: Vec::new(),
        edges: (0..pieces.curves.len())
            .map(|p| StepEdge {
                curve: pieces.curves[p].clone(),
                ends: pieces.ends[p].map(|v| vertices.points[v]),
                faces: Vec::new(),
            })
            .collect(),
        skipped: model.skipped.clone(),
        notes: model.notes.clone(),
    };
    let mut front: Vec<Option<usize>> = Vec::new();
    let mut source: Vec<Vec<usize>> = Vec::new();
    let mut parts_of: Vec<Vec<usize>> = vec![Vec::new(); model.faces.len()];
    let mut emit = |brep: &mut StepBrep,
                    parts_of: &mut Vec<Vec<usize>>,
                    owner: usize,
                    loops: Vec<Vec<Run>>,
                    other: Option<usize>,
                    from: Vec<usize>| {
        let face = &model.faces[owner];
        let edges: BTreeSet<usize> = loops.iter().flatten().map(|r| r.0).collect();
        let number = brep.faces.len();
        for &e in &edges {
            brep.edges[e].faces.push(number);
        }
        brep.faces.push(StepFace {
            name: face.name.clone(),
            body: face.body,
            surface: face.surface.clone(),
            same_sense: face.same_sense,
            edges: edges.into_iter().collect(),
            loops,
            color: face.color,
        });
        front.push(other.map(|f| model.faces[f].body));
        for &f in &from {
            parts_of[f].push(number);
        }
        source.push(from);
    };
    let solid = |f: usize| {
        model
            .bodies
            .get(model.faces[f].body)
            .is_some_and(|b| b.solid)
    };
    // whether a face's outward normal is its group's surface normal
    let along = |f: usize, g: usize| -> bool {
        let face = &model.faces[f];
        let sign = match (&face.surface, &model.faces[g].surface) {
            (CadSurface::Plane { frame: a }, CadSurface::Plane { frame: b }) => a.z.dot(b.z) > 0.0,
            _ => true,
        };
        sign == face.same_sense
    };
    let mut done = vec![false; model.faces.len()];
    for (g, faces) in &groups {
        let mut regions = Err(String::new());
        for level in 0..3 {
            let o = TessOptions {
                chord: (1e-5 * diagonal).max(tol) / 16f64.powi(level),
                angle_deg: 5.0 / 4f64.powi(level),
                max_edge: None,
            };
            regions = overlay(
                faces,
                &loops,
                &pieces,
                &vertices.points,
                &charts[g],
                tol,
                &o,
            );
            if regions.is_ok() {
                break;
            }
        }
        let regions = match regions {
            Ok(r) => r,
            Err(why) => {
                let names: BTreeSet<&str> = faces.iter().map(|&f| body_name(f)).collect();
                problems.push(format!(
                    "the faces of {} on one {} could not be laid over each other: {why}",
                    names.into_iter().collect::<Vec<_>>().join(", "),
                    model.faces[*g].surface.kind()
                ));
                continue;
            }
        };
        for &f in faces {
            done[f] = true;
        }
        for region in regions {
            let solids: Vec<usize> = region.cover.iter().copied().filter(|&f| solid(f)).collect();
            let owner = solids.first().or(region.cover.first()).copied();
            let Some(owner) = owner else { continue };
            let other = solids.get(1).copied();
            if let Some(other) = other {
                let (a, b) = (body_name(owner), body_name(other));
                if solids.len() > 2 || model.faces[owner].body == model.faces[other].body {
                    problems.push(format!(
                        "faces of {a} and {b} lie on each other more than once"
                    ));
                } else if along(owner, *g) == along(other, *g) {
                    problems.push(format!("the bodies {a} and {b} run into each other"));
                }
            }
            // a face no other touches stays as it is
            let own: BTreeSet<usize> = loops[owner].iter().flatten().map(|r| r.0).collect();
            let here: BTreeSet<usize> = region.loops.iter().flatten().map(|r| r.0).collect();
            let from: Vec<usize> = match other {
                Some(other) => vec![owner, other],
                None => vec![owner],
            };
            let runs = if region.cover.len() == 1 && own == here {
                loops[owner].clone()
            } else if along(owner, *g) {
                region.loops
            } else {
                turned(&region.loops)
            };
            emit(&mut brep, &mut parts_of, owner, runs, other, from);
        }
    }
    for f in 0..model.faces.len() {
        if !done[f] {
            emit(&mut brep, &mut parts_of, f, loops[f].clone(), None, vec![f]);
        }
    }
    // 8. the bodies list their faces, shared ones too
    for body in &mut brep.bodies {
        let parts = |fs: &[usize]| -> Vec<usize> {
            let set: BTreeSet<usize> = fs
                .iter()
                .flat_map(|&f| parts_of[f].iter().copied())
                .collect();
            set.into_iter().collect()
        };
        body.faces = parts(&body.faces);
        for shell in &mut body.shells {
            *shell = parts(shell);
        }
    }
    problems.sort();
    problems.dedup();
    let mut edge_source: Vec<Vec<usize>> = vec![Vec::new(); brep.edges.len()];
    for (e, runs) in of_edge.iter().enumerate() {
        for &(p, _) in runs {
            if edge_source[p].last() != Some(&e) {
                edge_source[p].push(e);
            }
        }
    }
    Assembly {
        brep,
        front,
        source,
        edge_source,
        problems,
    }
}

// ------------------------------------------------------------------ sides

/// A triangle at an edge: its number, whether it runs the edge from the
/// lower point to the higher, and its third corner.
type AtEdge = (usize, bool, usize);

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// The side of a triangle that the room `room` sees from its far end: the
/// room is the one round a closed group of faces, and a ray from the point
/// of the group that lies farthest along it meets nothing of the group
/// again, so the first triangle it meets shows the room the group lies in.
/// `None` when it meets nothing: the room is the outside of all.
fn seen_from(mesh: &Tessellation, parent: &mut [usize], room: usize) -> Option<usize> {
    // a little off the axis, so that it does not run along the edges of
    // a part that is drawn along the axes
    let way = Vec3::new(1.0, 0.013_17, 0.017_31);
    let mut start: Option<(f64, usize)> = None;
    for (t, tri) in mesh.triangles.iter().enumerate() {
        if root(parent, 2 * t) != room && root(parent, 2 * t + 1) != room {
            continue;
        }
        for &v in tri {
            let far = mesh.points[v].dot(way);
            if start.is_none_or(|s| far > s.0) {
                start = Some((far, v));
            }
        }
    }
    let (_, v) = start?;
    let from = mesh.points[v];
    let mut first: Option<(f64, usize)> = None;
    for (t, tri) in mesh.triangles.iter().enumerate() {
        if tri.contains(&v) {
            continue;
        }
        let [a, b, c] = tri.map(|i| mesh.points[i]);
        let (e1, e2) = (b - a, c - a);
        let normal = e1.cross(e2);
        let down = way.dot(normal);
        let size = e1.length() * e2.length();
        if down.abs() <= 1e-12 * size {
            continue;
        }
        let along = (a - from).dot(normal) / down;
        let hit = from + way * along;
        // inside the triangle, its rim with it
        let w = hit - a;
        let (d11, d12, d22) = (e1.dot(e1), e1.dot(e2), e2.dot(e2));
        let (w1, w2) = (w.dot(e1), w.dot(e2));
        let det = d11 * d22 - d12 * d12;
        if det <= 0.0 {
            continue;
        }
        let (p, q) = ((d22 * w1 - d12 * w2) / det, (d11 * w2 - d12 * w1) / det);
        let slack = 1e-9;
        if along <= 0.0 || p < -slack || q < -slack || p + q > 1.0 + slack {
            continue;
        }
        if first.is_none_or(|f| along < f.0) {
            // its front looks against its normal's way of the ray
            first = Some((along, 2 * t + usize::from(down > 0.0)));
        }
    }
    first.map(|(_, side)| side)
}

impl Assembly {
    /// What lies on either side of every face, from the triangles `mesh`
    /// of [`Assembly::brep`]: round every edge the triangles are sorted by
    /// angle, and two that follow each other look at the same room. A
    /// body that touches nothing, a block that floats in a tank, is in the
    /// room it lies in: the faces of the block look at the tank's space.
    pub fn sides(&self, mesh: &Tessellation) -> Sides {
        let brep = &self.brep;
        let mut problems = Vec::new();
        let name = |b: usize| brep.bodies.get(b).map_or("?", |b| b.name.as_str());
        let solid = |b: usize| brep.bodies.get(b).is_some_and(|b| b.solid);
        let n = mesh.triangles.len();
        // side 2 t is in front of triangle t, 2 t + 1 behind it
        let mut parent: Vec<usize> = (0..2 * n).collect();
        let mut round: HashMap<(usize, usize), Vec<AtEdge>> = HashMap::default();
        for (t, tri) in mesh.triangles.iter().enumerate() {
            for i in 0..3 {
                let (a, b, c) = (tri[i], tri[(i + 1) % 3], tri[(i + 2) % 3]);
                round
                    .entry((a.min(b), a.max(b)))
                    .or_default()
                    .push((t, a < b, c));
            }
        }
        let mut edges: Vec<_> = round.into_iter().collect();
        edges.sort_unstable_by_key(|e| e.0);
        let mut folded = 0usize;
        for ((a, b), mut list) in edges {
            let (pa, pb) = (mesh.points[a], mesh.points[b]);
            let d = pb - pa;
            let across = |c: usize| {
                let w = mesh.points[c] - pa;
                w - d * (w.dot(d) / d.dot(d))
            };
            let e1 = across(list[0].2);
            let e2 = d.cross(e1) / d.length().max(f64::MIN_POSITIVE);
            let angle = |c: usize| {
                let w = across(c);
                w.dot(e2).atan2(w.dot(e1))
            };
            list.sort_by(|x, y| angle(x.2).total_cmp(&angle(y.2)).then(x.0.cmp(&y.0)));
            for k in 0..list.len() {
                let (t0, f0, c0) = list[k];
                let (t1, f1, c1) = list[(k + 1) % list.len()];
                if list.len() > 1 && (angle(c0) - angle(c1)).abs() < 1e-9 {
                    folded += 1;
                }
                // a triangle that runs the edge forward looks with its
                // front at the next one
                let ahead = 2 * t0 + usize::from(!f0);
                let behind = 2 * t1 + usize::from(f1);
                let (x, y) = (root(&mut parent, ahead), root(&mut parent, behind));
                parent[x.max(y)] = x.min(y);
            }
        }
        if folded > 0 {
            problems.push(format!(
                "{folded} edges have two faces on each other: bodies run into each other there"
            ));
        }
        // the body on each side of a triangle
        let body_at = |t: usize, behind: bool| -> Option<usize> {
            let f = mesh.face_of[t];
            if behind {
                Some(brep.faces[f].body).filter(|&b| solid(b))
            } else {
                self.front.get(f).copied().flatten()
            }
        };
        let origin = mesh.points.first().copied().unwrap_or(Vec3::ZERO);
        let signed = |t: usize| {
            let [a, b, c] = mesh.triangles[t].map(|i| mesh.points[i] - origin);
            a.dot(b.cross(c)) / 6.0
        };
        // a body, or a group of them, that touches nothing else has a room
        // of its own round it: it is one with the room the group lies in
        let mut round: BTreeMap<usize, (f64, bool)> = BTreeMap::new();
        for t in 0..n {
            for behind in [false, true] {
                let r = root(&mut parent, 2 * t + usize::from(behind));
                let room = round.entry(r).or_insert((0.0, true));
                room.0 += if behind { signed(t) } else { -signed(t) };
                room.1 &= body_at(t, behind).is_none();
            }
        }
        for (r, (volume, void)) in round {
            if !void || volume >= 0.0 {
                continue;
            }
            if let Some(side) = seen_from(mesh, &mut parent, r) {
                let (x, y) = (root(&mut parent, r), root(&mut parent, side));
                parent[x.max(y)] = x.min(y);
            }
        }
        let area = |t: usize| {
            let [a, b, c] = mesh.triangles[t].map(|i| mesh.points[i]);
            0.5 * (b - a).cross(c - a).length()
        };
        // every room: its volume and what is in it
        let mut volume: BTreeMap<usize, f64> = BTreeMap::new();
        let mut inside: BTreeMap<usize, BTreeSet<Option<usize>>> = BTreeMap::new();
        for t in 0..n {
            for behind in [false, true] {
                let r = root(&mut parent, 2 * t + usize::from(behind));
                *volume.entry(r).or_default() += if behind { signed(t) } else { -signed(t) };
                inside.entry(r).or_default().insert(body_at(t, behind));
            }
        }
        let mut body_volume = vec![0.0; brep.bodies.len()];
        let mut kind: BTreeMap<usize, Side> = BTreeMap::new();
        let mut spaces: Vec<Space> = Vec::new();
        for (&r, what) in &inside {
            let bodies: Vec<usize> = what.iter().flatten().copied().collect();
            let void = what.contains(&None);
            match (bodies.as_slice(), void) {
                ([b], false) => {
                    body_volume[*b] += volume[&r];
                    kind.insert(r, Side::Body(*b));
                }
                ([], _) if volume[&r] > 0.0 => {
                    kind.insert(r, Side::Space(spaces.len()));
                    spaces.push(Space {
                        volume: volume[&r],
                        faces: Vec::new(),
                        bodies: Vec::new(),
                        caps: Vec::new(),
                    });
                }
                ([], _) => {
                    kind.insert(r, Side::Outside);
                }
                (many, _) => {
                    let names: Vec<&str> = many.iter().map(|&b| name(b)).collect();
                    problems.push(if void {
                        format!("the body {} is not closed", names.join(", "))
                    } else {
                        format!("the bodies {} run into each other", names.join(", "))
                    });
                    kind.insert(r, Side::Body(many[0]));
                }
            }
        }
        // per face, and what is round every space
        let mut of_face: Vec<Option<[Side; 2]>> = vec![None; brep.faces.len()];
        let mut contact: BTreeMap<[usize; 2], (BTreeSet<usize>, f64)> = BTreeMap::new();
        let mut split = BTreeSet::new();
        for (t, &f) in mesh.face_of.iter().enumerate().take(n) {
            let at = [true, false].map(|behind| {
                let r = root(&mut parent, 2 * t + usize::from(behind));
                kind.get(&r).copied().unwrap_or(Side::Outside)
            });
            match of_face[f] {
                None => of_face[f] = Some(at),
                Some(known) if known != at => {
                    split.insert(f);
                }
                Some(_) => {}
            }
            if let [Side::Body(a), Side::Body(b)] = at
                && a != b
            {
                let entry = contact.entry([a.min(b), a.max(b)]).or_default();
                entry.0.insert(f);
                entry.1 += area(t);
            }
        }
        for f in split {
            problems.push(format!(
                "face {f} of body {} has more than one room on a side",
                name(brep.faces[f].body)
            ));
        }
        let of_face: Vec<[Side; 2]> = of_face
            .into_iter()
            .map(|s| s.unwrap_or([Side::Outside; 2]))
            .collect();
        for (f, sides) in of_face.iter().enumerate() {
            let owner = brep.faces[f].body;
            for (k, side) in sides.iter().enumerate() {
                let Side::Space(s) = *side else { continue };
                let space = &mut spaces[s];
                if !space.faces.contains(&f) {
                    space.faces.push(f);
                }
                let list = match sides[1 - k] {
                    Side::Body(b) => Some((&mut space.bodies, b)),
                    _ if !solid(owner) => Some((&mut space.caps, owner)),
                    _ => None,
                };
                if let Some((list, b)) = list
                    && !list.contains(&b)
                {
                    list.push(b);
                }
            }
        }
        for space in &mut spaces {
            space.bodies.sort_unstable();
            space.caps.sort_unstable();
        }
        Sides {
            of_face,
            spaces,
            contacts: contact
                .into_iter()
                .map(|(bodies, (faces, area))| Contact {
                    bodies,
                    faces: faces.into_iter().collect(),
                    area,
                })
                .collect(),
            body_volume,
            problems,
        }
    }
}
