//! The gaps between solid parts (FS-15; KoflCraft MD-10): places where two
//! parts run along each other closer than a limit but do not touch, such as
//! the play of a pipe in its hole. Each is listed with its width and place;
//! a person says whether it is closed, or kept so that the fluid is in it.
//!
//! Points of the free faces of every part are dropped on the faces of the
//! others. Two flat faces, or two round ones about parallel axes, face each
//! other in the region where one covers the other: it is found by laying
//! the one face over the other ([`mesh_step::assembly`]). The filling is a
//! solid of its own between the two copies of that region, so a closed gap
//! is joined to its parts like any other part.

use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};

use mesh_step::Vec3;
use mesh_step::assembly::{Assembly, assemble, same_surface};
use mesh_step::cad::{CadSurface, Frame, NurbsCurve, NurbsSurface};
use mesh_step::resolution::{Preset, Resolution, model_size};
use mesh_step::step::{StepBody, StepBrep, StepEdge, StepFace};
use mesh_step::tessellate::tessellate;
use mesh_step::trimmed::{FaceSet, TrimmedFace};

use crate::join::extract;
use crate::openings::length;
use crate::part::{HashMap, Run, chosen_solids, join, place, reversed, root, unit};

/// The widest gap that is looked for, as a share of the size of the parts.
pub const LIMIT: f64 = 3e-3;

/// Pieces every edge of a face is looked at in, and points inside it.
const EDGE: usize = 8;
const INSIDE: usize = 60;

/// What is done with a gap.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GapState {
    /// Nobody has said yet. Until then it is taken for closed where it can
    /// be, so that the spaces show as they are most often meant; a mesh
    /// waits for the answer.
    #[default]
    Ask,
    /// Filled: the two parts are as if they touched.
    Close,
    /// Left open: the fluid is in it.
    Keep,
}

impl GapState {
    pub fn name(self) -> &'static str {
        match self {
            Self::Ask => "ask",
            Self::Close => "close",
            Self::Keep => "keep",
        }
    }

    pub fn named(name: &str) -> Option<Self> {
        [Self::Ask, Self::Close, Self::Keep]
            .into_iter()
            .find(|s| s.name() == name)
    }
}

/// A gap between two parts.
#[derive(Clone, Debug)]
pub struct Gap {
    /// The two parts by name.
    pub parts: [String; 2],
    /// The CAD faces of each that look at each other, by number.
    pub faces: [Vec<usize>; 2],
    /// Its smallest and its largest width (metres).
    pub width: [f64; 2],
    /// The area over which the two face each other (m²); 0 where only
    /// points of it are known.
    pub area: f64,
    /// Its middle (metres); of a gap all round a pipe a point on the axis.
    pub centre: Vec3,
    pub state: GapState,
    /// The solid that fills it, or why it cannot be filled.
    fill: Result<StepBrep, String>,
}

impl Gap {
    /// Where it is and how wide, for a sentence: "between a and b at ...".
    pub fn words(&self) -> String {
        let [a, b] = &self.parts;
        let [low, high] = self.width;
        let width = if high - low <= 0.05 * high {
            length(high)
        } else {
            format!("{} to {}", length(low), length(high))
        };
        format!(
            "between {a} and {b} at {}, {width} wide",
            place(self.centre)
        )
    }

    /// Whether the parts are taken as if they touched there: it is to be
    /// closed, or nobody has said and it can be.
    pub fn is_filled(&self) -> bool {
        match self.state {
            GapState::Close => true,
            GapState::Ask => self.fill.is_ok(),
            GapState::Keep => false,
        }
    }

    /// Why it cannot be closed, if it cannot.
    pub fn open_for_good(&self) -> Option<&str> {
        self.fill.as_ref().err().map(String::as_str)
    }

    /// The solid that fills it, where the parts are taken as if they
    /// touched ([`Self::is_filled`]) and it can be filled: one body, its
    /// faces on the faces of the two parts that look at each other and,
    /// between them, the ends of the gap.
    pub fn filling(&self) -> Option<&StepBrep> {
        self.fill.as_ref().ok().filter(|_| self.is_filled())
    }

    /// The solid that fills it.
    pub(crate) fn fill(&self) -> Result<StepBrep, String> {
        self.fill.clone().map_err(|why| {
            format!(
                "the gap {} cannot be closed: {why}; keep it, or close it in the CAD program",
                self.words()
            )
        })
    }
}

/// The gap limit used where nobody sets one (metres).
pub fn default_limit(model: &StepBrep, names: &[&str]) -> Result<f64, String> {
    let bodies = chosen_solids(model, names)?;
    Ok(LIMIT * model_size(&extract(model, &bodies).0))
}

/// The gaps between the solids `names` of `model` (without names all the
/// file shows) that are at most `limit` metres wide, by default
/// [`default_limit`]. Faces nearer than the tolerance of the file touch.
pub fn gaps(model: &StepBrep, names: &[&str], limit: Option<f64>) -> Result<Vec<Gap>, String> {
    let bodies = chosen_solids(model, names)?;
    if bodies.len() < 2 {
        return Ok(Vec::new());
    }
    let (parts, faces, _) = extract(model, &bodies);
    let limit = match limit {
        Some(l) if l.is_finite() && l >= 0.0 => l,
        Some(_) => return Err("the widest gap must have a width of 0 or more".into()),
        None => LIMIT * model_size(&parts),
    };
    let joined = assemble(&parts);
    let free = Free::new(&parts, &joined);
    let mut out = Vec::new();
    for ((f, g), near) in free.near(limit) {
        out.extend(free.between(f, g, &near, limit)?);
    }
    // the numbers of the file
    for g in &mut out {
        for side in &mut g.faces {
            let mut cad: Vec<usize> = side.iter().map(|&p| faces[joined.source[p][0]]).collect();
            cad.sort_unstable();
            cad.dedup();
            *side = cad;
        }
    }
    let at = |g: &Gap| [g.centre.x, g.centre.y, g.centre.z].map(|x| (x * 1e6).round() as i64);
    out.sort_by(|a, b| {
        (&a.faces, at(a))
            .cmp(&(&b.faces, at(b)))
            .then(a.parts.cmp(&b.parts))
    });
    Ok(out)
}

/// Where two of the bodies of `parts` run into each other deeper than the
/// tolerance of the file, in words; `joined` is what [`assemble`] made of
/// them.
pub(crate) fn run_into(parts: &StepBrep, joined: &Assembly) -> Option<String> {
    let free = Free::new(parts, joined);
    let mut deepest: Option<(f64, usize, usize, Vec3)> = None;
    for (k, face) in free.faces.iter().enumerate() {
        for (b, body) in free.bodies.iter().enumerate() {
            if b == free.body[k] {
                continue;
            }
            for &(p, _) in &free.points[k] {
                if let Some(d) = body.depth(p)
                    && d > 2.0 * free.tol
                    && deepest.is_none_or(|x| d > x.0)
                {
                    deepest = Some((d, face.0, b, p));
                }
            }
        }
    }
    deepest.map(|(d, f, b, p)| {
        let name = |b: usize| parts.bodies[b].name.as_str();
        format!(
            "{} and {} run into each other by {} at {}: correct one of them in the CAD program, or leave it out",
            name(joined.brep.faces[f].body),
            name(b),
            length(d),
            place(p)
        )
    })
}

/// A body to ask how deep a point is in it.
struct Solid<'a> {
    parts: &'a StepBrep,
    number: usize,
    /// Its exact faces, made when the first point is asked for.
    set: OnceCell<FaceSet>,
    low: Vec3,
    high: Vec3,
}

impl Solid<'_> {
    /// Whether `p` is in its box, or nearer to it than `by`.
    fn holds(&self, p: Vec3, by: f64) -> bool {
        p.x >= self.low.x - by
            && p.y >= self.low.y - by
            && p.z >= self.low.z - by
            && p.x <= self.high.x + by
            && p.y <= self.high.y + by
            && p.z <= self.high.z + by
    }

    /// How deep `p` is inside; `None` outside and where the nearest place
    /// is an edge, which does not tell the sides apart.
    fn depth(&self, p: Vec3) -> Option<f64> {
        if !self.holds(p, 0.0) {
            return None;
        }
        let set = (self.set)
            .get_or_init(|| FaceSet::new(self.parts, &self.parts.bodies[self.number].faces));
        let q = set.closest_point(p)?;
        let way = p - q.point;
        (!q.on_boundary && way.dot(q.normal) < 0.0).then(|| way.length())
    }
}

/// Points of one face over another, and how far apart the two are there.
#[derive(Default)]
struct Near {
    /// The points nearer than the tolerance, and those in a gap.
    touching: usize,
    apart: Vec<(Vec3, f64)>,
    /// The points looked at, of the face that has more of them here.
    of: usize,
}

/// The faces of the parts that no other part touches.
struct Free<'a> {
    parts: &'a StepBrep,
    joined: &'a Assembly,
    /// Their numbers in the joined parts, with the exact face.
    faces: Vec<(usize, TrimmedFace)>,
    body: Vec<usize>,
    /// Points on each, with the direction out of the part.
    points: Vec<Vec<(Vec3, Vec3)>>,
    bodies: Vec<Solid<'a>>,
    size: f64,
    tol: f64,
}

impl<'a> Free<'a> {
    fn new(parts: &'a StepBrep, joined: &'a Assembly) -> Self {
        let size = model_size(parts);
        let tol = (parts.precision.unwrap_or(0.0))
            .max(1e-7 * size)
            .min(1e-3 * size);
        let mut faces = Vec::new();
        let mut body = Vec::new();
        let mut points = Vec::new();
        let far = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut boxes = vec![(far, far * -1.0); parts.bodies.len()];
        for (f, face) in joined.brep.faces.iter().enumerate() {
            let exact = joined.brep.trimmed(face).0;
            let edges = face.edges.iter().flat_map(|&e| {
                let c = &joined.brep.edges[e].curve;
                let (a, b) = c.domain();
                (0..=EDGE).map(move |k| c.point(a + (b - a) * k as f64 / EDGE as f64))
            });
            let inner: Vec<Vec3> = exact.inside_points().collect();
            let every = inner.len().div_ceil(INSIDE).max(1);
            let on: Vec<Vec3> = edges.chain(inner.into_iter().step_by(every)).collect();
            // a face two parts share bounds both
            for b in std::iter::once(face.body).chain(joined.front[f]) {
                let (low, high) = &mut boxes[b];
                for p in &on {
                    *low = Vec3::new(low.x.min(p.x), low.y.min(p.y), low.z.min(p.z));
                    *high = Vec3::new(high.x.max(p.x), high.y.max(p.y), high.z.max(p.z));
                }
            }
            if joined.front[f].is_none() {
                points.push(
                    on.into_iter()
                        .filter_map(|p| Some((p, exact.surface.closest(p)?.1 * exact.sign)))
                        .collect::<Vec<_>>(),
                );
                body.push(face.body);
                faces.push((f, exact));
            }
        }
        // the points of a round face lie a little inside its box
        let bodies = boxes
            .into_iter()
            .enumerate()
            .map(|(number, (low, high))| {
                let pad = 0.02 * (high - low).length();
                let pad = Vec3::new(pad, pad, pad);
                Solid {
                    parts,
                    number,
                    set: OnceCell::new(),
                    low: low - pad,
                    high: high + pad,
                }
            })
            .collect();
        Self {
            parts,
            joined,
            faces,
            body,
            points,
            bodies,
            size,
            tol,
        }
    }

    /// The pairs of faces of two parts that look at each other within
    /// `limit`, each with the place of its first face in `faces` first. A
    /// point counts for the nearest face it looks at only: what lies behind
    /// that one is no gap.
    fn near(&self, limit: f64) -> BTreeMap<(usize, usize), Near> {
        let mut out: BTreeMap<(usize, usize), Near> = BTreeMap::new();
        let reach = limit.max(self.tol);
        for (i, points) in self.points.iter().enumerate() {
            let others: Vec<usize> = (0..self.faces.len())
                .filter(|&k| self.body[k] != self.body[i])
                .filter(|&k| {
                    let b = &self.bodies[self.body[k]];
                    points.iter().any(|&(p, _)| b.holds(p, reach))
                })
                .collect();
            let mut seen: BTreeMap<usize, (usize, Vec<(Vec3, f64)>)> = BTreeMap::new();
            for &(p, n) in points {
                let mut best: Option<(f64, usize)> = None;
                for &k in &others {
                    let g = &self.faces[k].1;
                    if g.box_distance_sq(p) > reach * reach {
                        continue;
                    }
                    let Some((q, m, (u, v))) = g.surface.locate(p, None) else {
                        continue;
                    };
                    let d = (q - p).length();
                    let faces_it =
                        n.dot(m) * g.sign < -0.8 && (d <= self.tol || (q - p).dot(n) > 0.8 * d);
                    if d <= reach && faces_it && best.is_none_or(|b| d < b.0) && g.contains(u, v) {
                        best = Some((d, k));
                    }
                }
                if let Some((d, k)) = best {
                    let at = seen.entry(k).or_default();
                    if d <= self.tol {
                        at.0 += 1;
                    } else {
                        at.1.push((p, d));
                    }
                }
            }
            for (k, (touching, apart)) in seen {
                let pair = out.entry((i.min(k), i.max(k))).or_default();
                // a small face over a large one says more than the reverse
                let share = |n: usize, of: usize| n as f64 / of.max(1) as f64;
                let more = share(touching + apart.len(), points.len())
                    > share(pair.touching + pair.apart.len(), pair.of);
                if more {
                    *pair = Near {
                        touching,
                        apart,
                        of: points.len(),
                    };
                }
            }
        }
        // the faces on one surface go together: their first pair stands for
        // them all
        let class = |k: usize| {
            (0..k)
                .find(|&o| {
                    self.body[o] == self.body[k]
                        && same_surface(
                            &self.faces[o].1.surface,
                            &self.faces[k].1.surface,
                            self.tol,
                            self.size,
                        )
                        && self.faces[o].1.sign * self.turn(o, k) == self.faces[k].1.sign
                })
                .unwrap_or(k)
        };
        let mut joined: BTreeMap<(usize, usize), Near> = BTreeMap::new();
        for ((f, g), near) in out {
            let (a, b) = (class(f), class(g));
            let key = if self.body[a] <= self.body[b] {
                (a, b)
            } else {
                (b, a)
            };
            let at = joined.entry(key).or_default();
            at.touching += near.touching;
            at.apart.extend(near.apart);
            at.of += near.of;
        }
        joined
    }

    /// 1 where the surface normals of two faces on one surface agree, -1
    /// where they are opposite.
    fn turn(&self, a: usize, b: usize) -> f64 {
        match (&self.faces[a].1.surface, &self.faces[b].1.surface) {
            (CadSurface::Plane { frame: f }, CadSurface::Plane { frame: g })
                if f.z.dot(g.z) < 0.0 =>
            {
                -1.0
            }
            _ => 1.0,
        }
    }

    /// The gaps between two parts along the surfaces of the faces `f` and
    /// `g`.
    fn between(&self, f: usize, g: usize, near: &Near, limit: f64) -> Result<Vec<Gap>, String> {
        let name = |k: usize| self.parts.bodies[self.body[k]].name.clone();
        let parts = [name(f), name(g)];
        let much = |n: usize| 2 * n >= near.of;
        if much(near.touching) {
            let kinds = [f, g].map(|k| self.faces[k].1.surface.kind());
            let at = self.points[f].first().map_or(Vec3::ZERO, |p| p.0);
            return Err(format!(
                "{} and {} touch near {} ({} on {}) in a way that cannot be joined: parts are joined where they touch on planes, cylinders, cones and spheres that are the same to the tolerance of the file",
                parts[0],
                parts[1],
                place(at),
                kinds[0],
                kinds[1]
            ));
        }
        if near.apart.is_empty() {
            return Ok(Vec::new());
        }
        let (a, b) = (&self.faces[f].1.surface, &self.faces[g].1.surface);
        let Some(across) = Across::new(a, b, self.tol / self.size) else {
            // other surfaces are listed where they run along each other over
            // most of a face
            if !much(near.apart.len()) {
                return Ok(Vec::new());
            }
            let low = near.apart.iter().fold(f64::INFINITY, |l, x| l.min(x.1));
            let high = near.apart.iter().fold(0.0f64, |h, x| h.max(x.1));
            let centre =
                (near.apart.iter()).fold(Vec3::ZERO, |s, x| s + x.0) / near.apart.len() as f64;
            return Ok(vec![Gap {
                parts,
                faces: [vec![self.faces[f].0], vec![self.faces[g].0]],
                width: [low, high],
                area: 0.0,
                centre,
                state: GapState::Ask,
                fill: Err(format!(
                    "its walls are a {} and a {}, and only gaps between two planes or two cylinders with parallel axes can be filled",
                    a.kind(),
                    b.kind()
                )),
            }]);
        };
        // all free faces on the two surfaces, the second laid on the first
        let on = |k: usize| -> Vec<usize> {
            (0..self.faces.len())
                .filter(|&o| {
                    self.body[o] == self.body[k]
                        && same_surface(
                            &self.faces[o].1.surface,
                            &self.faces[k].1.surface,
                            self.tol,
                            self.size,
                        )
                })
                .map(|o| self.faces[o].0)
                .collect()
        };
        let sides = [on(f), on(g)];
        let mut flat = StepBrep {
            precision: self.parts.precision,
            unit: self.parts.unit.clone(),
            to_metre: self.parts.to_metre,
            system: self.parts.system.clone(),
            ..StepBrep::default()
        };
        let first = &self.joined.brep.faces[self.faces[f].0];
        let second = &self.joined.brep.faces[self.faces[g].0];
        for (s, faces) in sides.iter().enumerate() {
            let mut edge: BTreeMap<usize, usize> = BTreeMap::new();
            let start = flat.faces.len();
            for &p in faces {
                let old = &self.joined.brep.faces[p];
                let number = flat.faces.len();
                let mut new = old.clone();
                new.body = s;
                if s == 1 {
                    new.surface = first.surface.clone();
                    new.same_sense = !first.same_sense;
                }
                for r in new.loops.iter_mut().flatten() {
                    let old = r.0;
                    r.0 = *edge.entry(old).or_insert_with(|| {
                        let e = &self.joined.brep.edges[old];
                        flat.edges.push(if s == 1 {
                            moved(e, |p| across.back(p))
                        } else {
                            StepEdge {
                                faces: Vec::new(),
                                ..e.clone()
                            }
                        });
                        flat.edges.len() - 1
                    });
                }
                new.edges = new.loops.iter().flatten().map(|r| r.0).collect();
                new.edges.sort_unstable();
                new.edges.dedup();
                for &e in &new.edges {
                    flat.edges[e].faces.push(number);
                }
                flat.faces.push(new);
            }
            let all: Vec<usize> = (start..flat.faces.len()).collect();
            flat.bodies.push(solid_body(&parts[s], all));
        }
        let laid = assemble(&flat);
        if let Some(why) = laid.problems.first() {
            return Err(format!(
                "the gap between {} and {} cannot be measured: {why}",
                parts[0], parts[1]
            ));
        }
        let regions: Vec<usize> = (0..laid.brep.faces.len())
            .filter(|&r| laid.front[r].is_some())
            .collect();
        let mut out = Vec::new();
        for part in pieces(&laid.brep, &regions) {
            let options = Resolution::from(Preset::Coarse).options(self.size)?;
            let mesh = tessellate(&laid.brep, &part, &options);
            let (mut area, mut centre) = (0.0, Vec3::ZERO);
            let (mut low, mut high) = (f64::INFINITY, 0.0f64);
            let mut middles = Vec::new();
            for t in &mesh.triangles {
                let [p, q, r] = t.map(|i| mesh.points[i]);
                let a = 0.5 * (q - p).cross(r - p).length();
                let m = (p + q + r) / 3.0;
                area += a;
                centre = centre + (m + across.to(m)) * (0.5 * a);
                middles.push((m + across.to(m)) * 0.5);
                for p in [p, q, r] {
                    let w = (across.to(p) - p).length();
                    low = low.min(w);
                    high = high.max(w);
                }
            }
            // a corner that two faces share a sliver over is no gap, nor is
            // a wedge that opens beyond the limit
            if area <= high * high || high > 1.5 * limit {
                continue;
            }
            let faces = [0, 1].map(|s| {
                let mut on: Vec<usize> = part
                    .iter()
                    .filter_map(|&r| laid.source[r].get(s))
                    .map(|&k| sides.concat()[k])
                    .collect();
                on.sort_unstable();
                on.dedup();
                on
            });
            let within = (0..self.bodies.len())
                .filter(|&b| b != self.body[f] && b != self.body[g])
                .find(|&b| {
                    middles
                        .iter()
                        .any(|&p| self.bodies[b].depth(p).is_some_and(|d| d > 2.0 * self.tol))
                });
            let fill = if low <= self.tol {
                Err("the two parts touch in it along a line".into())
            } else if let Some(b) = within {
                Err(format!("{} is in it", self.parts.bodies[b].name))
            } else {
                filling(&laid.brep, &part, &across, second, self.tol)
            };
            out.push(Gap {
                parts: parts.clone(),
                faces,
                width: [low, high],
                area,
                centre: centre / area,
                state: GapState::Ask,
                fill,
            });
        }
        Ok(out)
    }
}

fn solid_body(name: &str, faces: Vec<usize>) -> StepBody {
    StepBody {
        name: name.into(),
        part: name.into(),
        solid: true,
        shells: vec![faces.clone()],
        faces,
        color: None,
        material: None,
        hidden: false,
    }
}

/// An edge with every point moved by a map that keeps straight lines
/// straight: its curve is the curve through the moved control points.
fn moved(e: &StepEdge, to: impl Fn(Vec3) -> Vec3) -> StepEdge {
    let mut curve = e.curve.clone();
    for p in &mut curve.points {
        *p = to(*p);
    }
    StepEdge {
        curve,
        ends: e.ends.map(&to),
        faces: Vec::new(),
    }
}

/// The faces `faces` in groups that hang together over edges.
fn pieces(brep: &StepBrep, faces: &[usize]) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..brep.faces.len()).collect();
    for e in &brep.edges {
        let on: Vec<usize> = (e.faces.iter().copied())
            .filter(|f| faces.contains(f))
            .collect();
        for w in on.windows(2) {
            join(&mut parent, w[0], w[1]);
        }
    }
    let mut out: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &f in faces {
        out.entry(root(&mut parent, f)).or_default().push(f);
    }
    out.into_values().collect()
}

/// The way from one wall of a gap straight over to the other: along the
/// normal of a plane, along the radius of a cylinder. Both ways keep
/// straight lines straight.
enum Across {
    Planes {
        first: Frame,
        second: Frame,
    },
    Cylinders {
        /// A point on the first axis and the one beside it on the second.
        axes: [Vec3; 2],
        z: Vec3,
        radii: [f64; 2],
    },
}

impl Across {
    /// `level`: the sine of the angle below which two axes are parallel.
    fn new(a: &CadSurface, b: &CadSurface, level: f64) -> Option<Self> {
        match (a, b) {
            (CadSurface::Plane { frame: first }, CadSurface::Plane { frame: second })
                if first.z.cross(second.z).length() <= 1f64.to_radians().sin() =>
            {
                Some(Self::Planes {
                    first: *first,
                    second: *second,
                })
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
            ) if f.z.cross(g.z).length() <= level => {
                let beside = g.origin - f.z * (g.origin - f.origin).dot(f.z);
                Some(Self::Cylinders {
                    axes: [f.origin, beside],
                    z: f.z,
                    radii: [*r, *s],
                })
            }
            _ => None,
        }
    }

    /// The point of the second wall over `p` on the first.
    fn to(&self, p: Vec3) -> Vec3 {
        match self {
            Self::Planes { first, second } => {
                let n = first.z;
                p + n * ((second.origin - p).dot(second.z) / n.dot(second.z))
            }
            Self::Cylinders { axes, z, radii } => scaled(p, *z, [axes[0], axes[1]], *radii),
        }
    }

    /// The point of the first wall under `q` on the second.
    fn back(&self, q: Vec3) -> Vec3 {
        match self {
            Self::Planes { first, .. } => q - first.z * (q - first.origin).dot(first.z),
            Self::Cylinders { axes, z, radii } => {
                scaled(q, *z, [axes[1], axes[0]], [radii[1], radii[0]])
            }
        }
    }
}

/// A point about the first axis put about the second, its distance scaled
/// from the first radius to the second.
fn scaled(p: Vec3, z: Vec3, axes: [Vec3; 2], radii: [f64; 2]) -> Vec3 {
    let d = p - axes[0];
    let along = z * d.dot(z);
    axes[1] + along + (d - along) * (radii[1] / radii[0])
}

/// The solid between the faces `region` of `laid` on the first wall of a
/// gap and their copies on the second, whose face there is `second`.
fn filling(
    laid: &StepBrep,
    region: &[usize],
    across: &Across,
    second: &StepFace,
    tol: f64,
) -> Result<StepBrep, String> {
    let mut fill = Filling {
        out: StepBrep {
            unit: laid.unit.clone(),
            to_metre: laid.to_metre,
            precision: laid.precision,
            system: laid.system.clone(),
            ..StepBrep::default()
        },
        across,
        tol,
        lines: HashMap::default(),
    };
    // an edge one face of the region runs once bounds it
    let mut runs: BTreeMap<usize, usize> = BTreeMap::new();
    for &(e, _) in region
        .iter()
        .flat_map(|&f| laid.faces[f].loops.iter().flatten())
    {
        *runs.entry(e).or_default() += 1;
    }
    let mut edges: BTreeMap<usize, Vec<[usize; 2]>> = BTreeMap::new();
    for (&e, &n) in &runs {
        let whole = &laid.edges[e];
        let closed = (whole.ends[0] - whole.ends[1]).length() <= tol;
        // a wall over a closed line that is neither flat nor round would
        // close on itself: it is made in three parts
        let parts = if n == 1 && closed && fill.simple(&whole.curve).is_none() {
            let (a, b) = whole.curve.domain();
            let at = |k: usize| a + (b - a) * k as f64 / 3.0;
            (0..3)
                .map(|k| {
                    let curve = (whole.curve.between(at(k), at(k + 1)))
                        .ok_or("an edge of it cannot be cut in pieces")?;
                    let (a, b) = curve.domain();
                    Ok(StepEdge {
                        ends: [curve.point(a), curve.point(b)],
                        curve,
                        faces: Vec::new(),
                    })
                })
                .collect::<Result<Vec<_>, String>>()?
        } else {
            vec![StepEdge {
                faces: Vec::new(),
                ..whole.clone()
            }]
        };
        let pairs = parts
            .into_iter()
            .map(|low| {
                let high = moved(&low, |p| across.to(p));
                [low, high].map(|e| fill.edge(e))
            })
            .collect();
        edges.insert(e, pairs);
    }
    let along = |l: &[Run], side: usize| -> Vec<Run> {
        let mut out = Vec::new();
        for &(e, fw) in l {
            let of = &edges[&e];
            if fw {
                out.extend(of.iter().map(|p| (p[side], true)));
            } else {
                out.extend(of.iter().rev().map(|p| (p[side], false)));
            }
        }
        out
    };
    for &f in region {
        let face = &laid.faces[f];
        // seen from the filling, both ends look the other way than the
        // walls they lie on
        let low = face.loops.iter().map(|l| reversed(&along(l, 0))).collect();
        fill.face(face.surface.clone(), !face.same_sense, low);
        let high = face.loops.iter().map(|l| along(l, 1)).collect();
        fill.face(second.surface.clone(), !second.same_sense, high);
        for l in &face.loops {
            for &(e, fw) in l.iter().filter(|r| runs[&r.0] == 1) {
                for &[low, high] in &edges[&e] {
                    fill.wall(low, high, fw)?;
                }
            }
        }
    }
    if fill.lines.values().any(|l| l.1 != 2) {
        return Err("two parts of it touch in a point".into());
    }
    let all: Vec<usize> = (0..fill.out.faces.len()).collect();
    fill.out
        .bodies
        .push(solid_body("the filling of a gap", all));
    Ok(fill.out)
}

struct Filling<'a> {
    out: StepBrep,
    across: &'a Across,
    tol: f64,
    /// The line over every corner of the region, and how many walls use it.
    lines: HashMap<[u64; 3], (usize, usize)>,
}

impl Filling<'_> {
    fn edge(&mut self, e: StepEdge) -> usize {
        self.out.edges.push(e);
        self.out.edges.len() - 1
    }

    fn face(&mut self, surface: CadSurface, same_sense: bool, loops: Vec<Vec<Run>>) {
        let edges: BTreeSet<usize> = loops.iter().flatten().map(|r| r.0).collect();
        let number = self.out.faces.len();
        for &e in &edges {
            self.out.edges[e].faces.push(number);
        }
        self.out.faces.push(StepFace {
            name: String::new(),
            body: 0,
            surface,
            same_sense,
            edges: edges.into_iter().collect(),
            loops,
            color: None,
        });
    }

    /// The line from a corner of the first wall over to the second.
    fn line(&mut self, p: Vec3) -> Result<usize, String> {
        let key = [p.x, p.y, p.z].map(f64::to_bits);
        if let Some(l) = self.lines.get_mut(&key) {
            l.1 += 1;
            return Ok(l.0);
        }
        let q = self.across.to(p);
        let curve = NurbsCurve::new(1, vec![p, q], vec![1.0; 2], vec![0.0, 0.0, 1.0, 1.0])
            .ok_or("it has no width")?;
        let e = self.edge(StepEdge {
            curve,
            ends: [p, q],
            faces: Vec::new(),
        });
        self.lines.insert(key, (e, 1));
        Ok(e)
    }

    /// The wall over the edge `low`, which the region runs as `fw` says,
    /// up to its copy `high`.
    fn wall(&mut self, low: usize, high: usize, fw: bool) -> Result<(), String> {
        let base = self.out.edges[low].clone();
        let closed = (base.ends[0] - base.ends[1]).length() <= self.tol;
        let (surface, along) = match self.simple(&base.curve) {
            Some(s) => s,
            None => (self.ruled(&base.curve)?, true),
        };
        let loops = if closed {
            vec![vec![(low, fw)], vec![(high, !fw)]]
        } else {
            let [from, to] = if fw {
                base.ends
            } else {
                [base.ends[1], base.ends[0]]
            };
            let (near, far) = (self.line(from)?, self.line(to)?);
            vec![vec![(low, fw), (far, true), (high, !fw), (near, false)]]
        };
        // the wall looks away from the region, which is on the left
        self.face(surface, along == fw, loops);
        Ok(())
    }

    /// The plane or the cylinder that holds a curve and its copy, and
    /// whether its normal looks to the right of the curve (away from a
    /// region on its left).
    fn simple(&self, c: &NurbsCurve) -> Option<(CadSurface, bool)> {
        let (a, b) = c.domain();
        let (p, d, _) = c.eval(a + 0.37 * (b - a));
        let up = self.across.to(p) - p;
        let right = unit(d.cross(up))?;
        let on = |f: &dyn Fn(Vec3) -> f64| {
            c.points.iter().all(|&x| {
                f(x).abs() <= 0.1 * self.tol && f(self.across.to(x)).abs() <= 0.1 * self.tol
            })
        };
        if on(&|x| (x - p).dot(right)) {
            let frame = Frame::from_axes(p, right, up)?;
            return Some((CadSurface::Plane { frame }, true));
        }
        // a circle square to the way over
        let Across::Planes { first, second } = self.across else {
            return None;
        };
        if first.z.cross(second.z).length() > 1e-9 {
            return None;
        }
        let at = |x: f64| c.point(a + (b - a) * x);
        let (p, q, r) = (at(0.0), at(0.31), at(0.67));
        let (u, v) = (q - p, r - p);
        let n = u.cross(v);
        let nn = n.dot(n);
        if nn <= 1e-12 * u.dot(u) * v.dot(v) {
            return None;
        }
        let centre = p + (v.cross(n) * u.dot(u) * -1.0 + u.cross(n) * v.dot(v)) * (-0.5 / nn);
        let radius = (p - centre).length();
        let round = (0..=32).all(|k| {
            ((at(f64::from(k) / 32.0) - centre).length() - radius).abs() <= 0.1 * self.tol
        });
        if !round {
            return None;
        }
        let frame = Frame::from_axes(centre, first.z, crate::cap::across(first.z))?;
        let (m, ..) = c.eval(a + 0.37 * (b - a));
        Some((
            CadSurface::Cylinder { frame, radius },
            right.dot(m - centre) > 0.0,
        ))
    }

    /// The surface a line from the curve to its copy sweeps; its normal
    /// looks to the right of the curve.
    fn ruled(&self, c: &NurbsCurve) -> Result<CadSurface, String> {
        let points = (c.points.iter())
            .flat_map(|&p| [p, self.across.to(p)])
            .collect();
        let weights = c.weights.iter().flat_map(|&w| [w, w]).collect();
        NurbsSurface::new(
            c.degree,
            1,
            c.points.len(),
            2,
            points,
            weights,
            c.knots.clone(),
            vec![0.0, 0.0, 1.0, 1.0],
        )
        .map(|s| CadSurface::Nurbs(Box::new(s)))
        .ok_or_else(|| "a wall of its filling cannot be made".into())
    }
}
