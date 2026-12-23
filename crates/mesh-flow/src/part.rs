//! One solid of a CAD model with what the search for its flow space needs:
//! its triangles, which faces meet at every edge, the faces a CAD system
//! split but that lie on one surface, and the loops round those.

use std::collections::{BTreeMap, BTreeSet};
use std::hash::{BuildHasherDefault, DefaultHasher};

use mesh_step::Vec3;
use mesh_step::cad::CadSurface;
use mesh_step::check::match_edges;
use mesh_step::resolution::{Preset, Resolution, model_size};
use mesh_step::step::StepBrep;
use mesh_step::tessellate::{Tessellation, tessellate};

pub(crate) type HashMap<K, V> =
    std::collections::HashMap<K, V, BuildHasherDefault<DefaultHasher>>;

/// An edge of a loop and whether the loop runs it forward.
pub type Run = (usize, bool);

/// No face, no group.
const NONE: usize = usize::MAX;

pub(crate) fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// A closed line on the part: the boundary of a group of faces on one
/// surface, with the group to its left seen from outside the solid.
#[derive(Clone, Debug)]
pub(crate) struct Loop {
    pub group: usize,
    pub runs: Vec<Run>,
    /// How its faces look at it: the mean of the faces' outward normals
    /// against the direction the loop turns about. 1 round a face, -1
    /// round a hole in one, about 0 at the end of a tube.
    pub facing: f64,
    /// Whether the faces look to its middle (the inside of a tube): the
    /// mean of their normals against the way there.
    pub inward: f64,
    /// The angle of the solid along it (degrees): 90 at the end of a
    /// drilled hole, near 0 at a knife edge, over 180 in a corner.
    pub solid_deg: f64,
    pub length: f64,
}

impl Loop {
    /// Whether it is a hole in its faces.
    pub fn is_hole(&self) -> bool {
        self.facing < -0.3
    }

    /// Whether it is an end of a wall that looks to its middle, straight or
    /// widening.
    pub fn is_tube_end(&self) -> bool {
        self.inward > 0.3 && !self.is_hole()
    }
}

/// A closed line and the plane it lies in, or nearly.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Turn {
    /// Half the sum of the cross products of its points: its length is the
    /// area inside, its direction the one the line turns about.
    pub area: Vec3,
    pub centre: Vec3,
    pub length: f64,
}

/// A solid of a CAD model, ready to look for its flow space.
pub struct Part {
    /// The model with the edges of the solid made one where the file has
    /// them twice.
    pub(crate) brep: StepBrep,
    /// The edges that became another one.
    kept: HashMap<usize, usize>,
    pub(crate) body: usize,
    /// The solid's faces.
    pub(crate) faces: Vec<usize>,
    /// The faces of all bodies that are no solids (caps the CAD file has).
    pub(crate) sheets: Vec<usize>,
    /// Triangles of the solid and of the sheets.
    pub(crate) mesh: Tessellation,
    /// The triangle of the solid at every directed triangle edge.
    ahead: HashMap<(usize, usize), usize>,
    /// The solid's faces at every edge, with the way each runs it.
    pub(crate) uses: Vec<Vec<(usize, bool)>>,
    /// The group of every face: faces on one surface that meet.
    pub(crate) group: Vec<usize>,
    pub(crate) groups: Vec<Vec<usize>>,
    pub(crate) loops: Vec<Loop>,
    /// Six times the volume between every face and `origin`.
    volume: Vec<f64>,
    origin: Vec3,
    /// The size of the solid, and the distance below which points are one.
    pub(crate) size: f64,
    pub(crate) tol: f64,
}

/// The solids of `model` by name.
pub fn solids(model: &StepBrep) -> Vec<&str> {
    model
        .bodies
        .iter()
        .filter(|b| b.solid)
        .map(|b| b.name.as_str())
        .collect()
}

impl Part {
    /// The solid called `name` of `model`; without a name the only solid
    /// there is.
    pub fn new(model: &StepBrep, name: Option<&str>) -> Result<Self, String> {
        let names = solids(model);
        let body = match name {
            Some(n) => {
                let b = model.body(n).ok_or_else(|| {
                    format!(
                        "the CAD file has no part named {n:?}; its solid parts are {}",
                        list(&names)
                    )
                })?;
                if !model.bodies[b].solid {
                    return Err(format!(
                        "{n:?} is a surface, not a solid part; the solid parts are {}",
                        list(&names)
                    ));
                }
                b
            }
            None => match names.as_slice() {
                [] => {
                    return Err(
                        "the CAD file holds surfaces only: a flow space is taken out of a solid part"
                            .into(),
                    );
                }
                [_] => model.bodies.iter().position(|b| b.solid).unwrap_or(0),
                many => {
                    return Err(format!(
                        "the CAD file holds {} solid parts; name the one to take the flow space out of: {}",
                        many.len(),
                        list(many)
                    ));
                }
            },
        };
        let mut brep = model.clone();
        let kept: HashMap<usize, usize> = match_edges(&mut brep)
            .into_iter()
            .map(|(keep, drop)| (drop, keep))
            .collect();
        let faces = brep.bodies[body].faces.clone();
        let sheets: Vec<usize> = brep
            .bodies
            .iter()
            .filter(|b| !b.solid)
            .flat_map(|b| b.faces.iter().copied())
            .collect();
        let mut uses = vec![Vec::new(); brep.edges.len()];
        for &f in &faces {
            for &(e, fw) in brep.faces[f].loops.iter().flatten() {
                uses[e].push((f, fw));
            }
        }
        // the size of the solid alone: the other parts say nothing about it
        let alone = alone(&brep, &faces);
        let size = model_size(&alone);
        let options = Resolution::from(Preset::Coarse).options(size)?;
        let chosen: Vec<usize> = faces.iter().chain(&sheets).copied().collect();
        let mesh = tessellate(&brep, &chosen, &options);
        if let Some((f, why)) = mesh.refused.iter().find(|r| faces.contains(&r.0)) {
            return Err(format!(
                "CAD face {f} of {:?} could not be cut into triangles: {why}",
                brep.bodies[body].name
            ));
        }
        let tol = brep
            .precision
            .unwrap_or(0.0)
            .max(1e-7 * size)
            .min(1e-4 * size);
        let origin = mesh.points.first().copied().unwrap_or(Vec3::ZERO);
        let mut ahead = HashMap::default();
        let mut volume = vec![0.0; brep.faces.len()];
        let mut mine = vec![false; brep.faces.len()];
        for &f in &faces {
            mine[f] = true;
        }
        for (t, tri) in mesh.triangles.iter().enumerate() {
            let f = mesh.face_of[t];
            if !mine[f] {
                continue;
            }
            for i in 0..3 {
                ahead.insert((tri[i], tri[(i + 1) % 3]), t);
            }
            let [a, b, c] = tri.map(|i| mesh.points[i] - origin);
            volume[f] += a.dot(b.cross(c));
        }
        let mut part = Self {
            group: vec![NONE; brep.faces.len()],
            brep,
            kept,
            body,
            faces,
            sheets,
            mesh,
            ahead,
            uses,
            groups: Vec::new(),
            loops: Vec::new(),
            volume,
            origin,
            size,
            tol,
        };
        part.group_faces();
        part.find_loops();
        Ok(part)
    }

    /// The name of the part.
    pub fn name(&self) -> &str {
        &self.brep.bodies[self.body].name
    }

    /// The solid's CAD faces, by their number in the file.
    pub fn faces(&self) -> &[usize] {
        &self.faces
    }

    /// The face of `faces` with the largest area.
    pub(crate) fn largest_face(&self, faces: &[usize]) -> Option<usize> {
        let mut area: BTreeMap<usize, f64> = faces.iter().map(|&f| (f, 0.0)).collect();
        for (t, f) in self.mesh.triangles.iter().zip(&self.mesh.face_of) {
            if let Some(a) = area.get_mut(f) {
                let [p, q, r] = t.map(|i| self.mesh.points[i]);
                *a += (q - p).cross(r - p).length();
            }
        }
        area.into_iter()
            .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)))
            .map(|x| x.0)
    }

    /// The edge the solid's faces run where the file names `edge`: the
    /// same one, unless the file has it twice.
    pub(crate) fn edge(&self, edge: usize) -> usize {
        self.kept.get(&edge).copied().unwrap_or(edge)
    }

    /// The points an edge was cut at, as `run` runs it.
    fn along(&self, run: Run) -> Vec<usize> {
        let mut p = self
            .mesh
            .edge_points
            .get(run.0)
            .cloned()
            .unwrap_or_default();
        if !run.1 {
            p.reverse();
        }
        p
    }

    /// The points round a loop, each once.
    pub(crate) fn round(&self, runs: &[Run]) -> Vec<usize> {
        let mut out = Vec::new();
        for &r in runs {
            let p = self.along(r);
            out.extend_from_slice(&p[..p.len().saturating_sub(1)]);
        }
        out
    }

    /// The area, the middle and the length of a closed line.
    pub(crate) fn turn(&self, points: &[usize]) -> Turn {
        let at = |i: usize| self.mesh.points[points[i % points.len()]];
        let mut centre = Vec3::ZERO;
        let mut length = 0.0;
        for i in 0..points.len() {
            let (p, q) = (at(i), at(i + 1));
            let l = (q - p).length();
            centre = centre + (p + q) * (0.5 * l);
            length += l;
        }
        if length > 0.0 {
            centre = centre / length;
        }
        let mut area = Vec3::ZERO;
        for i in 0..points.len() {
            area = area + (at(i) - centre).cross(at(i + 1) - centre) * 0.5;
        }
        Turn {
            area,
            centre,
            length,
        }
    }

    pub(crate) fn normal(&self, triangle: usize) -> Vec3 {
        let [a, b, c] = self.mesh.triangles[triangle].map(|i| self.mesh.points[i]);
        unit((b - a).cross(c - a)).unwrap_or(Vec3::ZERO)
    }

    /// The solid's triangle to the left of the way from `a` to `b`.
    pub(crate) fn left(&self, a: usize, b: usize) -> Option<usize> {
        self.ahead.get(&(a, b)).copied()
    }

    fn group_faces(&mut self) {
        let mut parent: Vec<usize> = (0..self.brep.faces.len()).collect();
        for u in &self.uses {
            if let [(f, _), (g, _)] = u[..]
                && f != g
                && self.one_surface(f, g)
            {
                join(&mut parent, f, g);
            }
        }
        let mut number: BTreeMap<usize, usize> = BTreeMap::new();
        for &f in &self.faces {
            let r = root(&mut parent, f);
            let k = *number.entry(r).or_insert_with(|| {
                self.groups.push(Vec::new());
                self.groups.len() - 1
            });
            self.groups[k].push(f);
            self.group[f] = k;
        }
    }

    /// Whether two faces that share an edge lie on one surface: a tube or
    /// a flat face the CAD system wrote in pieces.
    fn one_surface(&self, f: usize, g: usize) -> bool {
        let (a, b) = (&self.brep.faces[f], &self.brep.faces[g]);
        if a.surface == b.surface {
            return a.same_sense == b.same_sense;
        }
        if a.surface.kind() != b.surface.kind() || matches!(a.surface, CadSurface::Nurbs(_)) {
            return false;
        }
        // every boundary point of the one lies on the other, and the two
        // look the same way there
        let sense = |s: bool| if s { 1.0 } else { -1.0 };
        b.edges.iter().all(|&e| {
            self.mesh.edge_points[e].iter().all(|&i| {
                let p = self.mesh.points[i];
                match (a.surface.closest(p), b.surface.closest(p)) {
                    (Some((q, n)), Some((_, m))) => {
                        (q - p).length() <= 2.0 * self.tol
                            && n.dot(m) * sense(a.same_sense) * sense(b.same_sense) > 0.999
                    }
                    _ => false,
                }
            })
        })
    }

    fn find_loops(&mut self) {
        for (g, faces) in self.groups.iter().enumerate() {
            // the runs of the group's faces that another group is across
            let runs: Vec<Run> = faces
                .iter()
                .flat_map(|&f| self.brep.faces[f].loops.iter().flatten().copied())
                .filter(|&(e, _)| self.uses[e].iter().any(|&(f, _)| self.group[f] != g))
                .collect();
            for runs in self.chain(&runs) {
                if let Some(l) = self.look(g, runs) {
                    self.loops.push(l);
                }
            }
        }
    }

    /// `runs` put end to end to closed loops; what does not close is left
    /// out.
    fn chain(&self, runs: &[Run]) -> Vec<Vec<Run>> {
        let ends = |r: Run| {
            let p = &self.mesh.edge_points[r.0];
            let (a, b) = (
                p.first().copied().unwrap_or(NONE),
                p.last().copied().unwrap_or(NONE),
            );
            if r.1 { (a, b) } else { (b, a) }
        };
        let mut from: HashMap<usize, Vec<usize>> = HashMap::default();
        for (i, &r) in runs.iter().enumerate() {
            from.entry(ends(r).0).or_default().push(i);
        }
        let mut used = vec![false; runs.len()];
        let mut out = Vec::new();
        for start in 0..runs.len() {
            if used[start] {
                continue;
            }
            used[start] = true;
            let (first, mut at) = ends(runs[start]);
            let mut round = vec![runs[start]];
            while at != first {
                let Some(&next) = from
                    .get(&at)
                    .and_then(|l| l.iter().find(|&&i| !used[i]))
                else {
                    break;
                };
                used[next] = true;
                round.push(runs[next]);
                at = ends(runs[next]).1;
            }
            if at == first {
                out.push(round);
            }
        }
        out
    }

    /// What a loop of the group `g` is like.
    fn look(&self, g: usize, runs: Vec<Run>) -> Option<Loop> {
        let points = self.round(&runs);
        if points.len() < 3 {
            return None;
        }
        let turn = self.turn(&points);
        // a slit has no inside
        if turn.area.length() < 1e-4 * turn.length * turn.length {
            return None;
        }
        let axis = unit(turn.area)?;
        let (mut facing, mut inward, mut solid, mut weight) = (0.0, 0.0, 0.0, 0.0);
        for i in 0..points.len() {
            let (a, b) = (points[i], points[(i + 1) % points.len()]);
            let (Some(own), Some(other)) = (self.left(a, b), self.left(b, a)) else {
                continue;
            };
            let (p, q) = (self.mesh.points[a], self.mesh.points[b]);
            let l = (q - p).length();
            let (n, m) = (self.normal(own), self.normal(other));
            facing += l * n.dot(axis);
            if let Some(way) = unit(turn.centre - (p + q) * 0.5) {
                inward += l * n.dot(way);
            }
            let bend = n.dot(m).clamp(-1.0, 1.0).acos().to_degrees();
            let third = self.mesh.triangles[other]
                .iter()
                .copied()
                .find(|&c| c != a && c != b)
                .unwrap_or(a);
            let convex = (self.mesh.points[third] - p).dot(n) <= 0.0;
            solid += l * if convex { 180.0 - bend } else { 180.0 + bend };
            weight += l;
        }
        (weight > 0.0).then(|| Loop {
            group: g,
            runs,
            facing: facing / weight,
            inward: inward / weight,
            solid_deg: solid / weight,
            length: turn.length,
        })
    }

    /// The runs of the edges `edges` as one closed loop, or why they are
    /// none. Which way it turns is open.
    pub(crate) fn close(&self, edges: &[usize]) -> Result<Vec<Run>, String> {
        let chosen: BTreeSet<usize> = edges.iter().map(|&e| self.edge(e)).collect();
        if chosen.is_empty() {
            return Err("no edge is chosen".into());
        }
        for &e in &chosen {
            if self.uses.get(e).is_none_or(Vec::is_empty) {
                return Err(format!(
                    "edge {e} does not belong to the part {:?}",
                    self.name()
                ));
            }
        }
        let ends = |e: usize| {
            let p = &self.mesh.edge_points[e];
            [p[0], p[p.len() - 1]]
        };
        let mut left: Vec<usize> = chosen.into_iter().collect();
        let first = left.remove(0);
        let [start, mut at] = ends(first);
        let mut runs = vec![(first, true)];
        while at != start {
            let Some(k) = left.iter().position(|&e| ends(e).contains(&at)) else {
                return Err(format!(
                    "the {} chosen edges do not close: the line ends at {}",
                    edges.len(),
                    place(self.mesh.points[at])
                ));
            };
            let e = left.remove(k);
            let [a, b] = ends(e);
            runs.push((e, a == at));
            at = if a == at { b } else { a };
        }
        if left.is_empty() {
            Ok(runs)
        } else {
            Err(format!(
                "the chosen edges form more than one closed line; edge {} is not on the first",
                left[0]
            ))
        }
    }

    /// The room every face is in when the part is cut along `rims`.
    pub(crate) fn rooms(&self, rims: &[&Rim]) -> Rooms {
        let mut cut = vec![false; self.uses.len()];
        for r in rims {
            for &(e, _) in r.runs() {
                cut[e] = true;
            }
        }
        let mut parent: Vec<usize> = (0..self.brep.faces.len()).collect();
        for (e, u) in self.uses.iter().enumerate() {
            if !cut[e] {
                for w in u.windows(2) {
                    join(&mut parent, w[0].0, w[1].0);
                }
            }
        }
        // a cap joins the faces along its rim, on the one side and on the
        // other
        for r in rims {
            for inner in [true, false] {
                let side: Vec<usize> = r
                    .runs()
                    .filter_map(|&run| self.beside(run, inner))
                    .collect();
                for w in side.windows(2) {
                    join(&mut parent, w[0], w[1]);
                }
            }
        }
        let of: Vec<usize> = (0..self.brep.faces.len())
            .map(|f| root(&mut parent, f))
            .collect();
        let mut volume: BTreeMap<usize, f64> = BTreeMap::new();
        for &f in &self.faces {
            *volume.entry(of[f]).or_default() += self.volume[f] / 6.0;
        }
        for r in rims {
            let cap = self.under(r);
            for (inner, sign) in [(true, -1.0), (false, 1.0)] {
                if let Some(f) = r.runs().find_map(|&run| self.beside(run, inner)) {
                    *volume.entry(of[f]).or_default() += sign * cap;
                }
            }
        }
        Rooms { of, volume }
    }

    /// The face on the flow side of a rim's edge (`inner`) or outside.
    pub(crate) fn beside(&self, run: Run, inner: bool) -> Option<usize> {
        self.uses[run.0]
            .iter()
            .find(|&&(_, fw)| (fw == run.1) == inner)
            .map(|u| u.0)
    }

    /// The volume between a cap spanned over the rim and the origin.
    fn under(&self, rim: &Rim) -> f64 {
        let apex = rim.centre - self.origin;
        rim.loops
            .iter()
            .map(|runs| {
                let p = self.round(runs);
                (0..p.len())
                    .map(|i| {
                        let a = self.mesh.points[p[i]] - self.origin;
                        let b = self.mesh.points[p[(i + 1) % p.len()]] - self.origin;
                        apex.dot(a.cross(b)) / 6.0
                    })
                    .sum::<f64>()
            })
            .sum()
    }

    /// The rim of closed loops, each run as a cap over the opening runs
    /// it: the cap to the left seen from outside.
    pub(crate) fn rim(&self, loops: Vec<Vec<Run>>) -> Option<Rim> {
        let first = self.exact_turn(loops.first()?);
        let out = unit(first.area)?;
        let area: f64 = loops.iter().map(|l| self.exact_turn(l).area.dot(out)).sum();
        let mut off = 0.0f64;
        for p in loops.iter().flat_map(|l| self.round(l)) {
            off = off.max((self.mesh.points[p] - first.centre).dot(out).abs());
        }
        Some(Rim {
            centre: first.centre,
            out,
            area: area.abs(),
            length: first.length,
            uneven: off,
            loops,
        })
    }

    /// [`Self::turn`] of the exact curves: a circle is a circle here, not
    /// the polygon it is cut into, whose area is up to 1.2 % smaller.
    fn exact_turn(&self, runs: &[Run]) -> Turn {
        // Gauss points on eighths of every knot span
        const GAUSS: [(f64, f64); 3] = [
            (0.112_701_665_379_258_31, 5.0 / 18.0),
            (0.5, 8.0 / 18.0),
            (0.887_298_334_620_741_7, 5.0 / 18.0),
        ];
        let mut parts: Vec<(Vec3, Vec3)> = Vec::new();
        for &(e, fw) in runs {
            let c = &self.brep.edges[e].curve;
            let (from, to) = c.domain();
            for w in c.knots.windows(2) {
                let (a, b) = (w[0].max(from), w[1].min(to));
                if b <= a {
                    continue;
                }
                let h = (b - a) / 8.0;
                for k in 0..8 {
                    for (x, weight) in GAUSS {
                        let (p, d, _) = c.eval(a + h * (f64::from(k) + x));
                        parts.push((p, d * (h * weight * if fw { 1.0 } else { -1.0 })));
                    }
                }
            }
        }
        let length: f64 = parts.iter().map(|(_, d)| d.length()).sum();
        let middle = parts
            .iter()
            .fold(Vec3::ZERO, |s, (p, d)| s + *p * d.length());
        let centre = if length > 0.0 {
            middle / length
        } else {
            Vec3::ZERO
        };
        let area = parts.iter().fold(Vec3::ZERO, |s, (p, d)| {
            s + (*p - centre).cross(*d) * 0.5
        });
        Turn {
            area,
            centre,
            length,
        }
    }
}

/// The rooms a part falls into when it is cut along some rims.
pub(crate) struct Rooms {
    /// The room of every face, by the number of one of its faces.
    pub of: Vec<usize>,
    /// The volume every room encloses, its rims capped: positive round
    /// solid matter, negative round a void.
    pub volume: BTreeMap<usize, f64>,
}

/// The rim of an opening: where the flow space ends and the outside
/// begins.
#[derive(Clone, Debug, PartialEq)]
pub struct Rim {
    /// Its closed loops: the first round it, any others round parts of the
    /// solid that end in it. Each runs with the cap to its left seen from
    /// outside.
    pub loops: Vec<Vec<Run>>,
    /// Its middle (metres).
    pub centre: Vec3,
    /// The direction out of the part.
    pub out: Vec3,
    /// Its free area (m²).
    pub area: f64,
    /// The length of its outer loop (metres).
    pub length: f64,
    /// The largest distance of a point of it from the plane through its
    /// middle (metres); 0 for a flat one.
    pub uneven: f64,
}

impl Rim {
    pub(crate) fn runs(&self) -> impl Iterator<Item = &Run> {
        self.loops.iter().flatten()
    }

    /// Its CAD edges, by number, sorted.
    pub fn edges(&self) -> Vec<usize> {
        let mut e: Vec<usize> = self.runs().map(|r| r.0).collect();
        e.sort_unstable();
        e.dedup();
        e
    }

    /// The diameter of the circle of the same area (metres).
    pub fn diameter(&self) -> f64 {
        2.0 * (self.area / std::f64::consts::PI).sqrt()
    }

    /// The rim with the other side for its outside.
    pub(crate) fn turned(&self) -> Self {
        Self {
            loops: self.loops.iter().map(|l| reversed(l)).collect(),
            out: self.out * -1.0,
            ..self.clone()
        }
    }
}

/// The loop run the other way.
pub(crate) fn reversed(runs: &[Run]) -> Vec<Run> {
    runs.iter().rev().map(|&(e, fw)| (e, !fw)).collect()
}

pub(crate) fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

pub(crate) fn join(parent: &mut [usize], a: usize, b: usize) {
    let (x, y) = (root(parent, a), root(parent, b));
    parent[x.max(y)] = x.min(y);
}

/// `model` with nothing but `faces` and their edges, for its size.
fn alone(model: &StepBrep, faces: &[usize]) -> StepBrep {
    let mut out = StepBrep::default();
    let mut number: BTreeMap<usize, usize> = BTreeMap::new();
    for &f in faces {
        let mut face = model.faces[f].clone();
        let edges = &mut out.edges;
        let mut at = |e: &mut usize| {
            *e = *number.entry(*e).or_insert_with(|| {
                edges.push(model.edges[*e].clone());
                edges.len() - 1
            });
        };
        face.edges.iter_mut().for_each(&mut at);
        face.loops
            .iter_mut()
            .flatten()
            .for_each(|(e, _)| at(e));
        out.faces.push(face);
    }
    out
}

/// Names for a sentence, at most twenty.
fn list(names: &[&str]) -> String {
    let more = names.len().saturating_sub(20);
    let mut out = names[..names.len() - more].join(", ");
    if more > 0 {
        out.push_str(&format!(" and {more} more"));
    }
    if out.is_empty() { "none".into() } else { out }
}

/// A place in the file's coordinates, in millimetres.
pub(crate) fn place(p: Vec3) -> String {
    let r = |x: f64| {
        let v = (x * 1e5).round() / 100.0;
        if v == 0.0 { 0.0 } else { v }
    };
    format!("({}, {}, {}) mm", r(p.x), r(p.y), r(p.z))
}
