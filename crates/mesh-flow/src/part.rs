//! One solid of a CAD model, or several joined to one, with what the search
//! for its flow space needs: its triangles, which faces meet at every edge,
//! the faces a CAD system split but that lie on one surface, and the loops
//! round those.

use std::collections::{BTreeMap, BTreeSet};
use std::hash::{BuildHasherDefault, DefaultHasher};

use mesh_step::Vec3;
use mesh_step::cad::CadSurface;
use mesh_step::check::match_edges;
use mesh_step::resolution::{Preset, Resolution, model_size};
use mesh_step::step::StepBrep;
use mesh_step::tessellate::{Tessellation, tessellate};

use crate::gaps::Gap;
use crate::join::{Origin, United, extract};

pub(crate) type HashMap<K, V> = std::collections::HashMap<K, V, BuildHasherDefault<DefaultHasher>>;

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

/// One solid of a CAD model, or several joined where they touch, ready to
/// look for its flow space.
///
/// Faces and edges go by their number in the CAD file wherever a caller
/// sees them. Inside, a face or an edge that another part cuts is there in
/// pieces with numbers of their own.
pub struct Part {
    /// The solid and the surfaces of the file, edges that lie on each other
    /// made one.
    pub(crate) brep: StepBrep,
    /// Where every face of `brep` comes from.
    pub(crate) origin: Vec<Origin>,
    /// The CAD edge every edge of `brep` is a piece of.
    edge_of: Vec<Option<usize>>,
    /// The edges of `brep` on every CAD edge.
    pieces: HashMap<usize, Vec<usize>>,
    /// The parts by name, and the name of the whole.
    names: Vec<String>,
    name: String,
    gaps: Vec<Gap>,
    /// The CAD faces of the parts, by their number in the file.
    cad_faces: Vec<usize>,
    /// The part every CAD face belongs to, by its place in `names`.
    part_of: HashMap<usize, usize>,
    /// The solid's faces.
    pub(crate) solid: Vec<usize>,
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
    /// Six times the volume between every face and `origin_point`.
    volume: Vec<f64>,
    origin_point: Vec3,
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

/// The solids a flow space is taken out of when nobody names one: all the
/// file shows, and where it shows none, all it has.
pub fn shown_solids(model: &StepBrep) -> Vec<&str> {
    let shown: Vec<&str> = model
        .bodies
        .iter()
        .filter(|b| b.solid && !b.hidden)
        .map(|b| b.name.as_str())
        .collect();
    if shown.is_empty() {
        solids(model)
    } else {
        shown
    }
}

/// The numbers of the bodies `names` of `model`, each once; without names
/// those of [`shown_solids`].
pub(crate) fn chosen_solids(model: &StepBrep, names: &[&str]) -> Result<Vec<usize>, String> {
    let all = solids(model);
    if all.is_empty() {
        return Err(
            "the CAD file holds surfaces only: a flow space is taken out of a solid part".into(),
        );
    }
    let names = if names.is_empty() {
        shown_solids(model)
    } else {
        names.to_vec()
    };
    let mut out = Vec::with_capacity(names.len());
    for n in names {
        let b = model.body(n).ok_or_else(|| {
            format!(
                "the CAD file has no part named {n:?}; its solid parts are {}",
                list(&all)
            )
        })?;
        if !model.bodies[b].solid {
            return Err(format!(
                "{n:?} is a surface, not a solid part; the solid parts are {}",
                list(&all)
            ));
        }
        if out.contains(&b) {
            return Err(format!("the part {n:?} is named twice"));
        }
        out.push(b);
    }
    // the order of the file, whoever names them
    out.sort_unstable();
    Ok(out)
}

impl Part {
    /// The solids `names` of `model` as one, joined where they touch;
    /// without names all the file shows.
    pub fn new(model: &StepBrep, names: &[&str]) -> Result<Self, String> {
        Self::with_gaps(model, names, Vec::new())
    }

    /// [`Self::new`] with the gaps between the parts
    /// ([`gaps`](crate::gaps::gaps)): each filled unless it is to be kept.
    pub fn with_gaps(model: &StepBrep, names: &[&str], gaps: Vec<Gap>) -> Result<Self, String> {
        let bodies = chosen_solids(model, names)?;
        let names: Vec<String> = (bodies.iter())
            .map(|&b| model.bodies[b].name.clone())
            .collect();
        let name = match &names[..] {
            [one] => one.clone(),
            many => format!("{} parts", many.len()),
        };
        let cad_faces: Vec<usize> = (bodies.iter())
            .flat_map(|&b| model.bodies[b].faces.iter().copied())
            .collect();
        let part_of = (bodies.iter().enumerate())
            .flat_map(|(k, &b)| model.bodies[b].faces.iter().map(move |&f| (f, k)))
            .collect();
        let united = if let [body] = bodies[..] {
            Self::alone(model, body)
        } else {
            let fills = (gaps.iter().enumerate())
                .filter(|(_, g)| g.is_filled())
                .map(|(k, g)| Ok((k, g.fill()?)))
                .collect::<Result<Vec<_>, String>>()?;
            United::of(model, &bodies, &fills, &name)?
        };
        let United {
            brep,
            body,
            origin,
            edge_of,
            pieces,
        } = united;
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
        let size = model_size(&extract(&brep, &[body]).0);
        let options = Resolution::from(Preset::Coarse).options(size)?;
        let chosen: Vec<usize> = faces.iter().chain(&sheets).copied().collect();
        let mesh = tessellate(&brep, &chosen, &options);
        if let Some((f, why)) = mesh.refused.iter().find(|r| faces.contains(&r.0)) {
            return Err(match origin[*f] {
                Origin::Cad(f) => {
                    format!("CAD face {f} of {name:?} could not be cut into triangles: {why}")
                }
                Origin::Gap(k) => format!(
                    "the filling of the gap {} could not be cut into triangles: {why}",
                    gaps[k].words()
                ),
            });
        }
        let tol = brep
            .precision
            .unwrap_or(0.0)
            .max(1e-7 * size)
            .min(1e-4 * size);
        let origin_point = mesh.points.first().copied().unwrap_or(Vec3::ZERO);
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
            let [a, b, c] = tri.map(|i| mesh.points[i] - origin_point);
            volume[f] += a.dot(b.cross(c));
        }
        let mut part = Self {
            group: vec![NONE; brep.faces.len()],
            brep,
            origin,
            edge_of,
            pieces,
            names,
            name,
            gaps,
            cad_faces,
            part_of,
            solid: faces,
            sheets,
            mesh,
            ahead,
            uses,
            groups: Vec::new(),
            loops: Vec::new(),
            volume,
            origin_point,
            size,
            tol,
        };
        part.group_faces();
        part.find_loops();
        Ok(part)
    }

    /// One solid as the file has it, but for the edges it has twice.
    fn alone(model: &StepBrep, body: usize) -> United {
        let mut brep = model.clone();
        let mut edge: Vec<usize> = (0..brep.edges.len()).collect();
        for (keep, drop) in match_edges(&mut brep) {
            edge[drop] = keep;
        }
        United {
            body,
            origin: (0..brep.faces.len()).map(Origin::Cad).collect(),
            edge_of: (0..brep.edges.len()).map(Some).collect(),
            pieces: (edge.into_iter().enumerate())
                .map(|(e, p)| (e, vec![p]))
                .collect(),
            brep,
        }
    }

    /// The name of the part, of several how many they are.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The names of the parts, in the order of the file.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// The gaps between the parts, as they were given.
    pub fn gaps(&self) -> &[Gap] {
        &self.gaps
    }

    /// The CAD faces of the parts, by their number in the file.
    pub fn faces(&self) -> &[usize] {
        &self.cad_faces
    }

    /// The part CAD face `face` belongs to, by its place in
    /// [`Self::names`].
    pub fn part_of(&self, face: usize) -> Option<usize> {
        self.part_of.get(&face).copied()
    }

    /// Why nothing can be done with CAD face `face`.
    pub(crate) fn no_face(&self, face: usize) -> String {
        if self.part_of.contains_key(&face) {
            format!("CAD face {face} lies whole between two parts that touch")
        } else {
            format!(
                "CAD face {face} does not belong to the part {:?}",
                self.name()
            )
        }
    }

    /// A face of the solid in words: its CAD face, and of several parts
    /// the part it is of.
    pub(crate) fn face_words(&self, f: usize) -> String {
        match self.origin[f] {
            Origin::Cad(c) => match self.part_of(c) {
                Some(k) if self.names.len() > 1 => format!("CAD face {c} of {}", self.names[k]),
                _ => format!("CAD face {c}"),
            },
            Origin::Gap(_) => "the filling of a gap".into(),
        }
    }

    /// The faces of the solid that are CAD face `face` or pieces of it.
    pub(crate) fn pieces_of_face(&self, face: usize) -> impl Iterator<Item = usize> + '_ {
        (self.solid.iter().copied()).filter(move |&f| self.origin[f] == Origin::Cad(face))
    }

    /// The CAD faces the faces `faces` are pieces of, each once.
    pub(crate) fn cad_faces_of(&self, faces: &[usize]) -> Vec<usize> {
        let mut out: Vec<usize> = Vec::new();
        let mut seen = BTreeSet::new();
        for &f in faces {
            if let Origin::Cad(c) = self.origin[f]
                && seen.insert(c)
            {
                out.push(c);
            }
        }
        out
    }

    /// The largest CAD face that is all in `faces`, but for what lies
    /// between two parts.
    pub(crate) fn wall_of(&self, faces: &[usize]) -> Option<usize> {
        let here: BTreeSet<usize> = faces.iter().copied().collect();
        let mut area: BTreeMap<usize, f64> = BTreeMap::new();
        for (t, &f) in self.mesh.triangles.iter().zip(&self.mesh.face_of) {
            if let Origin::Cad(c) = self.origin[f]
                && here.contains(&f)
            {
                let [p, q, r] = t.map(|i| self.mesh.points[i]);
                *area.entry(c).or_default() += (q - p).cross(r - p).length();
            }
        }
        area.into_iter()
            .filter(|&(c, _)| self.pieces_of_face(c).all(|f| here.contains(&f)))
            .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)))
            .map(|x| x.0)
    }

    /// The edges the solid's faces run where the file names `edge`: one,
    /// or its pieces that are not between two parts.
    pub(crate) fn edges_on(&self, edge: usize) -> impl Iterator<Item = usize> + '_ {
        (self.pieces.get(&edge).into_iter().flatten().copied())
            .filter(|&e| self.uses.get(e).is_some_and(|u| !u.is_empty()))
    }

    /// The CAD edges `pieces` lie on, sorted.
    pub(crate) fn cad_edges(&self, pieces: &[usize]) -> Vec<usize> {
        let mut out: Vec<usize> = pieces.iter().filter_map(|&e| self.edge_of[e]).collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The lines of a rim, edge by edge, as points on the exact curves: of
    /// a CAD edge that another part cuts, only the piece the rim runs.
    pub fn lines(&self, rim: &Rim) -> Vec<Vec<Vec3>> {
        rim.runs()
            .map(|&r| self.along(r).iter().map(|&i| self.mesh.points[i]).collect())
            .collect()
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
        for &f in &self.solid {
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
                let Some(&next) = from.get(&at).and_then(|l| l.iter().find(|&&i| !used[i])) else {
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
        (weight > 0.0).then_some(Loop {
            group: g,
            runs,
            facing: facing / weight,
            inward: inward / weight,
            solid_deg: solid / weight,
            length: turn.length,
        })
    }

    /// Why nothing can be done with CAD edge `edge`.
    pub(crate) fn no_edge(&self, edge: usize) -> String {
        if self.pieces.contains_key(&edge) && self.names.len() > 1 {
            format!("edge {edge} lies between two parts that touch, or belongs to none of them")
        } else {
            format!("edge {edge} does not belong to the part {:?}", self.name())
        }
    }

    /// The runs of the CAD edges `edges` as one closed loop, or why they are
    /// none. Which way it turns is open.
    pub(crate) fn close(&self, edges: &[usize]) -> Result<Vec<Run>, String> {
        if edges.is_empty() {
            return Err("no edge is chosen".into());
        }
        let mut chosen: BTreeSet<usize> = BTreeSet::new();
        for &e in edges {
            let before = chosen.len();
            chosen.extend(self.edges_on(e));
            if chosen.len() == before && self.edges_on(e).next().is_none() {
                return Err(self.no_edge(e));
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
                self.edge_of[left[0]].unwrap_or(left[0])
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
        for &f in &self.solid {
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

    /// The rooms of the parts that float in the void `room`: closed round
    /// matter, no rim on them, and not inside such a part again.
    pub(crate) fn islands(&self, rooms: &Rooms, room: usize, rims: &[&Rim]) -> Vec<usize> {
        let beside: BTreeSet<usize> = rims
            .iter()
            .flat_map(|r| r.runs())
            .flat_map(|&run| [true, false].map(|inner| self.beside(run, inner)))
            .flatten()
            .map(|f| rooms.of[f])
            .collect();
        let found: Vec<usize> = (rooms.volume.iter())
            .filter(|&(r, v)| *v > 0.0 && !beside.contains(r))
            .map(|(&r, _)| r)
            .collect();
        let at = |r: usize| {
            (self.mesh.triangles.iter().zip(&self.mesh.face_of))
                .find(|(_, f)| self.group[**f] != NONE && rooms.of[**f] == r)
                .map(|(t, _)| self.mesh.points[t[0]])
        };
        let inside: Vec<(usize, Vec3)> = found
            .into_iter()
            .filter_map(|r| Some((r, at(r)?)))
            .filter(|&(_, p)| self.turns(rooms, room, rims, p) < -0.5)
            .collect();
        inside
            .iter()
            .filter(|&&(r, p)| {
                !inside
                    .iter()
                    .any(|&(o, _)| o != r && self.turns(rooms, o, &[], p) > 0.5)
            })
            .map(|x| x.0)
            .collect()
    }

    /// How often the surface of a room, closed by caps over its rims, turns
    /// round a point: 1 inside matter, -1 inside a void, 0 outside. The sum
    /// of the solid angles of its triangles (Van Oosterom and Strackee
    /// 1983).
    fn turns(&self, rooms: &Rooms, room: usize, rims: &[&Rim], p: Vec3) -> f64 {
        let angle = |t: [Vec3; 3]| {
            let [a, b, c] = t.map(|q| q - p);
            let (la, lb, lc) = (a.length(), b.length(), c.length());
            let below = la * lb * lc + a.dot(b) * lc + b.dot(c) * la + c.dot(a) * lb;
            2.0 * a.dot(b.cross(c)).atan2(below)
        };
        let mut sum = 0.0;
        for (t, &f) in self.mesh.triangles.iter().zip(&self.mesh.face_of) {
            if self.group[f] != NONE && rooms.of[f] == room {
                sum += angle(t.map(|i| self.mesh.points[i]));
            }
        }
        for r in rims {
            for (inner, sign) in [(true, -1.0), (false, 1.0)] {
                let here = r
                    .runs()
                    .find_map(|&run| self.beside(run, inner))
                    .is_some_and(|f| rooms.of[f] == room);
                if !here {
                    continue;
                }
                for l in &r.loops {
                    let q = self.round(l);
                    for i in 0..q.len() {
                        let (a, b) = (q[i], q[(i + 1) % q.len()]);
                        sum += sign * angle([r.centre, self.mesh.points[a], self.mesh.points[b]]);
                    }
                }
            }
        }
        sum / (4.0 * std::f64::consts::PI)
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
        let apex = rim.centre - self.origin_point;
        rim.loops
            .iter()
            .map(|runs| {
                let p = self.round(runs);
                (0..p.len())
                    .map(|i| {
                        let a = self.mesh.points[p[i]] - self.origin_point;
                        let b = self.mesh.points[p[(i + 1) % p.len()]] - self.origin_point;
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
            edges: self.cad_edges(&loops.iter().flatten().map(|r| r.0).collect::<Vec<_>>()),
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
        let area = parts
            .iter()
            .fold(Vec3::ZERO, |s, (p, d)| s + (*p - centre).cross(*d) * 0.5);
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
    pub(crate) loops: Vec<Vec<Run>>,
    /// The CAD edges it runs, by their number in the file, sorted.
    edges: Vec<usize>,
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

    /// Its CAD edges, by their number in the file, sorted.
    pub fn edges(&self) -> Vec<usize> {
        self.edges.clone()
    }

    /// Whether parts of the solid end flush in it, so that it is a ring or
    /// has holes.
    pub fn is_ring(&self) -> bool {
        self.loops.len() > 1
    }

    /// The edges it runs, by the numbers of the part's own B-rep, sorted.
    pub(crate) fn pieces(&self) -> Vec<usize> {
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
