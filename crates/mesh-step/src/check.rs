//! The problems of a STEP B-rep that meshing must know about (STP-06):
//! edges a face does not share, edges of more than two faces, edges that
//! stray from their faces, faces too narrow and edges too short for the
//! cells, solids that are not closed, faces the tessellation refused and
//! what the reader skipped. Each problem names its CAD faces and edges, a
//! point and a box, and the numbers that measure it, so a heal panel can
//! show it and a repair can act on it. Never silent, never repaired here:
//! [`match_edges`] is the one repair, and it is a separate call.

use std::collections::HashMap;

use crate::Vec3;
use crate::step::StepBrep;
use crate::tessellate::Tessellation;

/// What kind of problem.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum StepProblemKind {
    /// An edge of a solid that only one face uses: the solid is open there.
    UnsharedEdge,
    /// Two edges of different faces that lie on each other but are not one
    /// edge in the file: [`match_edges`] makes them one.
    UnmatchedEdges,
    /// An edge used by more than two faces.
    NonManifoldEdge,
    /// An edge farther from one of its faces than the file's uncertainty.
    EdgeGap,
    /// A face narrower than the cell size (2 × area / perimeter).
    SliverFace,
    /// An edge shorter than a tenth of the cell size.
    TinyEdge,
    /// A solid body whose faces do not close.
    OpenShell,
    /// A face the tessellation could not mesh in its parameter plane.
    FaceNotMeshed,
    /// Something of the file the reader skipped (a face or an edge without
    /// an exact form).
    Skipped,
}

impl StepProblemKind {
    /// The heal code of the kind (HEAL14 and up; HEAL01 to HEAL13 are the
    /// triangle checks of `mesh-features`).
    pub fn code(self) -> &'static str {
        match self {
            Self::UnsharedEdge => "HEAL14",
            Self::UnmatchedEdges => "HEAL15",
            Self::NonManifoldEdge => "HEAL16",
            Self::EdgeGap => "HEAL17",
            Self::SliverFace => "HEAL18",
            Self::TinyEdge => "HEAL19",
            Self::OpenShell => "HEAL20",
            Self::FaceNotMeshed => "HEAL21",
            Self::Skipped => "HEAL22",
        }
    }
}

/// One problem of a STEP model.
#[derive(Clone, Debug, PartialEq)]
pub struct StepProblem {
    pub kind: StepProblemKind,
    /// Its size: a gap or a width or a length (metres), by kind; 0 where
    /// there is none.
    pub size: f64,
    /// A point on it and its box.
    pub at: Vec3,
    pub bounds: [Vec3; 2],
    /// The CAD faces and edges it lies on (the file's reading order).
    pub faces: Vec<usize>,
    pub edges: Vec<usize>,
    /// Whether no mesh can be made until it is repaired.
    pub stops_mesh: bool,
    /// The numbers its words are made of (see [`StepProblem::words`]).
    pub numbers: Vec<f64>,
    /// For [`StepProblemKind::Skipped`] and [`StepProblemKind::FaceNotMeshed`]:
    /// the reader's or the tessellation's own words.
    pub note: String,
}

impl StepProblem {
    /// What it is and why it matters, in words.
    pub fn words(&self) -> String {
        let n = |i: usize| self.numbers.get(i).copied().unwrap_or(f64::NAN);
        let list = |v: &[usize]| {
            v.iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(", ")
        };
        match self.kind {
            StepProblemKind::UnsharedEdge => format!(
                "Edge {} is used by face {} only: the solid is open there ({:.3e} m long).",
                list(&self.edges),
                list(&self.faces),
                n(0)
            ),
            StepProblemKind::UnmatchedEdges => format!(
                "Edges {} of faces {} lie on each other (within {:.3e} m) but are not one edge in the file; matching them closes the model.",
                list(&self.edges),
                list(&self.faces),
                n(0)
            ),
            StepProblemKind::NonManifoldEdge => format!(
                "Edge {} is used by {} faces ({}).",
                list(&self.edges),
                n(0),
                list(&self.faces)
            ),
            StepProblemKind::EdgeGap => format!(
                "Edge {} lies up to {:.3e} m off face {}, more than the file's uncertainty {:.3e} m.",
                list(&self.edges),
                n(0),
                list(&self.faces),
                n(1)
            ),
            StepProblemKind::SliverFace => format!(
                "Face {} is {:.3e} m wide, narrower than the cell size {:.3e} m.",
                list(&self.faces),
                n(0),
                n(1)
            ),
            StepProblemKind::TinyEdge => format!(
                "Edge {} is {:.3e} m long, shorter than a tenth of the cell size {:.3e} m.",
                list(&self.edges),
                n(0),
                n(1)
            ),
            StepProblemKind::OpenShell => format!(
                "Solid {} is not closed: {} of its edges are used by one face only.",
                self.note,
                n(0)
            ),
            StepProblemKind::FaceNotMeshed => format!(
                "Face {} could not be triangulated in its parameter plane: {}.",
                list(&self.faces),
                self.note
            ),
            StepProblemKind::Skipped => format!("The reader skipped {}.", self.note),
        }
    }
}

fn bounds_of(points: &[Vec3]) -> [Vec3; 2] {
    let mut lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in points {
        lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    [lo, hi]
}

/// Points along an edge: its ends and `n - 1` between.
fn samples(brep: &StepBrep, e: usize, n: usize) -> Vec<Vec3> {
    let c = &brep.edges[e].curve;
    let (a, b) = c.domain();
    (0..=n)
        .map(|k| c.point(a + (b - a) * k as f64 / n as f64))
        .collect()
}

fn length(pts: &[Vec3]) -> f64 {
    pts.windows(2).map(|w| (w[1] - w[0]).length()).sum()
}

/// The uncertainty problems are judged against: the file's, else 1e-6 of
/// the model's size.
pub fn tolerance(brep: &StepBrep) -> f64 {
    let ends: Vec<Vec3> = brep.edges.iter().flat_map(|e| e.ends).collect();
    let [lo, hi] = bounds_of(&ends);
    let d = (hi - lo).length();
    let d = if d.is_finite() && d > 0.0 { d } else { 1.0 };
    brep.precision.unwrap_or(1e-6 * d).max(1e-9 * d)
}

/// How often the loops of all faces run each edge: 2 for an edge between
/// two faces and for a seam (one face runs it twice), 1 for an open edge.
fn uses(brep: &StepBrep) -> Vec<usize> {
    let mut n = vec![0usize; brep.edges.len()];
    for f in &brep.faces {
        for lp in &f.loops {
            for &(e, _) in lp {
                n[e] += 1;
            }
        }
    }
    n
}

/// Pairs of edges that only one face each uses and that lie on each other
/// within `tol` (17 samples of each on the other): candidates to be one edge.
fn unmatched_pairs(brep: &StepBrep, tol: f64) -> Vec<(usize, usize, f64)> {
    let used = uses(brep);
    let lone: Vec<usize> = (0..brep.edges.len()).filter(|&e| used[e] == 1).collect();
    let pts: HashMap<usize, Vec<Vec3>> = lone.iter().map(|&e| (e, samples(brep, e, 16))).collect();
    let boxes: HashMap<usize, [Vec3; 2]> = pts.iter().map(|(&e, p)| (e, bounds_of(p))).collect();
    let near = |e: usize, f: usize| {
        let (a, b) = (boxes[&e], boxes[&f]);
        a[0].x <= b[1].x + tol
            && b[0].x <= a[1].x + tol
            && a[0].y <= b[1].y + tol
            && b[0].y <= a[1].y + tol
            && a[0].z <= b[1].z + tol
            && b[0].z <= a[1].z + tol
    };
    let mut out = Vec::new();
    let mut taken = vec![false; brep.edges.len()];
    for (i, &e) in lone.iter().enumerate() {
        if taken[e] {
            continue;
        }
        for &f in &lone[i + 1..] {
            if taken[f] || brep.edges[e].faces == brep.edges[f].faces || !near(e, f) {
                continue;
            }
            // every sample of each within tol of the other curve
            let off = |a: usize, b: usize| {
                pts[&a]
                    .iter()
                    .map(|&p| (brep.edges[b].curve.closest(p).point - p).length())
                    .fold(0.0, f64::max)
            };
            let d = off(e, f).max(off(f, e));
            if d <= tol {
                out.push((e, f, d));
                taken[e] = true;
                taken[f] = true;
                break;
            }
        }
    }
    out
}

/// The problems of `brep` for cells of `cell_size` (metres); `tess`, when
/// given, adds the faces it refused and gives the faces' areas.
pub fn check(brep: &StepBrep, cell_size: f64, tess: Option<&Tessellation>) -> Vec<StepProblem> {
    let tol = tolerance(brep);
    let mut out: Vec<StepProblem> = Vec::new();
    let edge_pts: Vec<Vec<Vec3>> = (0..brep.edges.len())
        .map(|e| samples(brep, e, 16))
        .collect();
    let problem =
        |kind, size, pts: &[Vec3], faces: Vec<usize>, edges: Vec<usize>, numbers: Vec<f64>| {
            let at = pts.get(pts.len() / 2).copied().unwrap_or(Vec3::ZERO);
            StepProblem {
                kind,
                size,
                at,
                bounds: bounds_of(pts),
                faces,
                edges,
                stops_mesh: false,
                numbers,
                note: String::new(),
            }
        };
    // edges: shared, unshared, non-manifold, gaps, length
    let pairs = unmatched_pairs(brep, 10.0 * tol);
    let mut paired = vec![false; brep.edges.len()];
    for &(e, f, d) in &pairs {
        paired[e] = true;
        paired[f] = true;
        let mut pts = edge_pts[e].clone();
        pts.extend(&edge_pts[f]);
        let mut faces = brep.edges[e].faces.clone();
        faces.extend(&brep.edges[f].faces);
        let mut p = problem(
            StepProblemKind::UnmatchedEdges,
            d,
            &pts,
            faces,
            vec![e, f],
            vec![d],
        );
        p.stops_mesh = true;
        out.push(p);
    }
    let used = uses(brep);
    let mut open_of_body: HashMap<usize, usize> = HashMap::new();
    for (e, edge) in brep.edges.iter().enumerate() {
        let pts = &edge_pts[e];
        let len = length(pts);
        if edge.faces.is_empty() {
            continue;
        }
        match used[e] {
            1 => {
                let body = brep.faces[edge.faces[0]].body;
                *open_of_body.entry(body).or_default() += 1;
                if brep.bodies[body].solid && !paired[e] {
                    let mut p = problem(
                        StepProblemKind::UnsharedEdge,
                        len,
                        pts,
                        edge.faces.clone(),
                        vec![e],
                        vec![len],
                    );
                    p.stops_mesh = true;
                    out.push(p);
                }
            }
            n if n > 2 => {
                let mut p = problem(
                    StepProblemKind::NonManifoldEdge,
                    len,
                    pts,
                    edge.faces.clone(),
                    vec![e],
                    vec![n as f64],
                );
                p.stops_mesh = true;
                out.push(p);
            }
            _ => {}
        }
        for &f in &edge.faces {
            let gap = pts
                .iter()
                .filter_map(|&p| {
                    brep.faces[f]
                        .surface
                        .closest(p)
                        .map(|(q, _)| (q - p).length())
                })
                .fold(0.0, f64::max);
            if gap > tol {
                out.push(problem(
                    StepProblemKind::EdgeGap,
                    gap,
                    pts,
                    vec![f],
                    vec![e],
                    vec![gap, tol],
                ));
            }
        }
        if len < 0.1 * cell_size {
            out.push(problem(
                StepProblemKind::TinyEdge,
                len,
                pts,
                edge.faces.clone(),
                vec![e],
                vec![len, cell_size],
            ));
        }
    }
    // faces: width from the tessellation's area and the loops' length
    if let Some(t) = tess {
        let mut area = vec![0.0; brep.faces.len()];
        let mut pts: Vec<Vec<Vec3>> = vec![Vec::new(); brep.faces.len()];
        for (k, tri) in t.triangles.iter().enumerate() {
            let [a, b, c] = tri.map(|i| t.points[i]);
            area[t.face_of[k]] += 0.5 * (b - a).cross(c - a).length();
            pts[t.face_of[k]].push(a);
        }
        for (f, face) in brep.faces.iter().enumerate() {
            if area[f] <= 0.0 {
                continue;
            }
            let perimeter: f64 = face.edges.iter().map(|&e| length(&edge_pts[e])).sum();
            let width = 2.0 * area[f] / perimeter.max(f64::MIN_POSITIVE);
            if width < cell_size {
                out.push(problem(
                    StepProblemKind::SliverFace,
                    width,
                    &pts[f],
                    vec![f],
                    face.edges.clone(),
                    vec![width, cell_size],
                ));
            }
        }
        for (f, why) in &t.refused {
            let face_pts: Vec<Vec3> = brep.faces[*f]
                .edges
                .iter()
                .flat_map(|&e| edge_pts[e].clone())
                .collect();
            let mut p = problem(
                StepProblemKind::FaceNotMeshed,
                0.0,
                &face_pts,
                vec![*f],
                brep.faces[*f].edges.clone(),
                vec![],
            );
            p.stops_mesh = true;
            p.note = why.clone();
            out.push(p);
        }
    }
    for (b, body) in brep.bodies.iter().enumerate() {
        let open = open_of_body.get(&b).copied().unwrap_or(0);
        let still_open = body
            .faces
            .iter()
            .flat_map(|&f| brep.faces[f].edges.iter().copied())
            .filter(|&e| used[e] == 1 && !paired[e])
            .count();
        if body.solid && open > 0 {
            let pts: Vec<Vec3> = body
                .faces
                .iter()
                .flat_map(|&f| {
                    brep.faces[f]
                        .edges
                        .iter()
                        .flat_map(|&e| edge_pts[e].clone())
                })
                .collect();
            let mut p = problem(
                StepProblemKind::OpenShell,
                0.0,
                &pts,
                body.faces.clone(),
                vec![],
                vec![open as f64],
            );
            p.stops_mesh = still_open > 0;
            p.note = body.name.clone();
            out.push(p);
        }
    }
    for s in &brep.skipped {
        out.push(StepProblem {
            kind: StepProblemKind::Skipped,
            size: 0.0,
            at: Vec3::ZERO,
            bounds: [Vec3::ZERO, Vec3::ZERO],
            faces: vec![],
            edges: vec![],
            stops_mesh: false,
            numbers: vec![],
            note: s.clone(),
        });
    }
    // a stable order: by kind, then by the first edge or face
    out.sort_by(|a, b| {
        (a.kind, a.edges.first(), a.faces.first()).cmp(&(b.kind, b.edges.first(), b.faces.first()))
    });
    out
}

/// The one repair: make each pair of [`StepProblemKind::UnmatchedEdges`]
/// one edge (STP-06, "gaps closed when edges are matched"): the second
/// edge's face runs the first edge instead, in the direction that follows
/// its old one. Returns the pairs matched (kept, dropped); a dropped edge
/// stays in the list with no face, so edge numbers do not change.
pub fn match_edges(brep: &mut StepBrep) -> Vec<(usize, usize)> {
    let tol = 10.0 * tolerance(brep);
    let pairs = unmatched_pairs(brep, tol);
    let mut done = Vec::new();
    for (keep, drop, _) in pairs {
        // the same direction: the tangents agree at the middle of the kept
        // edge (a closed curve can start anywhere, so not by the ends)
        let same = {
            let c = &brep.edges[keep].curve;
            let (a, b) = c.domain();
            let (mid, tk, _) = c.eval(0.5 * (a + b));
            let d = &brep.edges[drop].curve;
            let (_, td, _) = d.eval(d.closest(mid).parameter);
            tk.dot(td) >= 0.0
        };
        for &f in &brep.edges[drop].faces.clone() {
            let face = &mut brep.faces[f];
            for lp in &mut face.loops {
                for (e, fw) in lp.iter_mut() {
                    if *e == drop {
                        *e = keep;
                        if !same {
                            *fw = !*fw;
                        }
                    }
                }
            }
            for e in &mut face.edges {
                if *e == drop {
                    *e = keep;
                }
            }
            if !brep.edges[keep].faces.contains(&f) {
                brep.edges[keep].faces.push(f);
            }
        }
        brep.edges[drop].faces.clear();
        done.push((keep, drop));
    }
    done
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step::{StepEdge, read_step};
    use crate::tessellate::{TessOptions, tessellate};

    fn fixture(path: &str) -> StepBrep {
        let p = format!("{}/../../test-fixtures/{path}", env!("CARGO_MANIFEST_DIR"));
        read_step(&std::fs::read(&p).unwrap()).unwrap()
    }

    fn kinds(p: &[StepProblem]) -> Vec<StepProblemKind> {
        p.iter().map(|x| x.kind).collect()
    }

    // Keep rule (SW-18): the closed public fixtures have no problem that
    // stops a mesh: a seam (one face runs its edge twice) is not an open
    // edge, and the heat exchanger's port caps (surface bodies) are not
    // solids. Breaks when edges are counted by their faces instead of their
    // uses (every seam of the heat exchanger becomes HEAL14, as it did
    // when first written).
    #[test]
    fn closed_fixtures_have_nothing_that_stops_a_mesh() {
        for name in [
            "block-bench/elbow.step",
            "block-bench/barrel_chamber.step",
            "block-bench/split_chamber.step",
            "heat-exchanger/SHELL_TUBE_HX.step",
            "heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step",
        ] {
            let b = fixture(name);
            let t = tessellate(&b, &[], &TessOptions::coarse(0.5));
            let p = check(&b, 1e-3, Some(&t));
            assert!(p.iter().all(|x| !x.stops_mesh), "{name}: {:?}", kinds(&p));
        }
    }

    // Keep rule (SW-18): an edge two faces each have their own copy of
    // is found as one unmatched pair that stops the mesh, and matching
    // closes the tessellation again with every edge number kept. Breaks
    // when the pair is reported as two open edges, or when matching runs
    // the kept edge the wrong way round (the face's loop then crosses
    // itself and the tessellation refuses it).
    #[test]
    fn an_edge_copied_for_one_face_is_matched_back() {
        let mut b = fixture("block-bench/barrel_chamber.step");
        let e = (0..b.edges.len())
            .find(|&e| b.edges[e].faces.len() == 2)
            .unwrap();
        let f = b.edges[e].faces[1];
        // the copy runs the curve backwards
        let c = &b.edges[e].curve;
        let points: Vec<Vec3> = c.points.iter().rev().copied().collect();
        let weights: Vec<f64> = c.weights.iter().rev().copied().collect();
        let (lo, hi) = c.domain();
        let knots: Vec<f64> = c.knots.iter().rev().map(|k| lo + hi - k).collect();
        let copy = crate::cad::NurbsCurve::new(c.degree, points, weights, knots).unwrap();
        let (a, z) = copy.domain();
        b.edges.push(StepEdge {
            ends: [copy.point(a), copy.point(z)],
            curve: copy,
            faces: vec![f],
        });
        let n = b.edges.len() - 1;
        b.edges[e].faces.retain(|&g| g != f);
        for lp in &mut b.faces[f].loops {
            for (x, fw) in lp.iter_mut() {
                if *x == e {
                    *x = n;
                    *fw = !*fw;
                }
            }
        }
        for x in &mut b.faces[f].edges {
            if *x == e {
                *x = n;
            }
        }
        let o = TessOptions::coarse(0.3);
        assert!(!tessellate(&b, &[], &o).open_edges().is_empty());
        let p = check(&b, 1e-3, None);
        assert_eq!(
            kinds(&p),
            vec![StepProblemKind::UnmatchedEdges, StepProblemKind::OpenShell]
        );
        assert!(p[0].stops_mesh && p[0].edges == vec![e, n]);
        assert!(!p[1].stops_mesh, "the shell closes once matched");
        assert_eq!(match_edges(&mut b), vec![(e, n)]);
        let t = tessellate(&b, &[], &o);
        assert!(t.refused.is_empty() && t.open_edges().is_empty());
        assert!(check(&b, 1e-3, Some(&t)).is_empty());
    }

    // Keep rule (SW-18): a solid with a face taken out is open: each edge
    // of the missing face is an unshared edge and the body an open shell,
    // all stopping the mesh; a narrow face and a short edge are found
    // against the cell size and do not stop it. Breaks when the uses of
    // an edge are not counted per loop or the size checks lose their
    // cell size.
    #[test]
    fn open_solids_narrow_faces_and_short_edges_are_found() {
        let mut b = fixture("block-bench/split_chamber.step");
        let gone = 0;
        let edges = b.faces[gone].edges.clone();
        b.faces[gone].loops.clear();
        for &e in &edges {
            b.edges[e].faces.retain(|&g| g != gone);
        }
        let p = check(&b, 1e-3, None);
        let unshared: Vec<&StepProblem> = p
            .iter()
            .filter(|x| x.kind == StepProblemKind::UnsharedEdge)
            .collect();
        assert_eq!(unshared.len(), edges.len());
        assert!(
            p.iter()
                .any(|x| x.kind == StepProblemKind::OpenShell && x.stops_mesh)
        );
        // sizes: the 10 mm chamfer is narrower than 20 mm cells
        let b = fixture("block-bench/split_chamber.step");
        let t = tessellate(&b, &[], &TessOptions::coarse(0.3));
        let p = check(&b, 0.02, Some(&t));
        assert!(
            p.iter().any(|x| x.kind == StepProblemKind::SliverFace),
            "{:?}",
            kinds(&p)
        );
        assert!(p.iter().all(|x| !x.stops_mesh));
        let p = check(&b, 10.0, Some(&t));
        assert!(p.iter().any(|x| x.kind == StepProblemKind::TinyEdge));
        for x in &p {
            let w = x.words();
            let named = x
                .edges
                .iter()
                .chain(&x.faces)
                .any(|n| w.contains(&n.to_string()));
            assert!(named, "{w}");
        }
    }
}
