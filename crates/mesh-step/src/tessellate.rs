//! A watertight tessellation of the faces of a STEP B-rep (STP-05): the
//! start mesh a remesher projects onto the exact faces, and the picture a
//! viewer draws.
//!
//! Method, edges first (as in every B-rep mesher since the 1990s; see
//! Borouchaki et al. 1997 and the Gmsh papers for the parameter-plane
//! form): every CAD edge is cut once, adaptively to a chord tolerance, a
//! largest turn and a longest piece, and the faces that share it all use
//! those points, so the triangles meet edge to edge along every CAD edge.
//! Then each face is laid out in a plane of its own ([`crate::face`]),
//! triangulated there by a constrained Delaunay triangulation of its
//! boundary points and refined by inserting points until every triangle
//! lies within the chord tolerance of the surface. Every triangle carries
//! its CAD face number and every corner its (u, v) on that face.
//!
//! A face that cannot be laid out (more than two loops round its surface, a
//! parametrisation that folds) is not triangulated and is listed by number
//! with the reason: it is left for the topology-first method of Zhou et al.
//! (2026), which the maintainer chose for such faces. How fine a model is
//! cut is a [`crate::resolution::Resolution`].

use std::hash::{BuildHasherDefault, DefaultHasher};

/// A fixed hasher: the start mesh, and so the facet numbers patch maps
/// refer to, is the same in every run.
type HashMap<K, V> = std::collections::HashMap<K, V, BuildHasherDefault<DefaultHasher>>;

use crate::Vec3;
use crate::face::face;
use crate::resolution::model_size;
use crate::step::StepBrep;

/// How fine a tessellation is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TessOptions {
    /// The largest distance of a triangle or an edge piece from the exact
    /// surface or curve (metres).
    pub chord: f64,
    /// The largest turn of the tangent along an edge piece and of the
    /// normal over a triangle (degrees).
    pub angle_deg: f64,
    /// The longest triangle edge (metres); `None`: no limit.
    pub max_edge: Option<f64>,
}

impl TessOptions {
    /// A coarse start mesh for a model whose box has the diagonal
    /// `diagonal`: chord 1/500 of it, 30°, edges up to 1/10 of it.
    pub fn coarse(diagonal: f64) -> Self {
        Self {
            chord: 2e-3 * diagonal,
            angle_deg: 30.0,
            max_edge: Some(0.1 * diagonal),
        }
    }
}

/// The triangles of the faces of a B-rep, closed along the CAD edges.
#[derive(Clone, Debug, Default)]
pub struct Tessellation {
    pub points: Vec<Vec3>,
    /// Triangles, counter-clockwise seen from the face's outward side.
    pub triangles: Vec<[usize; 3]>,
    /// The CAD face number (the file's reading order) of every triangle.
    pub face_of: Vec<usize>,
    /// The (u, v) of every triangle corner on its face's surface.
    pub uv: Vec<[[f64; 2]; 3]>,
    /// For every CAD edge, the points it was cut at, in the curve's
    /// direction (empty for an edge no chosen face uses).
    pub edge_points: Vec<Vec<usize>>,
    /// The CAD vertex a point is, if it is one (`None` for points inside
    /// edges and faces).
    pub vertex_of: Vec<Option<usize>>,
    /// The faces not triangulated, by number, and why.
    pub refused: Vec<(usize, String)>,
    /// The largest distance of a triangle centre from its face that was
    /// left (metres), per face (0 for refused faces).
    pub deviation: Vec<f64>,
}

impl Tessellation {
    /// The edges of the triangles used by other than two triangles, as
    /// point pairs: empty when the tessellation is closed.
    pub fn open_edges(&self) -> Vec<[usize; 2]> {
        let mut count: HashMap<(usize, usize), i32> = HashMap::default();
        for t in &self.triangles {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                *count.entry((a.min(b), a.max(b))).or_default() += 1;
            }
        }
        let mut out: Vec<[usize; 2]> = count
            .into_iter()
            .filter(|&(_, c)| c != 2)
            .map(|((a, b), _)| [a, b])
            .collect();
        out.sort_unstable();
        out
    }
}

/// Welds points closer than a tolerance, by a grid of cells of that size.
pub(crate) struct Welder {
    tol: f64,
    cells: HashMap<[i64; 3], Vec<usize>>,
}

impl Welder {
    pub(crate) fn new(tol: f64) -> Self {
        Self {
            tol,
            cells: HashMap::default(),
        }
    }

    fn key(&self, p: Vec3) -> [i64; 3] {
        [p.x, p.y, p.z].map(|c| (c / self.tol).floor() as i64)
    }

    pub(crate) fn find(&self, points: &[Vec3], p: Vec3) -> Option<usize> {
        let k = self.key(p);
        let mut best: Option<(f64, usize)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(list) = self.cells.get(&[
                        k[0].saturating_add(dx),
                        k[1].saturating_add(dy),
                        k[2].saturating_add(dz),
                    ]) else {
                        continue;
                    };
                    for &i in list {
                        let d = (points[i] - p).length();
                        if d <= self.tol && best.is_none_or(|b| d < b.0) {
                            best = Some((d, i));
                        }
                    }
                }
            }
        }
        best.map(|b| b.1)
    }

    pub(crate) fn add(&mut self, i: usize, p: Vec3) {
        let k = self.key(p);
        self.cells.entry(k).or_default().push(i);
    }
}

pub(crate) fn angle_between(a: Vec3, b: Vec3) -> f64 {
    let (la, lb) = (a.length(), b.length());
    if la <= 0.0 || lb <= 0.0 {
        return 0.0;
    }
    (a.dot(b) / (la * lb)).clamp(-1.0, 1.0).acos().to_degrees()
}

/// The most pieces one edge is cut into.
const MAX_PIECES: usize = 100_000;

/// The parameters an edge curve is cut at between `t0` and `t1`: the
/// interval is halved until each piece lies within the tolerances. `None`
/// where that takes more than [`MAX_PIECES`] or leads nowhere: a curve with
/// a damaged point.
pub(crate) fn cut_curve(
    curve: &crate::cad::NurbsCurve,
    t0: f64,
    t1: f64,
    pieces: usize,
    o: &TessOptions,
) -> Option<Vec<f64>> {
    let mut out = vec![t0];
    let mut stack: Vec<(f64, f64, usize)> = Vec::new();
    for k in (0..pieces).rev() {
        let a = t0 + (t1 - t0) * k as f64 / pieces as f64;
        let b = t0 + (t1 - t0) * (k + 1) as f64 / pieces as f64;
        stack.push((a, b, 0));
    }
    while let Some((a, b, depth)) = stack.pop() {
        let m = 0.5 * (a + b);
        let (pa, da, _) = curve.eval(a);
        let (pb, db, _) = curve.eval(b);
        let pm = curve.point(m);
        // the chord's distance from the curve, at its middle and quarters
        let q1 = curve.point(0.5 * (a + m));
        let q3 = curve.point(0.5 * (m + b));
        let chord = (pm - (pa + pb) * 0.5)
            .length()
            .max((q1 - (pa * 0.75 + pb * 0.25)).length())
            .max((q3 - (pa * 0.25 + pb * 0.75)).length());
        if !chord.is_finite() || out.len() + stack.len() > MAX_PIECES {
            return None;
        }
        let long = o.max_edge.is_some_and(|l| (pb - pa).length() > l);
        let split = depth < 24 && (chord > o.chord || angle_between(da, db) > o.angle_deg || long);
        if split {
            stack.push((m, b, depth + 1));
            stack.push((a, m, depth + 1));
        } else {
            out.push(b);
        }
    }
    Some(out)
}

/// The model's size and the distance below which two points are one: the
/// file's own uncertainty, at least 1e-9 and at most 1e-3 of the size.
pub(crate) fn weld_tolerance(brep: &StepBrep) -> (f64, f64) {
    let diagonal = Some(model_size(brep)).filter(|d| *d > 0.0).unwrap_or(1.0);
    let tol = brep
        .precision
        .unwrap_or(0.0)
        .max(1e-9 * diagonal)
        .min(1e-3 * diagonal);
    (diagonal, tol)
}

/// Tessellate the faces numbered `faces` of `brep` (all when empty).
pub fn tessellate(brep: &StepBrep, faces: &[usize], o: &TessOptions) -> Tessellation {
    let chosen: Vec<usize> = if faces.is_empty() {
        (0..brep.faces.len()).collect()
    } else {
        faces.to_vec()
    };
    let mut out = Tessellation {
        edge_points: vec![Vec::new(); brep.edges.len()],
        deviation: vec![0.0; brep.faces.len()],
        ..Default::default()
    };
    let tol = weld_tolerance(brep).1;
    let mut welder = Welder::new(tol);
    // 1. the vertices: the ends of the open edges, welded
    let used: Vec<bool> = {
        let mut u = vec![false; brep.edges.len()];
        for &f in &chosen {
            for &e in &brep.faces[f].edges {
                u[e] = true;
            }
        }
        u
    };
    let closed_edge = |e: usize| {
        let [p, q] = brep.edges[e].ends;
        (p - q).length() <= tol
    };
    let mut vertices = 0usize;
    let mut vertex_point = |out: &mut Tessellation, welder: &mut Welder, p: Vec3| {
        if let Some(i) = welder.find(&out.points, p) {
            return i;
        }
        out.points.push(p);
        out.vertex_of.push(Some(vertices));
        vertices += 1;
        let i = out.points.len() - 1;
        welder.add(i, p);
        i
    };
    let mut ends: Vec<[usize; 2]> = vec![[usize::MAX; 2]; brep.edges.len()];
    for e in 0..brep.edges.len() {
        if used[e] && !closed_edge(e) {
            ends[e] = brep.edges[e]
                .ends
                .map(|p| vertex_point(&mut out, &mut welder, p));
        }
    }
    // 2. every edge cut once
    let mut uncut = vec![false; brep.edges.len()];
    let mut cut = |e: usize, t0: f64, t1: f64, pieces: usize| {
        cut_curve(&brep.edges[e].curve, t0, t1, pieces, o).unwrap_or_else(|| {
            uncut[e] = true;
            vec![t0, t1]
        })
    };
    for e in 0..brep.edges.len() {
        if !used[e] {
            continue;
        }
        let c = &brep.edges[e].curve;
        let (a, b) = c.domain();
        let spans = c.knots.windows(2).filter(|w| w[1] > w[0]).count().max(1);
        if closed_edge(e) {
            // a full circle starts at its curve's origin, not at a vertex;
            // it is cut at every vertex on it, and a loop that runs it
            // starts where it enters (see `face`)
            // (the curve lies in the box of its control points)
            let near = c.points.iter().fold(None, |b: Option<(Vec3, Vec3)>, p| {
                let (l, h) = b.unwrap_or((*p, *p));
                Some((
                    Vec3::new(l.x.min(p.x), l.y.min(p.y), l.z.min(p.z)),
                    Vec3::new(h.x.max(p.x), h.y.max(p.y), h.z.max(p.z)),
                ))
            });
            let in_box = |p: Vec3| {
                near.is_none_or(|(l, h)| {
                    let out = |x: f64, a: f64, b: f64| x < a - tol || x > b + tol;
                    !(out(p.x, l.x, h.x) || out(p.y, l.y, h.y) || out(p.z, l.z, h.z))
                })
            };
            let mut on: Vec<(f64, usize)> = (0..out.points.len())
                .filter(|&i| out.vertex_of[i].is_some() && in_box(out.points[i]))
                .map(|i| (i, c.closest(out.points[i])))
                .filter(|(i, cp)| (cp.point - out.points[*i]).length() <= tol)
                .map(|(i, cp)| (cp.parameter, i))
                .collect();
            if on.is_empty() {
                on.push((a, vertex_point(&mut out, &mut welder, c.point(a))));
            }
            on.sort_by(|x, y| x.0.total_cmp(&y.0));
            on.dedup_by(|x, y| x.1 == y.1);
            let share = |x: f64| ((x / (b - a)) * spans.max(4) as f64).ceil().max(1.0) as usize;
            let mut ids = vec![on[0].1];
            for k in 0..on.len() {
                let (t0, _) = on[k];
                let (t1, v1) = if k + 1 < on.len() {
                    on[k + 1]
                } else {
                    (on[0].0 + (b - a), on[0].1)
                };
                // a piece that runs over the end of the domain: two parts
                let mut ts = Vec::new();
                if t1 <= b + 1e-12 * (b - a) {
                    ts.extend(cut(e, t0, t1.min(b), share(t1 - t0)));
                } else {
                    if b - t0 > 1e-12 * (b - a) {
                        ts.extend(cut(e, t0, b, share(b - t0)));
                    }
                    let rest = t1 - (b - a);
                    if rest - a > 1e-12 * (b - a) {
                        let second = cut(e, a, rest, share(rest - a));
                        ts.extend(second.into_iter().skip(usize::from(!ts.is_empty())));
                    }
                }
                for &t in ts.iter().take(ts.len().saturating_sub(1)).skip(1) {
                    out.points.push(c.point(t));
                    out.vertex_of.push(None);
                    ids.push(out.points.len() - 1);
                }
                ids.push(v1);
            }
            out.edge_points[e] = ids;
        } else {
            let ts = cut(e, a, b, spans);
            let mut ids = vec![ends[e][0]];
            for &t in &ts[1..ts.len() - 1] {
                out.points.push(c.point(t));
                out.vertex_of.push(None);
                ids.push(out.points.len() - 1);
            }
            ids.push(ends[e][1]);
            out.edge_points[e] = ids;
        }
    }
    // 3. every face in its parameter plane
    for &f in &chosen {
        if let Some(e) = brep.faces[f].edges.iter().find(|&&e| uncut[e]) {
            out.refused
                .push((f, format!("the curve of its edge {e} cannot be followed")));
        } else if let Err(why) = face(brep, f, o, tol, &mut out) {
            out.refused.push((f, why));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::face::{self, surface_at};
    use crate::resolution::{Preset, Resolution};
    use crate::step::read_step;
    use crate::trimmed::TrimmedFace;

    fn fixture(path: &str) -> StepBrep {
        let p = format!("{}/../../test-fixtures/{path}", env!("CARGO_MANIFEST_DIR"));
        read_step(&std::fs::read(&p).unwrap()).unwrap()
    }

    fn volume(t: &Tessellation, tris: impl Iterator<Item = usize>) -> f64 {
        tris.map(|k| {
            let [a, b, c] = t.triangles[k].map(|i| t.points[i]);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
    }

    // Keep rule (SW-18): the tessellation of every public STEP fixture is
    // closed (every triangle edge used twice), no face is refused, every
    // triangle carries a face of the file and every corner (u, v) that
    // evaluates to its point, and no triangle centre is farther from its
    // face than the chord. Breaks when a CAD edge is cut twice (once per
    // face), when a full circle starts at its curve's origin instead of its
    // vertex, when a cut line of a band gets two sets of points, or when a
    // periodic B-spline is evaluated outside its domain (the heat
    // exchanger's face 38 then folds), or when the holes of a full
    // cylinder lie a turn away from its outer loop, or when a triangle
    // of boundary points on one parameter line refuses a whole face (the heat exchanger's faces 47 and 38 cut at 10
    // degrees). No other test tessellates.
    #[test]
    fn the_fixtures_tessellate_closed_with_faces_and_parameters() {
        for (name, chord, angle) in [
            ("block-bench/elbow.step", 2e-3, 30.0),
            ("block-bench/barrel_chamber.step", 2e-3, 30.0),
            ("block-bench/split_chamber.step", 2e-3, 30.0),
            ("heat-exchanger/SHELL_TUBE_HX.step", 2e-3, 30.0),
            ("block-bench/elbow.step", 1e-4, 30.0),
            ("heat-exchanger/SHELL_TUBE_HX.step", 2e-4, 30.0),
            ("heat-exchanger/SHELL_TUBE_HX.step", 5e-4, 10.0),
        ] {
            let b = fixture(name);
            let d = model_size(&b);
            let mut o = TessOptions::coarse(d);
            o.chord = chord * d;
            o.angle_deg = angle;
            let t = tessellate(&b, &[], &o);
            assert!(t.refused.is_empty(), "{name}: refused {:?}", t.refused);
            assert!(
                t.open_edges().is_empty(),
                "{name}: {} open edges",
                t.open_edges().len()
            );
            assert_eq!(t.face_of.len(), t.triangles.len());
            assert_eq!(t.uv.len(), t.triangles.len());
            for f in 0..b.faces.len() {
                assert!(t.face_of.contains(&f), "{name}: face {f} has no triangle");
                assert!(t.deviation[f] <= o.chord * (1.0 + 1e-9), "{name}: face {f}");
            }
            let mut on_edge = vec![false; t.points.len()];
            for pts in &t.edge_points {
                for &i in pts {
                    on_edge[i] = true;
                }
            }
            for (k, tri) in t.triangles.iter().enumerate() {
                let face = &b.faces[t.face_of[k]];
                let periods = TrimmedFace::periods_of(&face.surface);
                for c in 0..3 {
                    let [u, v] = t.uv[k][c];
                    let (p, _) = surface_at(&face.surface, periods, u, v).unwrap();
                    // boundary corners lie on the edge curve, which strays
                    // from the face by the file's gaps (5.9 µm in the heat
                    // exchanger); inner corners lie on the face
                    let off = (p - t.points[tri[c]]).length();
                    let gap = if t.vertex_of[tri[c]].is_some() || on_edge[tri[c]] {
                        2e-5 * d
                    } else {
                        1e-9 * d
                    };
                    assert!(off <= gap, "{name}: triangle {k} corner {c} {off:e} off");
                }
            }
        }
    }

    // Keep rule (SW-18): triangles face out of their body, so the solids
    // of the chambers enclose a positive volume, and a coarse and a fine
    // tessellation enclose the same volume within their chords. Breaks
    // when a face with a reversed sense or a surface whose normal is
    // −S_u × S_v keeps the parameter plane's orientation. The closed test
    // above passes with inward triangles.
    #[test]
    fn triangles_face_out_and_enclose_the_volume() {
        for name in [
            "block-bench/barrel_chamber.step",
            "block-bench/split_chamber.step",
        ] {
            let b = fixture(name);
            let d = model_size(&b);
            let mut vols = Vec::new();
            for chord in [2e-3, 1e-4] {
                let mut o = TessOptions::coarse(d);
                o.chord = chord * d;
                let t = tessellate(&b, &[], &o);
                vols.push(volume(&t, 0..t.triangles.len()));
            }
            assert!(vols[0] > 0.0 && vols[1] > 0.0, "{name}: {vols:?}");
            assert!(
                (vols[0] - vols[1]).abs() <= 0.02 * vols[1],
                "{name}: {vols:?}"
            );
        }
    }

    // Keep rule (SW-18): the same file gives the same start mesh, point
    // for point and triangle for triangle, because patch maps name facets
    // by number. Breaks when the tessellator's output depends on a hash
    // map's iteration order (a random hasher seed per map).
    #[test]
    fn the_same_file_gives_the_same_start_mesh() {
        let b = fixture("heat-exchanger/SHELL_TUBE_HX.step");
        let opts = TessOptions::coarse(model_size(&b));
        let first = tessellate(&b, &[], &opts);
        for _ in 0..3 {
            let again = tessellate(&b, &[], &opts);
            assert_eq!(again.triangles, first.triangles);
            assert_eq!(again.face_of, first.face_of);
            assert!(
                again
                    .points
                    .iter()
                    .zip(&first.points)
                    .all(|(a, b)| a.x == b.x && a.y == b.y && a.z == b.z)
            );
        }
    }

    // Keep rule (SW-18): a CAD edge shared by two faces is cut once: each
    // piece of it is an edge of exactly one triangle of each face, and its
    // ends are the vertices. Breaks when a face cuts its own copy of an
    // edge; the closed test would still pass if both cuts happened to
    // coincide (a straight edge).
    #[test]
    fn every_shared_edge_is_cut_once_for_both_faces() {
        let b = fixture("heat-exchanger/SHELL_TUBE_HX.step");
        let t = tessellate(&b, &[], &TessOptions::coarse(model_size(&b)));
        let mut by_edge: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
        for (k, tri) in t.triangles.iter().enumerate() {
            for i in 0..3 {
                let (a, c) = (tri[i], tri[(i + 1) % 3]);
                by_edge
                    .entry((a.min(c), a.max(c)))
                    .or_default()
                    .push(t.face_of[k]);
            }
        }
        let mut checked = 0;
        for (e, edge) in b.edges.iter().enumerate() {
            if edge.faces.len() != 2 {
                continue;
            }
            let pts = &t.edge_points[e];
            assert!(pts.len() >= 2, "edge {e}");
            assert!(t.vertex_of[pts[0]].is_some() && t.vertex_of[pts[pts.len() - 1]].is_some());
            for w in pts.windows(2) {
                let mut faces = by_edge[&(w[0].min(w[1]), w[0].max(w[1]))].clone();
                faces.sort_unstable();
                let mut want = edge.faces.clone();
                want.sort_unstable();
                assert_eq!(faces, want, "edge {e}");
            }
            checked += 1;
        }
        assert!(checked > 100, "{checked}");
    }

    /// The seams taken out of a model: a loop that runs an edge once each
    /// way falls into two loops, or into one where the edge ends at a pole.
    /// So the same shape comes as CAD systems write it that know no seams.
    fn seamless(b: &StepBrep) -> StepBrep {
        let mut out = b.clone();
        for f in &mut out.faces {
            let (loops, seams) = face::without_seams(&f.loops);
            f.loops = loops;
            f.edges.retain(|e| !seams.contains(e));
        }
        out
    }

    fn area(t: &Tessellation) -> f64 {
        t.triangles
            .iter()
            .map(|c| {
                let [a, b, c] = c.map(|i| t.points[i]);
                0.5 * (b - a).cross(c - a).length()
            })
            .sum()
    }

    // Keep rule (FS-08, STP-05): the shapes that need every way a face is
    // laid out (test-fixtures/step-shapes) close at every preset, as
    // Open CASCADE writes them and with their seams taken out, within the
    // chord, with the volume the CAD program gives: a sphere, a torus and a
    // spindle without a border, caps up to a pole or a sharp tip, holes in
    // all of them, one hole over a pole, windows that leave no straight cut
    // along a tube, a cavity inside a solid. Breaks when a face without a
    // loop, or with one loop round it, is refused; when a loop past a pole
    // takes the wrong way round it (a sphere's complement is meshed); when
    // the size of a disc is taken for its thickness (half a million
    // triangles); when a cavity is lost or points the wrong way. The other
    // fixtures have none of these faces.
    #[test]
    fn everyday_shapes_close_with_their_volume() {
        let shapes = [
            ("sphere", 4188.790205),
            ("hemisphere", 2094.395102),
            ("cone_tip", 2094.395102),
            ("torus", 9869.604401),
            ("disc", 15707.963268),
            ("capsule", 8176.518480),
            ("box_with_bubble", 61855.339415),
            ("corner_fillet", 5657.557449),
            ("sphere_dent", 3996.880655),
            ("sphere_bore", 3636.224567),
            ("torus_holes", 9760.545627),
            ("perforated_tube", 965.037587),
            ("spindle", 2196.620998),
        ];
        let closes = |(name, exact): (&str, f64)| {
            let read = fixture(&format!("step-shapes/{name}.step"));
            let size = model_size(&read);
            for (b, how) in [(&read, "as written"), (&seamless(&read), "no seams")] {
                for preset in Preset::ALL {
                    let o = Resolution::from(preset).options(size).unwrap();
                    let t = tessellate(b, &[], &o);
                    let what = format!("{name}, {how}, {}", preset.name());
                    assert!(t.refused.is_empty(), "{what}: {:?}", t.refused);
                    assert!(t.open_edges().is_empty(), "{what}: open");
                    let worst = t.deviation.iter().copied().fold(0.0, f64::max);
                    assert!(worst <= o.chord * (1.0 + 1e-9), "{what}: {worst:e}");
                    let v = volume(&t, 0..t.triangles.len()) * 1e9;
                    let slack = area(&t) * o.chord * 1e9;
                    assert!((v - exact).abs() <= slack, "{what}: {v} mm3, not {exact}");
                    assert!(t.triangles.len() < 200_000, "{what}: {}", t.triangles.len());
                }
            }
        };
        std::thread::scope(|s| {
            for some in shapes.chunks(4) {
                s.spawn(move || some.iter().for_each(|&shape| closes(shape)));
            }
        });
    }
}
