//! The exact CAD geometry a polyhedral wall is remeshed onto (route 2 of
//! the STEP hand-over, decided by the maintainer on 2026-12-11): the
//! trimmed STEP faces and the curves of their kept edges behind
//! [`Closest`], and the start mesh the remesher takes its connectivity
//! from (`mesh_step::tessellate`), with a patch per CAD face and the CAD
//! edges kept or relaxed by the rules of the block mesher
//! (`block::edges`, FE-14).

use std::collections::HashMap;

use mesh_core::block::ExactSurface;
use mesh_core::geometry::Vec3;
use mesh_geometry::step::StepBrep;
use mesh_geometry::step_exact::{StepExact, to_core, to_step};
use mesh_geometry::trimmed::FaceSet;
use mesh_step::cad::NurbsCurve;
use mesh_step::resolution::MAX_ANGLE_DEG;
use mesh_step::tessellate::{TessOptions, Tessellation, tessellate};

use crate::block::edges::{ClassifiedEdge, EdgeClass, cad_facts, classify};
use crate::remesh::{Closest, ClosestSet};

/// The trimmed faces of a STEP model.
pub struct ExactFaces(pub FaceSet);

impl Closest for ExactFaces {
    fn closest(&self, p: Vec3) -> Option<(Vec3, f64)> {
        self.0.closest_point(to_step(p)).map(|f| {
            let q = to_core(f.point);
            (q, (q - p).length())
        })
    }
}

/// Exact edge curves, each with the box of its control points (a NURBS
/// curve with positive weights lies in their convex hull).
pub struct ExactCurves {
    curves: Vec<(NurbsCurve, Vec3, Vec3)>,
}

impl ExactCurves {
    pub fn new(curves: Vec<NurbsCurve>) -> Self {
        let curves = curves
            .into_iter()
            .map(|c| {
                let (mut lo, mut hi) = (
                    Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
                    Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
                );
                let positive = c.weights.iter().all(|&w| w > 0.0);
                for p in &c.points {
                    let p = to_core(*p);
                    lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
                    hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
                }
                if !positive {
                    lo = Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
                    hi = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
                }
                (c, lo, hi)
            })
            .collect();
        Self { curves }
    }

    pub fn len(&self) -> usize {
        self.curves.len()
    }

    pub fn is_empty(&self) -> bool {
        self.curves.is_empty()
    }

    /// The curves within `reach` of `p`.
    pub fn at(&self, p: Vec3, reach: f64) -> Vec<usize> {
        (0..self.curves.len())
            .filter(|&i| {
                let (_, lo, hi) = &self.curves[i];
                box_distance(p, *lo, *hi) <= reach && (self.closest_on(i, p) - p).length() <= reach
            })
            .collect()
    }

    /// The closest point of curve `i`.
    pub fn closest_on(&self, i: usize, p: Vec3) -> Vec3 {
        to_core(self.curves[i].0.closest(to_step(p)).point)
    }
}

fn box_distance(p: Vec3, lo: Vec3, hi: Vec3) -> f64 {
    let d = |x: f64, a: f64, b: f64| (a - x).max(0.0).max(x - b);
    let (dx, dy, dz) = (d(p.x, lo.x, hi.x), d(p.y, lo.y, hi.y), d(p.z, lo.z, hi.z));
    (dx * dx + dy * dy + dz * dz).sqrt()
}

impl Closest for ExactCurves {
    fn closest(&self, p: Vec3) -> Option<(Vec3, f64)> {
        let mut order: Vec<(f64, usize)> = self
            .curves
            .iter()
            .enumerate()
            .map(|(i, (_, lo, hi))| (box_distance(p, *lo, *hi), i))
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut best: Option<(Vec3, f64)> = None;
        for (d, i) in order {
            if best.is_some_and(|b| d >= b.1) {
                break;
            }
            let q = to_core(self.curves[i].0.closest(to_step(p)).point);
            let dq = (q - p).length();
            if best.is_none_or(|b| dq < b.1) {
                best = Some((q, dq));
            }
        }
        best
    }
}

/// The exact faces of a model and the curves of the edges its surface
/// mesh follows.
pub struct Exact {
    pub faces: ExactFaces,
    pub curves: ExactCurves,
}

impl std::fmt::Debug for Exact {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Exact({} faces, {} curves)",
            self.faces.0.faces.len(),
            self.curves.len()
        )
    }
}

/// A wall corner is moved by at most this share of the length of its
/// edge (of the shortest edge of its triangle): the sagitta of an arc of
/// about 65 degrees. A surface mesh coarser than that against its
/// geometry keeps the corner where it is.
pub const LIFT_SHARE: f64 = 0.15;

/// What [`wall_lift`] did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LiftStats {
    /// Edge midpoints and triangle centres looked at.
    pub corners: usize,
    /// Those that move (the others lie on the geometry already).
    pub moved: usize,
    /// Edge midpoints moved onto the curve of a CAD edge.
    pub on_curves: usize,
    /// Those further from the geometry than [`LIFT_SHARE`] allows: kept.
    pub kept: usize,
    /// The largest and the mean distance of the moved corners from the
    /// geometry before the move.
    pub largest: f64,
    pub mean: f64,
}

/// The moves of the wall corners of the polyhedral cells onto the exact
/// geometry ([`WallLift`](crate::duct::WallLift)) for the surface
/// `triangles` over `points` that lie on `faces` (the triangles of ports
/// and other surfaces that are no CAD face are left out by the caller).
///
/// The centre of a triangle goes to the closest point of the faces. The
/// midpoint of an edge between two triangles on one CAD face goes to the
/// closest point of that face; of an edge whose triangles lie on
/// different faces (or that has one triangle, or three and more) to the
/// closest point of `curves`, when both its ends lie on a curve (within
/// `tol` of their distance) and the curve is no further than
/// [`LIFT_SHARE`] of its length: an edge along a kept CAD edge. Else (an
/// edge across a smooth CAD edge that the mesh does not follow) to the
/// closest point of all faces.
pub fn wall_lift(
    faces: &ExactFaces,
    curves: &ExactCurves,
    points: &[Vec3],
    triangles: &[[usize; 3]],
    tol: f64,
) -> (crate::duct::WallLift, LiftStats) {
    let mut lift = crate::duct::WallLift::default();
    let mut stats = LiftStats::default();
    let mut total = 0.0;
    let mut take = |from: Vec3, to: Vec3, length: f64, stats: &mut LiftStats| -> Option<Vec3> {
        let d = (to - from).length();
        stats.corners += 1;
        if !d.is_finite() || d <= 1e-12 * length {
            return None;
        }
        if d > LIFT_SHARE * length {
            stats.kept += 1;
            return None;
        }
        stats.moved += 1;
        stats.largest = stats.largest.max(d);
        total += d;
        Some(to - from)
    };
    // the CAD face of every triangle, and the triangles at every edge
    let mut face_of: Vec<Option<usize>> = Vec::with_capacity(triangles.len());
    let mut at_edge: HashMap<[usize; 2], Vec<usize>> = HashMap::new();
    for (i, t) in triangles.iter().enumerate() {
        let [a, b, c] = t.map(|v| points[v]);
        let centre = (a + b + c) / 3.0;
        let shortest = (b - a).length().min((c - b).length()).min((a - c).length());
        let found = faces.0.closest_with_face(to_step(centre));
        face_of.push(found.map(|f| f.1));
        if let Some((f, _)) = found
            && let Some(d) = take(centre, to_core(f.point), shortest, &mut stats)
        {
            let mut key = *t;
            key.sort_unstable();
            lift.faces.insert(key, d);
        }
        for k in 0..3 {
            let (u, v) = (t[k], t[(k + 1) % 3]);
            at_edge.entry([u.min(v), u.max(v)]).or_default().push(i);
        }
    }
    // the distance of every vertex of such an edge from the curves
    let mut from_curve: HashMap<usize, f64> = HashMap::new();
    let mut edges: Vec<([usize; 2], Vec<usize>)> = at_edge.into_iter().collect();
    edges.sort_unstable();
    for (edge, around) in edges {
        let (a, b) = (points[edge[0]], points[edge[1]]);
        let (mid, length) = ((a + b) * 0.5, (b - a).length());
        let one_face = match around[..] {
            [i, j] => face_of[i].filter(|f| face_of[j] == Some(*f)),
            _ => None,
        };
        let target = if let Some(f) = one_face {
            faces
                .0
                .closest_on(f, to_step(mid))
                .map(|f| (to_core(f.point), false))
        } else {
            let mut on = |v: usize| {
                *from_curve
                    .entry(v)
                    .or_insert_with(|| curves.closest(points[v]).map_or(f64::INFINITY, |(_, d)| d))
                    <= tol * length
            };
            let along = (on(edge[0]) && on(edge[1]))
                .then(|| curves.closest(mid))
                .flatten()
                .filter(|&(_, d)| d <= LIFT_SHARE * length)
                .map(|(q, _)| (q, true));
            along.or_else(|| {
                faces
                    .0
                    .closest_point(to_step(mid))
                    .map(|f| (to_core(f.point), false))
            })
        };
        if let Some((to, curve)) = target
            && let Some(d) = take(mid, to, length, &mut stats)
        {
            stats.on_curves += usize::from(curve);
            lift.edges.insert(edge, d);
        }
    }
    if stats.moved > 0 {
        stats.mean = total / stats.moved as f64;
    }
    (lift, stats)
}

/// The walls of a CAD model of which some openings moved in along the flow
/// (the slabs of [`crate::duct::opening_slab`]): the exact faces of the
/// walls and the triangles of the moved openings, which lie inside the
/// model on no face of it.
pub struct MovedOpenings {
    /// The exact faces without those of the moved openings.
    pub walls: ExactFaces,
    /// The moved openings.
    pub openings: ClosestSet,
    /// The exact curves without the old rims of the moved openings.
    pub curves: ExactCurves,
    /// The new rims, as chords of the wall.
    pub rims: ClosestSet,
}

/// The exact faces and curves along which the points of an opening's slab
/// move, by patch id.
pub struct Rails {
    /// The exact faces of every patch.
    pub faces: std::collections::HashMap<usize, ExactFaces>,
    /// The curves the wall follows, without the rims of the openings.
    pub curves: ExactCurves,
    /// A point this close to a curve lies on it.
    pub tol: f64,
}

/// Most alternating projections onto the faces and the curve of a point.
const SETTLE_ROUNDS: usize = 40;

impl Rails {
    /// `p` moved onto the exact faces of every patch of `on`, and onto the
    /// curve the point lay on at `from`, before it moved: a point on a CAD
    /// edge stays on it. The second value says whether it did lie on one.
    pub fn settle(&self, from: Vec3, p: Vec3, on: &[usize]) -> (Vec3, bool) {
        let curves = self.curves.at(from, self.tol);
        let mut q = p;
        for _ in 0..SETTLE_ROUNDS {
            let before = q;
            for &c in &curves {
                q = self.curves.closest_on(c, q);
            }
            for set in on.iter().filter_map(|k| self.faces.get(k)) {
                q = set.closest(q).map_or(q, |(x, _)| x);
            }
            if (q - before).length() <= 0.01 * self.tol {
                break;
            }
        }
        (q, !curves.is_empty())
    }
}

/// The closest point on a surface of [`MovedOpenings`].
pub struct MovedSurface<'a>(pub &'a MovedOpenings);

/// The closest point on a line of [`MovedOpenings`].
pub struct MovedLines<'a>(pub &'a MovedOpenings);

type Found = Option<(Vec3, f64)>;

fn nearer(a: Found, b: Found) -> Found {
    match (a, b) {
        (Some(x), Some(y)) => Some(if y.1 < x.1 { y } else { x }),
        (a, b) => a.or(b),
    }
}

impl Closest for MovedSurface<'_> {
    fn closest(&self, p: Vec3) -> Found {
        nearer(self.0.walls.closest(p), self.0.openings.closest(p))
    }
}

impl Closest for MovedLines<'_> {
    fn closest(&self, p: Vec3) -> Found {
        // a new rim lies on the wall, not on the chord between two of its
        // points: else no split of a facet beside it brings it to the wall
        let rim = self.0.rims.closest(p).map(|(q, d)| {
            self.0
                .walls
                .closest(q)
                .map_or((q, d), |(w, _)| (w, (w - p).length()))
        });
        nearer(self.0.curves.closest(p), rim)
    }
}

/// A STEP model ready for the wall remesh: the start mesh, its patches,
/// the feature lines and the exact geometry.
pub struct StepWall {
    /// The start mesh (a coarse tessellation): only its connectivity and
    /// curvature are used.
    pub vertices: Vec<Vec3>,
    pub triangles: Vec<[usize; 3]>,
    /// The CAD face of every start triangle.
    pub face_of: Vec<usize>,
    /// The patch (group) of every start triangle.
    pub group: Vec<usize>,
    /// Start-mesh edges along kept CAD edges and along edges between
    /// patches: the feature lines of the remesh.
    pub features: Vec<(usize, usize)>,
    /// Start-mesh edges along relaxed sharp CAD edges (see
    /// [`ExactSource::relaxed`]).
    pub relaxed: Vec<(usize, usize)>,
    /// Every CAD edge between two chosen faces with its class and reason.
    pub edges: Vec<ClassifiedEdge>,
    /// The CAD edges the wall follows: kept ones and patch borders.
    pub followed: Vec<usize>,
    pub faces: ExactFaces,
    /// The curves of the relaxed sharp CAD edges.
    pub relaxed_curves: ExactCurves,
    pub curves: ExactCurves,
    pub tessellation: Tessellation,
}

/// The edges of a triangle mesh that run along `curves`: both ends on a
/// curve (within `tol`) and the middle within a tenth of the edge's length
/// (a chord of a curved edge, not a chord across a face between two
/// points of one curve). Matched in space, so the mesh may be any remesh
/// of the start mesh (caps meshed in their plane, shells imprinted).
pub fn edges_along(
    curves: &ExactCurves,
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    tol: f64,
) -> Vec<(usize, usize)> {
    if curves.curves.is_empty() {
        return Vec::new();
    }
    let on: Vec<bool> = vertices
        .iter()
        .map(|&p| curves.closest(p).is_some_and(|(_, d)| d <= tol))
        .collect();
    let mut out: Vec<(usize, usize)> = triangles
        .iter()
        .flat_map(|t| (0..3).map(move |i| (t[i].min(t[(i + 1) % 3]), t[i].max(t[(i + 1) % 3]))))
        .filter(|&(a, b)| a != b && on[a] && on[b])
        .filter(|&(a, b)| {
            let (p, q) = (vertices[a], vertices[b]);
            let mid = (p + q) * 0.5;
            curves
                .closest(mid)
                .is_some_and(|(_, d)| d <= tol.max(0.1 * (q - p).length()))
        })
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// Prepare the faces `faces` of `brep` (all when empty) for the remesh:
/// tessellate them with `tess`, put CAD face `f` into patch `patch(f)`,
/// and keep or relax every CAD edge by the block mesher's rules for cells
/// of `cell`, the engineer's `keep` and `relax` lists first. Refused when
/// a face cannot be trimmed or tessellated, or the start mesh is open.
pub fn step_wall(
    brep: &StepBrep,
    faces: &[usize],
    tess: &TessOptions,
    cell: f64,
    patch: &dyn Fn(usize) -> usize,
    keep: &[usize],
    relax: &[usize],
) -> Result<StepWall, String> {
    prepare(brep, faces, tess, cell, patch, keep, relax, false)
}

/// [`step_wall`] for the joined bodies of an assembly
/// (`mesh_step::assembly`): all faces of `brep`, where three or more may
/// meet at an edge. Such an edge is always followed, and so is every
/// sharp edge, also of a face narrower than a cell; an edge with one face
/// only (a body that is not closed) is refused. The remesh of the result
/// needs [`crate::remesh::RemeshOptions::complex`].
pub fn step_complex(
    brep: &StepBrep,
    tess: &TessOptions,
    cell: f64,
    patch: &dyn Fn(usize) -> usize,
    keep: &[usize],
    relax: &[usize],
) -> Result<StepWall, String> {
    prepare(brep, &[], tess, cell, patch, keep, relax, true)
}

/// [`step_complex`] for the faces `faces` only (all when empty): the
/// faces round the bodies and spaces that are meshed, where others of the
/// assembly are left out. Every edge of them must still have two of them.
pub fn step_complex_of(
    brep: &StepBrep,
    faces: &[usize],
    tess: &TessOptions,
    cell: f64,
    patch: &dyn Fn(usize) -> usize,
) -> Result<StepWall, String> {
    prepare(brep, faces, tess, cell, patch, &[], &[], true)
}

#[allow(clippy::too_many_arguments)]
fn prepare(
    brep: &StepBrep,
    faces: &[usize],
    tess: &TessOptions,
    cell: f64,
    patch: &dyn Fn(usize) -> usize,
    keep: &[usize],
    relax: &[usize],
    complex: bool,
) -> Result<StepWall, String> {
    let chosen: Vec<usize> = if faces.is_empty() {
        (0..brep.faces.len()).collect()
    } else {
        faces.to_vec()
    };
    let set = FaceSet::new(brep, &chosen);
    if let Some((f, why)) = set.warnings.first() {
        return Err(format!("face {f} cannot be trimmed: {why}"));
    }
    // The remesher takes its curvature sizes from the start mesh and leaves
    // out every edge bent more than its feature angle (30 degrees), so the
    // start mesh turns at most half of that between neighbours: a coarser
    // turn reads a curved face as flat and sizes it far too coarse.
    let tess = TessOptions {
        angle_deg: tess.angle_deg.min(MAX_ANGLE_DEG),
        ..*tess
    };
    let t = tessellate(brep, &chosen, &tess);
    if let Some((f, why)) = t.refused.first() {
        return Err(format!(
            "face {f} cannot be tessellated in its parameter plane: {why} (left for the topology-first method)"
        ));
    }
    let mut uses: HashMap<(usize, usize), usize> = HashMap::default();
    for t in &t.triangles {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let open = uses
        .values()
        .filter(|&&n| if complex { n < 2 } else { n != 2 })
        .count();
    if open > 0 {
        return Err(format!(
            "the start mesh of the faces is open at {open} edges (a face of the solid is missing, or two faces do not share their edge)"
        ));
    }
    // keep or relax: the block mesher's rules (FE-14), one cell size
    let exact = StepExact::new(FaceSet::new(brep, &chosen));
    let cad = exact.edges();
    let sharp = crate::block::edges::sharp_ids(&cad);
    let facts = cad_facts(&cad, &exact.chains(&sharp));
    let mid = cad.first().map_or(Vec3::ZERO, |e| e.mid);
    // The bodies of an assembly are thin by nature (tube walls, plates):
    // a sharp edge of a face narrower than a cell is kept all the same,
    // or the rim of a plate would be cut to a wedge. The engineer's
    // `relax` list still wins.
    let forced: Vec<usize> = if complex {
        keep.iter()
            .copied()
            .chain(sharp.iter().copied().filter(|e| !relax.contains(e)))
            .collect()
    } else {
        keep.to_vec()
    };
    let classified = classify(&facts, &[(mid, cell)], &forced, relax);
    let mut followed: Vec<usize> = classified
        .iter()
        .filter(|e| e.class == EdgeClass::Keep)
        .map(|e| e.id)
        .collect();
    // of the faces that are meshed: a face that is left out (between a
    // part and what is added to it) makes no line of its edges
    let mut meshed = vec![false; brep.faces.len()];
    for &f in &chosen {
        if let Some(m) = meshed.get_mut(f) {
            *m = true;
        }
    }
    for (e, edge) in brep.edges.iter().enumerate() {
        let groups: Vec<usize> = (edge.faces.iter())
            .filter(|&&f| meshed.get(f).copied().unwrap_or(false))
            .map(|&f| patch(f))
            .collect();
        if (groups.windows(2).any(|w| w[0] != w[1]) || (complex && groups.len() > 2))
            && !followed.contains(&e)
        {
            followed.push(e);
        }
    }
    followed.sort_unstable();
    let mut features = Vec::new();
    for &e in &followed {
        for w in t.edge_points[e].windows(2) {
            if w[0] != w[1] {
                features.push((w[0], w[1]));
            }
        }
    }
    let relaxed: Vec<(usize, usize)> = classified
        .iter()
        .filter(|e| {
            e.class == EdgeClass::Relax && sharp.contains(&e.id) && !followed.contains(&e.id)
        })
        .filter_map(|e| t.edge_points.get(e.id))
        .flat_map(|pts| {
            pts.windows(2)
                .filter(|w| w[0] != w[1])
                .map(|w| (w[0], w[1]))
        })
        .collect();
    let relaxed_ids: Vec<usize> = classified
        .iter()
        .filter(|e| {
            e.class == EdgeClass::Relax && sharp.contains(&e.id) && !followed.contains(&e.id)
        })
        .map(|e| e.id)
        .collect();
    let relaxed_curves = ExactCurves::new(
        relaxed_ids
            .iter()
            .map(|&e| brep.edges[e].curve.clone())
            .collect(),
    );
    let curves = ExactCurves::new(
        followed
            .iter()
            .map(|&e| brep.edges[e].curve.clone())
            .collect(),
    );
    Ok(StepWall {
        vertices: t.points.iter().map(|&p| to_core(p)).collect(),
        triangles: t.triangles.clone(),
        face_of: t.face_of.clone(),
        group: t.face_of.iter().map(|&f| patch(f)).collect(),
        features,
        relaxed,
        edges: classified,
        followed,
        faces: ExactFaces(set),
        relaxed_curves,
        curves,
        tessellation: t,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::remesh::{ExactSource, RemeshOptions, remesh_exact, remesh_features};
    use mesh_geometry::step::read_step;

    fn fixture(path: &str) -> StepBrep {
        let p = format!("{}/../../test-fixtures/{path}", env!("CARGO_MANIFEST_DIR"));
        read_step(&std::fs::read(&p).unwrap()).unwrap()
    }

    /// The largest distance from the exact faces of the wall's vertices and
    /// of 7 points in each facet.
    fn exact_deviation(faces: &ExactFaces, v: &[Vec3], t: &[[usize; 3]]) -> (f64, f64) {
        let on = v
            .iter()
            .map(|&p| faces.closest(p).map_or(f64::INFINITY, |x| x.1))
            .fold(0.0, f64::max);
        let inside = t
            .iter()
            .flat_map(|tri| crate::remesh::samples(tri.map(|i| v[i])))
            .map(|p| faces.closest(p).map_or(f64::INFINITY, |x| x.1))
            .fold(0.0, f64::max);
        (on, inside)
    }

    // Keep rule (SW-18): remeshed onto the exact faces, every wall vertex
    // lies on a CAD face (to rounding), every facet within the chord
    // tolerance of the faces, and the vertices of the kept CAD edges on
    // their curves; remeshed onto the start mesh's triangles instead, the
    // vertices lie off the CAD faces by the start mesh's chord, which is
    // far more. Breaks when the remesher projects onto the start triangles
    // (the `exact` source dropped) or measures its deviation against them.
    #[test]
    fn a_wall_remeshed_on_exact_faces_lies_on_them() {
        for (name, tol) in [
            ("block-bench/barrel_chamber.step", 2e-4),
            ("block-bench/elbow.step", 1e-4),
        ] {
            let b = fixture(name);
            let d = {
                let pts: Vec<Vec3> = b.edges.iter().flat_map(|e| e.ends).map(to_core).collect();
                let lo = pts.iter().fold(pts[0], |a, p| {
                    Vec3::new(a.x.min(p.x), a.y.min(p.y), a.z.min(p.z))
                });
                let hi = pts.iter().fold(pts[0], |a, p| {
                    Vec3::new(a.x.max(p.x), a.y.max(p.y), a.z.max(p.z))
                });
                (hi - lo).length()
            };
            // a coarse start mesh: 1/100 of the size off the faces
            let start = TessOptions {
                chord: 1e-2 * d,
                angle_deg: 30.0,
                max_edge: Some(0.2 * d),
            };
            let cell = 0.03 * d;
            let wall = step_wall(&b, &[], &start, cell, &|_| 0, &[], &[]).unwrap();
            let opts = RemeshOptions {
                tolerance: tol * d,
                min_size: 0.2 * cell,
                max_size: cell,
                ..Default::default()
            };
            let keep = vec![false; wall.triangles.len()];
            let src = ExactSource {
                surface: &wall.faces,
                lines: &wall.curves,
                relaxed: &wall.relaxed,
                stretch: None,
                tolerance: None,
            };
            let r = remesh_exact(
                &wall.vertices,
                &wall.triangles,
                &keep,
                &wall.group,
                opts,
                None,
                &[],
                Some(&wall.features),
                &[],
                Some(src),
            )
            .unwrap();
            let (on, inside) = exact_deviation(&wall.faces, &r.vertices, &r.triangles);
            assert!(on <= 1e-9 * d, "{name}: vertices {on:e} off the faces");
            assert!(
                inside <= opts.tolerance * 1.01,
                "{name}: facets {inside:e} off, tolerance {:e}",
                opts.tolerance
            );
            assert!(r.stats.max_deviation <= opts.tolerance * 1.01);
            // vertices of the kept edges lie on their curves
            if !wall.curves.is_empty() {
                let on_lines = r
                    .vertices
                    .iter()
                    .filter(|&&p| wall.curves.closest(p).is_some_and(|x| x.1 < 1e-3 * cell))
                    .map(|&p| wall.curves.closest(p).map_or(0.0, |x| x.1))
                    .fold(0.0, f64::max);
                assert!(
                    on_lines <= 1e-9 * d,
                    "{name}: line vertices {on_lines:e} off"
                );
            }
            // the same remesh on the start triangles stays off the faces
            let tri = remesh_features(
                &wall.vertices,
                &wall.triangles,
                &keep,
                &wall.group,
                opts,
                None,
                &[],
                Some(&wall.features),
                &[],
            )
            .unwrap();
            let (on_tri, _) = exact_deviation(&wall.faces, &tri.vertices, &tri.triangles);
            assert!(
                on_tri > 100.0 * on.max(1e-12 * d),
                "{name}: {on_tri:e} vs {on:e}"
            );
        }
    }

    // Keep rule (SW-18): the barrel chamber's sharp CAD edges are kept
    // (followed) and its open start mesh is refused with the count of
    // open edges. Breaks when the keep/relax rules are not applied to the
    // CAD edges (nothing followed) or an open start mesh is remeshed.
    #[test]
    fn sharp_cad_edges_are_followed_and_open_models_refused() {
        let b = fixture("block-bench/barrel_chamber.step");
        let wall = step_wall(&b, &[], &TessOptions::coarse(0.3), 0.01, &|_| 0, &[], &[]).unwrap();
        assert_eq!(wall.followed.len(), 12, "{:?}", wall.followed);
        assert!(!wall.features.is_empty());
        let err = step_wall(
            &b,
            &[0, 1, 2],
            &TessOptions::coarse(0.3),
            0.01,
            &|_| 0,
            &[],
            &[],
        )
        .err()
        .unwrap();
        assert!(err.contains("open"), "{err}");
        // a patch per face follows every edge
        let all = step_wall(&b, &[], &TessOptions::coarse(0.3), 0.01, &|f| f, &[], &[]).unwrap();
        assert_eq!(
            all.followed.len(),
            b.edges.iter().filter(|e| e.faces.len() == 2).count()
        );
    }
}
