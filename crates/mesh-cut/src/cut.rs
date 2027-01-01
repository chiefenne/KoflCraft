//! Conservative cut cells: a body is cut out of
//! any polyhedral mesh, the fluid parts of the cut cells stay ordinary
//! polyhedral cells, small ones are merged into a neighbour and the
//! body surface becomes an ordinary wall boundary.
//!
//! **Input.** The body is an implicit function φ(x) ([`ImplicitBody`]),
//! negative inside the solid, zero on its surface, positive in the fluid
//! (the surface counts as solid). For a signed distance the values are lengths, but any level
//! set works. The value is taken at the mesh nodes; where an edge runs from
//! a fluid node to a solid one, the crossing point is
//! [`ImplicitBody::edge_point`]: the zero of the linear interpolant
//! (marching-cubes style), or the root of the body's own function on the
//! edge, which puts the point on the true surface.
//!
//! **Faces.** Every face is clipped to its fluid part: the ring of its
//! nodes keeps the fluid nodes and puts the crossing point of each mixed
//! edge in between. A crossing point belongs to the edge, so the faces of
//! an edge share it, and the clipped faces of two cells match exactly. The
//! ring edge from the point where the ring leaves the fluid to the point
//! where it comes back is a *chord*: a straight piece of the cut surface
//! across the face.
//!
//! **Cells.** The chords of the faces of a cell, reversed, form closed
//! loops: the wall faces that close the fluid part of the cell. The cell
//! keeps its clipped faces plus these wall faces; as every polygon's area
//! vector is ½ Σ xᵢ × xᵢ₊₁ over its ring (the fan of the geometry module
//! gives exactly that), the area vectors of a cut cell sum to zero to
//! round-off, whatever the shape of the wall faces (closure, the
//! conservation of the discretisation). A cell whose fluid falls into
//! pieces that share no point becomes one cell per piece.
//!
//! **Wall faces.** A wall loop is one (generally non-planar) face, or, with
//! [`CutOptions::wall_point`], a fan of triangles around a point put on
//! the surface by [`ImplicitBody::project`] (in the spirit of the vertex of
//! dual contouring: the face follows a curved surface inside the cell). Each
//! wall face goes to the boundary of the body that is nearest to its
//! centre ([`ImplicitBody::patch`]).
//!
//! **Small cells.** A cut cell whose
//! volume is below [`CutOptions::min_fraction`] of its uncut cell, or that
//! has a face whose normal does not point from its centroid to the
//! neighbour's (the discretisation needs d · S > 0), is merged into the
//! neighbour with which it shares the largest face area, or the next one
//! where that union would have a face with d · S ≤ 0. A merged cell is a
//! polyhedron; the faces it shares with one neighbour are joined into one
//! face where they lie in one plane, and kept as separate faces where they
//! do not: a joined face across a bend (an
//! L-shaped group around its neighbour) is fanned about one point and moves
//! volume from one cell to the other, so two cells may share several faces
//! ([`MeshBuilder::allow_shared_pairs`]). A cell that cannot be merged at
//! all is kept and counted in the report.
//!
//! **Determinism.** The cut runs in face and cell order: the cut mesh is
//! bitwise the same for any number of threads.

use crate::builder::MeshBuilder;
use crate::geometry::{add, dot, norm, polygon_area_centroid, scale, sub};
use crate::{Geometry, Mesh};
use rayon::prelude::*;
use std::collections::HashMap;

/// A body given by an implicit function φ (negative inside, positive in
/// the fluid).
pub trait ImplicitBody: Sync {
    /// φ(x).
    fn value(&self, x: [f64; 3]) -> f64;

    /// φ at the mesh nodes. Node `i` is farther than `reach[i]` from the
    /// surface only if no mesh edge from it reaches the surface, so beyond
    /// that distance only the sign of its value matters (a body can give
    /// a narrow-band distance there). The default is [`Self::value`] at
    /// every point.
    fn values(&self, points: &[[f64; 3]], reach: &[f64]) -> Vec<f64> {
        let _ = reach;
        points.par_iter().map(|&x| self.value(x)).collect()
    }

    /// The crossing point on the edge from fluid node `a` (φ_a > 0) to
    /// solid node `b` (φ_b ≤ 0). The default is the zero of the linear
    /// interpolant.
    fn edge_point(&self, a: [f64; 3], b: [f64; 3], fa: f64, fb: f64) -> [f64; 3] {
        let t = fa / (fa - fb);
        add(a, scale(sub(b, a), t))
    }

    /// A point on the surface near `x`, for the wall point of
    /// [`CutOptions::wall_point`]; `None` keeps the wall face whole.
    fn project(&self, _x: [f64; 3]) -> Option<[f64; 3]> {
        None
    }

    /// The point a wall face is fanned around ([`CutOptions::wall_point`]):
    /// `ring` is the closed loop of the wall face (points on the surface),
    /// `centre` its centroid. The default projects the centroid onto the
    /// surface ([`Self::project`]); a body with sharp edges can put the
    /// point on the edge or corner that runs through the cell (the vertex
    /// of dual contouring, [`feature_point`]).
    fn wall_point(&self, ring: &[[f64; 3]], centre: [f64; 3]) -> Option<[f64; 3]> {
        let _ = ring;
        self.project(centre)
    }

    /// A point on the surface between the ends `p` and `q` of a chord, the
    /// straight cut across a face with unit normal `n`
    /// ([`CutOptions::face_point`]): in the plane of the face, where the
    /// surface crosses the perpendicular bisector of the chord, or where a
    /// sharp edge of the body pierces the face. `None` keeps the chord
    /// straight. The cut checks that the face stays a simple polygon inside
    /// the uncut face and drops the point otherwise.
    fn face_point(&self, p: [f64; 3], q: [f64; 3], n: [f64; 3]) -> Option<[f64; 3]> {
        let _ = (p, q, n);
        None
    }

    /// The body (index into the names of [`cut`]) whose surface is
    /// nearest to `x`.
    fn patch(&self, _x: [f64; 3]) -> usize {
        0
    }
}

/// The root of φ on the edge from `a` (φ_a > 0) to `b` (φ_b ≤ 0) by the
/// Illinois variant of regula falsi, a fixed number of steps at most, so
/// the point is the same on every machine: the point on the true surface
/// for [`ImplicitBody::edge_point`] of a body with an exact function.
pub fn edge_root<F: Fn([f64; 3]) -> f64>(
    f: F,
    a: [f64; 3],
    b: [f64; 3],
    fa: f64,
    fb: f64,
) -> [f64; 3] {
    if fb == 0.0 {
        return b;
    }
    let d = sub(b, a);
    let at = |t: f64| add(a, scale(d, t));
    let (mut t0, mut t1, mut f0, mut f1) = (0.0f64, 1.0f64, fa, fb);
    let mut side = 0i8;
    for _ in 0..80 {
        let t = (t0 * f1 - t1 * f0) / (f1 - f0);
        if !(t > t0 && t < t1) {
            break;
        }
        let ft = f(at(t));
        if ft == 0.0 {
            return at(t);
        }
        if ft > 0.0 {
            t0 = t;
            f0 = ft;
            if side == 1 {
                f1 *= 0.5;
            }
            side = 1;
        } else {
            t1 = t;
            f1 = ft;
            if side == -1 {
                f0 *= 0.5;
            }
            side = -1;
        }
        if t1 - t0 <= 1e-15 {
            break;
        }
    }
    // the end on the solid side: the surface counts as solid
    let t = (t0 * f1 - t1 * f0) / (f1 - f0);
    at(t.clamp(t0, t1))
}

/// A point on the zero level of `f` near `x` by Newton steps along the
/// gradient (central differences with step `h`); `None` if it does not
/// settle.
pub fn project_newton<F: Fn([f64; 3]) -> f64>(f: F, x: [f64; 3], h: f64) -> Option<[f64; 3]> {
    let mut p = x;
    for _ in 0..8 {
        let v = f(p);
        if v == 0.0 {
            return Some(p);
        }
        let mut g = [0.0; 3];
        for (i, gi) in g.iter_mut().enumerate() {
            let mut a = p;
            let mut b = p;
            a[i] += h;
            b[i] -= h;
            *gi = (f(a) - f(b)) / (2.0 * h);
        }
        let gg = dot(g, g);
        if gg.is_nan() || gg <= 0.0 || !gg.is_finite() {
            return None;
        }
        let step = scale(g, v / gg);
        p = sub(p, step);
        if norm(step) <= 1e-13 * (1.0 + norm(p)) {
            break;
        }
    }
    let v = f(p);
    (v.abs() <= 1e-9 * (1.0 + norm(p)) || v.abs() <= 1e-3 * h).then_some(p)
}

/// Opening angle of the surface normals at the points of a wall loop or
/// the ends of a chord above which the cut looks for a sharp edge or
/// corner (the feature test of extended marching cubes, Kobbelt et al.
/// 2001, there with cos θ < 0.9): 15°.
pub const FEATURE_COS: f64 = 0.965_925_826_289_068_3;

/// The vertex of dual contouring (Ju, Losasso, Schaefer & Warren 2002) for
/// a wall loop: the point `x` that minimises Σ (nᵢ · (x − pᵢ))² over the
/// loop points `p` with their surface normals `n`, the quadratic error
/// function (QEF), solved with the pseudo-inverse about the mass point of
/// the loop (Lindstrom 2000; Schaefer & Warren 2002, eigenvalues below
/// 1 % of the largest dropped). It lies on the sharp edge or corner where
/// the planes of the normals meet. `None` when the normals open less than
/// [`FEATURE_COS`] (a smooth piece, where the projection of the centroid is
/// better) or the point leaves the loop's ball about `centre`. The caller
/// checks that the point lies on its surface.
pub fn feature_point(p: &[[f64; 3]], n: &[[f64; 3]], centre: [f64; 3]) -> Option<[f64; 3]> {
    let k = p.len();
    if k < 2 || n.len() != k {
        return None;
    }
    let mut cmin = 1.0f64;
    for i in 0..k {
        for j in i + 1..k {
            cmin = cmin.min(dot(n[i], n[j]));
        }
    }
    if cmin.is_nan() || cmin > FEATURE_COS {
        return None;
    }
    let mut m = [0.0; 3];
    for &x in p {
        m = add(m, x);
    }
    let m = scale(m, 1.0 / k as f64);
    // AᵀA and Aᵀ(b − A m), about the mass point
    let mut ata = [[0.0f64; 3]; 3];
    let mut atb = [0.0f64; 3];
    for (x, nn) in p.iter().zip(n) {
        let r = dot(*nn, sub(*x, m));
        for a in 0..3 {
            atb[a] += nn[a] * r;
            for b in 0..3 {
                ata[a][b] += nn[a] * nn[b];
            }
        }
    }
    let (lam, vec) = sym_eigen3(ata);
    let lmax = lam.iter().fold(0.0f64, |a, &b| a.max(b));
    if lmax <= 0.0 || !lmax.is_finite() {
        return None;
    }
    let mut x = m;
    for j in 0..3 {
        if lam[j] > 1e-2 * lmax {
            let v = [vec[0][j], vec[1][j], vec[2][j]];
            x = add(x, scale(v, dot(v, atb) / lam[j]));
        }
    }
    let r = p.iter().map(|&y| norm(sub(y, centre))).fold(0.0, f64::max);
    (norm(sub(x, centre)) <= r && x.iter().all(|v| v.is_finite())).then_some(x)
}

/// Eigenvalues and eigenvectors (columns) of a symmetric 3 × 3 matrix by
/// cyclic Jacobi rotations (a fixed number of sweeps at most: the same
/// result on every machine).
pub fn sym_eigen3(a: [[f64; 3]; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut a = a;
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..32 {
        let off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        let diag = a[0][0] * a[0][0] + a[1][1] * a[1][1] + a[2][2] * a[2][2];
        if off <= 1e-30 * diag || off == 0.0 {
            break;
        }
        for (p, q) in [(0usize, 1usize), (0, 2), (1, 2)] {
            if a[p][q] == 0.0 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
            let t = if theta == 0.0 { 1.0 } else { t };
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            // A ← Jᵀ A J
            for row in &mut a {
                let (akp, akq) = (row[p], row[q]);
                row[p] = c * akp - s * akq;
                row[q] = s * akp + c * akq;
            }
            let (rp, rq) = (a[p], a[q]);
            a[p] = std::array::from_fn(|k| c * rp[k] - s * rq[k]);
            a[q] = std::array::from_fn(|k| s * rp[k] + c * rq[k]);
            for row in &mut v {
                let (vp, vq) = (row[p], row[q]);
                row[p] = c * vp - s * vq;
                row[q] = s * vp + c * vq;
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2]], v)
}

/// The face point of [`ImplicitBody::face_point`] for a body given by its
/// function `f` and its unit normal `normal` (out of the body): where two
/// sharp sides meet in the face (the normals at `p` and `q`, projected into
/// the face, open more than [`FEATURE_COS`]: the crossing of their two
/// lines, if it lies on the surface), else the root of `f` on the
/// perpendicular bisector of the chord nearest to its middle. `None` if
/// the point would be on the chord (a flat surface) or no root is found.
pub fn chord_point<F, N>(f: F, normal: N, p: [f64; 3], q: [f64; 3], n: [f64; 3]) -> Option<[f64; 3]>
where
    F: Fn([f64; 3]) -> f64,
    N: Fn([f64; 3]) -> Option<[f64; 3]>,
{
    let e = sub(q, p);
    let l = norm(e);
    if l == 0.0 || !l.is_finite() {
        return None;
    }
    let eu = scale(e, 1.0 / l);
    let d = crate::geometry::cross(n, eu);
    let dl = norm(d);
    if dl == 0.0 {
        return None;
    }
    let d = scale(d, 1.0 / dl);
    let c = scale(add(p, q), 0.5);
    let in_plane = |v: [f64; 3]| {
        let w = sub(v, scale(n, dot(v, n)));
        let wl = norm(w);
        (wl > 0.0).then(|| scale(w, 1.0 / wl))
    };
    // a sharp edge through the face: the crossing of the two lines
    if let (Some(n1), Some(n2)) = (normal(p), normal(q))
        && let (Some(a1), Some(a2)) = (in_plane(n1), in_plane(n2))
        && dot(a1, a2) < FEATURE_COS
    {
        // x = c + α eu + β d with a_i · (x − end_i) = 0
        let (m11, m12, r1) = (dot(a1, eu), dot(a1, d), dot(a1, sub(p, c)));
        let (m21, m22, r2) = (dot(a2, eu), dot(a2, d), dot(a2, sub(q, c)));
        let det = m11 * m22 - m12 * m21;
        if det.abs() > 1e-12 {
            let al = (r1 * m22 - m12 * r2) / det;
            let be = (m11 * r2 - r1 * m21) / det;
            let x = add(c, add(scale(eu, al), scale(d, be)));
            if norm(sub(x, c)) <= l && f(x).abs() <= 1e-7 * l {
                return (be.abs() > 1e-3 * l).then_some(x);
            }
        }
    }
    // the root on the bisector nearest to the middle of the chord
    let fc = f(c);
    if fc == 0.0 {
        return None;
    }
    let mut best: Option<[f64; 3]> = None;
    for s in [1.0, -1.0] {
        let end = add(c, scale(d, s * 0.5 * l));
        let fe = f(end);
        if fe.is_nan() || (fe > 0.0) == (fc > 0.0) {
            continue;
        }
        let x = if fc > 0.0 {
            edge_root(&f, c, end, fc, fe)
        } else {
            edge_root(&f, end, c, fe, fc)
        };
        if best.is_none_or(|b| norm(sub(x, c)) < norm(sub(b, c))) {
            best = Some(x);
        }
    }
    best.filter(|x| dot(sub(*x, c), d).abs() > 1e-3 * l)
}

/// Nodes closer to the surface than this fraction of their shortest edge
/// are put on it.
const SNAP: f64 = 1e-8;

/// Options of [`cut`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CutOptions {
    /// Cut cells with a smaller volume fraction (of their uncut cell) are
    /// merged into a neighbour; 0 merges only cells the discretisation
    /// cannot take.
    pub min_fraction: f64,
    /// Fan each wall face around a point on the surface (needs
    /// [`ImplicitBody::wall_point`] or [`ImplicitBody::project`]).
    pub wall_point: bool,
    /// Bend each chord of a cut face through a point on the surface
    /// ([`ImplicitBody::face_point`]): the clipped face follows a curved
    /// body or a sharp edge through the face instead of cutting straight
    /// across.
    pub face_point: bool,
}

impl Default for CutOptions {
    fn default() -> Self {
        Self {
            min_fraction: 0.2,
            wall_point: false,
            face_point: false,
        }
    }
}

/// What the cut did, for the log, the limitations and `result.json`.
#[derive(Debug, Clone, Default, PartialEq, serde::Serialize)]
pub struct CutReport {
    /// Cells of the input mesh.
    pub cells_in: usize,
    /// Cells of the cut mesh.
    pub cells_out: usize,
    /// Input cells cut by the surface (some nodes inside, some outside).
    pub cells_cut: usize,
    /// Input cells wholly inside the body, removed.
    pub cells_removed: usize,
    /// Extra cells from cut cells whose fluid falls into several pieces.
    pub cells_split: usize,
    /// Small or ill-shaped cut cells merged into a neighbour.
    pub cells_merged: usize,
    /// Small or ill-shaped cut cells that could not be merged (kept).
    pub merge_failed: usize,
    /// Smallest volume fraction (of its uncut cell) among the cut cells
    /// that were not merged.
    pub min_fraction: f64,
    /// Faces of the cut mesh where d · S ≤ 0 (the discretisation refuses
    /// them), and walls between fluid and solid behind the centre of one of
    /// their two cells; zero on a usable mesh.
    pub bad_faces: usize,
    /// Fluid volume of the cut mesh (m³).
    pub fluid_volume: f64,
    /// Wall area per body (m²), in the order of the names.
    pub wall_area: Vec<f64>,
    /// Largest |Σ S| of a cell over the largest face area of that cell.
    pub max_closure: f64,
    /// Pairs of cells that share more than one face: the faces between a
    /// merged cell and a neighbour that do not lie in one plane are kept
    /// apart (one joined face would fold).
    pub shared_pairs: usize,
    /// Input cells cut with fewer points than asked for, so that the
    /// discretisation takes their faces: the face points dropped first,
    /// then the sharp-feature wall point, then the projected one (the
    /// fallback runs where a face has d · S ≤ 0).
    pub simplified: usize,
    /// Rounds of the cut (one, plus one per fallback step).
    pub rounds: usize,
    /// Solid cells kept ([`cut_both`]), after the merge.
    pub solid_cells: usize,
    /// Small solid cells merged into a solid neighbour.
    pub solid_merged: usize,
    /// Small solid cells with no solid neighbour to merge into (kept): the
    /// body is thinner than about a cell there.
    pub solid_merge_failed: usize,
    /// Smallest volume fraction (of its uncut cell) among the cut solid
    /// cells that were not merged (1 without solid bodies).
    pub solid_min_fraction: f64,
    /// Volume of the solid cells per body (m³), in the order of the names
    /// (zero for a body cut out).
    pub solid_volume: Vec<f64>,
}

/// The mesh with the bodies cut out and their report; the cells of the cut
/// mesh know their cell in the input mesh (`parent`).
#[derive(Debug, Clone)]
pub struct CutMesh {
    /// The cut mesh: the input boundaries first, then one wall boundary per
    /// body (named by `names`, empty ones included) that is cut out; a
    /// body kept as solid cells ([`cut_both`]) has none.
    pub mesh: Mesh,
    /// The fluid cells come first, `0..n_fluid`; the solid cells of
    /// [`cut_both`] follow, in the zone named by their body.
    pub n_fluid: usize,
    /// Input cell of each cut-mesh cell (for a merged cell, the cell it
    /// was merged into).
    pub parent: Vec<u32>,
    /// The input cells whose fluid makes up each cut-mesh cell, in
    /// increasing order (one for a plain or split cell, several for a
    /// merged one).
    pub covers: Vec<Vec<u32>>,
    /// The fluid area of every input face as the cut clipped it (zero for
    /// a face inside the body): the aperture times the face area.
    pub face_fluid_area: Vec<f64>,
    /// The report.
    pub report: CutReport,
}

/// A face during the cut: its ring (outward from `a`) and its two cells
/// (`b`: neighbour cell or `!boundary`).
#[derive(Debug, Clone)]
pub(crate) struct Face {
    pub ring: Vec<u32>,
    pub a: u32,
    pub b: i64,
}

impl Face {
    pub(crate) fn boundary(&self) -> Option<usize> {
        (self.b < 0).then(|| (-self.b - 1) as usize)
    }
}

/// Cuts the bodies of `body` out of `mesh`. `names` names the body
/// boundaries; a program with periodic faces pairs them after the cut.
pub fn cut(
    mesh: &Mesh,
    body: &dyn ImplicitBody,
    names: &[String],
    opt: &CutOptions,
) -> Result<CutMesh, String> {
    cut_both(mesh, body, names, &[], opt)
}

/// [`cut`] both ways: the bodies with `solid[k]` keep
/// their inside as cells of their own zone, named by the body, after the
/// fluid cells ([`CutMesh::n_fluid`]). The solid part of every cut cell is
/// a cell too, made of the solid parts of its faces (the same crossing and
/// face points as the fluid part) and the wall faces of the fluid part
/// turned round; the wall faces between the two become interior faces (a
/// region interface), so the body has no wall boundary. Small solid
/// cells merge into solid neighbours as the fluid ones into fluid
/// neighbours; a solid cell that finds none counts in
/// [`CutReport::solid_merge_failed`] (a body thinner than about a cell).
pub fn cut_both(
    mesh: &Mesh,
    body: &dyn ImplicitBody,
    names: &[String],
    solid: &[bool],
    opt: &CutOptions,
) -> Result<CutMesh, String> {
    if !solid.is_empty() && solid.len() != names.len() {
        return Err("one solid flag per body".into());
    }
    if names.is_empty() {
        return Err("no body to cut".into());
    }
    for n in names {
        if mesh.boundary(n).is_some() {
            return Err(format!(
                "the mesh already has a boundary named `{n}`, the name of a body"
            ));
        }
    }
    let prep = Prep::new(mesh, body)?;
    // the per-cell fallback: cells next to a face the discretisation
    // refuses lose the finest point first (face points, then the
    // sharp-feature wall point, then the projected wall point)
    let first = if opt.face_point { 0 } else { 1 };
    let last = if opt.wall_point { 3 } else { 1 };
    let mut level = vec![first; mesh.n_cells];
    let points = SurfacePoints::new(mesh, body, &prep.phi, opt.face_point);
    let mut rounds = 0;
    loop {
        let mut out = cut_with(mesh, body, names, solid, opt, &prep, &level, &points)?;
        rounds += 1;
        let mut raised = false;
        if out.report.bad_faces > 0 && rounds < MAX_ROUNDS {
            let geo = Geometry::compute(&out.mesh);
            let mut bad = bad_cells(&out.mesh, &geo);
            for f in crate::quality::behind_centres(&out.mesh, &geo, &|c| c >= out.n_fluid) {
                bad[out.mesh.owner[f] as usize] = true;
                bad[out.mesh.neighbour[f] as usize] = true;
            }
            for (c, bad) in bad.into_iter().enumerate() {
                if !bad {
                    continue;
                }
                for &p in &out.covers[c] {
                    let l = &mut level[p as usize];
                    if *l < last && prep.cut[p as usize] {
                        *l += 1;
                        raised = true;
                    }
                }
            }
        }
        if !raised {
            out.report.simplified = level.iter().filter(|&&l| l > first).count();
            out.report.rounds = rounds;
            return Ok(out);
        }
    }
}

/// Rounds of the per-cell fallback of [`cut`].
const MAX_ROUNDS: usize = 8;

/// What every round of the cut shares: the uncut geometry, the node
/// values and the input cells the surface cuts.
struct Prep {
    geo0: Geometry,
    phi: Vec<f64>,
    cut: Vec<bool>,
}

impl Prep {
    fn new(mesh: &Mesh, body: &dyn ImplicitBody) -> Result<Self, String> {
        let geo0 = Geometry::compute(mesh);
        // the shortest and longest edge at every node: the snap below and
        // the reach of the node values
        let mut hmin = vec![f64::INFINITY; mesh.points.len()];
        let mut hmax = vec![0.0f64; mesh.points.len()];
        for f in 0..mesh.n_faces() {
            let nodes = mesh.face(f);
            for i in 0..nodes.len() {
                let (a, b) = (nodes[i] as usize, nodes[(i + 1) % nodes.len()] as usize);
                let l = norm(sub(mesh.points[a], mesh.points[b]));
                hmin[a] = hmin[a].min(l);
                hmin[b] = hmin[b].min(l);
                hmax[a] = hmax[a].max(l);
                hmax[b] = hmax[b].max(l);
            }
        }
        let reach: Vec<f64> = hmax
            .iter()
            .map(|&h| if h > 0.0 { 1.01 * h } else { f64::INFINITY })
            .collect();
        let phi = body.values(&mesh.points, &reach);
        if phi.len() != mesh.points.len() {
            return Err("the body gave a value count other than the node count".into());
        }
        if let Some(i) = phi.iter().position(|v| v.is_nan()) {
            return Err(format!("the body function is not a number at node {i}"));
        }
        // a node within round-off of the surface lies on it (solid, its own
        // crossing point): no crossing points a round-off away from a node
        let phi: Vec<f64> = phi
            .iter()
            .zip(&hmin)
            .map(|(&v, &h)| if v.abs() <= SNAP * h { 0.0 } else { v })
            .collect();
        let cut = (0..mesh.n_cells)
            .map(|c| {
                let (mut fl, mut so) = (false, false);
                for (f, _) in mesh.cell_face_iter(c) {
                    for &n in mesh.face(f) {
                        if phi[n as usize] > 0.0 {
                            fl = true;
                        } else {
                            so = true;
                        }
                    }
                }
                fl && so
            })
            .collect();
        Ok(Self { geo0, phi, cut })
    }
}

/// One round of [`cut`]: `level` per input cell, 0 all points, 1 no face
/// points, 2 the projected wall point only, 3 whole wall faces; a face
/// takes face points only when both its cells are at level 0. `on` are the
/// points of the surface on the edges and faces, the same in every round.
#[allow(clippy::too_many_arguments)]
fn cut_with(
    mesh: &Mesh,
    body: &dyn ImplicitBody,
    names: &[String],
    solid: &[bool],
    opt: &CutOptions,
    prep: &Prep,
    level: &[u8],
    on: &SurfacePoints,
) -> Result<CutMesh, String> {
    let geo0 = &prep.geo0;
    let phi = &prep.phi;
    let any_solid = solid.iter().any(|&s| s);
    let fluid = |n: u32| phi[n as usize] > 0.0;
    let mut points = mesh.points.clone();
    let mut crossing: HashMap<(u32, u32), u32> = HashMap::new();
    // the crossing point of edge (a fluid, b solid), shared by the faces
    let mut cross_pt = |a: u32, b: u32, points: &mut Vec<[f64; 3]>| -> u32 {
        if phi[b as usize] == 0.0 {
            return b;
        }
        *crossing.entry((a, b)).or_insert_with(|| {
            points.push(on.edge(a, b));
            (points.len() - 1) as u32
        })
    };

    // 1. clip the faces: ring outward from the owner, chords marked
    let ni = mesh.n_interior_faces();
    let nf = mesh.n_faces();
    let mut faces: Vec<Option<(Vec<u32>, Vec<bool>)>> = Vec::with_capacity(nf);
    // the solid parts of every face (cut both ways): one ring per stretch
    // of solid nodes, closed by the chord back to its start
    let mut sfaces: Vec<Vec<Vec<u32>>> = vec![Vec::new(); if any_solid { nf } else { 0 }];
    for f in 0..nf {
        let nodes = mesh.face(f);
        let nfl = nodes.iter().filter(|&&n| fluid(n)).count();
        if nfl == nodes.len() {
            faces.push(Some((nodes.to_vec(), vec![false; nodes.len()])));
            continue;
        }
        if nfl == 0 {
            if any_solid {
                sfaces[f].push(nodes.to_vec());
            }
            faces.push(None);
            continue;
        }
        let k = nodes.len();
        // (ring, the chord's end, its start): the chord of the fluid ring
        // runs start → end, the solid ring closes end → start
        let mut solid_rings: Vec<(Vec<u32>, u32, u32)> = Vec::new();
        if any_solid {
            let s0 = (0..k).find(|&i| fluid(nodes[i])).expect("a fluid node");
            let mut cur: Vec<u32> = Vec::new();
            let mut start = u32::MAX;
            for j in 0..k {
                let i = (s0 + j) % k;
                let (a, b) = (nodes[i], nodes[(i + 1) % k]);
                match (fluid(a), fluid(b)) {
                    (true, false) => {
                        start = cross_pt(a, b, &mut points);
                        cur = vec![start];
                    }
                    (false, false) => cur.push(a),
                    (false, true) => {
                        cur.push(a);
                        let end = cross_pt(b, a, &mut points);
                        cur.push(end);
                        solid_rings.push((std::mem::take(&mut cur), end, start));
                    }
                    (true, true) => {}
                }
            }
        }
        // (point, the ring edge leaving it is a chord)
        let mut ring = clip_ring(nodes, &fluid, &mut |a, b| cross_pt(a, b, &mut points));
        if ring.len() < 3 {
            if any_solid {
                for (r, _, _) in solid_rings {
                    push_ring(&mut sfaces[f], r);
                }
            }
            faces.push(None);
            continue;
        }
        // face points where both cells take them
        if opt.face_point
            && level[mesh.owner[f] as usize] == 0
            && (f >= ni || level[mesh.neighbour[f] as usize] == 0)
        {
            bend_chords(&mut ring, nodes, &mut points, on.face(f));
        }
        // the solid rings close along the same (bent) chords, backwards
        for (mut r, end, start) in solid_rings {
            if let Some(i) = ring.iter().position(|e| e.0 == start && e.1) {
                let mut mids = Vec::new();
                let mut found = false;
                for j in 1..ring.len() {
                    let p = ring[(i + j) % ring.len()].0;
                    if p == end {
                        found = true;
                        break;
                    }
                    mids.push(p);
                }
                if found {
                    r.extend(mids.into_iter().rev());
                }
            }
            push_ring(&mut sfaces[f], r);
        }
        let (r, c) = ring.into_iter().unzip();
        faces.push(Some((r, c)));
    }
    let face_fluid_area: Vec<f64> = faces
        .iter()
        .map(|f| {
            f.as_ref()
                .map_or(0.0, |(r, _)| norm(polygon_area_centroid(&points, r).0))
        })
        .collect();

    // 2. the cells: wall loops from the chords, pieces
    let mut out_faces: Vec<Face> = Vec::new();
    let mut walls: Vec<(u32, Vec<u32>)> = Vec::new(); // (new cell, loop outward)
    let mut parent: Vec<u32> = Vec::new();
    let mut cut_cell: Vec<bool> = Vec::new();
    // new cell of each (input cell, first point of a ring) is found by the
    // piece of that point
    let mut face_cell: Vec<[u32; 2]> = vec![[u32::MAX; 2]; nf];
    let mut report = CutReport {
        cells_in: mesh.n_cells,
        wall_area: vec![0.0; names.len()],
        ..Default::default()
    };
    for c in 0..mesh.n_cells {
        let mut has = false;
        let mut cut_here = false;
        let mut edges: Vec<(u32, u32)> = Vec::new();
        for (f, is_nb) in mesh.cell_face_iter(c) {
            let Some((ring, chord)) = &faces[f] else {
                cut_here = true;
                continue;
            };
            has = true;
            let k = ring.len();
            for i in 0..k {
                if chord[i] {
                    cut_here = true;
                    let (p, q) = (ring[i], ring[(i + 1) % k]);
                    // outward ring of the owner runs p → q, of the
                    // neighbour q → p; the wall runs the other way
                    edges.push(if is_nb { (p, q) } else { (q, p) });
                }
            }
        }
        if !has {
            report.cells_removed += 1;
            continue;
        }
        if cut_here {
            report.cells_cut += 1;
        }
        // pieces: union-find over the points of the rings and wall edges
        let mut uf = LocalUf::default();
        for (f, _) in mesh.cell_face_iter(c) {
            if let Some((ring, _)) = &faces[f] {
                for w in ring.windows(2) {
                    uf.union(w[0], w[1]);
                }
                uf.find(ring[0]);
            }
        }
        for &(p, q) in &edges {
            uf.union(p, q);
        }
        let mut roots: Vec<u32> = Vec::new();
        let mut piece_of = |p: u32, uf: &mut LocalUf| -> usize {
            let r = uf.find(p);
            match roots.iter().position(|&x| x == r) {
                Some(i) => i,
                None => {
                    roots.push(r);
                    roots.len() - 1
                }
            }
        };
        let base = parent.len() as u32;
        for (f, is_nb) in mesh.cell_face_iter(c) {
            if let Some((ring, _)) = &faces[f] {
                let k = piece_of(ring[0], &mut uf);
                face_cell[f][usize::from(is_nb)] = base + k as u32;
            }
        }
        let loops = chain(&edges);
        let mut loop_piece = Vec::with_capacity(loops.len());
        for l in &loops {
            loop_piece.push(piece_of(l[0], &mut uf));
        }
        let n_pieces = roots.len();
        report.cells_split += n_pieces - 1;
        for _ in 0..n_pieces {
            parent.push(c as u32);
            cut_cell.push(cut_here);
        }
        for (l, k) in loops.into_iter().zip(loop_piece) {
            if l.len() >= 3 {
                walls.push((base + k as u32, l));
            }
        }
    }
    // 2b. the solid cells (cut both ways): the pieces of the solid rings
    // and wall loops of every input cell, kept where their body is solid
    let mut s_parent: Vec<u32> = Vec::new();
    let mut s_cut: Vec<bool> = Vec::new();
    let mut s_pid: Vec<usize> = Vec::new();
    let mut s_face_cell: Vec<Vec<[u32; 2]>> = sfaces
        .iter()
        .map(|r| vec![[u32::MAX; 2]; r.len()])
        .collect();
    let mut wall_scell = vec![u32::MAX; walls.len()];
    if any_solid {
        let mut walls_of: Vec<Vec<usize>> = vec![Vec::new(); mesh.n_cells];
        for (w, (c, _)) in walls.iter().enumerate() {
            walls_of[parent[*c as usize] as usize].push(w);
        }
        #[allow(clippy::needless_range_loop)] // (several arrays share the index)
        for c in 0..mesh.n_cells {
            let mut uf = LocalUf::default();
            let mut any = false;
            for (f, _) in mesh.cell_face_iter(c) {
                for r in &sfaces[f] {
                    any = true;
                    for w in r.windows(2) {
                        uf.union(w[0], w[1]);
                    }
                    uf.find(r[0]);
                }
            }
            for &w in &walls_of[c] {
                let l = &walls[w].1;
                for i in 0..l.len() {
                    uf.union(l[i], l[(i + 1) % l.len()]);
                }
            }
            if !any && walls_of[c].is_empty() {
                continue;
            }
            // the pieces and the mean of their points (which body)
            let mut roots: Vec<u32> = Vec::new();
            let mut sums: Vec<([f64; 3], f64)> = Vec::new();
            let mut piece = |p: u32, uf: &mut LocalUf| -> usize {
                let r = uf.find(p);
                let k = match roots.iter().position(|&x| x == r) {
                    Some(i) => i,
                    None => {
                        roots.push(r);
                        sums.push(([0.0; 3], 0.0));
                        roots.len() - 1
                    }
                };
                sums[k].0 = add(sums[k].0, points[p as usize]);
                sums[k].1 += 1.0;
                k
            };
            let mut ring_piece: Vec<(usize, usize, bool, usize)> = Vec::new();
            for (f, is_nb) in mesh.cell_face_iter(c) {
                for (ri, r) in sfaces[f].iter().enumerate() {
                    let mut k = 0;
                    for &p in r {
                        k = piece(p, &mut uf);
                    }
                    ring_piece.push((f, ri, is_nb, k));
                }
            }
            let mut wall_piece = Vec::with_capacity(walls_of[c].len());
            for &w in &walls_of[c] {
                let mut k = 0;
                for &p in &walls[w].1 {
                    k = piece(p, &mut uf);
                }
                wall_piece.push((w, k));
            }
            let cell_of: Vec<u32> = sums
                .iter()
                .map(|&(x, n)| {
                    let pid = body.patch(scale(x, 1.0 / n)).min(names.len() - 1);
                    if !solid[pid] {
                        return u32::MAX;
                    }
                    s_parent.push(c as u32);
                    s_cut.push(prep.cut[c]);
                    s_pid.push(pid);
                    (s_parent.len() - 1) as u32
                })
                .collect();
            for (f, ri, is_nb, k) in ring_piece {
                s_face_cell[f][ri][usize::from(is_nb)] = cell_of[k];
            }
            for (w, k) in wall_piece {
                wall_scell[w] = cell_of[k];
            }
        }
    }
    let mut s_faces: Vec<Face> = Vec::new();
    for (f, rings) in sfaces.into_iter().enumerate() {
        for (ri, ring) in rings.into_iter().enumerate() {
            let [a, b] = s_face_cell[f][ri];
            if f < ni {
                match (a != u32::MAX, b != u32::MAX) {
                    (true, true) => s_faces.push(Face {
                        ring,
                        a,
                        b: b as i64,
                    }),
                    (false, false) => {}
                    _ => {
                        return Err(format!(
                            "the inside of a solid body touches a body that is cut out (at {:?})",
                            mesh.points[mesh.face(f)[0] as usize]
                        ));
                    }
                }
            } else if a != u32::MAX {
                let p = mesh.boundary_of(f).expect("boundary face");
                s_faces.push(Face {
                    ring,
                    a,
                    b: -(p as i64) - 1,
                });
            }
        }
    }
    for f in 0..nf {
        let Some((ring, _)) = faces[f].take() else {
            continue;
        };
        let a = face_cell[f][0];
        if f < ni {
            let b = face_cell[f][1];
            out_faces.push(Face {
                ring,
                a,
                b: b as i64,
            });
        } else {
            let p = mesh.boundary_of(f).expect("boundary face");
            out_faces.push(Face {
                ring,
                a,
                b: -(p as i64) - 1,
            });
        }
    }
    let nb0 = mesh.boundaries.len();
    for (w, (c, l)) in walls.into_iter().enumerate() {
        let (_, x) = polygon_area_centroid(&points, &l);
        let sc = wall_scell[w];
        let pc = parent[c as usize] as usize;
        let centre = if opt.wall_point && level[pc] <= 2 {
            // the fan stays inside the uncut cell: a point outside it (a
            // sharp edge that passes the cell, the projection of a bent
            // loop) falls back to the projection, then to no fan
            let ok = |m: &[f64; 3]| inside_cell(mesh, geo0, pc, *m);
            let feature = if level[pc] <= 1 {
                let ring: Vec<[f64; 3]> = l.iter().map(|&i| points[i as usize]).collect();
                body.wall_point(&ring, x).filter(ok)
            } else {
                None
            };
            feature.or_else(|| body.project(x).filter(ok))
        } else {
            None
        };
        let pid = body.patch(x).min(names.len() - 1);
        if let Some(m) = centre {
            points.push(m);
            let mi = (points.len() - 1) as u32;
            let k = l.len();
            for i in 0..k {
                out_faces.push(Face {
                    ring: vec![l[i], l[(i + 1) % k], mi],
                    a: c,
                    b: -((nb0 + pid) as i64) - 1,
                });
                if sc != u32::MAX {
                    s_faces.push(Face {
                        ring: vec![l[(i + 1) % k], l[i], mi],
                        a: sc,
                        b: -((nb0 + pid) as i64) - 1,
                    });
                }
            }
        } else {
            if sc != u32::MAX {
                s_faces.push(Face {
                    ring: reversed(&l),
                    a: sc,
                    b: -((nb0 + pid) as i64) - 1,
                });
            }
            out_faces.push(Face {
                ring: l,
                a: c,
                b: -((nb0 + pid) as i64) - 1,
            });
        }
    }
    let n_cells = parent.len();
    if n_cells == 0 {
        return Err("the bodies fill the whole mesh".into());
    }
    let mut bnames: Vec<String> = mesh.boundaries.iter().map(|b| b.name.clone()).collect();
    bnames.extend(names.iter().cloned());

    // 3. small cells: merge, again while a merged cell is ill-shaped; the
    // solid cells among themselves
    let mut counts = [0usize; 3];
    let from = Parents {
        zone: &mesh.cell_zone,
        zones: &mesh.zones,
        volume: &geo0.cell_volume,
        flat: 0.0,
    };
    let (out_faces, parent, covers, cut_cell, _) = merge_all(
        &from,
        &points,
        out_faces,
        parent,
        cut_cell,
        &bnames,
        opt.min_fraction,
        &mut counts,
    )?;
    report.cells_merged = counts[0];
    report.merge_failed = counts[1];
    report.shared_pairs = counts[2];
    let n_fluid = parent.len();
    let mut final_parent = parent;
    let mut covers = covers;
    let mut cut_all = cut_cell;
    let mut fzone: Vec<u32> = final_parent
        .iter()
        .map(|&p| mesh.cell_zone[p as usize])
        .collect();
    let mut zones = mesh.zones.clone();
    let mut fin_faces = out_faces;
    let mut skip = vec![false; bnames.len()];
    let mut solid_area = vec![0.0; names.len()];
    let mut s_body: Vec<usize> = Vec::new();
    if any_solid {
        let mut zone_of = vec![u32::MAX; names.len()];
        for (k, n) in names.iter().enumerate() {
            if solid[k] {
                if zones.contains(n) {
                    return Err(format!(
                        "the mesh already has a cell zone named `{n}`, the name of a solid body"
                    ));
                }
                zone_of[k] = zones.len() as u32;
                zones.push(n.clone());
                skip[nb0 + k] = true;
            }
        }
        let mut sc = [0usize; 3];
        let (sf, sp, scov, scut, sgid) = merge_all(
            &from,
            &points,
            s_faces,
            s_parent,
            s_cut,
            &bnames,
            opt.min_fraction,
            &mut sc,
        )?;
        report.solid_merged = sc[0];
        report.solid_merge_failed = sc[1];
        report.shared_pairs += sc[2];
        s_body = vec![0; sp.len()];
        for (old, &g) in sgid.iter().enumerate() {
            s_body[g as usize] = s_pid[old];
        }
        // the wall faces of a solid body and their solid twins become one
        // interior face
        let key = |r: &[u32]| {
            let mut v = r.to_vec();
            v.sort_unstable();
            v
        };
        // (a wall face can appear twice on the same points, in two cells of a
        // coarse polyhedral cut: the twins are paired in order)
        let mut twin: HashMap<Vec<u32>, std::collections::VecDeque<u32>> = HashMap::new();
        let mut rest = Vec::new();
        let nfl = n_fluid as u32;
        for f in sf {
            match f.boundary() {
                Some(p) if p >= nb0 && solid[p - nb0] => {
                    twin.entry(key(&f.ring)).or_default().push_back(f.a);
                }
                _ => rest.push(Face {
                    a: f.a + nfl,
                    b: if f.b >= 0 { f.b + i64::from(nfl) } else { f.b },
                    ring: f.ring,
                }),
            }
        }
        for f in &mut fin_faces {
            let Some(p) = f.boundary() else { continue };
            if p < nb0 || !solid[p - nb0] {
                continue;
            }
            let Some(c) = twin.get_mut(&key(&f.ring)).and_then(|q| q.pop_front()) else {
                return Err(format!(
                    "the cut of the solid body `{}` does not close: a wall face of the fluid \
                     without its solid twin",
                    names[p - nb0]
                ));
            };
            solid_area[p - nb0] += norm(polygon_area_centroid(&points, &f.ring).0);
            f.b = i64::from(c + nfl);
        }
        let left: usize = twin.values().map(|q| q.len()).sum();
        if left > 0 {
            return Err(format!(
                "the cut of a solid body does not close: {left} solid wall faces without a fluid twin"
            ));
        }
        fin_faces.extend(rest);
        report.solid_cells = sp.len();
        for &b in &s_body {
            fzone.push(zone_of[b]);
        }
        final_parent.extend(sp);
        covers.extend(scov);
        cut_all.extend(scut);
    }
    let nfin = final_parent.len();
    // drop unused points
    let mut used = vec![u32::MAX; points.len()];
    let mut fpoints = Vec::new();
    for f in &mut fin_faces {
        for n in &mut f.ring {
            if used[*n as usize] == u32::MAX {
                used[*n as usize] = fpoints.len() as u32;
                fpoints.push(points[*n as usize]);
            }
            *n = used[*n as usize];
        }
    }
    let declared: Vec<String> = bnames
        .iter()
        .zip(&skip)
        .filter(|(_, s)| !**s)
        .map(|(n, _)| n.clone())
        .collect();
    let out = build_named(
        &fpoints, nfin, &fin_faces, &bnames, &declared, &zones, &fzone,
    )?;
    let geo = Geometry::compute(&out);
    report.cells_out = out.n_cells;
    report.fluid_volume = geo.cell_volume[..n_fluid].iter().sum();
    report.solid_volume = vec![0.0; names.len()];
    for (c, &b) in s_body.iter().enumerate() {
        report.solid_volume[b] += geo.cell_volume[n_fluid + c];
    }
    report.bad_faces =
        bad_faces(&out, &geo) + crate::quality::behind_centres(&out, &geo, &|c| c >= n_fluid).len();
    for (k, n) in names.iter().enumerate() {
        report.wall_area[k] = match out.boundary(n) {
            Some(b) if !skip[nb0 + k] => b.range().map(|f| norm(geo.face_area[f])).sum(),
            _ => solid_area[k],
        };
    }
    let (mut minf, mut mins) = (f64::INFINITY, f64::INFINITY);
    for c in 0..nfin {
        if cut_all[c] {
            let fr = geo.cell_volume[c] / geo0.cell_volume[final_parent[c] as usize];
            if c < n_fluid {
                minf = minf.min(fr);
            } else {
                mins = mins.min(fr);
            }
        }
        let mut amax = 0.0f64;
        for (f, _) in out.cell_face_iter(c) {
            amax = amax.max(norm(geo.face_area[f]));
        }
        report.max_closure = report.max_closure.max(norm(geo.closure(&out, c)) / amax);
    }
    report.min_fraction = if minf.is_finite() { minf } else { 1.0 };
    report.solid_min_fraction = if mins.is_finite() { mins } else { 1.0 };
    Ok(CutMesh {
        mesh: out,
        n_fluid,
        parent: final_parent,
        covers,
        face_fluid_area,
        report,
    })
}

/// The cells the cells of [`merge_all`] were cut from.
pub(crate) struct Parents<'a> {
    /// Zone of each.
    pub zone: &'a [u32],
    /// Names of the zones.
    pub zones: &'a [String],
    /// Whole volume of each.
    pub volume: &'a [f64],
    /// Cells with a face to a neighbour whose normal has a smaller cosine
    /// with the line between the two centroids are joined, where that helps
    /// (0: only those the discretisation refuses).
    pub flat: f64,
}

/// The small-cell merge of one side (the fluid cells, or the solid cells
/// of [`cut_both`]) until no merged cell is ill-shaped: the faces, the
/// parents, the input cells each cell covers, the cut flags and the new
/// cell of every old one. `counts`: merged, without a neighbour to merge
/// into (as the passes leave them: one that found none may be taken in by
/// another cell later), shared pairs.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub(crate) fn merge_all(
    from: &Parents<'_>,
    points: &[[f64; 3]],
    mut faces: Vec<Face>,
    mut parent: Vec<u32>,
    mut cut_cell: Vec<bool>,
    bnames: &[String],
    min_fraction: f64,
    counts: &mut [usize; 3],
) -> Result<(Vec<Face>, Vec<u32>, Vec<Vec<u32>>, Vec<bool>, Vec<u32>), String> {
    let mut covers: Vec<Vec<u32>> = parent.iter().map(|&p| vec![p]).collect();
    let mut total: Vec<u32> = (0..parent.len() as u32).collect();
    if parent.is_empty() {
        return Ok((faces, parent, covers, cut_cell, total));
    }
    let mut min_fraction = min_fraction;
    let [merged, failed, shared] = counts;
    // the small cells that found none in the first pass, still alone
    let mut small: Vec<u32> = Vec::new();
    for pass in 0..10 {
        let (f, p, c, had_bad, gid, lone) = merge_pass(
            from,
            points,
            &faces,
            &parent,
            &cut_cell,
            bnames,
            min_fraction,
            merged,
            shared,
        )?;
        // (the ill-shaped cells come up in every pass, the small ones in
        // the first alone)
        let mut size = vec![0u32; p.len()];
        for &g in &gid {
            size[g as usize] += 1;
        }
        small = small
            .iter()
            .map(|&c| gid[c as usize])
            .filter(|&g| size[g as usize] == 1)
            .collect();
        let mut left = small.clone();
        left.extend(lone.iter().map(|l| l.0));
        left.sort_unstable();
        left.dedup();
        *failed = left.len();
        if pass == 0 {
            small = lone.iter().filter(|l| l.1).map(|l| l.0).collect();
        }
        let changed = p.len() != parent.len();
        let mut next: Vec<Vec<u32>> = vec![Vec::new(); p.len()];
        for (old, g) in gid.iter().enumerate() {
            next[*g as usize].extend_from_slice(&covers[old]);
        }
        for v in &mut next {
            v.sort_unstable();
            v.dedup();
        }
        for t in &mut total {
            *t = gid[*t as usize];
        }
        covers = next;
        faces = f;
        parent = p;
        cut_cell = c;
        // later passes merge only the cells the discretisation cannot take
        min_fraction = 0.0;
        // (after a pass over those alone that merged none, the next one
        // would do the same again)
        if !changed && (pass > 0 || !had_bad) {
            break;
        }
    }
    Ok((faces, parent, covers, cut_cell, total))
}

fn build(
    points: &[[f64; 3]],
    n_cells: usize,
    faces: &[Face],
    bnames: &[String],
    zones: &[String],
    zone: &[u32],
) -> Result<Mesh, String> {
    build_named(points, n_cells, faces, bnames, bnames, zones, zone)
}

/// [`build`] with the face of `faces` that every face of the mesh is.
pub(crate) fn build_ordered(
    from: &Parents<'_>,
    points: &[[f64; 3]],
    faces: &[Face],
    parent: &[u32],
    bnames: &[String],
) -> Result<(Mesh, Vec<u32>), String> {
    let zone: Vec<u32> = parent.iter().map(|&p| from.zone[p as usize]).collect();
    filled(
        points,
        parent.len(),
        faces,
        bnames,
        bnames,
        from.zones,
        &zone,
    )
    .finish_with_order()
}

/// [`build`] declaring only the boundaries `declared` (in that order).
fn build_named(
    points: &[[f64; 3]],
    n_cells: usize,
    faces: &[Face],
    bnames: &[String],
    declared: &[String],
    zones: &[String],
    zone: &[u32],
) -> Result<Mesh, String> {
    filled(points, n_cells, faces, bnames, declared, zones, zone).finish()
}

fn filled(
    points: &[[f64; 3]],
    n_cells: usize,
    faces: &[Face],
    bnames: &[String],
    declared: &[String],
    zones: &[String],
    zone: &[u32],
) -> MeshBuilder {
    let mut b = MeshBuilder::new(points.to_vec(), n_cells);
    b.allow_shared_pairs();
    for n in declared {
        b.declare_boundary(n);
    }
    b.set_zones(zones.to_vec(), zone.to_vec());
    for f in faces {
        match f.boundary() {
            Some(p) => b.add_boundary(&f.ring, f.a, &bnames[p]),
            None => b.add_interior(&f.ring, f.a, f.b as u32),
        }
    }
    b
}

/// Cells with a face whose normal does not point from the cell centroid
/// to the neighbour centroid (or the face centroid at a boundary).
fn bad_cells(mesh: &Mesh, geo: &Geometry) -> Vec<bool> {
    let mut bad = vec![false; mesh.n_cells];
    for f in 0..mesh.n_faces() {
        if !face_ok(mesh, geo, f) {
            bad[mesh.owner[f] as usize] = true;
            if f < mesh.n_interior_faces() {
                bad[mesh.neighbour[f] as usize] = true;
            }
        }
    }
    bad
}

fn bad_faces(mesh: &Mesh, geo: &Geometry) -> usize {
    (0..mesh.n_faces())
        .filter(|&f| !face_ok(mesh, geo, f))
        .count()
}

/// Whether the discretisation takes face `f`: d · S > 0 from the owner's
/// centroid. Two cells that share several faces are one face to it:
/// their summed area vector counts.
pub(crate) fn face_ok(mesh: &Mesh, geo: &Geometry, f: usize) -> bool {
    let p = mesh.owner[f] as usize;
    let ni = mesh.n_interior_faces();
    if f >= ni {
        return dot(
            sub(geo.face_centroid[f], geo.cell_centroid[p]),
            geo.face_area[f],
        ) > 0.0;
    }
    let same = |g: usize| mesh.owner[g] == mesh.owner[f] && mesh.neighbour[g] == mesh.neighbour[f];
    let (mut lo, mut hi) = (f, f + 1);
    while lo > 0 && same(lo - 1) {
        lo -= 1;
    }
    while hi < ni && same(hi) {
        hi += 1;
    }
    let s = geo.face_area[lo..hi]
        .iter()
        .fold([0.0; 3], |a, &x| add(a, x));
    dot(
        sub(
            geo.cell_centroid[mesh.neighbour[f] as usize],
            geo.cell_centroid[p],
        ),
        s,
    ) > 0.0
}

/// The points of the surface on the edges and the faces of the mesh, which
/// every round of the cut takes: computed once, in parallel.
struct SurfacePoints {
    /// The crossing point of every edge from a fluid to a solid node.
    edges: HashMap<(u32, u32), [f64; 3]>,
    /// The face point of every chord of a cut face, in the order of its
    /// ring ([`clip_ring`]).
    faces: HashMap<u32, Vec<Option<[f64; 3]>>>,
}

impl SurfacePoints {
    fn new(mesh: &Mesh, body: &dyn ImplicitBody, phi: &[f64], face_point: bool) -> Self {
        let fluid = |n: u32| phi[n as usize] > 0.0;
        let mut keys: Vec<(u32, u32)> = Vec::new();
        let mut cut: Vec<usize> = Vec::new();
        for f in 0..mesh.n_faces() {
            let nodes = mesh.face(f);
            let k = nodes.len();
            let mut any = false;
            for i in 0..k {
                let (a, b) = (nodes[i], nodes[(i + 1) % k]);
                if fluid(a) == fluid(b) {
                    continue;
                }
                any = true;
                let (a, b) = if fluid(a) { (a, b) } else { (b, a) };
                if phi[b as usize] != 0.0 {
                    keys.push((a, b));
                }
            }
            if any {
                cut.push(f);
            }
        }
        keys.sort_unstable();
        keys.dedup();
        let x = |i: u32| mesh.points[i as usize];
        let edges: HashMap<(u32, u32), [f64; 3]> = keys
            .par_iter()
            .map(|&(a, b)| {
                let p = body.edge_point(x(a), x(b), phi[a as usize], phi[b as usize]);
                ((a, b), p)
            })
            .collect();
        let mut out = Self {
            edges,
            faces: HashMap::new(),
        };
        if face_point {
            out.faces = cut
                .par_iter()
                .map(|&f| {
                    let nodes = mesh.face(f);
                    // the crossing points under numbers of their own
                    let np = mesh.points.len() as u32;
                    let mut own: Vec<(u32, u32)> = Vec::new();
                    let ring = clip_ring(nodes, &fluid, &mut |a, b| {
                        if phi[b as usize] == 0.0 {
                            return b;
                        }
                        let i = own.iter().position(|&e| e == (a, b)).unwrap_or_else(|| {
                            own.push((a, b));
                            own.len() - 1
                        });
                        np + i as u32
                    });
                    let at = |i: u32| {
                        if i < np {
                            x(i)
                        } else {
                            let (a, b) = own[(i - np) as usize];
                            out.edge(a, b)
                        }
                    };
                    let k = ring.len();
                    let n = unit_normal(&mesh.points, nodes).filter(|_| k >= 3);
                    let mids = (0..k)
                        .filter(|&i| ring[i].1)
                        .map(|i| {
                            n.and_then(|n| {
                                body.face_point(at(ring[i].0), at(ring[(i + 1) % k].0), n)
                            })
                        })
                        .collect();
                    (f as u32, mids)
                })
                .collect();
        }
        out
    }

    /// The crossing point of the edge from the fluid node `a` to the solid
    /// node `b`.
    fn edge(&self, a: u32, b: u32) -> [f64; 3] {
        self.edges.get(&(a, b)).copied().unwrap_or([f64::NAN; 3])
    }

    /// The face points of face `f`.
    fn face(&self, f: usize) -> &[Option<[f64; 3]>] {
        self.faces.get(&(f as u32)).map_or(&[], Vec::as_slice)
    }
}

/// The fluid part of a face: its points, each with a mark whether the edge
/// that leaves it is a chord, a straight piece of the cut surface.
/// `crossing` gives the point of an edge from a fluid to a solid node.
fn clip_ring(
    nodes: &[u32],
    fluid: &dyn Fn(u32) -> bool,
    crossing: &mut dyn FnMut(u32, u32) -> u32,
) -> Vec<(u32, bool)> {
    let k = nodes.len();
    let mut ring: Vec<(u32, bool)> = Vec::with_capacity(k + 2);
    for i in 0..k {
        let (a, b) = (nodes[i], nodes[(i + 1) % k]);
        match (fluid(a), fluid(b)) {
            (true, true) => ring.push((a, false)),
            (true, false) => {
                ring.push((a, false));
                ring.push((crossing(a, b), true));
            }
            (false, true) => ring.push((crossing(b, a), false)),
            (false, false) => {}
        }
    }
    dedupe(&mut ring);
    ring
}

/// The unit normal of the face `nodes`.
fn unit_normal(points: &[[f64; 3]], nodes: &[u32]) -> Option<[f64; 3]> {
    let (area, _) = polygon_area_centroid(points, nodes);
    let an = norm(area);
    (an > 0.0 && an.is_finite()).then(|| scale(area, 1.0 / an))
}

/// Puts a point of the surface into the chords of a clipped face ring
/// ([`CutOptions::face_point`]) where the face stays a simple polygon,
/// oriented as before, with the point inside the uncut face `nodes`; a
/// chord whose point fails that stays straight. The ring is computed once
/// per face, so both cells of the face see the same points.
fn bend_chords(
    ring: &mut Vec<(u32, bool)>,
    nodes: &[u32],
    points: &mut Vec<[f64; 3]>,
    mids: &[Option<[f64; 3]>],
) {
    let Some(n) = unit_normal(points, nodes) else {
        return;
    };
    let u = {
        let t = if n[0].abs() < 0.6 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let w = crate::geometry::cross(t, n);
        scale(w, 1.0 / norm(w))
    };
    let v = crate::geometry::cross(n, u);
    let to2 = |x: [f64; 3]| [dot(x, u), dot(x, v)];
    let poly: Vec<[f64; 2]> = nodes.iter().map(|&i| to2(points[i as usize])).collect();
    let mut i = 0;
    let mut mids = mids.iter();
    while i < ring.len() {
        if !ring[i].1 {
            i += 1;
            continue;
        }
        let Some(m) = mids.next().copied().flatten() else {
            i += 1;
            continue;
        };
        let m2 = to2(m);
        let mut cand: Vec<[f64; 2]> = ring.iter().map(|e| to2(points[e.0 as usize])).collect();
        cand.insert(i + 1, m2);
        if m.iter().all(|x| x.is_finite())
            && inside_2d(&poly, m2)
            && simple_at(&cand, i + 1)
            && area_2d(&cand) > 0.0
        {
            points.push(m);
            ring.insert(i + 1, ((points.len() - 1) as u32, true));
            i += 2;
        } else {
            i += 1;
        }
    }
}

/// Whether `x` lies inside cell `c` of the uncut mesh: behind the plane of
/// every face (exact for convex cells, the usual case of the cut cells).
fn inside_cell(mesh: &Mesh, geo: &Geometry, c: usize, x: [f64; 3]) -> bool {
    mesh.cell_face_iter(c).all(|(f, is_nb)| {
        let s = dot(sub(x, geo.face_centroid[f]), geo.face_area[f]);
        if is_nb { s >= 0.0 } else { s <= 0.0 }
    })
}

/// Twice the signed area of a 2D polygon.
fn area_2d(p: &[[f64; 2]]) -> f64 {
    let k = p.len();
    (0..k)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % k]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum()
}

/// Whether `x` lies strictly inside the polygon `p` (crossing number).
fn inside_2d(p: &[[f64; 2]], x: [f64; 2]) -> bool {
    let k = p.len();
    let mut inside = false;
    for i in 0..k {
        let (a, b) = (p[i], p[(i + 1) % k]);
        // on an edge: not strictly inside
        let cr = (b[0] - a[0]) * (x[1] - a[1]) - (b[1] - a[1]) * (x[0] - a[0]);
        let within = (x[0] - a[0]) * (x[0] - b[0]) + (x[1] - a[1]) * (x[1] - b[1]) <= 0.0;
        if cr == 0.0 && within {
            return false;
        }
        if (a[1] > x[1]) != (b[1] > x[1]) {
            let t = (x[1] - a[1]) / (b[1] - a[1]);
            if x[0] < a[0] + t * (b[0] - a[0]) {
                inside = !inside;
            }
        }
    }
    inside
}

/// Whether the two edges at vertex `j` of the polygon `p` meet no other
/// edge (touching counts as meeting).
fn simple_at(p: &[[f64; 2]], j: usize) -> bool {
    let k = p.len();
    let orient = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| {
        (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    };
    let on = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| {
        orient(a, b, c) == 0.0
            && c[0] >= a[0].min(b[0])
            && c[0] <= a[0].max(b[0])
            && c[1] >= a[1].min(b[1])
            && c[1] <= a[1].max(b[1])
    };
    let meet = |a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]| {
        let (o1, o2) = (orient(a, b, c), orient(a, b, d));
        let (o3, o4) = (orient(c, d, a), orient(c, d, b));
        ((o1 > 0.0) != (o2 > 0.0) && o1 != 0.0 && o2 != 0.0)
            && ((o3 > 0.0) != (o4 > 0.0) && o3 != 0.0 && o4 != 0.0)
            || on(a, b, c)
            || on(a, b, d)
            || on(c, d, a)
            || on(c, d, b)
    };
    let jm = (j + k - 1) % k;
    for (s0, s1) in [(jm, j), (j, (j + 1) % k)] {
        for e in 0..k {
            let e1 = (e + 1) % k;
            // adjacent edges share a vertex
            if e == s0 || e == s1 || e1 == s0 || e1 == s1 {
                continue;
            }
            if meet(p[s0], p[s1], p[e], p[e1]) {
                return false;
            }
        }
    }
    true
}

/// Removes ring entries whose point repeats the next one (zero-length ring
/// edges), keeping the chord flag of the edge that leaves the point.
fn dedupe(ring: &mut Vec<(u32, bool)>) {
    loop {
        let k = ring.len();
        if k < 2 {
            return;
        }
        let Some(i) = (0..k).find(|&i| ring[i].0 == ring[(i + 1) % k].0) else {
            return;
        };
        ring.remove(i);
    }
}

/// Adds a solid ring without repeated neighbouring points, if it still
/// has three points.
fn push_ring(to: &mut Vec<Vec<u32>>, mut r: Vec<u32>) {
    loop {
        let k = r.len();
        if k < 2 {
            break;
        }
        let Some(i) = (0..k).find(|&i| r[i] == r[(i + 1) % k]) else {
            break;
        };
        r.remove(i);
    }
    if r.len() >= 3 {
        to.push(r);
    }
}

/// Closed loops from directed edges whose points have as many edges in as
/// out; the first unused edge starts a loop, at a point with several edges
/// out the first given is taken.
fn chain(edges: &[(u32, u32)]) -> Vec<Vec<u32>> {
    let mut used = vec![false; edges.len()];
    let mut out = Vec::new();
    for s in 0..edges.len() {
        if used[s] {
            continue;
        }
        used[s] = true;
        let start = edges[s].0;
        let mut l = vec![start];
        let mut at = edges[s].1;
        while at != start {
            l.push(at);
            match (0..edges.len()).find(|&e| !used[e] && edges[e].0 == at) {
                Some(e) => {
                    used[e] = true;
                    at = edges[e].1;
                }
                None => break, // open chain: degenerate input, kept as is
            }
        }
        out.push(l);
    }
    out
}

fn reversed(r: &[u32]) -> Vec<u32> {
    let mut v = Vec::with_capacity(r.len());
    v.push(r[0]);
    v.extend(r[1..].iter().rev());
    v
}

/// Joins rings of the same orientation along their common edges into one
/// ring, `None` if what is left is not a single loop.
fn join(rings: &[Vec<u32>]) -> Option<Vec<u32>> {
    let mut edges: Vec<(u32, u32)> = Vec::new();
    for r in rings {
        let k = r.len();
        for i in 0..k {
            edges.push((r[i], r[(i + 1) % k]));
        }
    }
    let mut keep = vec![true; edges.len()];
    for i in 0..edges.len() {
        if !keep[i] {
            continue;
        }
        let (u, v) = edges[i];
        if let Some(j) = (0..edges.len()).find(|&j| keep[j] && j != i && edges[j] == (v, u)) {
            keep[i] = false;
            keep[j] = false;
        }
    }
    let rest: Vec<(u32, u32)> = edges
        .iter()
        .zip(&keep)
        .filter(|x| *x.1)
        .map(|x| *x.0)
        .collect();
    if rest.len() < 3 {
        return None;
    }
    let mut next: HashMap<u32, u32> = HashMap::new();
    for &(u, v) in &rest {
        if next.insert(u, v).is_some() {
            return None;
        }
    }
    let start = rest[0].0;
    let mut l = vec![start];
    let mut at = next[&start];
    while at != start {
        if l.len() > rest.len() {
            return None;
        }
        l.push(at);
        at = *next.get(&at)?;
    }
    (l.len() == rest.len()).then_some(l)
}

/// Faces that a merged cell shares with one neighbour are joined into one
/// face only where the join moves no volume between the two cells (the
/// pieces lie in one plane): at most this fraction of the smaller cell's
/// volume, round-off. Elsewhere they stay separate faces.
const PLANAR: f64 = 1e-9;

/// The merge prefers a neighbour whose union shares with every other cell
/// faces that join with at most this fraction of the smaller volume moved:
/// an L-shaped group around a neighbour shares two faces at an angle with
/// it, kept apart (exact volumes) one of them can be a small piece nearly
/// parallel to the line between the cell centres (cos 0.1 on the 32³ STL
/// sphere array), which costs the solver accuracy (the wall force dropped
/// from 1.004 to 0.94 of the driving force without this preference).
const FOLD: f64 = 1e-2;

/// The merge prefers unions without a face more skewed than this (the
/// solver's measure, its default `solver.skewness_limit`): a more skewed
/// face switches on the cell-quality remediation (D50) of the whole run.
const SKEWED: f64 = 0.9;

/// How the faces that the cells `un` share with each group other than those
/// in `skip` lie: 0 all in one plane (their join would move at most
/// [`FOLD`] of the smaller volume, the volume between the joined face's fan
/// about its node average and the pieces, ⅓ |Σᵢ (cᵢ − m) · Sᵢ|), 1 some at
/// a bend, 2 some that do not form one ring at all (the largest over the
/// groups).
#[allow(clippy::too_many_arguments)]
fn folds(
    points: &[[f64; 3]],
    un: &[usize],
    cell_faces: &[Vec<usize>],
    faces: &[Face],
    uf: &mut Uf,
    skip: &[usize],
    group_volume: &dyn Fn(usize) -> f64,
    un_volume: f64,
) -> u8 {
    let mut by: Vec<(usize, Vec<Vec<u32>>)> = Vec::new();
    for &m in un {
        for &fi in &cell_faces[m] {
            let f = &faces[fi];
            if f.b < 0 {
                continue;
            }
            let (o, ring) = if f.a as usize == m {
                (f.b as usize, f.ring.clone())
            } else {
                (f.a as usize, reversed(&f.ring))
            };
            let og = uf.find(o);
            if skip.contains(&og) {
                continue;
            }
            match by.iter_mut().find(|x| x.0 == og) {
                Some(x) => x.1.push(ring),
                None => by.push((og, vec![ring])),
            }
        }
    }
    by.into_iter()
        .map(|(og, r)| {
            if r.len() == 1 {
                return 0;
            }
            match join(&r) {
                None => 2,
                Some(joined) => {
                    let fr = fold_fraction(points, &r, &joined, group_volume(og).min(un_volume));
                    u8::from(fr > FOLD)
                }
            }
        })
        .max()
        .unwrap_or(0)
}

/// The faces of a union to one neighbour group: the group, its centroid,
/// the summed area vector and each piece's area vector and centroid.
type NeighbourFaces = (usize, [f64; 3], [f64; 3], Vec<([f64; 3], [f64; 3])>);

/// How well the discretisation takes a union of cells.
struct Score {
    /// The smallest cosine between the centroid distance d and the outward
    /// area vector S over its faces (from the union's centroid to the
    /// neighbour group's centroid, or to the face centroid at a boundary):
    /// positive when it takes the union.
    worst: f64,
    /// The largest skewness of its faces to the neighbour groups as the
    /// solver measures it.
    skew: f64,
    /// The smallest cosine between d and the summed area vector of its faces
    /// to one neighbour group.
    pair: f64,
}

/// The [`Score`] of the union of the cells `un`; with `stop` only of the
/// faces up to the first one with d · S ≤ 0.
#[allow(clippy::too_many_arguments)]
fn union_score(
    un: &[usize],
    cell_faces: &[Vec<usize>],
    faces: &[Face],
    face_geo: &[([f64; 3], [f64; 3])],
    geo: &Geometry,
    members: &[Vec<usize>],
    uf: &mut Uf,
    stop: bool,
) -> Score {
    let centroid = |cells: &[usize]| -> [f64; 3] {
        let mut v = 0.0;
        let mut m = [0.0; 3];
        for &c in cells {
            v += geo.cell_volume[c];
            m = add(m, scale(geo.cell_centroid[c], geo.cell_volume[c]));
        }
        scale(m, 1.0 / v)
    };
    let x = centroid(un);
    let mut worst = f64::INFINITY;
    // the faces to each neighbour group: (group, its centroid, Σ S, the
    // pieces' S and centroids)
    let mut pairs: Vec<NeighbourFaces> = Vec::new();
    for &m in un {
        for &fi in &cell_faces[m] {
            let f = &faces[fi];
            let (s0, c0) = face_geo[fi];
            let (s, other) = if f.a as usize == m {
                (s0, f.b)
            } else {
                (scale(s0, -1.0), f.a as i64)
            };
            let to = if other >= 0 {
                let o = other as usize;
                if un.contains(&o) {
                    continue;
                }
                let og = uf.find(o);
                match pairs.iter_mut().find(|p| p.0 == og) {
                    Some(p) => {
                        p.2 = add(p.2, s);
                        p.3.push((s, c0));
                        p.1
                    }
                    None => {
                        let to = centroid(&members[og]);
                        pairs.push((og, to, s, vec![(s, c0)]));
                        to
                    }
                }
            } else {
                c0
            };
            let d = sub(to, x);
            let den = norm(d) * norm(s);
            let cos = if den > 0.0 { dot(d, s) / den } else { -1.0 };
            worst = worst.min(cos);
            if stop && worst <= 0.0 {
                return Score {
                    worst,
                    skew: f64::INFINITY,
                    pair: -1.0,
                };
            }
        }
    }
    // a union whose members touch only along an edge is pinched there: the
    // edge is used twice in one direction, the cell is not a polyhedron
    let mut directed: Vec<(u32, u32)> = Vec::with_capacity(32 * un.len());
    for &m in un {
        for &fi in &cell_faces[m] {
            let f = &faces[fi];
            let other = if f.a as usize == m { f.b } else { f.a as i64 };
            if other >= 0 && un.contains(&(other as usize)) {
                continue;
            }
            let k = f.ring.len();
            for i in 0..k {
                let (p, q) = (f.ring[i], f.ring[(i + 1) % k]);
                directed.push(if f.a as usize == m { (p, q) } else { (q, p) });
            }
        }
    }
    directed.sort_unstable();
    if directed.windows(2).any(|e| e[0] == e[1]) {
        return Score {
            worst: f64::NEG_INFINITY,
            skew: f64::INFINITY,
            pair: -1.0,
        };
    }
    // the solver's skewness of the faces to each neighbour (the flow
    // crate's `face_skewness`, the faces of one pair as one face at the
    // centroid of the pieces projected onto its plane): how far the face
    // lies off the line between the two centroids, over their distance
    let mut skew = 0.0f64;
    let mut pair = 1.0f64;
    for (_, to, st, pieces) in &pairs {
        let d = sub(*to, x);
        let ds = dot(d, *st);
        pair = pair.min(ds / (norm(d) * norm(*st)).max(f64::MIN_POSITIVE));
        if ds <= 0.0 {
            continue;
        }
        let n = scale(*st, 1.0 / norm(*st));
        let (mut c, mut w) = ([0.0; 3], 0.0);
        for (sp, cp) in pieces {
            let a = dot(*sp, n).max(0.0);
            c = add(c, scale(*cp, a));
            w += a;
        }
        if w <= 0.0 {
            continue;
        }
        let r = sub(scale(c, 1.0 / w), x);
        let t = dot(r, *st) / ds;
        skew = skew.max(norm(sub(scale(d, t), r)) / norm(d));
    }
    Score { worst, skew, pair }
}

/// The volume a joined face moves between its two cells, over `volume`:
/// ⅓ |Σᵢ (cᵢ − m) · Sᵢ| over the pieces `rings`, m the node average of
/// the joined ring (its fan carries no flux of (x − m)).
fn fold_fraction(points: &[[f64; 3]], rings: &[Vec<u32>], joined: &[u32], volume: f64) -> f64 {
    let m = crate::geometry::node_average(points, joined);
    let mut dv = 0.0;
    for ring in rings {
        let (a, c) = polygon_area_centroid(points, ring);
        dv += dot(sub(c, m), a);
    }
    (dv / 3.0).abs() / volume.max(f64::MIN_POSITIVE)
}

/// Union-find over cells (the smaller root wins: deterministic).
struct Uf {
    p: Vec<usize>,
}

impl Uf {
    fn new(n: usize) -> Self {
        Self {
            p: (0..n).collect(),
        }
    }
    fn find(&mut self, mut x: usize) -> usize {
        while self.p[x] != x {
            self.p[x] = self.p[self.p[x]];
            x = self.p[x];
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) -> usize {
        let (a, b) = (self.find(a), self.find(b));
        let r = a.min(b);
        self.p[a] = r;
        self.p[b] = r;
        r
    }
}

/// Union-find over the few points of one cell.
#[derive(Default)]
struct LocalUf {
    p: HashMap<u32, u32>,
}

impl LocalUf {
    fn find(&mut self, x: u32) -> u32 {
        let mut r = x;
        loop {
            let q = *self.p.entry(r).or_insert(r);
            if q == r {
                break;
            }
            r = q;
        }
        // path compression
        let mut y = x;
        while y != r {
            let q = self.p[&y];
            self.p.insert(y, r);
            y = q;
        }
        r
    }
    fn union(&mut self, a: u32, b: u32) {
        let (a, b) = (self.find(a), self.find(b));
        if a != b {
            let (lo, hi) = (a.min(b), a.max(b));
            self.p.insert(hi, lo);
        }
    }
}

/// The analytic bodies of the tests and the benchmark: a sphere.
#[derive(Debug, Clone, Copy)]
pub struct Sphere {
    /// Centre.
    pub centre: [f64; 3],
    /// Radius.
    pub radius: f64,
    /// Put crossing points on the true surface (else linear).
    pub exact: bool,
}

impl ImplicitBody for Sphere {
    fn value(&self, x: [f64; 3]) -> f64 {
        norm(sub(x, self.centre)) - self.radius
    }
    fn edge_point(&self, a: [f64; 3], b: [f64; 3], fa: f64, fb: f64) -> [f64; 3] {
        if self.exact {
            edge_root(|x| self.value(x), a, b, fa, fb)
        } else {
            let t = fa / (fa - fb);
            add(a, scale(sub(b, a), t))
        }
    }
    fn project(&self, x: [f64; 3]) -> Option<[f64; 3]> {
        let d = sub(x, self.centre);
        let n = norm(d);
        (n > 0.0).then(|| add(self.centre, scale(d, self.radius / n)))
    }
    fn face_point(&self, p: [f64; 3], q: [f64; 3], n: [f64; 3]) -> Option<[f64; 3]> {
        let normal = |x: [f64; 3]| {
            let d = sub(x, self.centre);
            let l = norm(d);
            (l > 0.0).then(|| scale(d, 1.0 / l))
        };
        chord_point(|x| self.value(x), normal, p, q, n)
    }
}

/// The faces, parents and cut flags of the merged cells, whether the mesh
/// before the pass had ill-shaped cells, the merged cell of every cell, and
/// the merged cells that found no neighbour (`true`: too small).
type Merged = (
    Vec<Face>,
    Vec<u32>,
    Vec<bool>,
    bool,
    Vec<u32>,
    Vec<(u32, bool)>,
);

/// Joins cells that lie side by side to a face they share: where the line
/// between the centroids of two groups makes an angle with the normal of
/// their faces whose cosine is below `flat`, one of the two takes in the
/// neighbour that leaves the union with the best angles, if they are better
/// than that. Returns the number of unions.
#[allow(clippy::too_many_arguments)]
fn join_flat(
    flat: f64,
    points: &[[f64; 3]],
    m: &Mesh,
    geo: &Geometry,
    faces: &[Face],
    cell_faces: &[Vec<usize>],
    face_geo: &[([f64; 3], [f64; 3])],
    uf: &mut Uf,
    members: &mut [Vec<usize>],
) -> usize {
    let ni = m.n_interior_faces();
    // the pairs of cells, the flattest first
    let mut pairs: Vec<(f64, usize, usize)> = Vec::new();
    let mut f = 0;
    while f < ni {
        let (o, n) = (m.owner[f], m.neighbour[f]);
        let mut s = [0.0; 3];
        while f < ni && (m.owner[f], m.neighbour[f]) == (o, n) {
            s = add(s, geo.face_area[f]);
            f += 1;
        }
        let (o, n) = (o as usize, n as usize);
        let d = sub(geo.cell_centroid[n], geo.cell_centroid[o]);
        let cos = dot(d, s) / (norm(d) * norm(s)).max(f64::MIN_POSITIVE);
        if cos < flat {
            pairs.push((cos, o, n));
        }
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    let mut joined = 0;
    for (_, o, n) in pairs {
        let (a, b) = (uf.find(o), uf.find(n));
        if a == b {
            continue;
        }
        let score = |un: &[usize], members: &[Vec<usize>], uf: &mut Uf, stop: bool| {
            union_score(un, cell_faces, faces, face_geo, geo, members, uf, stop)
        };
        let now = [a, b].map(|g| score(&members[g], members, uf, false).pair);
        if now[0].min(now[1]) >= flat {
            continue;
        }
        let volume = |g: usize, members: &[Vec<usize>]| -> f64 {
            members[g].iter().map(|&c| geo.cell_volume[c]).sum()
        };
        let mut best: Option<((bool, bool), f64, [usize; 2])> = None;
        for g in [a, b] {
            let mut to: Vec<usize> = Vec::new();
            for &c in &members[g] {
                for &i in &cell_faces[c] {
                    let f = &faces[i];
                    if f.b >= 0 {
                        let h = if f.a as usize == c {
                            f.b as usize
                        } else {
                            f.a as usize
                        };
                        to.push(uf.find(h));
                    }
                }
            }
            to.sort_unstable();
            to.dedup();
            for h in to.into_iter().filter(|&h| h != g) {
                let mut un = members[g].clone();
                un.extend_from_slice(&members[h]);
                let s = score(&un, members, uf, true);
                if s.worst <= 0.0 || s.pair <= flat.min(now[0].min(now[1]) + 0.05) {
                    continue;
                }
                let gv = |x: usize| volume(x, members);
                let level = folds(
                    points,
                    &un,
                    cell_faces,
                    faces,
                    uf,
                    &[g, h],
                    &gv,
                    gv(g) + gv(h),
                );
                let rank = (level == 0, s.skew <= SKEWED);
                if best.as_ref().is_none_or(|b| (rank, s.pair) > (b.0, b.1)) {
                    best = Some((rank, s.pair, [g, h]));
                }
            }
        }
        if let Some((_, _, [g, h])) = best {
            let root = uf.union(g, h);
            let other = if root == g { h } else { g };
            let moved = std::mem::take(&mut members[other]);
            members[root].extend(moved);
            members[root].sort_unstable();
            joined += 1;
        }
    }
    joined
}

/// Where flat pairs are joined ([`Parents::flat`]) a cell that no merge puts
/// right takes in others up to this part of a background cell only: a lump
/// that goes on growing refuses more faces than it mends.
const LUMP: f64 = 3.0;

/// One pass of the small-cell merge (see the module docs).
#[allow(clippy::too_many_arguments)]
fn merge_pass(
    from: &Parents<'_>,
    points: &[[f64; 3]],
    out_faces: &[Face],
    parent: &[u32],
    cut_cell: &[bool],
    bnames: &[String],
    min_fraction: f64,
    merged: &mut usize,
    shared: &mut usize,
) -> Result<Merged, String> {
    let n_cells = parent.len();
    let zone: Vec<u32> = parent.iter().map(|&p| from.zone[p as usize]).collect();
    let tmp = build(points, n_cells, out_faces, bnames, from.zones, &zone)?;
    let geo1 = Geometry::compute(&tmp);
    let frac: Vec<f64> = (0..n_cells)
        .map(|c| geo1.cell_volume[c] / from.volume[parent[c] as usize])
        .collect();
    let bad1 = bad_cells(&tmp, &geo1);
    let mut small: Vec<usize> = (0..n_cells)
        .filter(|&c| cut_cell[c] && (frac[c] < min_fraction || bad1[c]))
        .collect();
    small.sort_by(|&x, &y| frac[x].total_cmp(&frac[y]).then(x.cmp(&y)));
    let is_small: Vec<bool> = {
        let mut v = vec![false; n_cells];
        for &c in &small {
            v[c] = true;
        }
        v
    };
    // faces of each cell in the cut mesh (index into out_faces)
    let mut cell_faces: Vec<Vec<usize>> = vec![Vec::new(); n_cells];
    for (i, f) in out_faces.iter().enumerate() {
        cell_faces[f.a as usize].push(i);
        if f.b >= 0 {
            cell_faces[f.b as usize].push(i);
        }
    }
    let face_geo: Vec<([f64; 3], [f64; 3])> = out_faces
        .par_iter()
        .map(|f| polygon_area_centroid(points, &f.ring))
        .collect();
    let face_area: Vec<f64> = face_geo.iter().map(|g| norm(g.0)).collect();
    let mut uf = Uf::new(n_cells);
    let mut members: Vec<Vec<usize>> = (0..n_cells).map(|c| vec![c]).collect();
    // cells that found no neighbour, with the size of their group
    let mut lone: Vec<(usize, usize)> = Vec::new();
    for &s in &small {
        let g = uf.find(s);
        if g != s && members[g].len() > 1 && members[g].iter().any(|&m| !is_small[m]) {
            continue; // already part of a large enough cell
        }
        // candidate groups by shared area
        let mut cand: Vec<(usize, f64)> = Vec::new();
        for &m in &members[g] {
            for &fi in &cell_faces[m] {
                let f = &out_faces[fi];
                if f.b < 0 {
                    continue;
                }
                let o = if f.a as usize == m {
                    f.b as usize
                } else {
                    f.a as usize
                };
                let og = uf.find(o);
                if og == g {
                    continue;
                }
                match cand.iter_mut().find(|x| x.0 == og) {
                    Some(x) => x.1 += face_area[fi],
                    None => cand.push((og, face_area[fi])),
                }
            }
        }
        let small_group = |h: usize| members[h].iter().all(|&m| is_small[m]);
        cand.sort_by(|x, y| {
            small_group(x.0)
                .cmp(&small_group(y.0))
                .then(y.1.total_cmp(&x.1))
                .then(x.0.cmp(&y.0))
        });
        // the first neighbour (largest shared face first) whose union with
        // the cell is valid (every face of the union with d · S > 0 from its
        // centroid), has no face more skewed than [`SKEWED`] and shares
        // only faces in one plane with every other cell; else the first
        // valid one with faces at a bend, else one with faces that do not
        // form a ring (both kept apart), each first without a skewed face;
        // if none is valid, the one whose union comes closest, faces that
        // form rings first. This keeps the groups compact
        let gv = |x: usize, members: &[Vec<usize>]| -> f64 {
            members[x].iter().map(|&m| geo1.cell_volume[m]).sum()
        };
        let mut valid: [Option<Vec<usize>>; 6] = Default::default();
        let mut fallback: [Option<(f64, Vec<usize>)>; 2] = [None, None];
        for &(h, _) in &cand {
            // (other small cells come last: with one of them instead of a
            // whole cell, the small cells along an edge of the body join
            // into one long cell)
            if valid.iter().any(Option::is_some) && small_group(h) {
                break;
            }
            let mut un: Vec<usize> = members[g].clone();
            un.extend_from_slice(&members[h]);
            let gvm = |x: usize| gv(x, &members);
            let v_un = gvm(g) + gvm(h);
            // (a faulty union of this size is not wanted, whatever its fault)
            let large = from.flat > 0.0 && v_un > LUMP * from.volume[parent[s] as usize];
            let Score {
                worst: score, skew, ..
            } = union_score(
                &un,
                &cell_faces,
                out_faces,
                &face_geo,
                &geo1,
                &members,
                &mut uf,
                large,
            );
            if score == f64::NEG_INFINITY {
                continue;
            }
            let level = folds(
                points,
                &un,
                &cell_faces,
                out_faces,
                &mut uf,
                &[g, h],
                &gvm,
                v_un,
            ) as usize;
            if score > 0.0 {
                let tier = level + if skew <= SKEWED { 0 } else { 3 };
                if valid[tier].is_none() {
                    valid[tier] = Some(vec![g, h]);
                }
                if tier == 0 {
                    break;
                }
            } else if !large {
                let fb = &mut fallback[usize::from(level == 2)];
                if fb.as_ref().is_none_or(|f| score > f.0) {
                    *fb = Some((score, vec![g, h]));
                }
            }
        }
        let [f0, f1] = fallback;
        let take = valid
            .into_iter()
            .flatten()
            .next()
            .or(f0.map(|f| f.1))
            .or(f1.map(|f| f.1));
        let mut done = false;
        if let Some(take) = take {
            let mut root = take[0];
            for &x in &take[1..] {
                root = uf.union(root, x);
            }
            for &x in &take {
                if x != root {
                    let moved = std::mem::take(&mut members[x]);
                    members[root].extend(moved);
                }
            }
            members[root].sort_unstable();
            done = true;
        }
        if done {
            *merged += 1;
        } else if from.flat <= 0.0 || bad1[s] || cand.is_empty() {
            // (else a small cell of good shape: it stays as it is rather
            // than start a faulty lump)
            lone.push((s, members[g].len()));
        }
    }

    if from.flat > 0.0 {
        *merged += join_flat(
            from.flat,
            points,
            &tmp,
            &geo1,
            out_faces,
            &cell_faces,
            &face_geo,
            &mut uf,
            &mut members,
        );
    }

    // 4. the final mesh: one cell per group, the faces between two groups
    // joined where they lie in one plane
    let mut gid = vec![u32::MAX; n_cells];
    let mut final_parent = Vec::new();
    for c in 0..n_cells {
        let g = uf.find(c);
        if gid[g] == u32::MAX {
            gid[g] = final_parent.len() as u32;
            // the parent of a group is that of its largest member
            let big = *members[g]
                .iter()
                .max_by(|&&x, &&y| {
                    geo1.cell_volume[x]
                        .total_cmp(&geo1.cell_volume[y])
                        .then(y.cmp(&x))
                })
                .expect("member");
            final_parent.push(parent[big]);
        }
        gid[c] = gid[g];
    }
    let nfin = final_parent.len();
    // (without those another cell chose later)
    let lone = lone
        .into_iter()
        .filter(|&(s, n)| members[uf.find(s)].len() == n)
        .map(|(s, _)| (gid[s], frac[s] < min_fraction))
        .collect();
    let mut volume = vec![0.0; nfin];
    for (c, &g) in gid.iter().enumerate() {
        volume[g as usize] += geo1.cell_volume[c];
    }
    let mut pair_faces: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    let mut order: Vec<(u32, u32)> = Vec::new();
    let mut fin_faces: Vec<Face> = Vec::new();
    for (i, f) in out_faces.iter().enumerate() {
        let a = gid[f.a as usize];
        if f.b < 0 {
            fin_faces.push(Face {
                ring: f.ring.clone(),
                a,
                b: f.b,
            });
            continue;
        }
        let b = gid[f.b as usize];
        if a == b {
            continue;
        }
        let key = (a.min(b), a.max(b));
        let e = pair_faces.entry(key).or_insert_with(|| {
            order.push(key);
            Vec::new()
        });
        e.push(i);
    }
    for key in order {
        let list = &pair_faces[&key];
        // rings outward from key.0
        let rings: Vec<Vec<u32>> = list
            .iter()
            .map(|&i| {
                let f = &out_faces[i];
                if gid[f.a as usize] == key.0 {
                    f.ring.clone()
                } else {
                    reversed(&f.ring)
                }
            })
            .collect();
        let joined = if rings.len() == 1 {
            Some(rings[0].clone())
        } else {
            let v = volume[key.0 as usize].min(volume[key.1 as usize]);
            join(&rings).filter(|j| fold_fraction(points, &rings, j, v) <= PLANAR)
        };
        match joined {
            Some(ring) => fin_faces.push(Face {
                ring,
                a: key.0,
                b: key.1 as i64,
            }),
            None => {
                *shared += 1;
                for ring in rings {
                    fin_faces.push(Face {
                        ring,
                        a: key.0,
                        b: key.1 as i64,
                    });
                }
            }
        }
    }
    let mut fin_cut = vec![false; nfin];
    for c in 0..n_cells {
        if cut_cell[c] {
            fin_cut[gid[c] as usize] = true;
        }
    }
    Ok((
        fin_faces,
        final_parent,
        fin_cut,
        bad1.iter().any(|&b| b),
        gid,
        lone,
    ))
}
