//! Openings extruded along the field lines of a harmonic potential
//! (`opening_layers` in the partition): the cells next to an inlet or an
//! outlet are layers of the opening's own size, stacked along the flow, in
//! place of core cells cut by the opening plane.
//!
//! For each opening k the potential φ_k is 0 on k, 1 on every other opening
//! and has no flux through walls and symmetry planes (linear finite
//! elements on a tet scaffold of the full domain, [`crate::fields`]). Its
//! level sets meet every wall at a right angle, and its field lines run
//! along the walls (Ni, Garland & Hart 2004; the streamwise coordinate of
//! potential flow). The slab of k is the part with φ_k below the level c_k
//! at which the mean field-line distance from the opening is the slab
//! thickness d_k (the layer count times the layer height).
//!
//! The pattern is the one of the yielding walls ([`super::yield_layers`]):
//! 1. [`shorten`] moves every STL vertex in a band behind the opening along
//!    its field line, from φ to c + φ (B - c) / B (B: the band's level), so
//!    the opening lands on the level set c and the band is compressed; wall
//!    and symmetry vertices are projected back onto their own patches, so
//!    the shortened domain is the STL cut at c.
//! 2. The duct is built on the shortened domain with the moved opening as a
//!    curved patch without layers: the wall layers slide on it.
//! 3. [`extrude`] fills the slab: each boundary face on the cut is traced
//!    back along the field lines through the layer levels down to the
//!    opening, the end points projected onto the STL. Under core faces these
//!    are the opening's own layers; under the wall layer columns they are
//!    blocks of (wall layer × opening layer) cells, conforming on all sides.
//!    With `one_cell` the faces of one cell on the cut stand under one
//!    column: each polyhedron continues as a stack of polygon prisms, the
//!    way the wall layers stand on the dual cells of their wall vertices.
//!
//! The domain of a CAD file has exact faces behind the STL ([`Rails`]):
//! every moved point on a wall ends on them, and one on a CAD edge on that
//! edge's curve. A band that crosses a CAD edge would drag it along, so
//! such a slab does not fit.

use super::*;
use crate::delaunay::HashMap;
use crate::exact_source::Rails;
use crate::fields::{self, Fem, Role, TetMesh, tet_gradients};
use crate::remesh::ClosestSet;
use crate::sizing::surface::Primitive;
use mesh_core::geometry::PatchId;
use mesh_geometry::SurfaceTriangle;
use std::collections::HashSet;

/// Width of the band behind the cut that moves with it, in slab
/// thicknesses (the band is compressed to (RAMP) / (RAMP + 1)).
pub const RAMP: f64 = 2.0;

/// Share of the potential difference left at which a stalled field line
/// counts as arrived (see [`FieldScaffold::trace`]).
const STALL_SHARE: f64 = 0.1;
/// A field line crawls when this many steps on end each go less than
/// [`CRAWL`] of the step asked for: just before the opening, where a step
/// past it is halved over and over and the wall holds the point back. Such a
/// line counts as stalled. Some went on for a hundred thousand steps, or slid
/// along the opening into the line beside them.
const CRAWL_STEPS: usize = 20;
/// See [`CRAWL_STEPS`].
const CRAWL: f64 = 0.05;

/// Largest part of its way that a vertex on a CAD edge may be pulled back by
/// that edge; more, and the edge runs across the flow.
const EDGE_PULL: f64 = 0.3;

/// Run `f` for every number below `count` on all cores, in order.
fn on_threads<T: Send>(count: usize, f: &(dyn Fn(usize) -> T + Sync)) -> Vec<T> {
    let threads = std::thread::available_parallelism()
        .map_or(1, |n| n.get())
        .clamp(1, 64);
    if threads == 1 || count < 2 * threads {
        return (0..count).map(f).collect();
    }
    // every thread takes each n-th one: the costly ones lie close together
    let mut parts: Vec<std::vec::IntoIter<T>> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|k| scope.spawn(move || (k..count).step_by(threads).map(f).collect::<Vec<T>>()))
            .collect();
        handles
            .into_iter()
            .map(|h| match h.join() {
                Ok(part) => part.into_iter(),
                Err(panic) => std::panic::resume_unwind(panic),
            })
            .collect()
    });
    (0..count)
        .filter_map(|i| parts[i % threads].next())
        .collect()
}

/// A tet scaffold of the full domain with a bin locator.
pub struct FieldScaffold {
    mesh: TetMesh,
    fem: Fem,
    origin: Vec3,
    cell: f64,
    dims: [usize; 3],
    bins: Vec<Vec<usize>>,
}

/// The potential of one opening.
#[derive(Clone)]
pub struct OpeningPotential {
    /// The opening's patch id (without the [`SLIP`] mark).
    pub patch: usize,
    phi: Vec<f64>,
    /// Volume-weighted mean of the tet gradients at each node.
    grad: Vec<Vec3>,
    /// Mean edge length of the scaffold's boundary faces on the opening.
    pub edge: f64,
    /// Scaffold boundary vertices on the opening, their areas (thirds of
    /// the face areas) and the other patches they lie on (the walls at the
    /// opening's rim): the seeds of the level choice.
    seeds: Vec<(Vec3, f64, Vec<usize>)>,
    pub converged: bool,
}

/// The level of an opening's slab.
#[derive(Clone, Copy, Debug)]
pub struct SlabLevel {
    /// The potential of the cut.
    pub cut: f64,
    /// The potential up to which the band behind the cut moves.
    pub band: f64,
    /// Smallest, area-weighted mean and largest field-line distance from
    /// the opening to the cut.
    pub thickness: [f64; 3],
}

impl SlabLevel {
    /// Largest over smallest slab thickness.
    pub fn ratio(&self) -> f64 {
        self.thickness[2] / self.thickness[0]
    }
}

/// One opening's slab: its potential, its level and its layer heights
/// (the first at the opening).
#[derive(Clone)]
pub struct Slab {
    pub potential: OpeningPotential,
    pub level: SlabLevel,
    pub steps: Vec<f64>,
}

/// What [`extrude`] made for one opening.
#[derive(Clone, Copy, Debug, Default)]
pub struct SlabStats {
    pub patch: usize,
    pub cells: usize,
    /// Faces on the cut that were extruded.
    pub faces: usize,
    /// Columns they stand under: one per face, or one per cell on the cut
    /// with `one_cell`.
    pub columns: usize,
    /// Cuts of a column in halves, because one of its cells or the cell it
    /// stands on failed the solver rules.
    pub split: usize,
    /// Smallest and largest traced slab thickness at the cut's nodes.
    pub thickness: [f64; 2],
}

fn bounds(points: &[Vec3]) -> (Vec3, Vec3) {
    let mut lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = lo * -1.0;
    for p in points {
        lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    (lo, hi)
}

impl FieldScaffold {
    /// The scaffold's points, tetrahedra and boundary faces with their
    /// patch ids (with or without the [`SLIP`] mark).
    pub fn new(
        points: Vec<Vec3>,
        tets: Vec<[usize; 4]>,
        boundary: &[([usize; 3], usize)],
    ) -> Result<Self, String> {
        // roles are set per opening; the tag is kept in a side table
        let mesh = TetMesh {
            points,
            tets,
            faces: boundary.iter().map(|&(f, _)| (f, Role::Wall)).collect(),
        };
        let fem = Fem::new(&mesh)?;
        let (lo, hi) = bounds(&mesh.points);
        let extent = hi - lo;
        // about two tetrahedra per bin
        let per = (mesh.tets.len().max(1) as f64 / 2.0).cbrt().max(1.0);
        let cell = (extent.max_abs_component() / per)
            .max(fem.h)
            .max(f64::MIN_POSITIVE);
        let dims = [extent.x, extent.y, extent.z].map(|e| ((e / cell).ceil() as usize).max(1));
        let index =
            |v: f64, o: f64, d: usize| (((v - o) / cell).floor().max(0.0) as usize).min(d - 1);
        let mut bins = vec![Vec::new(); dims[0] * dims[1] * dims[2]];
        for (t, tet) in mesh.tets.iter().enumerate() {
            let (a, b) = bounds(&tet.map(|v| mesh.points[v]));
            for i in index(a.x, lo.x, dims[0])..=index(b.x, lo.x, dims[0]) {
                for j in index(a.y, lo.y, dims[1])..=index(b.y, lo.y, dims[1]) {
                    for k in index(a.z, lo.z, dims[2])..=index(b.z, lo.z, dims[2]) {
                        bins[(i * dims[1] + j) * dims[2] + k].push(t);
                    }
                }
            }
        }
        Ok(Self {
            mesh,
            fem,
            origin: lo,
            cell,
            dims,
            bins,
        })
    }

    /// Mean edge length of the scaffold.
    pub fn h(&self) -> f64 {
        self.fem.h
    }

    /// The tetrahedron holding `x` and its barycentric coordinates; a
    /// point just outside the scaffold (on the STL, which the remeshed
    /// wall follows to the build tolerance) takes the nearest tetrahedron
    /// of its bin and the bins around, with the coordinates clamped.
    fn locate(&self, x: Vec3) -> Option<(usize, [f64; 4])> {
        self.locate_raw(x).map(|(t, b, _)| (t, b))
    }

    /// Whether `x` lies in the scaffold.
    fn inside(&self, x: Vec3) -> bool {
        self.locate_raw(x)
            .is_some_and(|(_, _, worst)| worst >= -1e-9)
    }

    /// [`FieldScaffold::locate`] with the least barycentric coordinate
    /// before clamping.
    fn locate_raw(&self, x: Vec3) -> Option<(usize, [f64; 4], f64)> {
        let rel = (x - self.origin) / self.cell;
        let raw = [rel.x, rel.y, rel.z];
        let mut idx = [0i64; 3];
        for a in 0..3 {
            idx[a] = (raw[a].floor() as i64).clamp(-1, self.dims[a] as i64);
        }
        let mut best: Option<(usize, [f64; 4], f64)> = None;
        let consider = |t: usize, best: &mut Option<(usize, [f64; 4], f64)>| {
            let ps = self.mesh.tets[t].map(|v| self.mesh.points[v]);
            let Some((g, _)) = tet_gradients(ps) else {
                return;
            };
            let mut b = [0.0; 4];
            for a in 1..4 {
                b[a] = g[a].dot(x - ps[0]);
            }
            b[0] = 1.0 - b[1] - b[2] - b[3];
            let worst = b.iter().copied().fold(f64::INFINITY, f64::min);
            if best.as_ref().is_none_or(|q| worst > q.2) {
                *best = Some((t, b, worst));
            }
        };
        let bin = |i: i64, j: i64, k: i64| -> Option<&Vec<usize>> {
            let ok = |v: i64, d: usize| v >= 0 && (v as usize) < d;
            (ok(i, self.dims[0]) && ok(j, self.dims[1]) && ok(k, self.dims[2])).then(|| {
                &self.bins[(i as usize * self.dims[1] + j as usize) * self.dims[2] + k as usize]
            })
        };
        if let Some(list) = bin(idx[0], idx[1], idx[2]) {
            for &t in list {
                consider(t, &mut best);
            }
        }
        if best.as_ref().is_none_or(|q| q.2 < -1e-9) {
            for di in -1..=1 {
                for dj in -1..=1 {
                    for dk in -1..=1 {
                        if let Some(list) = bin(idx[0] + di, idx[1] + dj, idx[2] + dk) {
                            for &t in list {
                                consider(t, &mut best);
                            }
                        }
                    }
                }
            }
        }
        let (t, mut b, worst) = best?;
        if worst < -0.5 {
            return None;
        }
        if worst < 0.0 {
            for v in &mut b {
                *v = v.max(0.0);
            }
            let s: f64 = b.iter().sum();
            for v in &mut b {
                *v /= s;
            }
        }
        Some((t, b, worst))
    }

    /// The potential of opening `patch`: 0 on its boundary faces, 1 on the
    /// faces of `others`, no flux elsewhere. `tags` is the patch id of each
    /// boundary face (as given to [`FieldScaffold::new`]).
    pub fn potential(
        &self,
        tags: &[usize],
        patch: usize,
        others: &[usize],
    ) -> Result<OpeningPotential, String> {
        let mut mesh = self.mesh.clone();
        let mut seeds = HashMap::<usize, f64>::default();
        let mut tags_at = HashMap::<usize, Vec<usize>>::default();
        for ((f, _), &tag) in mesh.faces.iter().zip(tags) {
            let id = patch_index(tag);
            if id != patch {
                for &v in f {
                    let list = tags_at.entry(v).or_default();
                    if !list.contains(&id) {
                        list.push(id);
                    }
                }
            }
        }
        let (mut edge_sum, mut edges) = (0.0, 0usize);
        for ((f, role), &tag) in mesh.faces.iter_mut().zip(tags) {
            let id = patch_index(tag);
            *role = if id == patch {
                let p = f.map(|v| self.mesh.points[v]);
                let area = (p[1] - p[0]).cross(p[2] - p[0]).length() / 2.0;
                for &v in f.iter() {
                    *seeds.entry(v).or_default() += area / 3.0;
                }
                for i in 0..3 {
                    edge_sum += (p[(i + 1) % 3] - p[i]).length();
                    edges += 1;
                }
                Role::Inlet
            } else if others.contains(&id) {
                Role::Outlet
            } else {
                Role::Wall
            };
        }
        if edges == 0 {
            return Err(format!("opening {patch} has no face on the field scaffold"));
        }
        let (phi, stats) = fields::potential(&mesh, &self.fem)?;
        let tet_grad = self.fem.gradient(&mesh, &phi);
        let mut grad = vec![Vec3::ZERO; mesh.points.len()];
        let mut weight = vec![0.0; mesh.points.len()];
        for (k, tet) in mesh.tets.iter().enumerate() {
            for &v in tet {
                grad[v] = grad[v] + tet_grad[k] * self.fem.volume[k];
                weight[v] += self.fem.volume[k];
            }
        }
        for (g, w) in grad.iter_mut().zip(&weight) {
            if *w > 0.0 {
                *g = *g / *w;
            }
        }
        let mut seeds: Vec<(Vec3, f64, Vec<usize>)> = seeds
            .into_iter()
            .map(|(v, a)| {
                let on = tags_at.get(&v).cloned().unwrap_or_default();
                (self.mesh.points[v], a, on)
            })
            .collect();
        seeds.sort_by(|a, b| {
            (a.0.x, a.0.y, a.0.z)
                .partial_cmp(&(b.0.x, b.0.y, b.0.z))
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        Ok(OpeningPotential {
            patch,
            phi,
            grad,
            edge: edge_sum / edges as f64,
            seeds,
            converged: stats.converged,
        })
    }

    /// The potential and its (interpolated vertex) gradient at `x`.
    fn sample(&self, pot: &OpeningPotential, x: Vec3) -> Option<(f64, Vec3)> {
        let (t, b) = self.locate(x)?;
        let tet = self.mesh.tets[t];
        let mut phi = 0.0;
        let mut g = Vec3::ZERO;
        for a in 0..4 {
            phi += b[a] * pot.phi[tet[a]];
            g = g + pot.grad[tet[a]] * b[a];
        }
        Some((phi, g))
    }

    /// The potential at `x`.
    pub fn value(&self, pot: &OpeningPotential, x: Vec3) -> Option<f64> {
        self.sample(pot, x).map(|s| s.0)
    }

    /// Follow the field line from `start` (up the potential when `up`,
    /// else down) until the potential reaches `target`, or the arc length
    /// `max_length` when given. `project` keeps each point on its walls.
    /// Returns the polyline and the potential at each of its points.
    #[allow(clippy::too_many_arguments)]
    fn trace(
        &self,
        pot: &OpeningPotential,
        start: Vec3,
        target: f64,
        up: bool,
        max_length: Option<f64>,
        step: f64,
        project: &dyn Fn(Vec3) -> Vec3,
    ) -> Result<(Vec<Vec3>, Vec<f64>), String> {
        let sign = if up { 1.0 } else { -1.0 };
        let lost = || {
            format!(
                "a field line of an opening's potential left the domain (from ({:.4}, {:.4}, {:.4}))",
                start.x, start.y, start.z
            )
        };
        let direction = |x: Vec3| -> Option<Vec3> {
            let (_, g) = self.sample(pot, x)?;
            let len = g.length();
            (len > 0.0 && len.is_finite()).then(|| g * (sign / len))
        };
        let (phi0, _) = self.sample(pot, start).ok_or_else(lost)?;
        let mut line = vec![start];
        let mut values = vec![phi0];
        let reached = |phi: f64| if up { phi >= target } else { phi <= target };
        if reached(phi0) {
            return Ok((line, values));
        }
        let mut length = 0.0;
        let mut crawled = 0;
        let limit = 200_000;
        for _ in 0..limit {
            let x = *line.last().unwrap_or(&start);
            let before = values[values.len() - 1];
            // a step that does not move along the potential (at a corner of
            // the domain, where the projections pull it back) is halved
            let mut h = step;
            let mut found = None;
            for _ in 0..8 {
                let u1 = direction(x).ok_or_else(lost)?;
                let mid = project(x + u1 * (0.5 * h));
                let u2 = direction(mid).unwrap_or(u1);
                let next = project(x + u2 * h);
                // past the boundary (at the opening): a shorter step
                let Some((phi, _)) = self.sample(pot, next) else {
                    h *= 0.5;
                    continue;
                };
                if (phi - before) * sign > 0.0 {
                    found = Some((next, phi));
                    break;
                }
                h *= 0.5;
            }
            let Some((next, phi)) = found else {
                // stalled within the last tenth of the way: the caller
                // projects the end onto the target patch
                if ((before - target) / (phi0 - target)).abs() < STALL_SHARE {
                    return Ok((line, values));
                }
                return Err(format!(
                    "a field line of an opening's potential stalls at ({:.4}, {:.4}, {:.4}): potential {before:.3e}, target {target:.3e}, after {} steps",
                    x.x,
                    x.y,
                    x.z,
                    line.len()
                ));
            };
            length += (next - x).length();
            if reached(phi) {
                let t = ((target - before) / (phi - before)).clamp(0.0, 1.0);
                line.push(project(x + (next - x) * t));
                values.push(target);
                return Ok((line, values));
            }
            line.push(next);
            values.push(phi);
            if (next - x).length() < CRAWL * step {
                crawled += 1;
            } else {
                crawled = 0;
            }
            if crawled >= CRAWL_STEPS && ((phi - target) / (phi0 - target)).abs() < STALL_SHARE {
                return Ok((line, values));
            }
            if max_length.is_some_and(|m| length >= m) {
                return Ok((line, values));
            }
        }
        Err(lost())
    }

    /// The level of a slab of mean thickness `d` for an opening: the
    /// potential at which the area-weighted mean field-line distance from
    /// the opening's scaffold vertices is `d`, and the band's level at
    /// (1 + [`RAMP`]) d. The seeds on the opening's rim stay on the walls
    /// they lie on.
    pub fn level(
        &self,
        pot: &OpeningPotential,
        d: f64,
        projector: &PatchProjector,
    ) -> Result<SlabLevel, String> {
        if !(d.is_finite() && d > 0.0) {
            return Err("the slab thickness must be positive".into());
        }
        let reach = (1.0 + RAMP) * d * 1.3;
        let step = 0.2 * self.h().min(d);
        let traced = on_threads(pot.seeds.len(), &|i| -> Result<_, String> {
            let (x, w, on) = &pot.seeds[i];
            let (x, w) = (*x, *w);
            // a seed on the opening's rim stays on the walls it lies on
            let project = |y: Vec3| projector.project(projector.inside(self, y), on);
            let (line, values) =
                self.trace(pot, project(x), 0.98, true, Some(reach), step, &project)?;
            let mut s = vec![0.0];
            for p in line.windows(2) {
                s.push(s[s.len() - 1] + (p[1] - p[0]).length());
            }
            Ok((values, s, w))
        });
        let lines = traced.into_iter().collect::<Result<Vec<_>, String>>()?;
        // the distance at potential c along one line (None beyond its end)
        let at = |values: &[f64], s: &[f64], c: f64| -> Option<f64> {
            if c <= values[0] {
                return Some(0.0);
            }
            for i in 1..values.len() {
                if values[i] >= c {
                    let t = (c - values[i - 1]) / (values[i] - values[i - 1]);
                    return Some(s[i - 1] + (s[i] - s[i - 1]) * t);
                }
            }
            None
        };
        let top = lines
            .iter()
            .map(|(v, _, _)| v[v.len() - 1])
            .fold(f64::INFINITY, f64::min);
        let mean = |c: f64| -> Option<f64> {
            let (mut sum, mut weight) = (0.0, 0.0);
            for (v, s, w) in &lines {
                sum += at(v, s, c)? * w;
                weight += w;
            }
            Some(sum / weight)
        };
        let solve = |want: f64| -> Option<f64> {
            if mean(top)? < want {
                return None;
            }
            let (mut lo, mut hi) = (0.0, top);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if mean(mid)? < want {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            Some(0.5 * (lo + hi))
        };
        let no_room = || {
            format!(
                "the opening slab ({d:.4} thick, a band of {:.4} behind it) does not fit in front of opening {}",
                RAMP * d,
                pot.patch
            )
        };
        let cut = solve(d).ok_or_else(no_room)?;
        let band = solve((1.0 + RAMP) * d).ok_or_else(no_room)?;
        let mut thickness = [f64::INFINITY, d, 0.0];
        for (v, s, _) in &lines {
            let t = at(v, s, cut).ok_or_else(no_room)?;
            thickness[0] = thickness[0].min(t);
            thickness[2] = thickness[2].max(t);
        }
        Ok(SlabLevel {
            cut,
            band,
            thickness,
        })
    }
}

/// Closest points on the STL facets of each patch id (without the
/// [`SLIP`] mark).
pub struct PatchProjector {
    sets: HashMap<usize, ClosestSet>,
    /// The exact faces behind the facets, of a CAD file.
    rails: Option<Rails>,
    /// Alternating projections that move a point no more than this are done.
    still: f64,
}

/// [`PatchProjector::still`] as a part of the surface's size: a hundredth of
/// what the single precision of an STL holds.
const STILL: f64 = 1e-9;

impl PatchProjector {
    pub fn new(surface: &ClosedSurface, patches: &[usize]) -> Self {
        let mut items = HashMap::<usize, Vec<Primitive>>::default();
        for (f, &p) in surface.facets().iter().zip(patches) {
            let t = f.triangle.vertices.map(|v| surface.vertices()[v]);
            items
                .entry(patch_index(p))
                .or_default()
                .push(Primitive::Triangle(t));
        }
        Self {
            sets: items
                .into_iter()
                .map(|(k, v)| (k, ClosestSet::new(v)))
                .collect(),
            rails: None,
            still: 0.0,
        }
    }

    /// The same projector for a surface whose facets stand for exact faces.
    /// Their numbers have no single precision to hide in, so projections
    /// that hardly move a point any more are done.
    pub fn on_rails(self, rails: Rails, size: f64) -> Self {
        Self {
            rails: Some(rails),
            still: STILL * size,
            ..self
        }
    }

    /// `y`, where a point at `from` moved to, on the exact faces of the
    /// patches `on` and the CAD edge it lay on (`true`: it did); `y` itself
    /// without exact faces.
    fn settle(&self, from: Vec3, y: Vec3, on: &[usize]) -> (Vec3, bool) {
        match &self.rails {
            Some(r) if !on.is_empty() => r.settle(from, y, on),
            _ => (y, false),
        }
    }

    /// The patches (other than `skip`) closer to `x` than `reach`, with
    /// the distance and the unit direction from the patch to `x`.
    fn near(&self, x: Vec3, skip: &[usize], reach: f64) -> Vec<Offset> {
        let mut out: Vec<Offset> = self
            .sets
            .iter()
            .filter(|(p, _)| !skip.contains(p))
            .filter_map(|(&p, set)| {
                let (q, d) = set.closest(x)?;
                let side = if d > 0.0 { (x - q) / d } else { Vec3::ZERO };
                (d < reach).then_some((p, d, side))
            })
            .collect();
        out.sort_by_key(|o| o.0);
        out
    }

    /// `y` kept at its distance from every patch of `offsets` (on the side
    /// it started on), then moved onto every patch of `on`; alternating
    /// projections, so a point on the line where two patches meet stays
    /// on both.
    fn project_offset(&self, y: Vec3, on: &[usize], offsets: &[Offset]) -> Vec3 {
        if offsets.is_empty() {
            return self.project(y, on);
        }
        let mut y = y;
        for _ in 0..8 {
            let before = y;
            for &(p, d, side) in offsets {
                if let Some((q, _)) = self.sets.get(&p).and_then(|s| s.closest(y)) {
                    let mut n = y - q;
                    let len = n.length();
                    n = if len > 0.0 { n / len } else { side };
                    if n.dot(side) < 0.0 {
                        n = n * -1.0;
                    }
                    y = q + n * d;
                }
            }
            for p in on {
                if let Some((q, _)) = self.sets.get(p).and_then(|s| s.closest(y)) {
                    y = q;
                }
            }
            if (y - before).length() <= self.still {
                break;
            }
        }
        y
    }

    /// `x`, or when it has left the field scaffold (a step of a field line
    /// near a wall, where the scaffold's gradients turn a little out of
    /// the domain) the closest point of the STL: the line then runs along
    /// the wall, as the exact field line does.
    fn inside(&self, field: &FieldScaffold, x: Vec3) -> Vec3 {
        if field.inside(x) {
            return x;
        }
        self.sets
            .values()
            .filter_map(|s| s.closest(x))
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map_or(x, |(q, _)| q)
    }

    /// `x` moved onto every patch of `on` (alternating projections: a
    /// point on the line where two patches meet stays on both).
    pub fn project(&self, x: Vec3, on: &[usize]) -> Vec3 {
        let rounds = if on.len() > 1 { 8 } else { 1 };
        let mut x = x;
        for _ in 0..rounds {
            let before = x;
            for p in on {
                if let Some((q, _)) = self.sets.get(p).and_then(|s| s.closest(x)) {
                    x = q;
                }
            }
            if (x - before).length() <= self.still {
                break;
            }
        }
        x
    }
}

/// A patch a point keeps its distance from: id, distance, direction.
type Offset = (usize, f64, Vec3);

/// Share of the field scaffold's edge length within which a point of a
/// slab keeps its distance from a wall it does not lie on (the wall layer
/// points on the cut: their field lines run along the wall at their layer
/// height, instead of following the scaffold's rough gradients there).
const OFFSET_REACH: f64 = 0.5;

/// The patches (ids without the [`SLIP`] mark) of the facets at each
/// vertex of a surface.
fn vertex_patches(surface: &ClosedSurface, patches: &[usize]) -> Vec<Vec<usize>> {
    let mut at = vec![Vec::new(); surface.vertices().len()];
    for (f, &p) in surface.facets().iter().zip(patches) {
        for &v in &f.triangle.vertices {
            let id = patch_index(p);
            if !at[v].contains(&id) {
                at[v].push(id);
            }
        }
    }
    at
}

/// Smoothing passes over the moves of [`shorten`].
const MOVE_SMOOTHING: usize = 10;

/// The closed surface of a scaffold's boundary faces and their tags: the
/// remeshed wall of the full domain, which [`shorten`] moves instead of the
/// STL. A CAD triangulation often spans a planar face with slivers from
/// one side to the other (the base of a dome, a pipe wall from end to end),
/// whose corners in the band would move past each other; the remeshed
/// wall's facets are about as wide as long, at the local cell size.
pub fn boundary_surface(
    points: &[Vec3],
    boundary: &[([usize; 3], usize)],
    names: &[String],
) -> Result<(ClosedSurface, Vec<usize>), String> {
    let mut index = HashMap::<usize, usize>::default();
    let mut vertices = Vec::new();
    let mut triangles = Vec::with_capacity(boundary.len());
    let mut tags = Vec::with_capacity(boundary.len());
    for &(face, tag) in boundary {
        let ids = face.map(|v| {
            *index.entry(v).or_insert_with(|| {
                vertices.push(points[v]);
                vertices.len() - 1
            })
        });
        triangles.push(SurfaceTriangle {
            vertices: ids,
            patch: PatchId(0),
        });
        tags.push(tag);
    }
    let surface = ClosedSurface::with_hollows(vertices, triangles, names.to_vec())
        .map_err(|e| format!("remeshed wall: {e:?}"))?;
    Ok((surface, tags))
}

/// Why the openings could not be moved in to their cuts.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Misfit {
    /// The slab that does not fit, by its place in the list; `None`: the
    /// surface as a whole.
    pub slab: Option<usize>,
    pub why: String,
}

/// Move the openings of `slabs` in to their cut (see the module doc).
/// Returns the shortened surface (same facets and patches) and the number
/// of vertices moved for each slab.
pub fn shorten(
    surface: &ClosedSurface,
    patches: &[usize],
    field: &FieldScaffold,
    slabs: &[Slab],
    projector: &PatchProjector,
) -> Result<(ClosedSurface, Vec<usize>), Misfit> {
    let misfit = |slab: usize, why: String| Misfit {
        slab: Some(slab),
        why,
    };
    let original = surface.vertices();
    let at = vertex_patches(surface, patches);
    let mut vertices = original.to_vec();
    let mut owner = vec![usize::MAX; original.len()];
    let mut moved = vec![0usize; slabs.len()];
    let steps = on_threads(original.len(), &|v| -> Result<
        Option<(usize, Vec3)>,
        Misfit,
    > {
        let x = original[v];
        let mut found: Option<(usize, Vec3)> = None;
        for (k, slab) in slabs.iter().enumerate() {
            let id = slab.potential.patch;
            let on_opening = at[v].contains(&id);
            // a vertex of another opening is at potential 1
            let other = slabs
                .iter()
                .any(|s| s.potential.patch != id && at[v].contains(&s.potential.patch));
            if other && !on_opening {
                continue;
            }
            let phi = if on_opening {
                0.0
            } else {
                match field.value(&slab.potential, x) {
                    Some(p) => p,
                    None => continue,
                }
            };
            let level = slab.level;
            if phi >= level.band {
                continue;
            }
            if let Some((other, _)) = found {
                // the thicker one gives way
                let thick = |k: usize| slabs[k].level.thickness[1];
                return Err(misfit(
                    if thick(other) > thick(k) { other } else { k },
                    "the slabs of two openings overlap; fewer or thinner opening layers help"
                        .into(),
                ));
            }
            let target = level.cut + phi * (level.band - level.cut) / level.band;
            let keep: Vec<usize> = at[v].iter().copied().filter(|&p| p != id).collect();
            let project = |y: Vec3| projector.project(projector.inside(field, y), &keep);
            let step = 0.2 * field.h().min(level.thickness[1]);
            let (line, _) = field
                .trace(&slab.potential, x, target, true, None, step, &project)
                .map_err(|e| misfit(k, e))?;
            found = Some((k, line[line.len() - 1]));
        }
        Ok(found)
    });
    for (v, step) in steps.into_iter().enumerate() {
        if let Some((k, end)) = step? {
            owner[v] = k;
            vertices[v] = end;
            moved[k] += 1;
        }
    }
    // The traced moves carry a little noise (the scaffold's piecewise
    // gradients, the steps); two close vertices of a thin facet could
    // move past each other. Smoothing the moves over the surface (Jacobi
    // passes, each vertex kept on its patches) takes the noise out and
    // keeps the course of the band.
    let mut neighbours = vec![Vec::new(); original.len()];
    for f in surface.facets() {
        for (a, b) in edges(f.triangle.vertices) {
            neighbours[a].push(b);
        }
    }
    for _ in 0..MOVE_SMOOTHING {
        let shift: Vec<Vec3> = (0..original.len())
            .map(|v| vertices[v] - original[v])
            .collect();
        for v in 0..original.len() {
            if owner[v] == usize::MAX || neighbours[v].is_empty() {
                continue;
            }
            let mean = neighbours[v].iter().fold(Vec3::ZERO, |s, &u| s + shift[u])
                / neighbours[v].len() as f64;
            let id = slabs[owner[v]].potential.patch;
            let keep: Vec<usize> = at[v].iter().copied().filter(|&p| p != id).collect();
            let moved = original[v] + (shift[v] + mean) * 0.5;
            vertices[v] = if at[v].contains(&id) && keep.is_empty() {
                moved
            } else {
                projector.project(moved, &keep)
            };
        }
    }
    if projector.rails.is_some() {
        let settled = on_threads(original.len(), &|v| {
            let slab = slabs.get(owner[v])?;
            let id = slab.potential.patch;
            let keep: Vec<usize> = at[v].iter().copied().filter(|&p| p != id).collect();
            Some(projector.settle(original[v], vertices[v], &keep))
        });
        for (v, found) in settled.into_iter().enumerate() {
            let Some((q, on_edge)) = found else { continue };
            let way = (vertices[v] - original[v]).length();
            if on_edge && (q - vertices[v]).length() > EDGE_PULL * way + 0.05 * field.h() {
                let x = original[v];
                return Err(misfit(
                    owner[v],
                    format!(
                        "a CAD edge near ({:.4}, {:.4}, {:.4}) runs across the opening's layers and the band behind them; fewer or thinner opening layers help",
                        x.x, x.y, x.z
                    ),
                ));
            }
            vertices[v] = q;
        }
    }
    for (f, facet) in surface.facets().iter().enumerate() {
        let t = facet.triangle.vertices;
        if t.iter().all(|&v| owner[v] == usize::MAX) {
            continue;
        }
        let [a, b, c] = t.map(|v| vertices[v]);
        let [p, q, r] = t.map(|v| original[v]);
        let turn = (b - a).cross(c - a).dot((q - p).cross(r - p));
        if turn.is_nan() || turn <= 0.0 {
            let slab = t.iter().map(|&v| owner[v]).find(|&k| k != usize::MAX);
            let why = format!(
                "facet {f} folds where an opening moves in to its slab; thinner opening layers help (corners ({:.3}, {:.3}, {:.3}), ({:.3}, {:.3}, {:.3}), ({:.3}, {:.3}, {:.3}) moved to ({:.3}, {:.3}, {:.3}), ({:.3}, {:.3}, {:.3}), ({:.3}, {:.3}, {:.3}))",
                p.x,
                p.y,
                p.z,
                q.x,
                q.y,
                q.z,
                r.x,
                r.y,
                r.z,
                a.x,
                a.y,
                a.z,
                b.x,
                b.y,
                b.z,
                c.x,
                c.y,
                c.z
            );
            return Err(Misfit { slab, why });
        }
    }
    let triangles: Vec<SurfaceTriangle> = surface.facets().iter().map(|f| f.triangle).collect();
    let short = ClosedSurface::with_hollows(vertices, triangles, surface.patch_names().to_vec())
        .map_err(|e| Misfit {
            slab: None,
            why: format!("shortened surface: {e:?}"),
        })?;
    Ok((short, moved))
}

/// Heights from the cut: the cumulative distance of each level from the cut
/// (level 0) to the opening (level n), as fractions of the slab, for layer
/// heights `steps` (the first at the opening).
fn fractions(steps: &[f64]) -> Vec<f64> {
    let total: f64 = steps.iter().sum();
    let n = steps.len();
    let mut out = vec![0.0; n + 1];
    for j in 1..=n {
        out[j] = out[j - 1] + steps[n - j] / total;
    }
    out[n] = 1.0;
    out
}

/// Passes of [`smooth`].
const SMOOTHING_PASSES: usize = 12;

/// Laplacian smoothing of the inner points of a polyline, each pass
/// followed by `project`.
fn smooth(line: &mut [Vec3], project: &dyn Fn(Vec3) -> Vec3) {
    if line.len() < 3 {
        return;
    }
    for _ in 0..SMOOTHING_PASSES {
        let before = line.to_vec();
        for i in 1..line.len() - 1 {
            line[i] = project((before[i - 1] + before[i] * 2.0 + before[i + 1]) * 0.25);
        }
    }
}

/// The point at arc length `s` of a polyline.
fn at_length(line: &[Vec3], s: f64) -> Vec3 {
    let mut run = 0.0;
    for w in line.windows(2) {
        let l = (w[1] - w[0]).length();
        if run + l >= s && l > 0.0 {
            return w[0] + (w[1] - w[0]) * ((s - run) / l);
        }
        run += l;
    }
    line[line.len() - 1]
}

/// The faces on the cuts in groups: those of one cell that hang together
/// across shared edges, in the order they come.
fn by_owner(slab: &[(BoundaryFace, usize)]) -> Vec<Vec<usize>> {
    let mut of_owner = HashMap::<(usize, usize), Vec<usize>>::default();
    let mut owners = Vec::new();
    for (f, (face, k)) in slab.iter().enumerate() {
        let list = of_owner.entry((face.owner, *k)).or_default();
        if list.is_empty() {
            owners.push((face.owner, *k));
        }
        list.push(f);
    }
    owners
        .iter()
        .flat_map(|o| connected(slab, of_owner.remove(o).unwrap_or_default()))
        .collect()
}

/// `faces` in groups that hang together across shared edges, each in the
/// order of a breadth-first walk from its first face.
fn connected(slab: &[(BoundaryFace, usize)], mut faces: Vec<usize>) -> Vec<Vec<usize>> {
    let mut groups = Vec::new();
    while !faces.is_empty() {
        let mut group = vec![faces.remove(0)];
        let mut at = 0;
        while at < group.len() {
            let ring = &slab[group[at]].0.nodes;
            let (beside, apart): (Vec<usize>, Vec<usize>) = faces.iter().partition(|f| {
                let other = &slab[**f].0.nodes;
                ring_edges(ring).any(|(a, b)| ring_edges(other).any(|e| e == (b, a)))
            });
            faces = apart;
            group.extend(beside);
            at += 1;
        }
        groups.push(group);
    }
    groups
}

/// The faces of a column in two halves that each hang together (or more
/// parts, where one half does not): walked from the face at one end, so a
/// ring of faces that is open at a notch is cut across from the notch.
fn halves(slab: &[(BoundaryFace, usize)], mut faces: Vec<usize>) -> Vec<Vec<usize>> {
    let middle = faces.len() / 2;
    // the last face of a walk lies at an end
    faces.rotate_right(1);
    let mut near: Vec<usize> = connected(slab, faces).into_iter().flatten().collect();
    let far = near.split_off(middle);
    let mut parts = connected(slab, near);
    parts.extend(connected(slab, far));
    parts
}

/// The directed edges of a ring.
fn ring_edges(ring: &[usize]) -> impl Iterator<Item = Edge> + '_ {
    (0..ring.len()).map(|i| (ring[i], ring[(i + 1) % ring.len()]))
}

/// The cells of one column, numbered from `first`, and their boundary
/// faces. A cell on several faces keeps them apart at its two ends and has
/// no sides between them; the hand-off joins the ends it shares with one
/// other cell into one polygon, as for the wall layers.
fn stack(
    points: &[Vec3],
    rings: &[&[usize]],
    levels: &HashMap<usize, Vec<usize>>,
    layers: usize,
    patch: usize,
    edge_patch: &HashMap<Edge, usize>,
    first: usize,
) -> (Vec<Cell>, Vec<BoundaryFace>) {
    let used: HashSet<Edge> = rings.iter().flat_map(|r| ring_edges(r)).collect();
    let fans: Vec<_> = rings
        .iter()
        .map(|r| columns::ears(&r.iter().map(|&v| points[v]).collect::<Vec<_>>()))
        .collect();
    let mut cells = Vec::with_capacity(layers);
    let mut outside = Vec::new();
    for j in 1..=layers {
        let id = first + cells.len();
        let at = |v: usize| (levels[&v][j - 1], levels[&v][j]);
        let (mut faces, mut wedges) = (Vec::new(), Vec::new());
        let (mut interior, mut corners) = (Vec3::ZERO, 0);
        for (ring, fan) in rings.iter().zip(&fans) {
            let (low, high): (Vec<usize>, Vec<usize>) = ring.iter().map(|&v| at(v)).unzip();
            faces.push(low.iter().rev().copied().collect::<Vec<_>>());
            faces.push(high.clone());
            for (u, v) in ring_edges(ring) {
                if used.contains(&(v, u)) {
                    continue;
                }
                let ((lu, hu), (lv, hv)) = (at(u), at(v));
                let quad = vec![lu, lv, hv, hu];
                if let Some(&patch) = edge_patch.get(&(v, u)) {
                    outside.push(BoundaryFace {
                        nodes: quad.clone(),
                        patch,
                        owner: id,
                    });
                }
                faces.push(quad);
            }
            interior = low
                .iter()
                .zip(&high)
                .fold(interior, |s, (&a, &b)| s + points[a] + points[b]);
            corners += 2 * ring.len();
            wedges.extend(
                fan.iter()
                    .map(|&[a, b, c]| [low[a], low[b], low[c], high[a], high[b], high[c]]),
            );
            if j == layers {
                outside.push(BoundaryFace {
                    nodes: high,
                    patch,
                    owner: id,
                });
            }
        }
        let volume = wedges
            .iter()
            .map(|w: &[usize; 6]| verify::wedge(w.map(|i| points[i])).1)
            .sum();
        let mut poly = Polyhedron::new(faces, interior / corners as f64, None, volume);
        poly.prism = Some(wedges);
        cells.push(Cell {
            element: Element::Polyhedron(Box::new(poly)),
            layer: 0,
            region: 0,
        });
    }
    (cells, outside)
}

/// Fill the slabs: extrude every boundary face of an opening of `slabs`
/// along the field lines down to the opening (see the module doc), then
/// check the whole mesh again. `stl` and `stl_patches` are the full
/// domain's surface and patch ids; `patch_count` the number of patch ids.
pub fn extrude(
    mesh: &mut DuctMesh,
    field: &FieldScaffold,
    slabs: &[Slab],
    projector: &PatchProjector,
    patch_count: usize,
    one_cell: bool,
) -> Result<Vec<SlabStats>, String> {
    let mut stats: Vec<SlabStats> = slabs
        .iter()
        .map(|s| SlabStats {
            patch: s.potential.patch,
            thickness: [f64::INFINITY, 0.0],
            ..Default::default()
        })
        .collect();
    let slab_of = |patch: usize| slabs.iter().position(|s| s.potential.patch == patch);
    // the boundary patches at each node, and the edge patches
    let mut node_patches = HashMap::<usize, Vec<usize>>::default();
    for face in &mesh.boundary {
        for &v in &face.nodes {
            let list = node_patches.entry(v).or_default();
            if !list.contains(&face.patch) {
                list.push(face.patch);
            }
        }
    }
    let mut slab = Vec::new();
    let mut keep = Vec::new();
    for face in std::mem::take(&mut mesh.boundary) {
        match slab_of(face.patch) {
            Some(k) => slab.push((face, k)),
            None => keep.push(face),
        }
    }
    let mut edge_patch = HashMap::<Edge, usize>::default();
    for face in &keep {
        let m = face.nodes.len();
        for i in 0..m {
            edge_patch.insert((face.nodes[i], face.nodes[(i + 1) % m]), face.patch);
        }
    }
    // the levels of every node on a cut: level 0 is the node itself
    let mut levels = HashMap::<usize, Vec<usize>>::default();
    let mut on_cut: Vec<(usize, usize)> = Vec::new();
    for (face, k) in &slab {
        for &v in &face.nodes {
            levels.entry(v).or_insert_with(|| {
                on_cut.push((v, *k));
                vec![v]
            });
        }
    }
    let columns = on_threads(on_cut.len(), &|i| -> Result<(Vec<Vec3>, f64), String> {
        let (v, k) = on_cut[i];
        let s = &slabs[k];
        let id = s.potential.patch;
        let frac = fractions(&s.steps);
        let step = 0.2 * field.h().min(s.level.thickness[1]);
        let on: Vec<usize> = node_patches[&v]
            .iter()
            .copied()
            .filter(|&p| p != id)
            .collect();
        let start = mesh.points[v];
        let mut skip = on.clone();
        skip.push(id);
        let offsets = projector.near(start, &skip, OFFSET_REACH * field.h());
        let project = |y: Vec3| projector.project_offset(projector.inside(field, y), &on, &offsets);
        let (line, _) = field.trace(&s.potential, start, 0.0, false, None, step, &project)?;
        let mut end_on = on.clone();
        end_on.push(id);
        let end = projector.project_offset(line[line.len() - 1], &end_on, &offsets);
        let mut full = line;
        let n = full.len();
        full[n - 1] = end;
        // the steps zigzag a little where the vertex gradients of the
        // scaffold turn (next to the walls); smoothing the line keeps
        // its ends and its course and takes out the zigzag, which
        // would otherwise lengthen it and shift the levels
        smooth(&mut full, &project);
        let length: f64 = full.windows(2).map(|w| (w[1] - w[0]).length()).sum();
        if crate::trace_enabled() && length > 1.2 * s.level.thickness[2] {
            eprintln!(
                "kofl trace: slab of patch {id}: field line from ({:.4}, {:.4}, {:.4}) to ({:.4}, {:.4}, {:.4}) is {length:.4} long (planned {:.4}), {} points, on {on:?}",
                start.x,
                start.y,
                start.z,
                end.x,
                end.y,
                end.z,
                s.level.thickness[1],
                full.len()
            );
        }
        let points = (1..frac.len())
            .map(|j| {
                if j + 1 == frac.len() {
                    projector.settle(start, end, &end_on).0
                } else {
                    let p = project(at_length(&full, frac[j] * length));
                    projector.settle(start, p, &on).0
                }
            })
            .collect();
        Ok((points, length))
    });
    for (&(v, k), column) in on_cut.iter().zip(columns) {
        let (points, length) = column?;
        let st = &mut stats[k];
        st.thickness[0] = st.thickness[0].min(length);
        st.thickness[1] = st.thickness[1].max(length);
        let ids = levels.entry(v).or_default();
        for p in points {
            mesh.points.push(p);
            ids.push(mesh.points.len() - 1);
        }
    }
    // the columns: the faces on the cut that each stands on
    let mut columns: Vec<Vec<usize>> = if one_cell {
        by_owner(&slab)
    } else {
        (0..slab.len()).map(|f| vec![f]).collect()
    };
    let built = mesh.cells.len();
    let mut split = vec![0; slabs.len()];
    loop {
        // cell `built + i` belongs to column `column_of[i]`
        let mut column_of = Vec::new();
        let mut sides = Vec::new();
        for (c, column) in columns.iter().enumerate() {
            let faces: Vec<&[usize]> = column.iter().map(|&f| &slab[f].0.nodes[..]).collect();
            let (patch, k) = (slab[column[0]].0.patch, slab[column[0]].1);
            let first = mesh.cells.len();
            let (cells, outside) = stack(
                &mesh.points,
                &faces,
                &levels,
                slabs[k].steps.len(),
                patch,
                &edge_patch,
                first,
            );
            column_of.extend(std::iter::repeat_n(c, cells.len()));
            mesh.cells.extend(cells);
            sides.extend(outside);
        }
        if columns.iter().any(|c| c.len() > 1) {
            // a cell that fails takes its column, or the one on it, in halves
            let mut apart = vec![false; columns.len()];
            let failing: HashSet<usize> = verify::failing_cells(&mesh.points, &mesh.cells)?
                .into_iter()
                .collect();
            for (c, column) in columns.iter().enumerate() {
                apart[c] = column.len() > 1 && failing.contains(&slab[column[0]].0.owner);
            }
            for &id in failing.iter().filter(|&&id| id >= built) {
                apart[column_of[id - built]] |= columns[column_of[id - built]].len() > 1;
            }
            if apart.contains(&true) {
                if crate::trace_enabled() {
                    for (column, _) in columns.iter().zip(&apart).filter(|(_, a)| **a) {
                        let face = &slab[column[0]].0;
                        let centre = column
                            .iter()
                            .fold(Vec3::ZERO, |s, &f| s + mesh.points[slab[f].0.nodes[0]])
                            / column.len() as f64;
                        eprintln!(
                            "kofl trace: slab of patch {}: the column of {} faces on cell {} (wall layer {}) near ({:.3}, {:.3}, {:.3}) is halved, the cell itself fails: {}",
                            face.patch,
                            column.len(),
                            face.owner,
                            mesh.cells[face.owner].layer,
                            centre.x,
                            centre.y,
                            centre.z,
                            failing.contains(&face.owner)
                        );
                    }
                }
                mesh.cells.truncate(built);
                let mut next = Vec::with_capacity(columns.len());
                for (column, apart) in columns.into_iter().zip(apart) {
                    if apart {
                        split[slab[column[0]].1] += 1;
                        next.extend(halves(&slab, column));
                    } else {
                        next.push(column);
                    }
                }
                columns = next;
                continue;
            }
        }
        keep.extend(sides);
        break;
    }
    for column in &columns {
        let k = slab[column[0]].1;
        stats[k].faces += column.len();
        stats[k].columns += 1;
        stats[k].cells += slabs[k].steps.len();
    }
    for (st, n) in stats.iter_mut().zip(split) {
        st.split = n;
    }
    mesh.boundary = keep;
    if crate::trace_enabled() {
        let first_slab = mesh.cells.len() - stats.iter().map(|s| s.cells).sum::<usize>();
        for c in verify::failing_cells(&mesh.points, &mesh.cells)? {
            let n = mesh.cells[c].element.nodes();
            let centre = n.iter().fold(Vec3::ZERO, |s, &v| s + mesh.points[v]) / n.len() as f64;
            eprintln!(
                "kofl trace: failing cell {c} ({}) at ({:.3}, {:.3}, {:.3}), layer {}",
                if c >= first_slab { "slab" } else { "built" },
                centre.x,
                centre.y,
                centre.z,
                mesh.cells[c].layer
            );
        }
    }
    let check = verify::check_edited(&mesh.points, &mesh.cells, &mesh.boundary, patch_count)?;
    let m = &mut mesh.measurements;
    m.volume = check.volume;
    m.minimum_volume = check.minimum_volume;
    m.areas = check.areas;
    m.solver_rules = check.solver_rules;
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fractions_run_from_the_cut_to_the_opening() {
        let f = fractions(&[1.0, 2.0, 4.0]);
        assert_eq!(f.len(), 4);
        assert!((f[1] - 4.0 / 7.0).abs() < 1e-12);
        assert!((f[2] - 6.0 / 7.0).abs() < 1e-12);
        assert_eq!(f[3], 1.0);
    }

    /// Keep rule. Invariant: the faces of one cell are one column, those of
    /// a cell that touches the cut in two places are two, and an open fan (a
    /// notched cell) is halved into two parts that each hang together.
    /// Breaks when the walk of [`halves`] starts in the middle of the fan.
    #[test]
    fn faces_of_a_cell_group_and_halve_without_a_gap() {
        // six triangles of an open fan round node 0, in a mixed order
        let fan = |i: usize| vec![0, i, i + 1];
        let face = |nodes: Vec<usize>, owner: usize| {
            let patch = 1;
            (
                BoundaryFace {
                    nodes,
                    patch,
                    owner,
                },
                0,
            )
        };
        let mut slab: Vec<_> = [3, 1, 6, 2, 5, 4].map(|i| face(fan(i), 7)).into();
        slab.push(face(vec![20, 21, 22], 7));
        slab.push(face(fan(7), 8));
        let groups = by_owner(&slab);
        let mut sizes: Vec<usize> = groups.iter().map(Vec::len).collect();
        sizes.sort_unstable();
        assert_eq!(sizes, [1, 1, 6]);
        let whole = groups.into_iter().find(|g| g.len() == 6).unwrap();
        let parts = halves(&slab, whole);
        assert_eq!(parts.iter().map(Vec::len).collect::<Vec<_>>(), [3, 3]);
    }
}
