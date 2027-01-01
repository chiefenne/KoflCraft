//! Boundary-fitted layers around an immersed body, with the cut away from
//! the wall.
//!
//! **Why.** Cut cells at the wall have any size and shape, just where the
//! velocity and the temperature change most: the first cell height, and
//! with it y+, jumps from face to face. Here the background mesh is cut at
//! an outer surface a stack of layers away from the wall, and the space
//! between is filled with prisms of a controlled height that end on the
//! wall itself. The irregular cut cells lie outside the wall layer, where
//! the fields are smooth.
//!
//! **Steps** ([`cut_layered`]):
//!
//! 1. the local thickness of the stack: the full one where there is room,
//!    less in a gap between two walls, none where nothing fits (`thickness`);
//! 2. the cut of the background at the outer surface φ(x) = t(x)
//!    ([`crate::cut::cut`] on the body grown by its layers, `offset`);
//! 3. the columns: every wall face of that cut is the top of a column that
//!    runs back to the wall, split at the sharp edges of the body, filled
//!    with cells of growing height (`columns`). The layers share every
//!    outer face with one cut cell, so the mesh is conformal: no
//!    interpolation, no overlap;
//! 4. the check: every face must have d · S > 0 and every cell a positive
//!    volume; where a column fails, its stack is made thinner and the steps
//!    run again, down to a cut at the wall itself.
//!
//! **A body kept as a solid** ([`cut_layered_both`]). The outer
//! surface then cuts the background in two parts that are both kept: the
//! inner one is moved back until it fills the body (`solid`), and the
//! columns, or a second stack inside the wall (`inner`), end on the same
//! wall faces, so the heat passes from cell to cell without interpolation.
//!
//! The body gives its closest point ([`WallBody`]); no surface mesh of it is
//! needed, a triangle surface works as well as a formula.

mod carve;
mod cleave;
mod columns;
mod inner;
mod offset;
mod rims;
mod solid;
mod thickness;
mod unfold;

use crate::builder::MeshBuilder;
use crate::cut::{CutOptions, CutReport, ImplicitBody, Sphere, cut_both};
use crate::geometry::{add, dot, norm, scale, sub};
use crate::{Geometry, Mesh};
use offset::OffsetBody;
use rayon::prelude::*;

/// The closest point of a wall.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Foot {
    /// The point.
    pub point: [f64; 3],
    /// Unit normal of the wall there, out of the solid.
    pub normal: [f64; 3],
}

/// A body whose [`ImplicitBody::value`] is the signed distance and that
/// knows its closest wall point.
pub trait WallBody: ImplicitBody {
    /// The wall point nearest to `x`, `None` for a body without a wall.
    fn closest(&self, x: [f64; 3]) -> Option<Foot>;

    /// The rims of patches that end inside a flat wall; the layers are split
    /// along them.
    fn rims(&self) -> Vec<Rim> {
        Vec::new()
    }
}

/// The closed line round a patch inside a flat wall: no edge of the body, but
/// the place where one patch ends ([`ImplicitBody::patch`]) and another
/// begins.
#[derive(Debug, Clone, PartialEq)]
pub struct Rim {
    /// Its points in order, all in the plane of the wall.
    pub points: Vec<[f64; 3]>,
    /// Normal of the wall, out of the solid.
    pub normal: [f64; 3],
}

impl WallBody for Sphere {
    fn closest(&self, x: [f64; 3]) -> Option<Foot> {
        let d = sub(x, self.centre);
        let l = norm(d);
        let normal = if l > 0.0 {
            scale(d, 1.0 / l)
        } else {
            [1.0, 0.0, 0.0]
        };
        Some(Foot {
            point: std::array::from_fn(|i| self.centre[i] + self.radius * normal[i]),
            normal,
        })
    }
}

/// Options of the layers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LayerOptions {
    /// Height of the first cell at the wall (m).
    pub first_height: f64,
    /// Ratio of the heights of two layers.
    pub growth: f64,
    /// Number of layers.
    pub count: usize,
    /// First layers that keep their height where the stack is thinner than
    /// the full one; the layers outside them take the loss
    /// ([`mesh_layers::Stack`]). 0: every layer gets thinner alike.
    pub keep_first: usize,
    /// Background cells to keep in the middle of a gap between two walls
    /// where that leaves the stacks more than 30 % of the gap
    /// ([`mesh_layers::GapRule`]).
    pub core_cells: f64,
    /// Stacks thinner than this fraction of the full one are left out: the
    /// cut runs along the wall there.
    pub min_thickness: f64,
    /// Largest slope of the thickness along the wall.
    pub slope: f64,
    /// Columns with a smaller part of the shadow of a background cell are
    /// joined to a neighbour.
    pub min_column: f64,
    /// Most sweeps that slide the feet into the inner corners (0: off).
    pub slide: usize,
    /// Cut cells below this volume fraction are merged
    /// ([`CutOptions::min_fraction`]).
    pub min_fraction: f64,
    /// Most rounds of making the stack thinner where a column fails.
    pub rounds: usize,
    /// Layers on the inner side of the wall of bodies kept as a solid
    /// ([`cut_layered_both`]); they grow by the same ratio.
    pub solid_count: usize,
    /// Height of the first layer inside (m).
    pub solid_first_height: f64,
    /// Spikes of wall faces close, and columns with a cell that passes
    /// through itself are built another way, with thinner stacks if nothing
    /// else helps, for a program that refuses such a cell. It takes up to seven times as long and can cost layers
    /// and some quality of other cells. Without it only the faces of such a
    /// cell are taken apart, where that is enough.
    pub untangle: bool,
}

impl Default for LayerOptions {
    fn default() -> Self {
        let gap = mesh_layers::GapRule::default();
        Self {
            first_height: 0.0,
            growth: 1.2,
            count: 5,
            keep_first: 0,
            core_cells: gap.core_cells,
            min_thickness: 0.1,
            slope: gap.slope,
            min_column: 0.3,
            slide: 40,
            min_fraction: 0.3,
            rounds: 20,
            solid_count: 0,
            solid_first_height: 0.0,
            untangle: false,
        }
    }
}

impl LayerOptions {
    /// Thickness of the full stack (m).
    pub fn thickness(&self) -> f64 {
        self.first_height * geometric_sum(self.growth, self.count)
    }

    /// The heights of the layers and how they give way in a thinner stack,
    /// by the rule KoflCraft uses too.
    pub fn stack(&self) -> mesh_layers::Stack {
        mesh_layers::Stack::geometric(self.first_height, self.growth, self.count, self.keep_first)
    }

    /// The heights of the layer edges over the full stack, `count + 1`
    /// numbers from 0 (wall) to 1.
    pub fn fractions(&self) -> Vec<f64> {
        fractions(&self.stack(), 1.0)
    }

    /// The rule for the gaps between two walls, KoflCraft's too.
    pub(super) fn gap_rule(&self) -> mesh_layers::GapRule {
        mesh_layers::GapRule {
            core_cells: self.core_cells,
            slope: self.slope,
            ..Default::default()
        }
    }

    /// Layers until the outermost is half as high as the background cells of
    /// the width `h` (m) are wide.
    pub fn count_for(&mut self, h: f64) {
        let (mut n, mut top) = (1, self.first_height);
        let mut all = top;
        while n < 1000 && (top * self.growth.sqrt() < 0.5 * h || all < 0.5 * h) {
            top *= self.growth;
            all += top;
            n += 1;
        }
        self.count = n;
    }

    /// Layers that fill the thickness `t` (m): the number that comes closest
    /// with the growth ratio, which is then adjusted to fill it exactly.
    pub fn fill(&mut self, t: f64) {
        let sum = |r: f64, n: usize| self.first_height * geometric_sum(r, n);
        let mut n = 1;
        while n < 1000 && sum(self.growth, n) < t {
            n += 1;
        }
        if n > 1 && t - sum(self.growth, n - 1) < sum(self.growth, n) - t {
            n -= 1;
        }
        self.count = n;
        if n == 1 || sum(1.0, n) >= t {
            self.first_height = t / n as f64;
            self.growth = 1.0;
            return;
        }
        let (mut lo, mut hi) = (1.0, 3.0f64.max(self.growth));
        while sum(hi, n) < t && hi < 100.0 {
            hi *= 2.0;
        }
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if sum(m, n) < t {
                lo = m;
            } else {
                hi = m;
            }
        }
        self.growth = 0.5 * (lo + hi);
    }

    fn check(&self) -> Result<(), String> {
        let bad = |what: &str| Err(format!("layers: {what}"));
        if !(self.first_height > 0.0 && self.first_height.is_finite()) {
            return bad("the height of the first layer must be positive");
        }
        if !(self.growth >= 1.0 && self.growth <= 3.0) {
            return bad("the growth ratio must be between 1 and 3");
        }
        if self.count == 0 || self.count > 1000 {
            return bad("the number of layers must be between 1 and 1000");
        }
        if !(self.slope > 0.0 && self.core_cells >= 0.0) {
            return bad("the slope must be positive and the core cells not negative");
        }
        if !(0.0..1.0).contains(&self.min_thickness) {
            return bad("the smallest stack must be a fraction below 1 of the full one");
        }
        Ok(())
    }
}

/// The width of the background cells across the wall (m): the median, over
/// the nodes of `mesh` within a cell of the wall, of the longest edge
/// projected on the wall normal; `None` when no wall crosses the mesh.
pub fn cell_width(mesh: &Mesh, body: &dyn WallBody) -> Option<f64> {
    let near = thickness::near_wall(mesh, body);
    if !(near.iter().any(|w| w.phi <= 0.0) && near.iter().any(|w| w.phi > 0.0)) {
        return None;
    }
    let mut h: Vec<f64> = near.iter().map(|w| w.width).filter(|&h| h > 0.0).collect();
    h.sort_by(f64::total_cmp);
    h.get(h.len() / 2).copied()
}

/// The heights of the layer edges, from 0 (wall) to 1, over a stack that has
/// the share `share` (above 0) of its full height.
fn fractions(stack: &mesh_layers::Stack, share: f64) -> Vec<f64> {
    let share = share.clamp(1e-6, 1.0);
    let n = stack.count();
    let all = stack.distance(n, share);
    let mut s: Vec<f64> = (0..=n).map(|k| stack.distance(k, share) / all).collect();
    s[n] = 1.0;
    s
}

/// 1 + r + … (n terms).
fn geometric_sum(r: f64, n: usize) -> f64 {
    let mut s = 0.0;
    let mut t = 1.0;
    for _ in 0..n {
        s += t;
        t *= r;
    }
    s
}

/// What [`cut_layered`] did.
#[derive(Debug, Clone, Default)]
pub struct LayerReport {
    /// The cut at the outer surface.
    pub cut: CutReport,
    /// Columns of layer cells.
    pub columns: usize,
    /// Layer cells.
    pub cells: usize,
    /// Columns without a wall face: they end on a sharp edge of the body.
    pub wedges: usize,
    /// Outer faces split along an edge of the body.
    pub split: usize,
    /// Cut cells that wrapped round an edge of the body, cut in two.
    pub cleft: usize,
    /// Small pieces joined to a neighbour.
    pub joined: usize,
    /// Edges of the outer surface that span an inner corner.
    pub inner_corners: usize,
    /// Points of a sharp edge left out since the stack is too thin above
    /// them.
    pub chamfered: usize,
    /// Outer faces that lie on the wall itself (no room for layers).
    pub bare: usize,
    /// Wall points where the stack is thinner than the full one.
    pub limited: usize,
    /// Smallest and mean height of the first layer over the wall faces with
    /// layers, twice the distance from the cell centroid to its wall face
    /// (m).
    pub first_height: (f64, f64),
    /// Share of the wall area that carries layers, that carries the full
    /// stack (within 5 %).
    pub covered: f64,
    /// Share of the wall area that carries the full stack (within 5 %).
    pub full: f64,
    /// Share of the wall area with layers where the wall bends by more than half the
    /// height of the first cell between two columns: the middle of a side
    /// face lies further from the cell centroid along the normal than the
    /// wall does, so an unlimited linear extrapolation to that face passes
    /// the wall value.
    pub bent: f64,
    /// Rounds of the build.
    pub rounds: usize,
    /// Wall area per body (m²); of a body kept as solid cells its interface
    /// to the fluid.
    pub wall_area: Vec<f64>,
    /// Fluid volume (m³).
    pub fluid_volume: f64,
    /// Cells of the bodies kept as a solid ([`cut_layered_both`]), those of
    /// their layers apart.
    pub solid_cells: usize,
    /// Cells of the layers inside the solid bodies.
    pub solid_layer_cells: usize,
    /// Fraction of the surface of the solid bodies with layers inside.
    pub solid_covered: f64,
    /// Fraction of it where they have at least 95 % of their full depth.
    pub solid_full: f64,
    /// Cells of the cut that went into a solid neighbour.
    pub solid_merged: usize,
    /// Small ones that found no neighbour.
    pub solid_merge_failed: usize,
    /// Volume of each solid body (m³).
    pub solid_volume: Vec<f64>,
    /// Largest |Σ S| of a cell over its largest face.
    pub max_closure: f64,
    /// Faces with d · S ≤ 0 left (zero on a usable mesh).
    pub bad_faces: usize,
    /// Cells that do not close or with a volume that is not positive (zero
    /// on a usable mesh).
    pub bad_cells: usize,
}

/// The result of [`cut_layered`].
#[derive(Debug, Clone)]
pub struct LayeredMesh {
    /// The mesh: first the cells of the cut background, then the layer
    /// cells, column by column from the wall outward; the boundaries as for
    /// [`crate::cut::cut`].
    pub mesh: Mesh,
    /// Cells of the cut background, `0..n_background`.
    pub n_background: usize,
    /// Cell of the input mesh each cell comes from: for a layer cell that
    /// of the cut cell above its column.
    pub parent: Vec<u32>,
    /// The input cells in every cell of the cut background.
    pub covers: Vec<Vec<u32>>,
    /// Layer of every cell, counted from the wall (0: background).
    pub layer: Vec<u16>,
    /// The body a cell belongs to as a solid ([`cut_layered_both`]), `None`
    /// for the fluid.
    pub solid: Vec<Option<u32>>,
    /// The report.
    pub report: LayerReport,
}

/// Cuts `mesh` a stack of layers away from the wall of `body` and fills the
/// space with the layers. `names` are the wall boundaries, one per body
/// ([`ImplicitBody::patch`]).
pub fn cut_layered(
    mesh: &Mesh,
    body: &dyn WallBody,
    names: &[String],
    opt: &LayerOptions,
) -> Result<LayeredMesh, String> {
    cut_layered_both(mesh, body, names, &[], opt)
}

/// [`cut_layered`] that keeps the inside of the bodies with `solid[k]` as
/// cells of their own zone, named by the body, for conjugate heat transfer.
/// The background is cut both ways at the outer
/// surface ([`cut_both`]); the solid cells then sink with the feet of the
/// columns to the wall (`solid`), so that every wall face of a layer cell is
/// the face of a solid cell too. With [`LayerOptions::solid_count`] the
/// columns go on inside the body (`inner`). The body has no wall boundary.
pub fn cut_layered_both(
    mesh: &Mesh,
    body: &dyn WallBody,
    names: &[String],
    solid: &[bool],
    opt: &LayerOptions,
) -> Result<LayeredMesh, String> {
    opt.check()?;
    let both = solid.iter().any(|&s| s);
    let rims = body.rims();
    let full = opt.thickness();
    let mut th = thickness::rooms(mesh, body, full, opt);
    let limited = th.limits();
    let geo0 = Geometry::compute(mesh);
    let width = cell_width(mesh, body).unwrap_or(full);
    let mut retreat = Retreat {
        width,
        least: (opt.min_thickness * full).max(thickness::LOWEST * width),
        rounds: opt.rounds,
        failed: Vec::new(),
        less: &LESS,
    };
    let copt = CutOptions {
        min_fraction: opt.min_fraction,
        // (on the walls without layers)
        wall_point: true,
        face_point: true,
    };
    // the layers inside the bodies kept as a solid
    let iopt = LayerOptions {
        first_height: opt.solid_first_height,
        count: opt.solid_count,
        keep_first: 0,
        core_cells: CORE,
        slope: SLOPE,
        min_thickness: 0.05,
        ..*opt
    };
    let inwards = both && opt.solid_count > 0;
    let mut depth = if inwards {
        iopt.check()?;
        thickness::rooms(mesh, &inner::Inside(body), iopt.thickness(), &iopt)
    } else {
        th.clone()
    };
    let fractions = iopt.fractions();
    let mut back_inside = Retreat {
        width,
        least: 0.05 * iopt.thickness(),
        rounds: opt.rounds,
        failed: Vec::new(),
        less: &LESS_INSIDE,
    };
    let nodes = std::sync::OnceLock::new();
    let mut calm = columns::Calm::new(opt.rounds);
    let mut round = 0;
    let mut search = Search::default();
    let (c, g, bad_faces, bad_cells) = loop {
        if search.done
            && let Some((_, (c, g))) = search.best.take()
        {
            break (c, g, 0, 0);
        }
        round += 1;
        let outer = OffsetBody {
            body,
            thickness: &th,
            nodes: &nodes,
        };
        let mut c = cut_both(mesh, &outer, names, solid, &copt)?;
        if both {
            c.mesh = open(&c.mesh, c.n_fluid, names, solid)?;
        }
        let first_wall = c.mesh.boundaries.len() - names.len();
        let volume: Vec<f64> = c
            .parent
            .iter()
            .map(|&p| geo0.cell_volume[p as usize])
            .collect();
        let below = both.then_some(solid::Below {
            boundary: first_wall - 1,
            n_fluid: c.n_fluid,
            volume: &volume,
            kept: solid,
            inner: inwards.then_some(inner::Stack {
                depth: &depth,
                fractions: &fractions,
            }),
        });
        if let Some(m) = columns::close_gaps(&c.mesh, first_wall)? {
            c.mesh = m;
        }
        if !rims.is_empty() {
            c.mesh = rims::split(&c.mesh, body, &rims, first_wall)?;
        }
        let size =
            |cell: usize, n: [f64; 3]| columns::shadow(mesh, &geo0, c.parent[cell] as usize, n);
        let outside = std::mem::take(&mut c.mesh);
        let mut g = match columns::grow(
            outside,
            body,
            first_wall,
            below.as_ref(),
            &th,
            (opt, &calm),
            &size,
        ) {
            Ok(g) => g,
            // (the best mesh is there already)
            Err(_) if search.best.is_some() => {
                search.done = true;
                continue;
            }
            Err(f) if f.places.is_empty() || round >= opt.rounds => return Err(f.what),
            Err(mut f) => {
                calm.tangled = false;
                let mut new = Vec::new();
                f.places
                    .retain(|&(x, r)| !calm.new_at(round, x, r, &mut new));
                calm.add(new);
                if f.places.is_empty() {
                    continue;
                }
                if !f.inside {
                    let failed = f
                        .places
                        .iter()
                        .map(|&(x, r)| place(body, x, th.at(x), r))
                        .collect();
                    if retreat.back(&mut th, failed, round) {
                        continue;
                    }
                    return Err(f.what);
                }
                let failed: Vec<Failure> = f
                    .places
                    .iter()
                    .map(|&(x, r)| {
                        let (at, up) = under(body, x);
                        let t = depth.at(at);
                        Failure { at, up, t, r }
                    })
                    .collect();
                if back_inside.back(&mut depth, failed, round) {
                    continue;
                }
                return Err(f.what);
            }
        };
        let n_background = g.origin.len();
        // (a little more than the whole input cell: a merged one is longer
        // than the place that fails)
        let origin = g.origin.clone();
        let around = |i: usize| {
            let k = c.parent[origin[i] as usize] as usize;
            let x: Vec<[f64; 3]> = mesh
                .cell_face_iter(k)
                .flat_map(|(f, _)| mesh.face(f))
                .map(|&i| sub(mesh.points[i as usize], geo0.cell_centroid[k]))
                .collect();
            scale(thickness::longest(&x), 2.4)
        };
        let mut faults = check(&g, &g.geo, n_background, &around);
        calm.tangled = faults.none();
        if faults.none() {
            // only tangled cells are left
            let left = take_apart(&mut g, &|g| check(g, &g.geo, n_background, &around))?;
            if !opt.untangle || left.is_empty() {
                break (c, g, 0, 0);
            }
            faults.add(&g, n_background, &around, &left);
            if search.best.as_ref().is_none_or(|b| left.len() < b.0) {
                search.best = Some((left.len(), (c.clone(), g.clone())));
            }
        }
        if search.best.is_some() {
            search.rounds += 1;
            if search.rounds > TANGLED {
                search.done = true;
                continue;
            }
        }
        let Faults {
            faces: bad_faces,
            cells: bad_cells,
            cols,
            mut bare,
            stacks,
            ..
        } = faults;
        if (round < opt.rounds || search.best.is_some())
            && !(cols.is_empty() && bare.is_empty() && stacks.is_empty())
        {
            let mut new = Vec::new();
            let mut failed: Vec<Failure> = stacks
                .iter()
                .map(|&k| {
                    let (at, up, t, r) = g.inner_feet[k as usize];
                    Failure { at, up, t, r }
                })
                .collect();
            // (stacks inside a body: both at once, few of them have a fault for
            // that reason)
            for f in &failed {
                calm.new_at(round, f.at, scale(f.r, WIDER), &mut new);
            }
            bare.retain(|&(x, r)| !calm.new_at(round, x, r, &mut new));
            // (a solid cell of the cut: the stack inside above it first)
            if inwards {
                bare.retain(|&(x, r)| {
                    let (at, up) = under(body, x);
                    let t = depth.at(at);
                    let own = body.value(x) < 0.0 && t > 0.0;
                    if own {
                        let r = scale(r, 0.4);
                        failed.push(Failure { at, up, t, r });
                    }
                    !own
                });
            }
            let mut again = !failed.is_empty() && back_inside.back(&mut depth, failed, round);
            // (a face of the cut itself: the stack below it, if there is one)
            let mut failed: Vec<Failure> = bare
                .iter()
                .map(|&(x, r)| place(body, x, th.at(x), r))
                .collect();
            failed.extend(cols.iter().filter_map(|&k| {
                let (at, up, t) = g.feet[k as usize];
                let r = g.reach[k as usize];
                let top = add(at, scale(up, t));
                (!calm.new_at(round, top, scale(r, WIDER), &mut new)).then_some(Failure {
                    at,
                    up,
                    t,
                    r,
                })
            }));
            again |= !failed.is_empty() && retreat.back(&mut th, failed, round);
            again |= !new.is_empty();
            calm.add(new);
            if again {
                continue;
            }
        }
        if search.best.is_some() {
            search.done = true;
            continue;
        }
        break (c, g, bad_faces, bad_cells);
    };
    let n_background = g.origin.len();
    let geo = &g.geo;
    let mut parent: Vec<u32> = g.origin.iter().map(|&i| c.parent[i as usize]).collect();
    let mut covers: Vec<Vec<u32>> = g
        .origin
        .iter()
        .map(|&i| c.covers[i as usize].clone())
        .collect();
    for (i, others) in g.merged.iter().flatten() {
        let v = &mut covers[*i as usize];
        v.extend(others.iter().flat_map(|&o| &c.covers[o as usize]));
        v.sort_unstable();
        v.dedup();
    }
    for i in n_background..g.mesh.n_cells {
        parent.push(parent[g.above[i] as usize]);
    }
    // (the cells of a solid body are in the zone with its name)
    let mut inside: Vec<Option<u32>> = vec![None; g.mesh.n_cells];
    let in_body = |i: usize| match g.origin.get(i) {
        Some(&o) => o as usize >= c.n_fluid,
        None => i >= g.inner_start,
    };
    for i in (0..g.mesh.n_cells).filter(|&i| in_body(i)) {
        let z = &g.mesh.zones[g.mesh.cell_zone[i] as usize];
        inside[i] = names.iter().position(|n| n == z).map(|k| k as u32);
    }
    let mut volume = vec![0.0; names.len()];
    let mut fluid = 0.0;
    for (i, s) in inside.iter().enumerate() {
        match s {
            Some(k) => volume[*k as usize] += geo.cell_volume[i],
            None => fluid += geo.cell_volume[i],
        }
    }
    let mut report = LayerReport {
        columns: g.report.columns,
        cells: g.inner_start - n_background,
        solid_layer_cells: g.mesh.n_cells - g.inner_start,
        wedges: g.report.wedges,
        split: g.report.split,
        cleft: g.report.cleft,
        joined: g.report.joined,
        inner_corners: g.report.inner_corners,
        chamfered: g.report.chamfered,
        bare: g.report.flat_tops,
        limited,
        rounds: round,
        fluid_volume: fluid,
        solid_cells: inside[..n_background].iter().flatten().count(),
        solid_merged: g.report.solid_merged,
        solid_merge_failed: g.report.solid_failed,
        solid_volume: volume,
        bad_faces,
        bad_cells,
        cut: c.report,
        ..LayerReport::default()
    };
    let depths = (full, iopt.thickness());
    measure(&g, geo, names, &inside, depths, &mut report);
    Ok(LayeredMesh {
        n_background,
        mesh: g.mesh,
        parent,
        covers,
        layer: g.layer,
        solid: inside,
        report,
    })
}

/// The cut both ways opened at the outer surface: every face between a
/// fluid and a solid cell becomes two boundary faces, that of the fluid
/// cell on the wall of the body and that of the solid cell on a boundary
/// before the walls. The points stay common to both.
fn open(mesh: &Mesh, n_fluid: usize, names: &[String], solid: &[bool]) -> Result<Mesh, String> {
    const SIDE: &str = "the solid side of the outer surface";
    let mut b = MeshBuilder::new(mesh.points.clone(), mesh.n_cells);
    b.allow_shared_pairs();
    b.set_zones(mesh.zones.clone(), mesh.cell_zone.clone());
    for bd in &mesh.boundaries {
        if !names.contains(&bd.name) {
            b.declare_boundary(&bd.name);
        }
    }
    b.declare_boundary(SIDE);
    for n in names {
        b.declare_boundary(n);
    }
    let ni = mesh.n_interior_faces();
    for f in 0..mesh.n_faces() {
        let r = mesh.face(f);
        let o = mesh.owner[f];
        if f >= ni {
            let k = mesh.boundary_of(f).ok_or("a face without a boundary")?;
            b.add_boundary(r, o, &mesh.boundaries[k].name);
            continue;
        }
        let n = mesh.neighbour[f];
        let inside = |c: u32| c as usize >= n_fluid;
        if inside(o) == inside(n) {
            b.add_interior(r, o, n);
            continue;
        }
        let mut back = r.to_vec();
        back.reverse();
        // (the face is turned from its owner to its neighbour)
        let (out, inn, fluid, s) = if inside(n) {
            (r, back.as_slice(), o, n)
        } else {
            (back.as_slice(), r, n, o)
        };
        let zone = &mesh.zones[mesh.cell_zone[s as usize] as usize];
        let name = names
            .iter()
            .zip(solid)
            .find(|(n, k)| **k && *n == zone)
            .ok_or("a solid cell outside the bodies")?
            .0;
        b.add_boundary(out, fluid, name);
        b.add_boundary(inn, s, SIDE);
    }
    b.finish()
}

/// Most rounds in which columns with a tangled cell are built another way.
const TANGLED: usize = 6;

/// The search for a mesh without tangled cells among those without a fault
/// ([`LayerOptions::untangle`]).
#[derive(Default)]
struct Search {
    /// The fewest tangled cells so far, with the cut and its columns.
    best: Option<(usize, (crate::cut::CutMesh, columns::Grown))>,
    rounds: usize,
    /// The best mesh is taken.
    done: bool,
}

/// Times the faces of tangled cells are taken apart, each time without those
/// whose pieces had a fault.
const APART: usize = 4;

/// Takes the faces of the tangled cells of `g` apart, where the pieces make
/// no fault in `check`, and returns the cells that stay tangled.
fn take_apart(
    g: &mut columns::Grown,
    check: &dyn Fn(&columns::Grown) -> Faults,
) -> Result<Vec<usize>, String> {
    let bad = crate::untangle::tangled(&g.mesh, &g.geo);
    let mut whole = std::collections::HashSet::new();
    for _ in 0..APART {
        if bad.is_empty() {
            break;
        }
        let u = crate::untangle::untangle(&g.mesh, &g.geo, &bad, &whole)?;
        let Some(m) = u.mesh else { break };
        let geo = Geometry::compute(&m);
        let old = (
            std::mem::replace(&mut g.mesh, m),
            std::mem::replace(&mut g.geo, geo),
        );
        let now = check(g);
        if now.none() {
            return Ok(u.left);
        }
        // (the faces of the cells with a fault stay whole)
        let n = whole.len();
        for c in now.at {
            whole.extend(old.0.cell_face_iter(c).map(|(f, _)| f));
        }
        (g.mesh, g.geo) = old;
        if whole.len() == n {
            break;
        }
    }
    Ok(bad)
}

/// Background cells of a solid body to keep between the layers of two of its
/// sides.
const CORE: f64 = 1.0;

/// Largest slope of the depth of the layers inside a solid body along the
/// wall. Steeper than outside: where a stack fails at a corner of the body a
/// flatter one takes the layers from half of its surface.
const SLOPE: f64 = 0.5;

/// A place where a column fails.
#[derive(Debug, Clone, Copy)]
struct Failure {
    /// Its foot.
    at: [f64; 3],
    /// Direction of the stack.
    up: [f64; 3],
    /// Height of the stack (0: a bare wall).
    t: f64,
    /// Half its extent along x, y and z.
    r: [f64; 3],
}

/// The wall point next to `x`, a point inside a body, and the direction from
/// it into the body.
fn under(body: &dyn WallBody, x: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let f = body.closest(x);
    f.map_or((x, [0.0; 3]), |f| (f.point, scale(f.normal, -1.0)))
}

/// The failure at the point `x` over the wall.
fn place(body: &dyn WallBody, x: [f64; 3], t: f64, r: [f64; 3]) -> Failure {
    let (at, up) = match body.closest(x) {
        Some(f) => {
            let d = sub(x, f.point);
            let l = norm(d);
            let up = if l > 1e-3 * norm(r) && body.value(x) > 0.0 {
                scale(d, 1.0 / l)
            } else {
                f.normal
            };
            (f.point, up)
        }
        None => (x, [0.0; 3]),
    };
    Failure { at, up, t, r }
}

/// Makes the stacks thinner where columns fail.
struct Retreat {
    /// Width of the background cells at the wall.
    width: f64,
    /// Lower stacks are left out.
    least: f64,
    /// Most rounds.
    rounds: usize,
    /// The places of every round so far.
    failed: Vec<Vec<Failure>>,
    /// The part of the stack that stays the first, the second … time a place
    /// fails.
    less: &'static [f64],
}

/// [`Retreat::less`] of the stacks outside and of those inside a solid body.
const LESS: [f64; 10] = [0.95, 0.9, 0.85, 0.8, 0.75, 0.7, 0.65, 0.6, 0.5, 0.4];
const LESS_INSIDE: [f64; 3] = [0.7, 0.4, 0.2];

impl Retreat {
    /// Thinner stacks at the places of this round: a little the first time a
    /// place fails, since the cut then meets the background elsewhere; none
    /// where it has failed in many rounds, and in the last rounds, over a
    /// neighbourhood that grows: between a bare wall and a full stack the
    /// stack needs some width.
    /// Whether anything changed.
    fn back(&mut self, th: &mut thickness::Thickness, failed: Vec<Failure>, round: usize) -> bool {
        const LAST: usize = 4;
        // how many rounds the last ones have gone on
        let end = (round + LAST + 1).saturating_sub(self.rounds);
        let mut changed = false;
        let less = self.less;
        for &Failure { at, up, t, r } in &failed {
            // (a column that leans over an edge is longer than the stack is
            // thick there)
            let t = t.min(th.at(add(at, scale(up, t))));
            let near = |q: &Failure| {
                let d = sub(at, q.at);
                (0..3).all(|i| d[i].abs() <= r[i].max(q.r[i]).max(0.5 * self.width))
            };
            let before = self.failed.iter().filter(|v| v.iter().any(near)).count();
            changed = true;
            if t <= 0.0 {
                th.limit(at, up, 0.0, scale(r, 1.5 + 0.5 * before as f64));
            } else if end == 0 && before < less.len() && less[before] * t >= self.least {
                th.limit(at, up, less[before] * t, r);
            } else {
                let more = end.max((before + 1).saturating_sub(less.len()));
                let wide = r.map(|r| r.max(0.6 * self.width) * (more + 1) as f64);
                th.limit(at, up, 0.0, wide);
            }
        }
        self.failed.push(failed);
        changed
    }
}

/// The columns next to a faulty one are left as they come too: its extent
/// times this.
const WIDER: f64 = 2.0;

/// What the discretisation refuses.
struct Faults {
    /// The cells they are at.
    at: Vec<usize>,
    /// Number of faces and of cells.
    faces: usize,
    cells: usize,
    /// The columns they belong to.
    cols: Vec<u32>,
    /// The places (centre, extent along x, y and z) of those that touch no
    /// layer.
    bare: Vec<([f64; 3], [f64; 3])>,
    /// The stacks inside solid bodies they belong to.
    stacks: Vec<u32>,
}

impl Faults {
    fn none(&self) -> bool {
        self.cols.is_empty() && self.bare.is_empty() && self.stacks.is_empty()
    }

    /// The columns of the cells `more` too.
    fn add(
        &mut self,
        g: &columns::Grown,
        n_background: usize,
        around: &dyn Fn(usize) -> [f64; 3],
        more: &[usize],
    ) {
        let count = (g.mesh.n_cells - g.inner_start) / g.inner_feet.len().max(1);
        for &c in more {
            if c >= g.inner_start {
                self.stacks
                    .push(((c - g.inner_start) / count.max(1)) as u32);
            } else if c < n_background {
                self.bare.push((g.geo.cell_centroid[c], around(c)));
            } else if g.column[c] != u32::MAX {
                self.cols.push(g.column[c]);
            }
        }
        for v in [&mut self.cols, &mut self.stacks] {
            v.sort_unstable();
            v.dedup();
        }
    }
}

/// What the discretisation would refuse. `around` gives the extent of the
/// place at a background cell.
fn check(
    g: &columns::Grown,
    geo: &Geometry,
    n_background: usize,
    around: &dyn Fn(usize) -> [f64; 3],
) -> Faults {
    let m = &g.mesh;
    let ni = m.n_interior_faces();
    let first_layer = |f: usize| {
        m.owner[f] as usize >= n_background || (f < ni && m.neighbour[f] as usize >= n_background)
    };
    let solid = |c: usize| c >= g.solid_start && c < n_background;
    let behind = crate::quality::behind_centres(m, geo, &|c| solid(c) || c >= g.inner_start);
    let bad: Vec<usize> = (0..m.n_faces())
        .into_par_iter()
        .filter(|&f| {
            if behind.binary_search(&f).is_ok() {
                return true;
            }
            if !first_layer(f) {
                return !crate::cut::face_ok(m, geo, f);
            }
            let mut s = geo.face_area[f];
            let o = m.owner[f] as usize;
            if f < ni {
                // the faces of one pair of cells are one face to the
                // discretisation
                let same = |g: usize| m.owner[g] == m.owner[f] && m.neighbour[g] == m.neighbour[f];
                let mut g = f;
                while g > 0 && same(g - 1) {
                    g -= 1;
                    s = add(s, geo.face_area[g]);
                }
                g = f + 1;
                while g < ni && same(g) {
                    s = add(s, geo.face_area[g]);
                    g += 1;
                }
            }
            let d = if f < ni {
                sub(
                    geo.cell_centroid[m.neighbour[f] as usize],
                    geo.cell_centroid[o],
                )
            } else {
                sub(geo.face_centroid[f], geo.cell_centroid[o])
            };
            let v = dot(d, s);
            // (a solid cell may touch a stack with a sliver, as in a cut)
            let least = if solid(o) || (f < ni && solid(m.neighbour[f] as usize)) {
                0.0
            } else {
                1e-3
            };
            v.is_nan() || v <= least * norm(d) * norm(s)
        })
        .collect();
    let mut cells: Vec<usize> = (0..m.n_cells)
        .filter(|&c| geo.cell_volume[c].is_nan() || geo.cell_volume[c] <= 0.0)
        .collect();
    let mut cols: Vec<u32> = Vec::new();
    let mut bare = Vec::new();
    let mut stacks: Vec<u32> = Vec::new();
    // the stack inside a body a cell belongs to
    let count = (m.n_cells - g.inner_start) / g.inner_feet.len().max(1);
    let stack = |c: usize| {
        let i = c.checked_sub(g.inner_start)?;
        Some((i / count.max(1)) as u32)
    };
    for &f in &bad {
        let o = stack(m.owner[f] as usize);
        let n = m.neighbour.get(f).filter(|_| f < ni);
        let n = n.and_then(|&n| stack(n as usize));
        if o.is_some() || n.is_some() {
            stacks.extend(o.into_iter().chain(n));
            continue;
        }
        if !first_layer(f) {
            let c = m.owner[f] as usize;
            bare.push((geo.face_centroid[f], around(c)));
            continue;
        }
        cols.push(g.column[m.owner[f] as usize]);
        if f < ni {
            cols.push(g.column[m.neighbour[f] as usize]);
        }
    }
    // cells whose faces do not close, edge by edge: the feet of the column
    // cross
    cells.par_extend((0..m.n_cells).into_par_iter().filter(|&c| {
        let mut e: Vec<(u32, u32)> = Vec::new();
        for (f, nb) in m.cell_face_iter(c) {
            let r = m.face(f);
            for i in 0..r.len() {
                let (u, v) = (r[i], r[(i + 1) % r.len()]);
                e.push(if nb { (v, u) } else { (u, v) });
            }
        }
        // (with solid cells a cell may be pinched along a line: the wall
        // pieces round a sharp edge close one by one)
        crate::mesh::open_edge(&mut e).is_some()
            || (g.merged.is_none() && e.windows(2).any(|w| w[0] == w[1]))
    }));
    cells.sort_unstable();
    cells.dedup();
    for &c in &cells {
        if let Some(k) = stack(c) {
            stacks.push(k);
        } else if c < n_background {
            bare.push((geo.cell_centroid[c], around(c)));
        } else {
            cols.push(g.column[c]);
        }
    }
    cols.retain(|&c| c != u32::MAX);
    cols.sort_unstable();
    cols.dedup();
    stacks.sort_unstable();
    stacks.dedup();
    let at = (bad.iter())
        .flat_map(|&f| [Some(&m.owner[f]), m.neighbour.get(f).filter(|_| f < ni)])
        .flatten()
        .map(|&c| c as usize)
        .chain(cells.iter().copied())
        .collect();
    Faults {
        at,
        faces: bad.len(),
        cells: cells.len(),
        cols,
        bare,
        stacks,
    }
}

/// Areas, heights and closure of the final mesh.
fn measure(
    g: &columns::Grown,
    geo: &Geometry,
    names: &[String],
    inside: &[Option<u32>],
    (full, inside_full): (f64, f64),
    r: &mut LayerReport,
) {
    let m = &g.mesh;
    let (mut all, mut with, mut whole, mut bent) = (0.0, 0.0, 0.0, 0.0);
    let (mut hmin, mut hsum) = (f64::INFINITY, 0.0);
    // the faces between the fluid and the bodies kept as solid cells
    let mut between: Vec<Vec<usize>> = vec![Vec::new(); names.len()];
    for f in 0..m.n_interior_faces() {
        match (inside[m.owner[f] as usize], inside[m.neighbour[f] as usize]) {
            (Some(k), None) | (None, Some(k)) => between[k as usize].push(f),
            _ => {}
        }
    }
    // the layers inside
    let count = (m.n_cells - g.inner_start) / g.inner_feet.len().max(1);
    let (mut own, mut some, mut deep) = (0.0, 0.0, 0.0);
    for &f in between.iter().flatten() {
        let a = norm(geo.face_area[f]);
        own += a;
        let n = [m.owner[f], m.neighbour[f]].map(|c| c as usize);
        let Some(i) = n.into_iter().find(|&c| c >= g.inner_start) else {
            continue;
        };
        some += a;
        if g.inner_feet[(i - g.inner_start) / count.max(1)].2 >= 0.95 * inside_full {
            deep += a;
        }
    }
    if own > 0.0 {
        r.solid_covered = some / own;
        r.solid_full = deep / own;
    }
    for (name, own) in names.iter().zip(between) {
        let mut area = 0.0;
        let wall = m.boundary(name).map_or(0..0, |b| b.range());
        for f in wall.chain(own) {
            let a = norm(geo.face_area[f]);
            area += a;
            let c = match m.neighbour.get(f) {
                Some(&n) if inside[m.owner[f] as usize].is_some() => n,
                _ => m.owner[f],
            } as usize;
            if g.layer[c] == 1 {
                with += a;
                let col = g.column[c] as usize;
                if g.feet[col].2 >= 0.95 * full {
                    whole += a;
                }
                let d = sub(geo.cell_centroid[c], geo.face_centroid[f]);
                let h = 2.0 * dot(d, geo.face_area[f]).abs() / a;
                hmin = hmin.min(h);
                hsum += h * a;
                // the side faces towards the first cells of other columns
                let off = m
                    .cell_face_iter(c)
                    .filter(|&(s, _)| {
                        m.neighbour.get(s).is_some_and(|&n| {
                            let o = if n as usize == c { m.owner[s] } else { n };
                            g.layer[o as usize] == 1
                        })
                    })
                    .map(|(s, _)| {
                        let e = sub(geo.face_centroid[s], geo.cell_centroid[c]);
                        dot(e, geo.face_area[f]).abs() / a
                    })
                    .fold(0.0, f64::max);
                if off > 0.5 * h {
                    bent += a;
                }
            }
        }
        all += area;
        r.wall_area.push(area);
    }
    if with > 0.0 {
        r.first_height = (hmin, hsum / with);
        r.bent = bent / with;
    }
    if all > 0.0 {
        r.covered = with / all;
        r.full = whole / all;
    }
    r.max_closure = (0..m.n_cells)
        .map(|c| {
            let largest = m
                .cell_face_iter(c)
                .map(|(f, _)| norm(geo.face_area[f]))
                .fold(0.0, f64::max);
            norm(geo.closure(m, c)) / largest
        })
        .fold(0.0, f64::max);
}
