//! Gap width per triangle and funnels (HEAL-05, HEAL-06).
//!
//! The width of the fluid in front of a triangle is the distance along
//! its inward normal to the first triangle that faces it (within
//! `facing_deg` of opposite): the shape diameter function of Shapira,
//! Shamir and Cohen-Or, "Consistent mesh partitioning and skeletonisation
//! using the shape diameter function" (Visual Computer 2008), measured on
//! the fluid side and, by default, with the one central ray that the gap
//! capping uses (`cap_gaps` measures with this same code), so a width map
//! and the caps agree. With `cone_rays` the paper's cone is used: rays
//! within `cone_deg` of the normal, the median of their facing hits.
//!
//! A **funnel** is a place beside a cap or a resolved ring where the
//! width stays under `cells` local cells: the mesh will need cells
//! smaller than that or will be poor there, so a view marks it before
//! meshing. Its length runs along the gap: the longest extent along the
//! directions in which the walls' normals hardly spread (the axis of a
//! ring round a stem; the long side of a flat slot), as the cap finds a
//! groove's axis.

use crate::bvh::Bvh;
use crate::heal::{Control, HealError, bounds_of};
use crate::surface::{CellSize, NONE, Point, Surface, add, cross, dot, norm, scale, sub};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct GapOptions {
    /// Rays reach this far (absolute); a triangle with nothing facing it
    /// within reach has no width (infinite).
    pub reach: f64,
    /// A hit counts when its normal is within this angle of opposite.
    pub facing_deg: f64,
    /// Extra rays on a cone around the normal (0: the central ray only).
    pub cone_rays: usize,
    /// The cone's half angle in degrees.
    pub cone_deg: f64,
}

impl Default for GapOptions {
    fn default() -> Self {
        Self {
            reach: f64::INFINITY,
            facing_deg: 30.0,
            cone_rays: 0,
            cone_deg: 30.0,
        }
    }
}

/// The gap width of every triangle, kept with what it takes to update
/// it after points move.
pub struct GapWidth {
    /// The width in front of every triangle; infinite where nothing faces
    /// it within reach.
    pub width: Vec<f64>,
    /// The triangle across (the central ray's hit), or [`NONE`].
    pub across: Vec<u32>,
    pub options: GapOptions,
    /// 1 when the surface's normals point out of the body, -1 when in.
    pub outward: f64,
    bvh: Bvh,
}

impl GapWidth {
    /// Measures every triangle.
    pub fn new(
        surface: &Surface,
        options: &GapOptions,
        control: Control<'_>,
    ) -> Result<Self, HealError> {
        let outward = if surface.signed_volume() < 0.0 {
            -1.0
        } else {
            1.0
        };
        let n = surface.triangles.len();
        let mut g = Self {
            width: vec![f64::INFINITY; n],
            across: vec![NONE; n],
            options: *options,
            outward,
            bvh: Bvh::new(surface),
        };
        for start in (0..n).step_by(1 << 16) {
            control.step(start as f64 / n.max(1) as f64)?;
            for t in start..(start + (1 << 16)).min(n) {
                g.measure(surface, t);
            }
        }
        control.step(1.0)?;
        Ok(g)
    }

    /// Measures again after the given points moved (the same triangles):
    /// the tree is refitted and every triangle whose ray may now end
    /// elsewhere (within reach of a moved triangle) is measured again.
    pub fn update(&mut self, surface: &Surface, moved: &[u32]) {
        if moved.is_empty() {
            return;
        }
        self.bvh.refit(&surface.points, &surface.triangles);
        let mut is_moved = vec![false; surface.points.len()];
        for &p in moved {
            if let Some(m) = is_moved.get_mut(p as usize) {
                *m = true;
            }
        }
        let touched: Vec<usize> = (0..surface.triangles.len())
            .filter(|&t| surface.triangles[t].iter().any(|&v| is_moved[v as usize]))
            .collect();
        let bounds = bounds_of(
            &surface.points,
            touched.iter().flat_map(|&t| surface.triangles[t]),
        );
        let reach = self.options.reach;
        let pad = if reach.is_finite() {
            reach
        } else {
            f64::INFINITY
        };
        for t in 0..surface.triangles.len() {
            let c = surface.centroid(t);
            let near = (0..3).all(|k| c[k] >= bounds[0][k] - pad && c[k] <= bounds[1][k] + pad);
            if near {
                self.measure(surface, t);
            }
        }
    }

    fn measure(&mut self, surface: &Surface, t: usize) {
        self.width[t] = f64::INFINITY;
        self.across[t] = NONE;
        if surface.areas[t] <= 0.0 {
            return;
        }
        let o = &self.options;
        let cos_facing = -o.facing_deg.to_radians().cos();
        let n = scale(surface.normals[t], -self.outward);
        let c = surface.centroid(t);
        let hit = |dir: Point| {
            self.bvh
                .nearest(surface, c, dir, o.reach, t as u32)
                .filter(|&(_, s)| {
                    dot(surface.normals[t], surface.normals[s as usize]) <= cos_facing
                })
        };
        let central = hit(n);
        if let Some((d, s)) = central {
            self.width[t] = d;
            self.across[t] = s;
        }
        if o.cone_rays == 0 {
            return;
        }
        // the cone: rays at cone_deg round the normal, the median of the
        // facing hits (the central one included)
        let a = if n[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let u = cross(n, a);
        let u = scale(u, 1.0 / norm(u));
        let v = cross(n, u);
        let (sin, cos) = o.cone_deg.to_radians().sin_cos();
        let mut hits: Vec<f64> = central.map(|h| h.0).into_iter().collect();
        for k in 0..o.cone_rays {
            let phi = std::f64::consts::TAU * k as f64 / o.cone_rays as f64;
            let dir = add(
                scale(n, cos),
                add(scale(u, sin * phi.cos()), scale(v, sin * phi.sin())),
            );
            if let Some((d, _)) = hit(dir) {
                // the distance across, not along the slanted ray
                hits.push(d * cos);
            }
        }
        if hits.is_empty() {
            return;
        }
        hits.sort_by(f64::total_cmp);
        self.width[t] = hits[hits.len() / 2];
    }
}

/// A place where the gap stays narrower than `cells` local cells beside
/// a cap or a resolved ring.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Funnel {
    /// Its thinnest place, in the middle of the gap.
    pub at: Point,
    pub bounds: [Point; 2],
    /// Its smallest width.
    pub width: f64,
    /// Its length along the gap.
    pub length: f64,
    /// The local cell size there.
    pub cell: f64,
    /// Its triangles (the walls on both sides).
    pub triangles: Vec<u32>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct FunnelOptions {
    /// A funnel is narrower than this many local cells.
    pub cells: f64,
    /// It starts within this many local cells of a seed point.
    pub near_cells: f64,
}

impl Default for FunnelOptions {
    fn default() -> Self {
        Self {
            cells: 2.0,
            near_cells: 2.0,
        }
    }
}

/// The funnels that start beside the seed points (the points of caps,
/// [`crate::Capped::cap_points`], and of resolved rings,
/// [`ring_points`]): triangles narrower than `cells` local cells, joined
/// where they touch or face each other, starting within `near_cells` of a
/// seed.
pub fn funnels(
    surface: &Surface,
    gap: &GapWidth,
    size: CellSize<'_>,
    seeds: &[Point],
    options: &FunnelOptions,
) -> Vec<Funnel> {
    let n = surface.triangles.len();
    let h: Vec<f64> = surface
        .triangles
        .iter()
        .map(|&t| size.at_triangle(t))
        .collect();
    let thin: Vec<bool> = (0..n)
        .map(|t| gap.width[t] < options.cells * h[t])
        .collect();
    // seeds on a grid of the largest reach
    let reach = (0..n)
        .filter(|&t| thin[t])
        .map(|t| options.near_cells * h[t])
        .fold(0.0f64, f64::max);
    if reach <= 0.0 || seeds.is_empty() {
        return Vec::new();
    }
    let key = |p: Point| p.map(|c| (c / reach).floor() as i64);
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (i, &p) in seeds.iter().enumerate() {
        grid.entry(key(p)).or_default().push(i);
    }
    let near_seed = |t: usize| {
        let c = surface.centroid(t);
        let k = key(c);
        let r = options.near_cells * h[t];
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(list) = grid.get(&[k[0] + dx, k[1] + dy, k[2] + dz])
                        && list.iter().any(|&i| norm(sub(seeds[i], c)) <= r)
                    {
                        return true;
                    }
                }
            }
        }
        false
    };
    // thin triangles joined through shared points and across the gap
    let mut by_point: Vec<Vec<u32>> = vec![Vec::new(); surface.points.len()];
    for (t, tri) in surface.triangles.iter().enumerate() {
        if thin[t] {
            for &v in tri {
                by_point[v as usize].push(t as u32);
            }
        }
    }
    let mut zone = vec![NONE; n];
    let mut out = Vec::new();
    for start in 0..n {
        if !thin[start] || zone[start] != NONE || !near_seed(start) {
            continue;
        }
        let id = out.len() as u32;
        let mut members = vec![start as u32];
        zone[start] = id;
        let mut k = 0;
        while k < members.len() {
            let t = members[k] as usize;
            k += 1;
            let mut next: Vec<u32> = surface.triangles[t]
                .iter()
                .flat_map(|&v| by_point[v as usize].iter().copied())
                .collect();
            if gap.across[t] != NONE && thin[gap.across[t] as usize] {
                next.push(gap.across[t]);
            }
            for s in next {
                if zone[s as usize] == NONE {
                    zone[s as usize] = id;
                    members.push(s);
                }
            }
        }
        members.sort_unstable();
        let thinnest = members
            .iter()
            .copied()
            .min_by(|&a, &b| gap.width[a as usize].total_cmp(&gap.width[b as usize]))
            .unwrap_or(start as u32) as usize;
        let width = gap.width[thinnest];
        let at = add(
            surface.centroid(thinnest),
            scale(surface.normals[thinnest], -0.5 * width * gap.outward),
        );
        // along the gap: the direction the walls' normals spread least
        let mut m = [[0.0f64; 3]; 3];
        for &t in &members {
            let nn = surface.normals[t as usize];
            let a = surface.areas[t as usize];
            for i in 0..3 {
                for j in 0..3 {
                    m[i][j] += a * nn[i] * nn[j];
                }
            }
        }
        let (values, vectors) = crate::heal::eigen(m);
        let top = values.iter().copied().fold(0.0f64, f64::max);
        let mut pts: Vec<u32> = members
            .iter()
            .flat_map(|&t| surface.triangles[t as usize])
            .collect();
        pts.sort_unstable();
        pts.dedup();
        // along every direction the normals hardly spread in (one for a
        // ring round a stem, two for a flat slot): the longest extent
        let mut length = 0.0f64;
        for k in 0..3 {
            if values[k] > 0.1 * top {
                continue;
            }
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for &p in &pts {
                let x = dot(surface.points[p as usize], vectors[k]);
                lo = lo.min(x);
                hi = hi.max(x);
            }
            length = length.max(hi - lo);
        }
        out.push(Funnel {
            at,
            bounds: bounds_of(&surface.points, pts.iter().copied()),
            width,
            length,
            cell: h[thinnest],
            triangles: members,
        });
    }
    out
}

/// The points of the kept lines of resolved rings (narrow faces with a
/// cell size to resolve them): seeds for [`funnels`].
pub fn ring_points(surface: &Surface, proposal: &crate::Proposal) -> Vec<Point> {
    let mut ids: Vec<u32> = proposal
        .narrow_faces
        .iter()
        .filter(|f| f.resolve.is_some())
        .flat_map(|f| f.lines.iter())
        .filter_map(|&l| proposal.lines.get(l as usize))
        .flat_map(|l| l.points.iter().copied())
        .collect();
    ids.sort_unstable();
    ids.dedup();
    ids.iter().map(|&p| surface.points[p as usize]).collect()
}
