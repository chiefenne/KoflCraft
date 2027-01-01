//! The local thickness of the layer stack: the full one where there is room,
//! less in a gap between two walls, zero where nothing fits.
//!
//! **Room.** From a point P of the wall the layers grow along the wall
//! normal n. P stays the closest wall point of P + s n up to the medial axis
//! of the fluid, s = s*, found by bisection on the distance alone, so it
//! works for every body. What lies beyond decides, by the rule KoflCraft
//! uses too ([`mesh_layers::GapRule`]): a wall that faces P (its normal
//! within 45° of −n) is the other side of a gap of width 2 s*, and the stack
//! may grow to 30 % of the gap or to s* − m h/2, which leaves m background
//! cells of width h in the middle, whichever is more; a wall at a flatter
//! angle is an inner corner, where the columns lean into the corner instead
//! and keep their thickness. A boundary of the mesh across from the body
//! counts as the middle of a gap.
//!
//! **Thickness.** t(x) = min over the limited wall points Pⱼ of
//! tⱼ + L max(dⱼ(x) − rⱼ, 0), never above the full thickness: the largest
//! function below the limits whose slope along the wall is at most L, so
//! that the outer surface φ = t(x) meets the columns at a good angle. dⱼ is
//! the distance from the line that rises from Pⱼ along the wall normal, so
//! that the limit holds at every height above Pⱼ, and rⱼ half the distance
//! of the limited points, along each axis for itself: a mesh of one deep
//! cell in z must not carry a limit as far in x and y. Where less than [`LayerOptions::min_thickness`] of
//! the stack or [`LOWEST`] of a cell fits there is none, so that a stack is
//! low only on its way down to a bare wall.

use super::{LayerOptions, WallBody};
use crate::geometry::{add, dot, norm, scale, sub};
use crate::{Geometry, Mesh};
use mesh_query::bvh::Bvh;
use rayon::prelude::*;
use std::collections::HashMap;

/// A limit of the stack: `t` in the box of the half widths `r` that is moved
/// along the line from the wall point `p` to `q`, the top of a full stack
/// there.
#[derive(Debug, Clone, Copy)]
struct Limit {
    p: [f64; 3],
    q: [f64; 3],
    t: f64,
    r: [f64; 3],
}

impl Limit {
    /// Distance from the box (its corners rounded as far as its narrowest
    /// side allows) of the farthest point of such a box of the half widths
    /// `r` around `x`.
    fn distance(&self, x: [f64; 3], r: [f64; 3]) -> f64 {
        let e = sub(self.q, self.p);
        let d = sub(x, self.p);
        let l2 = dot(e, e);
        let s = if l2 > 0.0 {
            (dot(d, e) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let v = sub(d, scale(e, s));
        let round = |r: [f64; 3]| r.into_iter().fold(f64::INFINITY, f64::min);
        let (a, b) = (round(self.r), round(r));
        let v = std::array::from_fn(|i| (v[i].abs() + (r[i] - b) - (self.r[i] - a)).max(0.0));
        (norm(v) + b - a).max(0.0)
    }
}

/// The local thickness t(x).
#[derive(Debug, Clone)]
pub(super) struct Thickness {
    /// Full thickness of the stack (m).
    pub full: f64,
    slope: f64,
    /// Number of limits given.
    count: usize,
    /// The limits by the blocks of the edges `size` they reach.
    size: [f64; 3],
    grid: HashMap<[i64; 3], Vec<Limit>>,
}

impl Thickness {
    fn new(full: f64, reach: [f64; 3], opt: &LayerOptions) -> Self {
        Self {
            full,
            slope: opt.slope,
            count: 0,
            size: reach.map(|r| 0.5 * (full / opt.slope + r)),
            grid: HashMap::new(),
        }
    }

    fn key(&self, x: [f64; 3]) -> [i64; 3] {
        std::array::from_fn(|i| (x[i] / self.size[i]).floor() as i64)
    }

    /// Whether the limit `a` holds everywhere the limit `b` does.
    fn covers(&self, a: &Limit, b: &Limit) -> bool {
        let far = a.distance(b.p, b.r).max(a.distance(b.q, b.r));
        a.t + self.slope * far <= b.t
    }

    /// Limits the stack to `t` within the half widths `r` of the wall point
    /// `p`; `n` is its direction there, away from the wall.
    pub fn limit(&mut self, p: [f64; 3], n: [f64; 3], t: f64, r: [f64; 3]) {
        let new = Limit {
            p,
            q: add(p, scale(n, self.full)),
            t: t.clamp(0.0, self.full),
            r,
        };
        // every block it reaches keeps it, unless a stronger one is there
        let reach = r.map(|r| r + (self.full - new.t) / self.slope);
        let lo = self.key(std::array::from_fn(|i| new.p[i].min(new.q[i]) - reach[i]));
        let hi = self.key(std::array::from_fn(|i| new.p[i].max(new.q[i]) + reach[i]));
        let mut kept = false;
        for i in lo[0]..=hi[0] {
            for j in lo[1]..=hi[1] {
                for k in lo[2]..=hi[2] {
                    let mut block = self.grid.remove(&[i, j, k]).unwrap_or_default();
                    if !block.iter().any(|s| self.covers(s, &new)) {
                        block.retain(|s| !self.covers(&new, s));
                        block.push(new);
                        kept = true;
                    }
                    self.grid.insert([i, j, k], block);
                }
            }
        }
        self.count += usize::from(kept);
    }

    /// Number of limited wall points.
    pub fn limits(&self) -> usize {
        self.count
    }

    /// The thickness at `x`.
    pub fn at(&self, x: [f64; 3]) -> f64 {
        if self.count == 0 {
            return self.full;
        }
        let Some(v) = self.grid.get(&self.key(x)) else {
            return self.full;
        };
        v.iter().fold(self.full, |t, s| {
            t.min(s.t + self.slope * s.distance(x, [0.0; 3]))
        })
    }
}

/// The larger part of each component.
pub(super) fn widest(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i].max(b[i].abs()))
}

/// The longest projection of the vectors on x, y and z.
pub(super) fn longest<'a>(v: impl IntoIterator<Item = &'a [f64; 3]>) -> [f64; 3] {
    v.into_iter().fold([0.0; 3], |a, v| widest(a, *v))
}

/// A node of the background mesh next to the wall.
pub(super) struct NearNode {
    /// The signed distance to the wall.
    pub phi: f64,
    /// Its closest wall point and the wall normal there.
    pub foot: [f64; 3],
    pub normal: [f64; 3],
    /// The width of the background cells along the normal: the longest
    /// projection of the edges at the node.
    pub width: f64,
    /// The extent of the cells at the node along x, y and z: the longest
    /// projection of its edges.
    pub edge: [f64; 3],
}

/// The nodes of the background mesh within about a cell of the wall.
pub(super) fn near_wall(mesh: &Mesh, body: &dyn WallBody) -> Vec<NearNode> {
    let np = mesh.points.len();
    let mut hmax = vec![0.0f64; np];
    let edges = |f: usize| {
        let nodes = mesh.face(f);
        (0..nodes.len()).flat_map(move |i| {
            let (a, b) = (nodes[i] as usize, nodes[(i + 1) % nodes.len()] as usize);
            [(a, b), (b, a)]
        })
    };
    for (a, b) in (0..mesh.n_faces()).flat_map(edges) {
        hmax[a] = hmax[a].max(norm(sub(mesh.points[a], mesh.points[b])));
    }
    let reach: Vec<f64> = hmax.iter().map(|&h| 1.6 * h).collect();
    let phi = body.values(&mesh.points, &reach);
    let near: Vec<usize> = (0..np)
        .filter(|&i| hmax[i] > 0.0 && phi[i].abs() < 1.5 * hmax[i])
        .collect();
    let mut at = vec![u32::MAX; np];
    for (k, &i) in near.iter().enumerate() {
        at[i] = k as u32;
    }
    let mut star: Vec<Vec<[f64; 3]>> = vec![Vec::new(); near.len()];
    for (a, b) in (0..mesh.n_faces()).flat_map(edges) {
        if at[a] != u32::MAX {
            star[at[a] as usize].push(sub(mesh.points[b], mesh.points[a]));
        }
    }
    near.par_iter()
        .zip(&star)
        .filter_map(|(&i, e)| {
            let x = mesh.points[i];
            let c = body.closest(x)?;
            let d = sub(x, c.point);
            let l = norm(d);
            let normal = if l > 1e-6 * hmax[i] {
                scale(d, phi[i].signum() / l)
            } else {
                c.normal
            };
            let width = e.iter().map(|v| dot(*v, normal).abs()).fold(0.0, f64::max);
            let edge = longest(e);
            // (the cells can be far longer in another direction)
            let across = dot(edge, normal.map(f64::abs));
            (phi[i].abs() < 1.5 * across).then_some(NearNode {
                phi: phi[i],
                foot: c.point,
                normal,
                width,
                edge,
            })
        })
        .collect()
}

/// The thickness of the stack over the whole body: the room at the wall
/// points next to the nodes of the background mesh.
pub(super) fn rooms(mesh: &Mesh, body: &dyn WallBody, full: f64, opt: &LayerOptions) -> Thickness {
    let near = near_wall(mesh, body);
    // a limit holds between the wall points, about half a cell around each
    let wide = near.iter().fold([0.0; 3], |a, w| widest(a, w.edge));
    let mut th = Thickness::new(full, scale(wide, 0.6), opt);
    if near.is_empty() {
        return th;
    }
    let walls = boundary_walls(mesh);
    let found: Vec<Option<f64>> = near
        .par_iter()
        .map(|w| room(body, walls.as_ref(), w.foot, w.normal, w.width, full, opt))
        .collect();
    for (w, t) in near.iter().zip(found) {
        if let Some(t) = t {
            th.limit(w.foot, w.normal, t, scale(w.edge, 0.6));
        }
    }
    th
}

/// The boundary faces of the background mesh as walls a layer may meet.
fn boundary_walls(mesh: &Mesh) -> Option<Bvh> {
    let geo = Geometry::faces(mesh);
    let g = Geometry {
        face_area: geo.0,
        face_centroid: geo.1,
        cell_volume: Vec::new(),
        cell_centroid: Vec::new(),
    };
    crate::walls::boundary_tree(mesh, &g)
}

/// Part of a background cell a stack is at least as high as; lower ones are
/// left out.
pub(super) const LOWEST: f64 = 0.2;

/// The thickness the wall point `p` with normal `n` allows, zero below the
/// smallest useful one, `None` when the full stack fits. `h` is the width of the background cells along `n`.
fn room(
    body: &dyn WallBody,
    walls: Option<&Bvh>,
    p: [f64; 3],
    n: [f64; 3],
    h: f64,
    full: f64,
    opt: &LayerOptions,
) -> Option<f64> {
    let mut best: Option<f64> = None;
    // the other side of a gap in the body
    let rule = opt.gap_rule();
    let smax = 0.5 * rule.reach(full, h);
    let at = |s: f64| add(p, scale(n, s));
    let free = |s: f64| {
        body.closest(at(s))
            .is_none_or(|c| norm(sub(at(s), c.point)) >= 0.98 * s)
    };
    if !free(smax) {
        let (mut lo, mut hi) = (0.0, smax);
        for _ in 0..16 {
            let m = 0.5 * (lo + hi);
            if free(m) {
                lo = m;
            } else {
                hi = m;
            }
        }
        let x = at(hi + 0.02 * smax);
        if let Some(c) = body.closest(x) {
            let d = sub(x, c.point);
            let l = norm(d);
            let nq = if body.value(x) > 0.0 && l > 0.0 {
                scale(d, 1.0 / l)
            } else {
                c.normal
            };
            if rule.faces(dot(n, nq)) {
                best = Some(rule.room(2.0 * hi, h));
            }
        }
    }
    // a boundary of the mesh across from the body (its normals point into
    // the domain)
    if let Some(w) = walls {
        let a = at(1e-6 * smax);
        if let Some(hit) = w
            .all_hits(a, at(smax))
            .into_iter()
            .find(|q| rule.faces(dot(n, q.normal)))
        {
            let t = rule.room(2.0 * hit.t * smax, h);
            best = Some(best.map_or(t, |b: f64| b.min(t)));
        }
    }
    let least = (opt.min_thickness * full).max(LOWEST * h).min(full);
    best.filter(|&t| t < full)
        .map(|t| if t < least { 0.0 } else { t })
}
