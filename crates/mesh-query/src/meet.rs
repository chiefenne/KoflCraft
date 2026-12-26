//! Whether two triangles meet, and how far corners lie off a plane.
//!
//! Every decision is exact: a triangle is degenerate when its corners are
//! exactly collinear, and two triangles meet when the orientation
//! predicates ([`crate::predicates`]) say so. Two triangles that share an
//! edge meet only when they fold onto each other (coplanar, the third
//! corners on the same side); two that share a corner when they meet
//! anywhere else. **Touching counts** (a corner on another triangle is a
//! defect of a solid). A caller that must tell a touch from a crossing
//! measures the depth with [`heights`].

use crate::Surface;
use crate::bvh::{Aabb, Triangle};
use crate::parallel::map;
use crate::predicates::{orient2d, orient3d};
use crate::vector::{cross, dot, norm, sub};

/// The corners of `t` are exactly collinear, or two of them equal.
pub fn degenerate(t: &Triangle) -> bool {
    // collinear in 3D ⇔ collinear in all three coordinate projections
    (0..3).all(|drop| orient2d(proj(t[0], drop), proj(t[1], drop), proj(t[2], drop)) == 0.0)
}

/// How far the points `p` lie off the plane of `t`, positive on the side
/// its normal points to; `None` when `t` has no plane (its corners are
/// collinear as far as rounding tells).
///
/// Right to about 1e-11 of the distance from the point to `t`'s first
/// corner, whatever the shape: the rounded normal of a needle points
/// anywhere, so for a thin triangle the exact determinant is used.
pub fn heights(t: &Triangle, p: &[[f64; 3]; 3]) -> Option<[f64; 3]> {
    let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
    let twice = norm(n);
    if twice == 0.0 {
        return None;
    }
    let longest = (0..3)
        .map(|k| {
            let e = sub(t[(k + 1) % 3], t[k]);
            dot(e, e)
        })
        .fold(0.0, f64::max);
    if twice > 1e-4 * longest {
        return Some(p.map(|x| dot(sub(x, t[0]), n) / twice));
    }
    Some(p.map(|x| -orient3d(t[0], t[1], t[2], x) / twice))
}

/// Triangles `a` and `b`, neither degenerate, meet outside the corners
/// they share; `ia` and `ib` are the numbers of their corners. Two with the
/// same three corners do not count.
pub fn meet(a: &Triangle, ia: [u32; 3], b: &Triangle, ib: [u32; 3]) -> bool {
    let (a, b, ti, tj) = (*a, *b, ia, ib);
    let shared: Vec<(usize, usize)> = (0..3)
        .flat_map(|x| (0..3).map(move |y| (x, y)))
        .filter(|&(x, y)| ti[x] == tj[y])
        .collect();
    match shared.len() {
        0 => {
            if coplanar(&a, &b) {
                let d = drop_axis(&a);
                let (a2, b2) = (a.map(|v| proj(v, d)), b.map(|v| proj(v, d)));
                (0..3).any(|x| {
                    (0..3).any(|y| seg_seg_2d(a2[x], a2[(x + 1) % 3], b2[y], b2[(y + 1) % 3]))
                }) || point_in_tri_2d(a2[0], &b2)
                    || point_in_tri_2d(b2[0], &a2)
            } else {
                (0..3).any(|x| seg_tri(a[x], a[(x + 1) % 3], &b))
                    || (0..3).any(|y| seg_tri(b[y], b[(y + 1) % 3], &a))
            }
        }
        1 => {
            let (x, y) = shared[0];
            let (a1, a2) = (a[(x + 1) % 3], a[(x + 2) % 3]);
            let (b1, b2) = (b[(y + 1) % 3], b[(y + 2) % 3]);
            if coplanar(&a, &b) {
                let d = drop_axis(&a);
                let v = proj(a[x], d);
                let (a1, a2, b1, b2) = (proj(a1, d), proj(a2, d), proj(b1, d), proj(b2, d));
                in_wedge(v, b1, b2, a1)
                    || in_wedge(v, b1, b2, a2)
                    || in_wedge(v, a1, a2, b1)
                    || in_wedge(v, a1, a2, b2)
            } else {
                seg_tri(a1, a2, &b) || seg_tri(b1, b2, &a)
            }
        }
        2 => {
            // shared edge: a fold when coplanar with the third corners on
            // the same side of it
            if !coplanar(&a, &b) {
                return false;
            }
            let xa = (0..3)
                .find(|&x| shared.iter().all(|&(sx, _)| sx != x))
                .unwrap_or(0);
            let yb = (0..3)
                .find(|&y| shared.iter().all(|&(_, sy)| sy != y))
                .unwrap_or(0);
            let (u, w) = (a[shared[0].0], a[shared[1].0]);
            let d = drop_axis(&a);
            let (u, w) = (proj(u, d), proj(w, d));
            let sa = sign(orient2d(u, w, proj(a[xa], d)));
            let sb = sign(orient2d(u, w, proj(b[yb], d)));
            sa * sb >= 0
        }
        _ => false,
    }
}

/// The point without coordinate `drop`.
fn proj(p: [f64; 3], drop: usize) -> [f64; 2] {
    match drop {
        0 => [p[1], p[2]],
        1 => [p[2], p[0]],
        _ => [p[0], p[1]],
    }
}

/// The coordinate to drop for a 2D view of the plane of `t` that keeps it
/// non-degenerate: the one where the projected triangle is not collinear
/// (largest normal component first).
fn drop_axis(t: &[[f64; 3]; 3]) -> usize {
    let nrm = cross(sub(t[1], t[0]), sub(t[2], t[0]));
    let mut order = [0usize, 1, 2];
    order.sort_by(|&a, &b| nrm[b].abs().total_cmp(&nrm[a].abs()));
    for d in order {
        if orient2d(proj(t[0], d), proj(t[1], d), proj(t[2], d)) != 0.0 {
            return d;
        }
    }
    order[0]
}

fn sign(x: f64) -> i8 {
    if x > 0.0 {
        1
    } else if x < 0.0 {
        -1
    } else {
        0
    }
}

/// Closed segments `p q` and `r s` in 2D intersect.
fn seg_seg_2d(p: [f64; 2], q: [f64; 2], r: [f64; 2], s: [f64; 2]) -> bool {
    let d1 = sign(orient2d(p, q, r));
    let d2 = sign(orient2d(p, q, s));
    let d3 = sign(orient2d(r, s, p));
    let d4 = sign(orient2d(r, s, q));
    if d1 * d2 < 0 && d3 * d4 < 0 {
        return true;
    }
    let on = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| {
        // c on the closed segment a b, given collinear
        a[0].min(b[0]) <= c[0]
            && c[0] <= a[0].max(b[0])
            && a[1].min(b[1]) <= c[1]
            && c[1] <= a[1].max(b[1])
    };
    (d1 == 0 && on(p, q, r))
        || (d2 == 0 && on(p, q, s))
        || (d3 == 0 && on(r, s, p))
        || (d4 == 0 && on(r, s, q))
}

/// Point `p` in the closed 2D triangle `t`.
fn point_in_tri_2d(p: [f64; 2], t: &[[f64; 2]; 3]) -> bool {
    let a = sign(orient2d(t[0], t[1], p));
    let b = sign(orient2d(t[1], t[2], p));
    let c = sign(orient2d(t[2], t[0], p));
    !((a < 0 || b < 0 || c < 0) && (a > 0 || b > 0 || c > 0))
}

/// Closed segment `p q` and closed triangle `t` in 3D.
fn seg_tri(p: [f64; 3], q: [f64; 3], t: &[[f64; 3]; 3]) -> bool {
    let op = sign(orient3d(t[0], t[1], t[2], p));
    let oq = sign(orient3d(t[0], t[1], t[2], q));
    if op * oq > 0 {
        return false;
    }
    if op == 0 && oq == 0 {
        let d = drop_axis(t);
        let t2 = t.map(|v| proj(v, d));
        let (p2, q2) = (proj(p, d), proj(q, d));
        return point_in_tri_2d(p2, &t2)
            || point_in_tri_2d(q2, &t2)
            || (0..3).any(|k| seg_seg_2d(p2, q2, t2[k], t2[(k + 1) % 3]));
    }
    let wa = sign(orient3d(p, q, t[1], t[2]));
    let wb = sign(orient3d(p, q, t[2], t[0]));
    let wc = sign(orient3d(p, q, t[0], t[1]));
    !((wa < 0 || wb < 0 || wc < 0) && (wa > 0 || wb > 0 || wc > 0))
}

/// Exactly coplanar triangles.
fn coplanar(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> bool {
    b.iter().all(|&p| orient3d(a[0], a[1], a[2], p) == 0.0)
}

/// The direction from `v` to `p` lies in the closed wedge of the 2D
/// triangle (v, b1, b2) at v, or along one of its sides.
fn in_wedge(v: [f64; 2], b1: [f64; 2], b2: [f64; 2], p: [f64; 2]) -> bool {
    let s = sign(orient2d(v, b1, b2));
    if s == 0 {
        return false;
    }
    let o1 = sign(orient2d(v, b1, p)) * s;
    let o2 = sign(orient2d(v, p, b2)) * s;
    let same_dir = |b: [f64; 2]| {
        // p collinear with v b: on the same side of v
        (0..2).any(|k| (b[k] - v[k]) * (p[k] - v[k]) > 0.0)
    };
    (o1 > 0 && o2 > 0) || (o1 == 0 && same_dir(b1)) || (o2 == 0 && same_dir(b2))
}

impl Surface {
    /// The pairs of triangles that [`meet()`], sorted, without those `skip`
    /// names (degenerate and doubled ones), on at most `threads` threads
    /// (0: all).
    pub fn meeting_pairs(
        &self,
        skip: impl Fn(usize) -> bool + Sync,
        threads: usize,
    ) -> Vec<[usize; 2]> {
        let bvh = &self.bvh;
        if bvh.nodes.is_empty() {
            return Vec::new();
        }
        let found = map(self.len(), 256, threads, |i| {
            let mut out = Vec::new();
            if skip(i) {
                return out;
            }
            let t = self.corners(i);
            let own = Aabb::of(t);
            let mut stack = vec![0u32];
            while let Some(k) = stack.pop() {
                let node = &bvh.nodes[k as usize];
                if !node.bx.overlaps(&own) {
                    continue;
                }
                if node.count == 0 {
                    stack.push(node.first);
                    stack.push(node.first + 1);
                    continue;
                }
                let s = node.first as usize;
                for &j in &bvh.order[s..s + node.count as usize] {
                    let j = j as usize;
                    if j > i
                        && !skip(j)
                        && meet(&t, self.triangles[i], &self.corners(j), self.triangles[j])
                    {
                        out.push([i, j]);
                    }
                }
            }
            out.sort_unstable();
            out
        });
        found.into_iter().flatten().collect()
    }
}
