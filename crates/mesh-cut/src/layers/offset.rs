//! The outer surface of the layers as the body of a cut: ψ(x) = φ(x) − t(x),
//! the distance to the wall less the local thickness of the stack.

use super::WallBody;
use super::thickness::Thickness;
use crate::cut::{ImplicitBody, edge_root};
use crate::geometry::{add, cross, dot, norm, scale, sub};
use std::sync::OnceLock;

/// The body grown by its layers.
pub(super) struct OffsetBody<'a> {
    pub body: &'a dyn WallBody,
    pub thickness: &'a Thickness,
    /// The distance of the nodes of the background from the wall, the same
    /// in every round.
    pub nodes: &'a OnceLock<Vec<f64>>,
}

impl OffsetBody<'_> {
    /// The direction away from the wall at `x`.
    fn direction(&self, x: [f64; 3]) -> Option<[f64; 3]> {
        let c = self.body.closest(x)?;
        let d = sub(x, c.point);
        let l = norm(d);
        Some(if l > 1e-9 * self.thickness.full {
            scale(d, 1.0 / l)
        } else {
            c.normal
        })
    }
}

impl ImplicitBody for OffsetBody<'_> {
    fn value(&self, x: [f64; 3]) -> f64 {
        self.body.value(x) - self.thickness.at(x)
    }

    fn values(&self, points: &[[f64; 3]], reach: &[f64]) -> Vec<f64> {
        use rayon::prelude::*;
        let full = self.thickness.full;
        let of = || {
            let wide: Vec<f64> = reach.iter().map(|&r| r + full).collect();
            self.body.values(points, &wide)
        };
        let phi = self.nodes.get_or_init(of);
        points
            .par_iter()
            .zip(phi)
            .map(|(&x, &v)| v - self.thickness.at(x))
            .collect()
    }

    fn edge_point(&self, a: [f64; 3], b: [f64; 3], fa: f64, fb: f64) -> [f64; 3] {
        if self.thickness.at(a) == 0.0 && self.thickness.at(b) == 0.0 {
            // the cut runs along the wall itself
            return self.body.edge_point(a, b, fa, fb);
        }
        let (va, vb) = (self.value(a), self.value(b));
        if va > 0.0 && vb <= 0.0 {
            edge_root(|x| self.value(x), a, b, va, vb)
        } else {
            let t = fa / (fa - fb);
            add(a, scale(sub(b, a), t))
        }
    }

    /// Where the outer surface bulges out of the chord `p q`, over a convex
    /// edge or a tight curve of the wall, its point farthest from the
    /// chord: the layers below keep clear of the edge. Without a stack the
    /// face point of the body itself.
    fn face_point(&self, p: [f64; 3], q: [f64; 3], n: [f64; 3]) -> Option<[f64; 3]> {
        if self.thickness.at(p) == 0.0 && self.thickness.at(q) == 0.0 {
            return self.body.face_point(p, q, n);
        }
        let e = sub(q, p);
        let l = norm(e);
        if l == 0.0 || !l.is_finite() {
            return None;
        }
        let eu = scale(e, 1.0 / l);
        let d = cross(n, eu);
        let dl = norm(d);
        if dl == 0.0 {
            return None;
        }
        let mut d = scale(d, 1.0 / dl);
        let (dp, dq) = (self.direction(p)?, self.direction(q)?);
        if dot(d, add(dp, dq)) < 0.0 {
            d = scale(d, -1.0);
        }
        // the outline over the chord point at `u`: its distance from the
        // chord
        let over = |u: f64| -> Option<(f64, [f64; 3])> {
            let foot = add(p, scale(e, u));
            let vf = self.value(foot);
            let far = add(foot, scale(d, l));
            let vo = self.value(far);
            if !(vf <= 0.0 && vo > 0.0) {
                return None;
            }
            let x = edge_root(|y| self.value(y), far, foot, vo, vf);
            Some((norm(sub(x, foot)), x))
        };
        // the point farthest from the chord: a coarse search, then golden
        // sections (the outline over a convex edge has one tip)
        let mut best: Option<(f64, f64, [f64; 3])> = None;
        for k in 1..8 {
            let u = f64::from(k) / 8.0;
            if let Some((h, x)) = over(u)
                && best.is_none_or(|b| h > b.1)
            {
                best = Some((u, h, x));
            }
        }
        let (u0, h0, _) = best?;
        // (a flat or gently curved outline: the tip of an edge between two
        // samples lies at most twice as high as the higher one)
        if h0 <= 0.01 * l {
            return None;
        }
        let (mut lo, mut hi) = (u0 - 0.125, u0 + 0.125);
        for _ in 0..12 {
            let (a, b) = (lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo));
            let (ha, hb) = (over(a), over(b));
            for (u, h) in [(a, ha), (b, hb)] {
                if let Some((h, x)) = h
                    && best.is_none_or(|q| h > q.1)
                {
                    best = Some((u, h, x));
                }
            }
            if ha.map_or(-1.0, |v| v.0) > hb.map_or(-1.0, |v| v.0) {
                hi = b;
            } else {
                lo = a;
            }
        }
        let (_, h, x) = best?;
        (h > 0.02 * l).then_some(x)
    }

    /// Only for a wall face without a stack, which lies on the wall itself:
    /// the tops of the layers stay whole.
    fn wall_point(&self, ring: &[[f64; 3]], centre: [f64; 3]) -> Option<[f64; 3]> {
        ring.iter()
            .all(|&x| self.thickness.at(x) == 0.0)
            .then(|| self.body.wall_point(ring, centre))
            .flatten()
    }

    fn patch(&self, x: [f64; 3]) -> usize {
        self.body.patch(x)
    }
}
