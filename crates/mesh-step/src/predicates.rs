//! The exact planar orientation: evaluated in floating point, and again in
//! exact expansion arithmetic when the rounded value is too small to trust
//! (Shewchuk, *Adaptive Precision Floating-Point Arithmetic and Fast Robust
//! Geometric Predicates*, Discrete & Computational Geometry 18, 1997:
//! two-sum, two-product and expansion growth with zero elimination).

use std::cmp::Ordering;

fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    let bv = x - a;
    let av = x - bv;
    (x, (a - av) + (b - bv))
}

fn two_product(a: f64, b: f64) -> (f64, f64) {
    let x = a * b;
    (x, a.mul_add(b, -x))
}

/// The expansion `e` plus `b`, without zero components.
fn grow(e: &[f64], b: f64) -> Vec<f64> {
    let mut out = Vec::with_capacity(e.len() + 1);
    let mut q = b;
    for &x in e {
        let (s, h) = two_sum(q, x);
        if h != 0.0 {
            out.push(h);
        }
        q = s;
    }
    if q != 0.0 || out.is_empty() {
        out.push(q);
    }
    out
}

/// A slack factor over the first-stage error bound of the paper.
const BOUND: f64 = 1e-13;

/// The sign of det[b − a, c − a]: `Greater` when a, b, c turn
/// counter-clockwise, `Equal` when they are collinear.
pub fn orient2d(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> Ordering {
    let l = (b[0] - a[0]) * (c[1] - a[1]);
    let r = (b[1] - a[1]) * (c[0] - a[0]);
    let det = l - r;
    if det.abs() > BOUND * (l.abs() + r.abs()) {
        return det.total_cmp(&0.0);
    }
    // every difference exactly as hi + lo, every product of two of them
    // exactly as four two-products, all summed exactly
    let d = |x: f64, y: f64| {
        let (h, l) = two_sum(x, -y);
        [h, l]
    };
    let (bx, by, cx, cy) = (d(b[0], a[0]), d(b[1], a[1]), d(c[0], a[0]), d(c[1], a[1]));
    let mut e: Vec<f64> = vec![0.0];
    for (p, q, s) in [(bx, cy, 1.0), (by, cx, -1.0)] {
        for x in p {
            for y in q {
                let (h, l) = two_product(x, y);
                e = grow(&e, s * l);
                e = grow(&e, s * h);
            }
        }
    }
    e.iter()
        .rev()
        .find(|x| **x != 0.0)
        .map_or(Ordering::Equal, |x| x.total_cmp(&0.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nearly_collinear_points_get_their_exact_side() {
        let a = [0.5, 0.5];
        let b = [12.0, 12.0];
        let c = [24.0, 24.0];
        assert_eq!(orient2d(a, b, c), Ordering::Equal);
        let up = [24.0, 24.0 + 24.0 * f64::EPSILON];
        assert_eq!(orient2d(a, b, up), Ordering::Greater);
        let down = [24.0, 24.0 - 24.0 * f64::EPSILON];
        assert_eq!(orient2d(a, b, down), Ordering::Less);
        assert_eq!(
            orient2d([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]),
            Ordering::Greater
        );
    }
}
