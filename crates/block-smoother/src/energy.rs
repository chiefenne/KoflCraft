//! The corner energy of the variational smoother: the regularised
//! quasi-isometric energy of Garanzha, Kaporin, Kudryavtseva, Protais, Ray
//! and Sokolov (*Foldover-free maps in 50 lines of code*, ACM Trans.
//! Graph. 40(4), SIGGRAPH 2021, arXiv 2102.03069), built from the paper
//! only (clean room, LIC-03).
//!
//! A corner of a cell is spanned by its edges A = [e₁ … e_d]; against its
//! target corner, an orthogonal corner with the edge lengths h₁ … h_d,
//! its Jacobian is J = A W⁻¹ with W = diag(h₁, …, h_d). Its energy is
//!
//! E = f_ε + λ g_ε,  f_ε = tr(JᵀJ) / χ(det J, ε)^{2/d},
//! g_ε = (det² J + 1) / χ(det J, ε),  χ(D, ε) = (D + √(ε² + D²)) / 2.
//!
//! f is the shape term (smallest for an orthogonal corner with the target
//! aspect), g the volume term (smallest at the target area or volume); as
//! ε → 0 both become barriers at det J = 0, so a minimiser has no folded
//! corner.

/// χ(D, ε) and dχ/dD.
pub fn chi(d: f64, eps: f64) -> (f64, f64) {
    let s = (eps * eps + d * d).sqrt();
    let c = 0.5 * (d + s);
    (c, if s > 0.0 { c / s } else { 0.5 })
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn scale3(a: [f64; 3], k: f64) -> [f64; 3] {
    [a[0] * k, a[1] * k, a[2] * k]
}

/// Energy of one hexahedron corner (d = 3), its derivative by the three
/// edges, and det J. `inv_h` holds 1/h of the target edge lengths.
pub fn corner3(
    e: [[f64; 3]; 3],
    inv_h: [f64; 3],
    lambda: f64,
    eps: f64,
) -> (f64, [[f64; 3]; 3], f64) {
    let m = [
        scale3(e[0], inv_h[0]),
        scale3(e[1], inv_h[1]),
        scale3(e[2], inv_h[2]),
    ];
    let t = dot3(m[0], m[0]) + dot3(m[1], m[1]) + dot3(m[2], m[2]);
    let dd = [cross3(m[1], m[2]), cross3(m[2], m[0]), cross3(m[0], m[1])];
    let d = dot3(m[0], dd[0]);
    let (c, dc) = chi(d, eps);
    let c23 = c.powf(2.0 / 3.0);
    let f = t / c23;
    let g = (d * d + 1.0) / c;
    let energy = f + lambda * g;
    let de_dt = 1.0 / c23;
    let de_dd = -(2.0 / 3.0) * f / c * dc + lambda * (2.0 * d / c - g / c * dc);
    let mut grad = [[0.0; 3]; 3];
    for i in 0..3 {
        let a = scale3(m[i], 2.0 * de_dt);
        let b = scale3(dd[i], de_dd);
        grad[i] = scale3([a[0] + b[0], a[1] + b[1], a[2] + b[2]], inv_h[i]);
    }
    (energy, grad, d)
}

/// Energy of one quadrilateral corner (d = 2), its derivative by the two
/// edges, and det J. The edges turn counter-clockwise: e₁ × e₂ > 0 for a
/// valid corner.
pub fn corner2(
    e: [[f64; 2]; 2],
    inv_h: [f64; 2],
    lambda: f64,
    eps: f64,
) -> (f64, [[f64; 2]; 2], f64) {
    let m = [
        [e[0][0] * inv_h[0], e[0][1] * inv_h[0]],
        [e[1][0] * inv_h[1], e[1][1] * inv_h[1]],
    ];
    let t = m[0][0] * m[0][0] + m[0][1] * m[0][1] + m[1][0] * m[1][0] + m[1][1] * m[1][1];
    let d = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    let (c, dc) = chi(d, eps);
    let f = t / c;
    let g = (d * d + 1.0) / c;
    let energy = f + lambda * g;
    let de_dt = 1.0 / c;
    let de_dd = -f / c * dc + lambda * (2.0 * d / c - g / c * dc);
    // d(det)/dm₁ = (m₂y, −m₂x), d(det)/dm₂ = (−m₁y, m₁x)
    let dd = [[m[1][1], -m[1][0]], [-m[0][1], m[0][0]]];
    let mut grad = [[0.0; 2]; 2];
    for i in 0..2 {
        for k in 0..2 {
            grad[i][k] = (2.0 * de_dt * m[i][k] + de_dd * dd[i][k]) * inv_h[i];
        }
    }
    (energy, grad, d)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: the analytic gradients match central differences. A
    /// sign or factor error in either corner moves every smoothed grid; the
    /// grid tests see only its effect.
    #[test]
    fn gradients_match_differences() {
        let h = 1e-6;
        let e2 = [[1.1, 0.2], [-0.3, 0.7]];
        let inv2 = [1.0 / 0.9, 1.0 / 0.6];
        let (_, g, _) = corner2(e2, inv2, 1.0, 1e-3);
        for i in 0..2 {
            for k in 0..2 {
                let mut p = e2;
                let mut q = e2;
                p[i][k] += h;
                q[i][k] -= h;
                let num =
                    (corner2(p, inv2, 1.0, 1e-3).0 - corner2(q, inv2, 1.0, 1e-3).0) / (2.0 * h);
                assert!(
                    (num - g[i][k]).abs() < 1e-6 * (1.0 + num.abs()),
                    "{i} {k}: {num} {}",
                    g[i][k]
                );
            }
        }
        let e3 = [[1.0, 0.1, 0.0], [0.2, 0.9, 0.1], [0.0, -0.1, 1.2]];
        let inv3 = [1.0, 1.0 / 0.8, 1.0 / 1.1];
        let (_, g, _) = corner3(e3, inv3, 1.0, 1e-3);
        for i in 0..3 {
            for k in 0..3 {
                let mut p = e3;
                let mut q = e3;
                p[i][k] += h;
                q[i][k] -= h;
                let num =
                    (corner3(p, inv3, 1.0, 1e-3).0 - corner3(q, inv3, 1.0, 1e-3).0) / (2.0 * h);
                assert!(
                    (num - g[i][k]).abs() < 1e-6 * (1.0 + num.abs()),
                    "{i} {k}: {num} {}",
                    g[i][k]
                );
            }
        }
    }

    /// Invariant: an orthogonal corner with the target lengths is the
    /// minimum (zero gradient). A wrong exponent of χ in 2D moves it.
    #[test]
    fn the_target_corner_is_stationary() {
        let (_, g, d) = corner2([[0.5, 0.0], [0.0, 0.25]], [2.0, 4.0], 1.0, 0.0);
        assert!((d - 1.0).abs() < 1e-15);
        assert!(g.iter().flatten().all(|v| v.abs() < 1e-12), "{g:?}");
    }
}
