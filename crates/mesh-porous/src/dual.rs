//! Forward-mode dual numbers with a gradient in three variables: one
//! evaluation of a TPMS function (built in or typed as a formula) gives
//! its value and its exact gradient, which the gradient-normalised field
//! needs (wall thickness in millimetres, PS-08).

use std::ops::{Add, Div, Mul, Neg, Sub};

/// A value and its partial derivatives by the three phase coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dual {
    pub v: f64,
    pub d: [f64; 3],
}

impl Dual {
    pub const fn constant(v: f64) -> Self {
        Self { v, d: [0.0; 3] }
    }

    /// The variable number `axis` (0, 1, 2) at the value `v`.
    pub fn var(v: f64, axis: usize) -> Self {
        let mut d = [0.0; 3];
        d[axis.min(2)] = 1.0;
        Self { v, d }
    }

    fn chain(self, v: f64, dv: f64) -> Self {
        Self {
            v,
            d: [self.d[0] * dv, self.d[1] * dv, self.d[2] * dv],
        }
    }

    pub fn sin(self) -> Self {
        self.chain(self.v.sin(), self.v.cos())
    }

    pub fn cos(self) -> Self {
        self.chain(self.v.cos(), -self.v.sin())
    }

    pub fn tan(self) -> Self {
        let c = self.v.cos();
        self.chain(self.v.tan(), 1.0 / (c * c))
    }

    pub fn exp(self) -> Self {
        let e = self.v.exp();
        self.chain(e, e)
    }

    pub fn ln(self) -> Self {
        self.chain(self.v.ln(), 1.0 / self.v)
    }

    pub fn sqrt(self) -> Self {
        let s = self.v.sqrt();
        self.chain(s, if s > 0.0 { 0.5 / s } else { 0.0 })
    }

    pub fn abs(self) -> Self {
        self.chain(self.v.abs(), if self.v < 0.0 { -1.0 } else { 1.0 })
    }

    pub fn min(self, other: Self) -> Self {
        if other.v < self.v { other } else { self }
    }

    pub fn max(self, other: Self) -> Self {
        if other.v > self.v { other } else { self }
    }

    /// `self ^ e`. A constant exponent uses the power rule, so a negative
    /// base with a whole exponent keeps a finite gradient.
    pub fn pow(self, e: Self) -> Self {
        let v = self.v.powf(e.v);
        if e.d == [0.0; 3] {
            return self.chain(v, e.v * self.v.powf(e.v - 1.0));
        }
        let ln = self.v.ln();
        let a = e.v * self.v.powf(e.v - 1.0);
        Self {
            v,
            d: [
                a * self.d[0] + v * ln * e.d[0],
                a * self.d[1] + v * ln * e.d[1],
                a * self.d[2] + v * ln * e.d[2],
            ],
        }
    }

    /// The length of the gradient.
    pub fn grad_norm(&self) -> f64 {
        (self.d[0] * self.d[0] + self.d[1] * self.d[1] + self.d[2] * self.d[2]).sqrt()
    }
}

impl Add for Dual {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self {
            v: self.v + o.v,
            d: [self.d[0] + o.d[0], self.d[1] + o.d[1], self.d[2] + o.d[2]],
        }
    }
}

impl Sub for Dual {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self {
            v: self.v - o.v,
            d: [self.d[0] - o.d[0], self.d[1] - o.d[1], self.d[2] - o.d[2]],
        }
    }
}

impl Mul for Dual {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self {
            v: self.v * o.v,
            d: [
                self.d[0] * o.v + self.v * o.d[0],
                self.d[1] * o.v + self.v * o.d[1],
                self.d[2] * o.v + self.v * o.d[2],
            ],
        }
    }
}

impl Div for Dual {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let inv = 1.0 / o.v;
        let v = self.v * inv;
        Self {
            v,
            d: [
                (self.d[0] - v * o.d[0]) * inv,
                (self.d[1] - v * o.d[1]) * inv,
                (self.d[2] - v * o.d[2]) * inv,
            ],
        }
    }
}

impl Neg for Dual {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            v: -self.v,
            d: [-self.d[0], -self.d[1], -self.d[2]],
        }
    }
}

impl Mul<Dual> for f64 {
    type Output = Dual;
    fn mul(self, o: Dual) -> Dual {
        Dual {
            v: self * o.v,
            d: [self * o.d[0], self * o.d[1], self * o.d[2]],
        }
    }
}

impl Add<f64> for Dual {
    type Output = Self;
    fn add(self, o: f64) -> Self {
        Self {
            v: self.v + o,
            d: self.d,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: the chain and product rules give the derivative that a
    /// central difference measures. A sign slip in one rule (say `cos`)
    /// would make the normalised field, and so every wall thickness, wrong;
    /// no other test looks at a single rule.
    #[test]
    fn derivatives_match_central_differences() {
        let f = |x: Dual, y: Dual, z: Dual| {
            (x.sin() * y.cos() + (2.0 * z).tan() / (x * x + Dual::constant(2.0)).sqrt()
                - (y * z).exp().ln()
                + x.abs().pow(Dual::constant(3.0))
                + (y + Dual::constant(2.0)).pow(z))
            .max(Dual::constant(-10.0))
        };
        let p = [0.3, -0.7, 0.2];
        let at = |p: [f64; 3]| f(Dual::var(p[0], 0), Dual::var(p[1], 1), Dual::var(p[2], 2));
        let d = at(p);
        for axis in 0..3 {
            let h = 1e-6;
            let mut a = p;
            let mut b = p;
            a[axis] += h;
            b[axis] -= h;
            let fd = (at(a).v - at(b).v) / (2.0 * h);
            assert!(
                (fd - d.d[axis]).abs() < 1e-6,
                "axis {axis}: {fd} vs {}",
                d.d[axis]
            );
        }
    }
}
