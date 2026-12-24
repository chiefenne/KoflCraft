//! TPMS lattices (PS-09): the nine built-in types as nodal approximations
//! in the phase angles X = 2π x / Lx, Y = 2π y / Ly, Z = 2π z / Lz, and the
//! three forms (sheet, network, surface only).
//!
//! The nodal (Fourier) approximations follow von Schnering and Nesper,
//! "Nodal surfaces of Fourier series: fundamental invariants of structured
//! matter", Z. Phys. B 83 (1991) 407–412; the coefficients of Lidinoid and
//! Split P are the ones in common use (see `research/porous-structures.md`).

use serde::{Deserialize, Serialize};

use crate::dual::Dual;
use crate::expr::Formula;

/// A TPMS type. `Formula` is your own expression (`formula` in the file).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TpmsType {
    Gyroid,
    SchwarzP,
    SchwarzD,
    Iwp,
    Neovius,
    FischerKochS,
    Frd,
    Lidinoid,
    SplitP,
    Formula,
}

impl TpmsType {
    /// The nine built-in types, in the order of the requirements.
    pub const BUILT_IN: [Self; 9] = [
        Self::Gyroid,
        Self::SchwarzP,
        Self::SchwarzD,
        Self::Iwp,
        Self::Neovius,
        Self::FischerKochS,
        Self::Frd,
        Self::Lidinoid,
        Self::SplitP,
    ];

    /// The name in the file.
    pub fn name(self) -> &'static str {
        match self {
            Self::Gyroid => "gyroid",
            Self::SchwarzP => "schwarz_p",
            Self::SchwarzD => "schwarz_d",
            Self::Iwp => "iwp",
            Self::Neovius => "neovius",
            Self::FischerKochS => "fischer_koch_s",
            Self::Frd => "frd",
            Self::Lidinoid => "lidinoid",
            Self::SplitP => "split_p",
            Self::Formula => "formula",
        }
    }
}

/// The value and phase-space gradient of a built-in type at the phase
/// angles `p`. `Formula` evaluates to zero here; [`Tpms`] evaluates it.
pub fn nodal(kind: TpmsType, p: [Dual; 3]) -> Dual {
    let [x, y, z] = p;
    let (sx, cx, sy, cy, sz, cz) = (x.sin(), x.cos(), y.sin(), y.cos(), z.sin(), z.cos());
    let two = |a: Dual| 2.0 * a;
    match kind {
        TpmsType::Gyroid => sx * cy + sy * cz + sz * cx,
        TpmsType::SchwarzP => cx + cy + cz,
        TpmsType::SchwarzD => sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz,
        TpmsType::Iwp => {
            2.0 * (cx * cy + cy * cz + cz * cx) - (two(x).cos() + two(y).cos() + two(z).cos())
        }
        TpmsType::Neovius => 3.0 * (cx + cy + cz) + 4.0 * (cx * cy * cz),
        TpmsType::FischerKochS => {
            two(x).cos() * sy * cz + cx * two(y).cos() * sz + sx * cy * two(z).cos()
        }
        TpmsType::Frd => {
            let (c2x, c2y, c2z) = (two(x).cos(), two(y).cos(), two(z).cos());
            4.0 * (cx * cy * cz) - (c2x * c2y + c2y * c2z + c2z * c2x)
        }
        TpmsType::Lidinoid => {
            let (s2x, s2y, s2z) = (two(x).sin(), two(y).sin(), two(z).sin());
            let (c2x, c2y, c2z) = (two(x).cos(), two(y).cos(), two(z).cos());
            0.5 * (s2x * cy * sz + s2y * cz * sx + s2z * cx * sy)
                - 0.5 * (c2x * c2y + c2y * c2z + c2z * c2x)
                + 0.15
        }
        TpmsType::SplitP => {
            let (s2x, s2y, s2z) = (two(x).sin(), two(y).sin(), two(z).sin());
            let (c2x, c2y, c2z) = (two(x).cos(), two(y).cos(), two(z).cos());
            1.1 * (s2x * sz * cy + s2y * sx * cz + s2z * sy * cx)
                - 0.2 * (c2x * c2y + c2y * c2z + c2z * c2x)
                - 0.4 * (c2x + c2y + c2z)
        }
        TpmsType::Formula => Dual::constant(0.0),
    }
}

/// What is solid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Form {
    /// Solid where the gradient-normalised field is within `wall / 2` of
    /// zero: a wall of thickness `wall` (to first order) between two
    /// labyrinths.
    Sheet { wall: f64 },
    /// Solid where `f <= level`: a skeleton in one fluid.
    Network { level: f64 },
    /// The zero set only (a zero-thickness shell).
    Surface,
}

impl Form {
    pub fn name(&self) -> &'static str {
        match self {
            Self::Sheet { .. } => "sheet",
            Self::Network { .. } => "network",
            Self::Surface => "surface",
        }
    }
}

/// A TPMS lattice in its own lattice frame.
#[derive(Clone, Debug, PartialEq)]
pub struct Tpms {
    pub kind: TpmsType,
    pub formula: Option<Formula>,
    /// Cell sizes along the lattice axes, in file units.
    pub cell: [f64; 3],
    pub form: Form,
}

impl Tpms {
    /// The function at the phases `at`, with its gradient by them.
    pub(crate) fn function(&self, at: [f64; 3]) -> Dual {
        let phase = [
            Dual::var(at[0], 0),
            Dual::var(at[1], 1),
            Dual::var(at[2], 2),
        ];
        match (&self.formula, self.kind) {
            (Some(formula), TpmsType::Formula) => formula.eval(phase),
            _ => nodal(self.kind, phase),
        }
    }

    /// How steep the function is on average (the root mean square of its
    /// gradient by the phases), which makes two types comparable where
    /// they blend (PS-10).
    pub(crate) fn steepness(&self) -> f64 {
        const N: usize = 16;
        let at = |i: usize| (i as f64 + 0.5) * std::f64::consts::TAU / N as f64;
        let sum: f64 = (0..N * N * N)
            .map(|n| {
                let f = self.function([at(n % N), at(n / N % N), at(n / N / N)]);
                f.grad_norm().powi(2)
            })
            .sum();
        (sum / (N * N * N) as f64).sqrt()
    }

    /// The raw function `f` at a point of the lattice frame, with its
    /// gradient by the lattice coordinates.
    pub fn raw(&self, p: [f64; 3]) -> Dual {
        let k = [
            std::f64::consts::TAU / self.cell[0],
            std::f64::consts::TAU / self.cell[1],
            std::f64::consts::TAU / self.cell[2],
        ];
        let f = self.function([p[0] * k[0], p[1] * k[1], p[2] * k[2]]);
        Dual {
            v: f.v,
            d: [f.d[0] * k[0], f.d[1] * k[1], f.d[2] * k[2]],
        }
    }

    /// The smallest gradient length used to normalise, so a point where
    /// the gradient vanishes gives a large (not an infinite) value.
    pub(crate) fn floor(&self) -> f64 {
        let longest = self.cell[0].max(self.cell[1]).max(self.cell[2]);
        1e-6 * std::f64::consts::TAU / longest
    }

    /// `f / |∇f|`, a first-order distance to the zero set (Taubin 1994).
    pub fn normalised(&self, p: [f64; 3]) -> f64 {
        let f = self.raw(p);
        f.v / f.grad_norm().max(self.floor())
    }

    /// The solid field: below zero in the solid. For `Surface` it is the
    /// normalised field itself (its zero set is the shell).
    pub fn solid(&self, p: [f64; 3]) -> f64 {
        match self.form {
            Form::Sheet { wall } => self.normalised(p).abs() - 0.5 * wall,
            Form::Network { level } => {
                let f = self.raw(p);
                (f.v - level) / f.grad_norm().max(self.floor())
            }
            Form::Surface => self.normalised(p),
        }
    }

    /// The solid field and the first-order distance to the mid surface,
    /// above zero in passage a and below in passage b, from one
    /// evaluation.
    pub fn solid_and_side(&self, p: [f64; 3]) -> (f64, f64) {
        let f = self.raw(p);
        let g = f.grad_norm().max(self.floor());
        let side = f.v / g;
        match self.form {
            Form::Sheet { wall } => (side.abs() - 0.5 * wall, side),
            Form::Network { level } => ((f.v - level) / g, side),
            Form::Surface => (side, side),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: every built-in type is periodic with period 2π in each
    /// phase angle and changes sign in a cell (so it has a surface). A
    /// typo in one coefficient or argument (cos X for cos 2X) can break
    /// periodicity or flatten the function; no other test checks all nine.
    #[test]
    fn built_in_types_are_periodic_and_have_a_surface() {
        for kind in TpmsType::BUILT_IN {
            let mut neg = 0;
            let mut pos = 0;
            for i in 0..1000 {
                let t = i as f64;
                let p = [0.37, 0.71, 1.13].map(|k| (t * k) % std::f64::consts::TAU);
                let at = |p: [f64; 3]| {
                    nodal(
                        kind,
                        [Dual::var(p[0], 0), Dual::var(p[1], 1), Dual::var(p[2], 2)],
                    )
                    .v
                };
                let f = at(p);
                for axis in 0..3 {
                    let mut q = p;
                    q[axis] += std::f64::consts::TAU;
                    assert!((at(q) - f).abs() < 1e-9, "{kind:?} axis {axis}");
                }
                if f < 0.0 { neg += 1 } else { pos += 1 }
            }
            assert!(
                neg > 100 && pos > 100,
                "{kind:?}: {neg} below, {pos} above zero"
            );
        }
    }

    /// Invariant: the gradient by the physical coordinates carries the
    /// factor 2π / L of each axis, so a stretched cell keeps the right
    /// wall thickness. Dropping the factor would leave sheet walls of
    /// stretched cells off by the stretch.
    #[test]
    fn the_gradient_carries_the_cell_sizes() {
        let t = Tpms {
            kind: TpmsType::Gyroid,
            formula: None,
            cell: [2.0, 3.0, 5.0],
            form: Form::Surface,
        };
        let p = [0.3, 0.8, 1.9];
        let g = t.raw(p);
        for axis in 0..3 {
            let h = 1e-6;
            let (mut a, mut b) = (p, p);
            a[axis] += h;
            b[axis] -= h;
            let fd = (t.raw(a).v - t.raw(b).v) / (2.0 * h);
            assert!((fd - g.d[axis]).abs() < 1e-6);
        }
    }
}
