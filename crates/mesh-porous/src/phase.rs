//! The phases of a lattice (PS-07, PS-24): three functions of the place
//! that each grow by 2π from one cell to the next along their axis. The
//! structure is a function of them, so cells change size where the
//! phases' gradients do, and the walls run on without a kink.
//!
//! - Cells of one size: 2π x / L, or in a cylindrical frame 2π r / L and
//!   N θ, with N whole cells round the axis.
//! - A size that changes along its own axis only: the exact integral
//!   2π ∫ ds / L(s), kept as a table with its slope and read by cubic
//!   Hermite pieces.
//! - Any size field: no phase has the wished gradient k e everywhere when
//!   k changes across e, so the one nearest to it in the least-squares
//!   sense is taken, the minimum of ∫ |∇φ - k e|². That is a Poisson
//!   problem with the natural (Neumann) boundary condition, solved on a
//!   grid by cosine transforms (Kawabe et al., "Distortion-minimized
//!   de-homogenization for optimization of cell-size distribution in TPMS
//!   structures", arXiv 2605.06011, equations 7 and 8). Between the nodes
//!   it is a quadratic B-spline, whose gradient has no jumps.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use crate::body::Point;
use crate::housing::{in_parallel, in_rows};

/// Nodes of a phase table.
pub const TABLE: usize = 129;
/// The most nodes of the phase grid along an axis.
pub const GRID: usize = 96;

/// The phases at a point and their gradients in the lattice frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Phase {
    pub at: [f64; 3],
    pub grad: [Point; 3],
}

/// A box in the lattice frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Region {
    pub lo: Point,
    pub hi: Point,
}

impl Region {
    /// The extent of the coordinate a phase runs along: x, y or z, or the
    /// distance from the axis.
    fn along(&self, axis: usize, round: bool) -> [f64; 2] {
        if round && axis == 0 {
            let far = |k: usize| self.lo[k].abs().max(self.hi[k].abs());
            [0.0, far(0).hypot(far(1))]
        } else {
            [self.lo[axis], self.hi[axis]]
        }
    }
}

/// A phase along one coordinate: its value and slope at even places.
#[derive(Clone, Debug, PartialEq)]
pub struct Table {
    pub lo: f64,
    pub step: f64,
    pub nodes: Vec<[f64; 2]>,
}

impl Table {
    /// The integral of 2π / `size` from 0, over `range`.
    fn new(range: [f64; 2], size: &dyn Fn(f64) -> f64) -> Self {
        let slope = |v: f64| TAU / size(v);
        // Gauss's rule with three points on each of `n` pieces.
        let integral = |a: f64, b: f64, n: usize| {
            let h = (b - a) / n as f64;
            let g = 0.6f64.sqrt() * 0.5;
            (0..n)
                .map(|i| {
                    let m = a + (i as f64 + 0.5) * h;
                    h / 18.0 * (5.0 * (slope(m - g * h) + slope(m + g * h)) + 8.0 * slope(m))
                })
                .sum::<f64>()
        };
        let step = ((range[1] - range[0]) / (TABLE - 1) as f64).max(1e-300);
        let mut at = integral(0.0, range[0], 1024);
        let nodes = (0..TABLE)
            .map(|i| {
                let v = range[0] + i as f64 * step;
                if i > 0 {
                    at += integral(v - step, v, 8);
                }
                [at, slope(v)]
            })
            .collect();
        Self {
            lo: range[0],
            step,
            nodes,
        }
    }

    /// The phase and its slope at `v`; straight on beyond the ends.
    fn at(&self, v: f64) -> (f64, f64) {
        let t = (v - self.lo) / self.step;
        let last = self.nodes.len() - 1;
        if t <= 0.0 || t >= last as f64 {
            let i = if t <= 0.0 { 0 } else { last };
            let [f, k] = self.nodes[i];
            return (f + k * (v - self.lo - i as f64 * self.step), k);
        }
        let i = (t as usize).min(last - 1);
        let t = t - i as f64;
        let ([f0, k0], [f1, k1]) = (self.nodes[i], self.nodes[i + 1]);
        let (d0, d1) = (k0 * self.step, k1 * self.step);
        // f0 + t (d0 + t (c + t d))
        let rise = f1 - f0;
        let c = 3.0 * rise - 2.0 * d0 - d1;
        let d = d0 + d1 - 2.0 * rise;
        (
            f0 + t * (d0 + t * (c + t * d)),
            (d0 + t * (2.0 * c + 3.0 * t * d)) / self.step,
        )
    }
}

/// What the solved phases differ from those of one even cell size by, at
/// the nodes of a grid.
#[derive(Clone, Debug, PartialEq)]
pub struct PhaseGrid {
    pub lo: Point,
    pub step: f64,
    pub nodes: [usize; 3],
    /// Per node, x fastest; the fourth is unused.
    pub values: Arc<Vec<[f32; 4]>>,
}

impl PhaseGrid {
    /// An empty grid over `region`, one and a half cells of room round it
    /// for the spline.
    fn over(region: &Region) -> Self {
        let size = [0, 1, 2].map(|k| region.hi[k] - region.lo[k]);
        let step = size.iter().fold(0.0f64, |a, &b| a.max(b)) / (GRID - 4) as f64;
        Self {
            lo: region.lo.map(|x| x - 1.5 * step),
            step,
            nodes: size.map(|s| ((s / step - 1e-9).ceil() as usize + 4).min(GRID)),
            values: Arc::default(),
        }
    }

    fn point(&self, n: usize) -> Point {
        let [nx, ny, _] = self.nodes;
        let ijk = [n % nx, (n / nx) % ny, n / (nx * ny)];
        [0, 1, 2].map(|k| self.lo[k] + ijk[k] as f64 * self.step)
    }

    /// The three differences and their gradients.
    fn at(&self, q: Point) -> ([f64; 3], [Point; 3]) {
        let mut base = [0usize; 3];
        let mut w = [[0.0f64; 3]; 3];
        let mut s = [[0.0f64; 3]; 3];
        for a in 0..3 {
            let most = self.nodes[a] as f64 - 1.5;
            let t = ((q[a] - self.lo[a]) / self.step).clamp(0.5, most);
            let i = (t + 0.5).floor().min((self.nodes[a] - 2) as f64);
            let f = t - i;
            base[a] = i as usize - 1;
            w[a] = [
                0.5 * (0.5 - f).powi(2),
                0.75 - f * f,
                0.5 * (0.5 + f).powi(2),
            ];
            s[a] = [f - 0.5, -2.0 * f, f + 0.5].map(|x| x / self.step);
        }
        let (mut v, mut g) = ([0.0; 3], [[0.0; 3]; 3]);
        let [nx, ny, _] = self.nodes;
        for k in 0..3 {
            for j in 0..3 {
                let row = base[0] + nx * (base[1] + j + ny * (base[2] + k));
                for i in 0..3 {
                    let c = self.values[row + i];
                    let ww = w[0][i] * w[1][j] * w[2][k];
                    let gg = [
                        s[0][i] * w[1][j] * w[2][k],
                        w[0][i] * s[1][j] * w[2][k],
                        w[0][i] * w[1][j] * s[2][k],
                    ];
                    for a in 0..3 {
                        let c = f64::from(c[a]);
                        v[a] += ww * c;
                        for (g, x) in g[a].iter_mut().zip(gg) {
                            *g += x * c;
                        }
                    }
                }
            }
        }
        (v, g)
    }
}

/// How the phases follow from the place.
#[derive(Clone, Debug, PartialEq)]
pub enum How {
    /// One cell size.
    Even,
    /// By a table per axis where its size changes.
    Tables([Option<Table>; 3]),
    /// Even phases and the grid's differences.
    Solved(PhaseGrid),
}

/// The phases of a zone over a region.
#[derive(Clone, Debug, PartialEq)]
pub struct Phases {
    /// 2π over the cell size along each axis; with [`How::Solved`] over a
    /// mean of it.
    pub wave: [f64; 3],
    /// Whole cells round the z axis.
    pub around: Option<u32>,
    pub how: How,
}

impl Phases {
    pub fn even(cell: [f64; 3], around: Option<u32>) -> Self {
        Self {
            wave: cell.map(|c| TAU / c),
            around,
            how: How::Even,
        }
    }

    /// Phases for sizes that change along their own axis only: `size`
    /// gives that of an axis at its coordinate.
    pub fn tables(
        cell: [f64; 3],
        around: Option<u32>,
        region: &Region,
        graded: [bool; 3],
        size: &dyn Fn(usize, f64) -> f64,
    ) -> Self {
        let table = |a: usize| {
            graded[a].then(|| Table::new(region.along(a, around.is_some()), &|v| size(a, v)))
        };
        Self {
            how: How::Tables([table(0), table(1), table(2)]),
            ..Self::even(cell, around)
        }
    }

    /// Phases for any size field: `sizes` gives the three cell sizes at a
    /// point, all above zero, or `None` for the place where they are not.
    pub fn solved(
        cell: [f64; 3],
        around: Option<u32>,
        region: &Region,
        sizes: &(dyn Fn(Point) -> [f64; 3] + Sync),
    ) -> Result<Self, Point> {
        let mut grid = PhaseGrid::over(region);
        let count = grid.nodes.iter().product::<usize>();
        // The wished wave numbers at the nodes; those round the region take
        // the size at its edge, so a size is asked for inside only.
        let edge = |n: usize| {
            let p = grid.point(n);
            [0, 1, 2].map(|k| p[k].clamp(region.lo[k], region.hi[k]))
        };
        let mut wave = vec![[0.0f64; 3]; count];
        in_parallel(&mut wave, |n, k| {
            *k = sizes(edge(n)).map(|s| if s > 0.0 { TAU / s } else { f64::NAN });
        });
        if let Some(n) = wave.iter().position(|k| k.iter().any(|k| !k.is_finite())) {
            return Err(edge(n));
        }
        let mut mean = [0, 1, 2].map(|a| wave.iter().map(|k| k[a]).sum::<f64>() / count as f64);
        if around.is_some() {
            // Round an axis the difference from an even phase would be a
            // cone, which the grid cannot follow at its tip; with the size
            // the cells have there it is flat.
            let near = (0..count).filter(|n| {
                let q = grid.point(*n);
                q[0].hypot(q[1]) < 1.5 * grid.step
            });
            let (n, sum) = near.fold((0, 0.0), |(n, sum), i| (n + 1, sum + wave[i][0]));
            if n > 0 {
                mean[0] = sum / f64::from(n);
            }
        }
        let mut out = Self::even(cell, around);
        out.wave = mean;
        let mut values = vec![[0.0; 4]; count];
        for a in 0..3 {
            if around.is_some() && a == 1 {
                continue;
            }
            let rest: Vec<f64> = wave.iter().map(|k| k[a] - mean[a]).collect();
            if rest.iter().all(|k| k.abs() <= 1e-12 * mean[a]) {
                continue;
            }
            // The direction the phase should grow in.
            let toward = |n: usize| {
                let mut e = [0.0; 3];
                if around.is_some() && a == 0 {
                    let q = grid.point(n);
                    let r = q[0].hypot(q[1]).max(1e-9 * grid.step);
                    e = [q[0] / r, q[1] / r, 0.0];
                } else {
                    e[a] = 1.0;
                }
                e.map(|x| x * rest[n])
            };
            let solved = least_squares(grid.nodes, grid.step, &toward);
            for (v, s) in values.iter_mut().zip(solved) {
                v[a] = s as f32;
            }
        }
        // Zero where the lattice starts, or at the region's nearest point.
        let start = [0, 1, 2].map(|k| 0.0f64.clamp(region.lo[k], region.hi[k]));
        grid.values = Arc::new(values);
        let (zero, _) = grid.at(start);
        for v in Arc::make_mut(&mut grid.values) {
            for (v, z) in v.iter_mut().zip(zero) {
                *v -= z as f32;
            }
        }
        out.how = How::Solved(grid);
        Ok(out)
    }

    pub fn at(&self, q: Point) -> Phase {
        let k = self.wave;
        let mut out = match self.around {
            None => Phase {
                at: [0, 1, 2].map(|a| k[a] * q[a]),
                grad: [[k[0], 0.0, 0.0], [0.0, k[1], 0.0], [0.0, 0.0, k[2]]],
            },
            Some(n) => {
                let r = q[0].hypot(q[1]).max(1e-9 / k[0]);
                let (c, s) = (q[0] / r, q[1] / r);
                let round = f64::from(n);
                Phase {
                    at: [k[0] * r, round * q[1].atan2(q[0]), k[2] * q[2]],
                    grad: [
                        [k[0] * c, k[0] * s, 0.0],
                        [-round / r * s, round / r * c, 0.0],
                        [0.0, 0.0, k[2]],
                    ],
                }
            }
        };
        match &self.how {
            How::Even => {}
            How::Tables(t) => {
                for (a, t) in t.iter().enumerate() {
                    if let Some(t) = t {
                        let v = if a == 0 && self.around.is_some() {
                            q[0].hypot(q[1])
                        } else {
                            q[a]
                        };
                        let (f, slope) = t.at(v);
                        out.at[a] = f;
                        out.grad[a] = out.grad[a].map(|g| g * slope / k[a]);
                    }
                }
            }
            How::Solved(g) => {
                let (v, d) = g.at(q);
                for a in 0..3 {
                    out.at[a] += v[a];
                    for (g, d) in out.grad[a].iter_mut().zip(d[a]) {
                        *g += d;
                    }
                }
            }
        }
        out
    }
}

/// The grid function whose differences over the edges are nearest to the
/// vectors `toward` (at the nodes) times the step, in the least-squares
/// sense, with mean zero.
///
/// Its normal equations are the grid's Laplacian with free ends, which
/// the cosine transform (DCT-II) along each axis turns into numbers. The
/// grids are small, so the transforms are plain matrix products.
fn least_squares(
    nodes: [usize; 3],
    step: f64,
    toward: &(dyn Fn(usize) -> Point + Sync),
) -> Vec<f64> {
    let stride = [1, nodes[0], nodes[0] * nodes[1]];
    let count = stride[2] * nodes[2];
    let mut b = vec![0.0; count];
    in_parallel(&mut b, |n, b| {
        let here = toward(n);
        for a in 0..3 {
            let i = n / stride[a] % nodes[a];
            if i > 0 {
                *b += 0.5 * step * (here[a] + toward(n - stride[a])[a]);
            }
            if i + 1 < nodes[a] {
                *b -= 0.5 * step * (here[a] + toward(n + stride[a])[a]);
            }
        }
    });
    let bases = nodes.map(cosines);
    for (a, basis) in bases.iter().enumerate() {
        b = transform(&b, nodes, a, basis, false);
    }
    let own = |a: usize, i: usize| 2.0 - 2.0 * (PI * i as f64 / nodes[a] as f64).cos();
    for (n, b) in b.iter_mut().enumerate() {
        let l: f64 = (0..3).map(|a| own(a, n / stride[a] % nodes[a])).sum();
        *b = if n == 0 { 0.0 } else { *b / l };
    }
    for (a, basis) in bases.iter().enumerate() {
        b = transform(&b, nodes, a, basis, true);
    }
    b
}

/// The orthonormal DCT-II basis of `n` values, a row per frequency.
fn cosines(n: usize) -> Vec<f64> {
    let mut m = Vec::with_capacity(n * n);
    for q in 0..n {
        let c = if q == 0 { 1.0 } else { 2.0 } / n as f64;
        for i in 0..n {
            m.push(c.sqrt() * (PI * q as f64 * (i as f64 + 0.5) / n as f64).cos());
        }
    }
    m
}

/// The product with a basis along one axis, or with its transpose, its
/// inverse.
fn transform(data: &[f64], nodes: [usize; 3], axis: usize, basis: &[f64], back: bool) -> Vec<f64> {
    let n = nodes[axis];
    // What entry `j` of a line gives to entry `i` of the new one.
    let share = |i: usize, j: usize| {
        if back {
            basis[j * n + i]
        } else {
            basis[i * n + j]
        }
    };
    let add = |to: &mut [f64], from: &[f64], m: f64| {
        for (o, f) in to.iter_mut().zip(from) {
            *o += m * f;
        }
    };
    let (width, layer) = (nodes[0], nodes[0] * nodes[1]);
    let mut out = vec![0.0; data.len()];
    if axis == 2 {
        in_rows(&mut out, layer, |i, to| {
            for (j, from) in data.chunks_exact(layer).enumerate() {
                add(to, from, share(i, j));
            }
        });
        return out;
    }
    // Along x the shares of one entry stand side by side, so that a line
    // too is made by adding whole rows.
    let shares: Vec<f64> = (0..n * n).map(|m| share(m % n, m / n)).collect();
    in_rows(&mut out, layer, |k, to| {
        let from = &data[k * layer..][..layer];
        if axis == 0 {
            for (to, from) in to.chunks_exact_mut(width).zip(from.chunks_exact(width)) {
                for (f, shares) in from.iter().zip(shares.chunks_exact(n)) {
                    add(to, shares, *f);
                }
            }
        } else {
            for (i, to) in to.chunks_exact_mut(width).enumerate() {
                for (j, from) in from.chunks_exact(width).enumerate() {
                    add(to, from, share(i, j));
                }
            }
        }
    });
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(a: f64, b: f64, tol: f64) {
        assert!((a - b).abs() <= tol, "{a} is not {b} within {tol}");
    }

    /// Invariant: a size that grows along its own axis gives the phase in
    /// closed form, 2π ln(1 + x/a) a / L, zero at the lattice's origin,
    /// with the slope 2π / L(x) everywhere, also beyond the table. A size
    /// put in where its inverse belongs, or a table that starts at the
    /// region's edge, still looks like a lattice and shows only here.
    #[test]
    fn a_size_along_its_axis_has_the_exact_phase() {
        let region = Region {
            lo: [-10.0, 0.0, 0.0],
            hi: [50.0, 10.0, 10.0],
        };
        // L = 4 (1 + x / 40)
        let size = |a: usize, v: f64| if a == 0 { 4.0 + 0.1 * v } else { 5.0 };
        let p = Phases::tables([4.0, 5.0, 5.0], None, &region, [true, false, false], &size);
        for x in [-10.0, -3.3, 0.0, 7.7, 31.0, 50.0] {
            let f = p.at([x, 2.0, 3.0]);
            near(f.at[0], TAU * 10.0 * (1.0 + x / 40.0).ln(), 1e-6);
            near(f.grad[0][0], TAU / (4.0 + 0.1 * x), 1e-6);
            near(f.at[1], TAU * 2.0 / 5.0, 1e-12);
        }
        let end = p.at([55.0, 0.0, 0.0]).at[0] - p.at([50.0, 0.0, 0.0]).at[0];
        near(end, 5.0 * TAU / 9.0, 1e-9);
    }

    /// Invariant: where a phase with the wished gradient exists, the solve
    /// finds it: the size along x changes with x only, in a cylindrical
    /// frame with r only, and the result is the integral. A wrong sign of
    /// the divergence, a transform along the wrong axis or a boundary
    /// that is held instead of free all miss it.
    #[test]
    fn the_solve_finds_the_phase_that_exists() {
        let region = Region {
            lo: [0.0, 0.0, 0.0],
            hi: [40.0, 24.0, 30.0],
        };
        let p = Phases::solved([4.0, 5.0, 6.0], None, &region, &|q| {
            [4.0 + 0.1 * q[0], 5.0, 6.0]
        })
        .unwrap();
        for q in [[1.0, 2.0, 3.0], [20.0, 23.0, 11.0], [39.0, 12.0, 29.0]] {
            let f = p.at(q);
            near(f.at[0], TAU * 10.0 * (1.0 + q[0] / 40.0).ln(), 2e-3);
            near(f.grad[0][0], TAU / (4.0 + 0.1 * q[0]), 2e-3);
            near(f.grad[0][1].hypot(f.grad[0][2]), 0.0, 1e-4);
            near(f.at[1], TAU * q[1] / 5.0, 1e-5);
        }
        let region = Region {
            lo: [-20.0, -20.0, 0.0],
            hi: [20.0, 20.0, 10.0],
        };
        let p = Phases::solved([4.0, 1.0, 5.0], Some(24), &region, &|q| {
            [4.0 + 0.1 * q[0].hypot(q[1]), 1.0, 5.0]
        })
        .unwrap();
        let zero = p.at([1e-6, 0.0, 0.0]).at[0];
        for q in [[7.0f64, 5.0, 3.0], [-12.0, 9.0, 8.0], [0.5, -18.0, 1.0]] {
            let r = q[0].hypot(q[1]);
            let f = p.at(q);
            near(f.at[0] - zero, TAU * 10.0 * (1.0 + r / 40.0).ln(), 0.02);
            let g = f.grad[0];
            near((g[0] * q[0] + g[1] * q[1]) / r, TAU / (4.0 + 0.1 * r), 0.01);
            near(f.at[1], 24.0 * q[1].atan2(q[0]), 1e-12);
        }
    }

    /// Invariant: where no phase has the wished gradient the solve gives
    /// the nearest one: for sizes that change across the cells no small
    /// change of the phase brings it nearer. An iteration stopped early,
    /// or weights on the edges, would still look right in the test above.
    #[test]
    fn a_size_across_the_cells_is_met_as_well_as_can_be() {
        let nodes = [14, 9, 11];
        let stride = [1, 14, 126];
        let toward = |n: usize| {
            let z = (n / 126) as f64;
            [1.0 + 0.2 * z, 0.0, 0.0]
        };
        let f = least_squares(nodes, 0.5, &toward);
        let miss = |f: &[f64]| {
            let mut sum = 0.0;
            for n in 0..f.len() {
                for a in 0..3 {
                    if n / stride[a] % nodes[a] + 1 < nodes[a] {
                        let m = n + stride[a];
                        let t = 0.25 * (toward(n)[a] + toward(m)[a]);
                        sum += (f[m] - f[n] - t).powi(2);
                    }
                }
            }
            sum
        };
        let least = miss(&f);
        assert!(least > 1.0);
        for n in (0..f.len()).step_by(97) {
            for d in [1e-3, -1e-3] {
                let mut g = f.clone();
                g[n] += d;
                assert!(miss(&g) > least);
            }
        }
        // The cells follow the size on average over the width: at half the
        // height the mean, more above and less below.
        let slope = |k: usize| f[13 + 14 * 4 + 126 * k] - f[14 * 4 + 126 * k];
        assert!(slope(0) < slope(5) && slope(5) < slope(10));
        near(slope(5), 13.0 * 0.5 * 2.0, 1e-9);
    }

    /// Invariant: a size that is not above zero is refused with the place
    /// it was found at.
    #[test]
    fn no_size_is_refused_with_its_place() {
        let region = Region {
            lo: [0.0; 3],
            hi: [10.0; 3],
        };
        let at = Phases::solved([1.0; 3], None, &region, &|q| [5.0 - q[2], 1.0, 1.0]).unwrap_err();
        assert!(at[2] >= 5.0, "{at:?}");
    }
}
