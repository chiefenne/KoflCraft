//! Conjugate gradients with an algebraic multigrid preconditioner for the
//! symmetric positive definite matrices of the field solves: smoothed
//! aggregation (Vaněk, Mandel & Brezina 1996) with a V-cycle whose
//! smoother is one Gauss-Seidel sweep forwards before and one backwards
//! after the coarse correction, so the cycle is a symmetric operator.
//!
//! The Jacobi-preconditioned solver of [`super::sparse`] needs a number
//! of iterations that grows with the number of cells across the domain,
//! and with thin wall layers that is thousands. Here it is tens.

use super::sparse::{Csr, SolveStats};

/// A level is not coarsened below this many unknowns; it is solved directly.
const COARSEST: usize = 400;
const MAX_LEVELS: usize = 16;
/// Two unknowns are strongly coupled when `|a_ij| >= STRENGTH * sqrt(a_ii a_jj)`
/// on the finest level; the factor halves from level to level.
const STRENGTH: f64 = 0.08;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The transpose of a matrix with `columns` columns.
fn transpose(m: &Csr, columns: usize) -> Csr {
    let mut start = vec![0usize; columns + 1];
    for &c in &m.col {
        start[c + 1] += 1;
    }
    for c in 0..columns {
        start[c + 1] += start[c];
    }
    let mut next = start.clone();
    let mut col = vec![0usize; m.col.len()];
    let mut val = vec![0.0; m.val.len()];
    for i in 0..m.n {
        for k in m.start[i]..m.start[i + 1] {
            let at = next[m.col[k]];
            next[m.col[k]] += 1;
            col[at] = i;
            val[at] = m.val[k];
        }
    }
    Csr {
        n: columns,
        start,
        col,
        val,
    }
}

/// The product `a b`, where `b` has `columns` columns.
fn multiply(a: &Csr, b: &Csr, columns: usize) -> Csr {
    let mut start = Vec::with_capacity(a.n + 1);
    start.push(0);
    let mut col = Vec::new();
    let mut val = Vec::new();
    let mut slot = vec![usize::MAX; columns];
    for i in 0..a.n {
        let first = col.len();
        for k in a.start[i]..a.start[i + 1] {
            let (j, v) = (a.col[k], a.val[k]);
            for l in b.start[j]..b.start[j + 1] {
                let c = b.col[l];
                if slot[c] == usize::MAX || slot[c] < first {
                    slot[c] = col.len();
                    col.push(c);
                    val.push(v * b.val[l]);
                } else {
                    val[slot[c]] += v * b.val[l];
                }
            }
        }
        // rows sorted by column, as `Csr::diagonal` and the smoother expect nothing else
        let mut row: Vec<(usize, f64)> = col[first..]
            .iter()
            .copied()
            .zip(val[first..].iter().copied())
            .collect();
        row.sort_unstable_by_key(|e| e.0);
        for (k, (c, v)) in row.into_iter().enumerate() {
            col[first + k] = c;
            val[first + k] = v;
            slot[c] = first + k;
        }
        start.push(col.len());
    }
    Csr {
        n: a.n,
        start,
        col,
        val,
    }
}

/// The aggregate of every unknown and the number of aggregates.
fn aggregate(a: &Csr, diagonal: &[f64], strength: f64) -> (Vec<usize>, usize) {
    const NONE: usize = usize::MAX;
    let n = a.n;
    let strong = |i: usize, k: usize| {
        let j = a.col[k];
        j != i && a.val[k].abs() >= strength * (diagonal[i] * diagonal[j]).abs().sqrt()
    };
    let mut of = vec![NONE; n];
    let mut count = 0;
    // an unknown whose strong neighbours are all free starts an aggregate with them
    for i in 0..n {
        if of[i] != NONE {
            continue;
        }
        let row = a.start[i]..a.start[i + 1];
        let mut any = false;
        let mut free = true;
        for k in row.clone() {
            if strong(i, k) {
                any = true;
                free &= of[a.col[k]] == NONE;
            }
        }
        if any && free {
            of[i] = count;
            for k in row {
                if strong(i, k) {
                    of[a.col[k]] = count;
                }
            }
            count += 1;
        }
    }
    // the others join the aggregate of their strongest neighbour of that pass
    let first = of.clone();
    for i in 0..n {
        if of[i] != NONE {
            continue;
        }
        let mut best = (0.0, NONE);
        for k in a.start[i]..a.start[i + 1] {
            let j = a.col[k];
            if strong(i, k) && first[j] != NONE && a.val[k].abs() > best.0 {
                best = (a.val[k].abs(), first[j]);
            }
        }
        of[i] = best.1;
    }
    // what is left forms aggregates of its own
    for i in 0..n {
        if of[i] != NONE {
            continue;
        }
        of[i] = count;
        for k in a.start[i]..a.start[i + 1] {
            if strong(i, k) && of[a.col[k]] == NONE {
                of[a.col[k]] = count;
            }
        }
        count += 1;
    }
    (of, count)
}

/// An estimate of the largest eigenvalue of `D^-1 A` (power iteration).
fn spectral_radius(a: &Csr, diagonal: &[f64]) -> f64 {
    let n = a.n;
    // a start vector that is no eigenvector of a regular grid
    let mut x: Vec<f64> = (0..n)
        .map(|i| 1.0 + ((i * 7919) % 104_729) as f64 / 104_729.0)
        .collect();
    let mut y = vec![0.0; n];
    let mut radius = 1.0;
    for _ in 0..15 {
        let norm = dot(&x, &x).sqrt();
        if norm == 0.0 || !norm.is_finite() {
            break;
        }
        for v in &mut x {
            *v /= norm;
        }
        a.mul(&x, &mut y);
        for (v, d) in y.iter_mut().zip(diagonal) {
            *v /= d;
        }
        radius = dot(&y, &y).sqrt();
        std::mem::swap(&mut x, &mut y);
    }
    radius
}

struct Level {
    a: Csr,
    diagonal: Vec<f64>,
    /// To the next finer level's unknowns from this level's coarse ones.
    prolong: Csr,
    restrict: Csr,
}

/// A hierarchy of coarser matrices of one matrix.
pub struct Multigrid {
    levels: Vec<Level>,
    /// The coarsest matrix and its Cholesky factor (lower triangle by
    /// rows), or `None` when it is not positive definite in floating
    /// point: then it is smoothed only.
    coarsest: Csr,
    coarsest_diagonal: Vec<f64>,
    factor: Option<Vec<f64>>,
}

fn cholesky(a: &Csr) -> Option<Vec<f64>> {
    let n = a.n;
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for k in a.start[i]..a.start[i + 1] {
            if a.col[k] <= i {
                l[i * n + a.col[k]] = a.val[k];
            }
        }
    }
    for j in 0..n {
        let mut d = l[j * n + j];
        for k in 0..j {
            d -= l[j * n + k] * l[j * n + k];
        }
        if d <= 0.0 || !d.is_finite() {
            return None;
        }
        let d = d.sqrt();
        l[j * n + j] = d;
        for i in j + 1..n {
            let mut s = l[i * n + j];
            for k in 0..j {
                s -= l[i * n + k] * l[j * n + k];
            }
            l[i * n + j] = s / d;
        }
    }
    Some(l)
}

fn gauss_seidel(a: &Csr, diagonal: &[f64], b: &[f64], x: &mut [f64], forwards: bool) {
    let mut relax = |i: usize| {
        let mut s = b[i];
        for k in a.start[i]..a.start[i + 1] {
            let j = a.col[k];
            if j != i {
                s -= a.val[k] * x[j];
            }
        }
        x[i] = s / diagonal[i];
    };
    if forwards {
        (0..a.n).for_each(&mut relax);
    } else {
        (0..a.n).rev().for_each(&mut relax);
    }
}

impl Multigrid {
    /// The hierarchy of a symmetric positive definite matrix.
    pub fn new(matrix: &Csr) -> Self {
        let mut levels = Vec::new();
        let mut a = matrix.clone();
        let mut strength = STRENGTH;
        while a.n > COARSEST && levels.len() < MAX_LEVELS {
            let diagonal = a.diagonal();
            if diagonal.iter().any(|d| d.is_nan() || *d <= 0.0) {
                break;
            }
            let (of, count) = aggregate(&a, &diagonal, strength);
            if count == 0 || 10 * count > 8 * a.n {
                break;
            }
            // the prolongation (1 - omega D^-1 A) applied to the constant of every aggregate
            let omega = 4.0 / (3.0 * spectral_radius(&a, &diagonal).max(1e-12));
            let mut entries = Vec::with_capacity(a.col.len() + a.n);
            for i in 0..a.n {
                entries.push((i, of[i], 1.0));
                for k in a.start[i]..a.start[i + 1] {
                    entries.push((i, of[a.col[k]], -omega * a.val[k] / diagonal[i]));
                }
            }
            let prolong = Csr::from_triplets(a.n, entries);
            let restrict = transpose(&prolong, count);
            let coarse = multiply(&restrict, &multiply(&a, &prolong, count), count);
            levels.push(Level {
                a,
                diagonal,
                prolong,
                restrict,
            });
            a = coarse;
            strength *= 0.5;
        }
        let factor = if a.n <= 4 * COARSEST {
            cholesky(&a)
        } else {
            None
        };
        Self {
            coarsest_diagonal: a.diagonal(),
            coarsest: a,
            levels,
            factor,
        }
    }

    /// The number of levels, the coarsest one included.
    pub fn levels(&self) -> usize {
        self.levels.len() + 1
    }

    /// Unknowns and stored entries of every level, the finest first.
    pub fn sizes(&self) -> Vec<(usize, usize)> {
        self.levels
            .iter()
            .map(|l| &l.a)
            .chain([&self.coarsest])
            .map(|a| (a.n, a.col.len()))
            .collect()
    }

    /// One V-cycle for the right-hand side `b` from the start 0: an
    /// approximation of `A^-1 b` that is a symmetric positive definite
    /// operator on `b`.
    pub fn cycle(&self, b: &[f64], x: &mut [f64]) {
        self.descend(0, b, x);
    }

    fn descend(&self, level: usize, b: &[f64], x: &mut [f64]) {
        x.fill(0.0);
        let Some(l) = self.levels.get(level) else {
            let n = self.coarsest.n;
            match &self.factor {
                Some(f) => {
                    for i in 0..n {
                        let mut s = b[i];
                        for k in 0..i {
                            s -= f[i * n + k] * x[k];
                        }
                        x[i] = s / f[i * n + i];
                    }
                    for i in (0..n).rev() {
                        let mut s = x[i];
                        for k in i + 1..n {
                            s -= f[k * n + i] * x[k];
                        }
                        x[i] = s / f[i * n + i];
                    }
                }
                None => {
                    for _ in 0..4 {
                        gauss_seidel(&self.coarsest, &self.coarsest_diagonal, b, x, true);
                    }
                    for _ in 0..4 {
                        gauss_seidel(&self.coarsest, &self.coarsest_diagonal, b, x, false);
                    }
                }
            }
            return;
        };
        gauss_seidel(&l.a, &l.diagonal, b, x, true);
        let mut residual = vec![0.0; l.a.n];
        l.a.mul(x, &mut residual);
        for (r, b) in residual.iter_mut().zip(b) {
            *r = b - *r;
        }
        let coarse = l.restrict.n;
        let mut rhs = vec![0.0; coarse];
        l.restrict.mul(&residual, &mut rhs);
        let mut correction = vec![0.0; coarse];
        self.descend(level + 1, &rhs, &mut correction);
        l.prolong.mul(&correction, &mut residual);
        for (x, c) in x.iter_mut().zip(&residual) {
            *x += c;
        }
        gauss_seidel(&l.a, &l.diagonal, b, x, false);
    }
}

/// The rows and columns of a matrix without a fixed value, as a system
/// of its own.
pub struct Reduced {
    /// The matrix of the free unknowns.
    pub matrix: Csr,
    /// The unknown of the full system behind every free one.
    pub free: Vec<usize>,
    /// The right-hand side: `b - A_fixed x_fixed`, on the free unknowns.
    pub rhs: Vec<f64>,
}

impl Reduced {
    pub fn new(a: &Csr, b: &[f64], fixed: &[Option<f64>]) -> Self {
        let mut index = vec![usize::MAX; a.n];
        let mut free = Vec::new();
        for i in 0..a.n {
            if fixed[i].is_none() {
                index[i] = free.len();
                free.push(i);
            }
        }
        let mut start = Vec::with_capacity(free.len() + 1);
        start.push(0);
        let (mut col, mut val) = (Vec::new(), Vec::new());
        let mut rhs = Vec::with_capacity(free.len());
        for &i in &free {
            let mut s = b[i];
            for k in a.start[i]..a.start[i + 1] {
                let j = a.col[k];
                match fixed[j] {
                    Some(value) => s -= a.val[k] * value,
                    None => {
                        col.push(index[j]);
                        val.push(a.val[k]);
                    }
                }
            }
            rhs.push(s);
            start.push(col.len());
        }
        Self {
            matrix: Csr {
                n: free.len(),
                start,
                col,
                val,
            },
            free,
            rhs,
        }
    }
}

/// Conjugate gradients for `apply(x) = rhs` with the preconditioner
/// `precondition` (both symmetric positive definite), from the start `x`.
pub fn conjugate_gradients(
    apply: &dyn Fn(&[f64], &mut [f64]),
    precondition: &dyn Fn(&[f64], &mut [f64]),
    rhs: &[f64],
    x: &mut [f64],
    tolerance: f64,
    max_iterations: usize,
) -> SolveStats {
    let n = rhs.len();
    let mut stats = SolveStats::default();
    let norm = dot(rhs, rhs).sqrt();
    if norm == 0.0 {
        x.fill(0.0);
        stats.converged = true;
        return stats;
    }
    let mut q = vec![0.0; n];
    apply(x, &mut q);
    let mut r: Vec<f64> = rhs.iter().zip(&q).map(|(b, a)| b - a).collect();
    let mut z = vec![0.0; n];
    precondition(&r, &mut z);
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    for it in 0..max_iterations {
        stats.iterations = it;
        stats.residual = dot(&r, &r).sqrt() / norm;
        if stats.residual <= tolerance {
            stats.converged = true;
            return stats;
        }
        apply(&p, &mut q);
        let pq = dot(&p, &q);
        if pq <= 0.0 || !pq.is_finite() {
            return stats;
        }
        let alpha = rz / pq;
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * q[i];
        }
        precondition(&r, &mut z);
        let next = dot(&r, &z);
        if next <= 0.0 || !next.is_finite() {
            break;
        }
        let beta = next / rz;
        rz = next;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
    }
    stats.iterations = max_iterations.min(stats.iterations + 1);
    stats.residual = dot(&r, &r).sqrt() / norm;
    stats.converged = stats.residual <= tolerance;
    stats
}

/// Solve `a x = b` for the rows without a fixed value, as
/// [`super::sparse::solve`] does, with the multigrid preconditioner.
pub fn solve(
    a: &Csr,
    b: &[f64],
    fixed: &[Option<f64>],
    tolerance: f64,
    max_iterations: usize,
) -> (Vec<f64>, SolveStats) {
    let reduced = Reduced::new(a, b, fixed);
    let multigrid = Multigrid::new(&reduced.matrix);
    let mut x = vec![0.0; reduced.free.len()];
    let stats = conjugate_gradients(
        &|v, out| reduced.matrix.mul(v, out),
        &|r, z| multigrid.cycle(r, z),
        &reduced.rhs,
        &mut x,
        tolerance,
        max_iterations,
    );
    let mut full: Vec<f64> = fixed.iter().map(|f| f.unwrap_or(0.0)).collect();
    for (value, &i) in x.iter().zip(&reduced.free) {
        full[i] = *value;
    }
    (full, stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 7-point Laplacian of an `n`³ grid whose spacing along z is
    /// `squeeze` times the others (thin layers).
    fn grid(n: usize, squeeze: f64) -> Csr {
        let id = |i: usize, j: usize, k: usize| i + n * (j + n * k);
        let mut t = Vec::new();
        let mut link = |a: usize, b: usize, w: f64| {
            t.extend([(a, a, w), (b, b, w), (a, b, -w), (b, a, -w)]);
        };
        for k in 0..n {
            for j in 0..n {
                for i in 0..n {
                    if i + 1 < n {
                        link(id(i, j, k), id(i + 1, j, k), 1.0);
                    }
                    if j + 1 < n {
                        link(id(i, j, k), id(i, j + 1, k), 1.0);
                    }
                    if k + 1 < n {
                        link(id(i, j, k), id(i, j, k + 1), 1.0 / (squeeze * squeeze));
                    }
                }
            }
        }
        Csr::from_triplets(n * n * n, t)
    }

    /// Keep: the multigrid solve gives the solution of the Jacobi solve
    /// on a grid with thin layers, in far fewer iterations. A wrong
    /// transpose, product or aggregate still converges (the outer
    /// iteration is conjugate gradients), only slowly: the iteration
    /// count is the test of the hierarchy.
    #[test]
    fn multigrid_solves_a_layered_grid_in_few_iterations() {
        let n = 24;
        let a = grid(n, 0.05);
        let fixed: Vec<Option<f64>> = (0..a.n)
            .map(|i| match i % n {
                0 => Some(0.0),
                r if r == n - 1 => Some(1.0),
                _ => None,
            })
            .collect();
        let b = vec![0.0; a.n];
        let (x, stats) = solve(&a, &b, &fixed, 1e-10, 200);
        assert!(stats.converged && stats.iterations < 40, "{stats:?}");
        let (reference, plain) = super::super::sparse::solve(&a, &b, &fixed, None, 1e-12, 20_000);
        assert!(
            plain.converged && plain.iterations > 2 * stats.iterations,
            "{plain:?}"
        );
        for (i, (v, r)) in x.iter().zip(&reference).enumerate() {
            assert!((v - r).abs() < 1e-7, "unknown {i}: {v} against {r}");
            assert!((v - (i % n) as f64 / (n - 1) as f64).abs() < 1e-7);
        }
    }

    /// Keep: a product and a transpose of small matrices against the
    /// values by hand; the hierarchy is built from nothing else.
    #[test]
    fn product_and_transpose_of_small_matrices() {
        // a = [1 2; 0 3; 4 0] (3 x 2), b = [1 0 2; 0 1 1] (2 x 3)
        let a = Csr::from_triplets(3, vec![(0, 0, 1.0), (0, 1, 2.0), (1, 1, 3.0), (2, 0, 4.0)]);
        let b = Csr::from_triplets(2, vec![(0, 0, 1.0), (0, 2, 2.0), (1, 1, 1.0), (1, 2, 1.0)]);
        let c = multiply(&a, &b, 3);
        let dense = |m: &Csr, columns: usize| -> Vec<Vec<f64>> {
            (0..m.n)
                .map(|i| {
                    let mut row = vec![0.0; columns];
                    for k in m.start[i]..m.start[i + 1] {
                        row[m.col[k]] += m.val[k];
                    }
                    row
                })
                .collect()
        };
        assert_eq!(
            dense(&c, 3),
            vec![
                vec![1.0, 2.0, 4.0],
                vec![0.0, 3.0, 3.0],
                vec![4.0, 0.0, 8.0]
            ]
        );
        assert_eq!(
            dense(&transpose(&a, 2), 3),
            vec![vec![1.0, 0.0, 4.0], vec![2.0, 3.0, 0.0]]
        );
    }
}
