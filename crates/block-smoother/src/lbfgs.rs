//! The minimiser of the variational smoother: L-BFGS (Liu and Nocedal
//! 1989) with a backtracking Armijo line search over the free coordinates,
//! inside the ε continuation of Garanzha et al. 2021 (eq. 6): ε shrinks by
//! the relative energy decrease σ ≥ 1/10 per outer step, and while a corner
//! is folded by the amount that keeps the folded corner inside the barrier.
//! It stops when no corner is folded and an outer step lowers the energy
//! by less than `tolerance`.
//!
//! The same loop serves the hexahedral grids of KoflCraft's block mesher
//! and the plane sections of this crate: the grid enters only through
//! [`Objective`].

/// L-BFGS memory.
const MEMORY: usize = 8;
/// Descent steps in a row that lower the energy by less than 1e-10 of it
/// before an outer step ends.
const STALL_STEPS: usize = 5;
/// The thin barrier a valid grid keeps: ε of at most this times the
/// smallest det J.
pub const BARRIER: f64 = 1e-3;

/// A grid as the minimiser sees it.
pub trait Objective {
    /// Energy, its gradient by the free coordinates `u`, and the smallest
    /// corner det J, at the regularisation `eps`.
    fn evaluate(&self, u: &[f64], eps: f64) -> (f64, Vec<f64>, f64);
    /// Start the free coordinates afresh at `u` (tangents, normals taken
    /// there); returns the new coordinates, zero.
    fn rebase(&mut self, u: &[f64]) -> Vec<f64>;
    /// After a failed line search: whether the tangents may be stale, so
    /// that a rebase is worth trying (nodes on curved entities).
    fn stale_tangents(&self) -> bool {
        false
    }
}

/// Iteration limits.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Limits {
    /// Total L-BFGS iterations over all outer steps.
    pub max_iterations: usize,
    /// L-BFGS iterations per outer step (one value of ε).
    pub inner_iterations: usize,
    /// Stop when an outer step lowers the energy by less than this
    /// fraction and no corner is folded.
    pub tolerance: f64,
    /// Only unfold: stop as soon as every corner has at least this det J.
    /// ε then follows the fold alone, ε² = ε₀² + 0.04 det² with the most
    /// folded corner's det (the other rule of the same authors), which
    /// reaches the barrier in far fewer steps than eq. 6.
    pub unfold: Option<f64>,
}

/// ε₀ of [`Limits::unfold`].
const UNFOLD_EPSILON: f64 = 1e-3;
/// Outer steps without a less folded corner after which unfolding ends.
const UNFOLD_STALL: usize = 12;

/// Where the minimiser is, after each descent step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Step {
    /// Descent steps done, and the most it may take.
    pub iterations: usize,
    pub max_iterations: usize,
    /// Outer steps begun (values of ε).
    pub outer_steps: usize,
    /// Smallest det J of a corner against its target; not above zero
    /// while a corner is folded.
    pub min_det: f64,
}

/// What the minimiser did.
#[derive(Clone, Debug, PartialEq)]
pub struct Outcome {
    /// The free coordinates at the end (against the last rebase).
    pub u: Vec<f64>,
    pub iterations: usize,
    pub outer_steps: usize,
    pub converged: bool,
    pub energy_before: f64,
    pub energy_after: f64,
    /// Smallest det J at the start (ε = 0).
    pub min_det_before: f64,
    pub epsilon: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Minimises the energy of `problem` over `dofs` free coordinates from
/// zero. `weight` is a diagonal preconditioner (one value per coordinate);
/// `hmin` the shortest target edge, which sizes the first step (the worst
/// node moves by about 1 % of it).
pub fn minimise(
    problem: &mut dyn Objective,
    dofs: usize,
    weight: &[f64],
    hmin: f64,
    limits: &Limits,
    progress: &mut dyn FnMut(&Step),
) -> Outcome {
    let mut u = vec![0.0; dofs];
    let (_, _, d0) = problem.evaluate(&u, 0.0);
    // A valid start needs no regularisation beyond a thin barrier; a
    // folded start begins with ε = 1 (eq. 6 of the paper).
    let by_fold = |d: f64| UNFOLD_EPSILON.hypot(0.2 * d.min(0.0));
    let mut eps = match limits.unfold {
        Some(_) => by_fold(d0),
        None if d0 > 0.0 => BARRIER * d0.min(1.0),
        None => 1.0,
    };
    let (mut energy, mut g, mut dmin) = problem.evaluate(&u, eps);
    let energy_before = energy;
    let mut iterations = 0;
    let mut outer = 0;
    let mut converged = false;
    let mut opened = (f64::NEG_INFINITY, 0);
    while iterations < limits.max_iterations && dofs > 0 {
        outer += 1;
        let start_energy = energy;
        let mut s_hist: Vec<Vec<f64>> = Vec::new();
        let mut y_hist: Vec<Vec<f64>> = Vec::new();
        let mut inner = 0;
        let mut stalled = 0;
        while inner < limits.inner_iterations && iterations < limits.max_iterations {
            // two-loop recursion
            let mut q = g.clone();
            let mut alpha = vec![0.0; s_hist.len()];
            for k in (0..s_hist.len()).rev() {
                let rho = 1.0 / dot(&y_hist[k], &s_hist[k]);
                alpha[k] = rho * dot(&s_hist[k], &q);
                for (qi, yi) in q.iter_mut().zip(&y_hist[k]) {
                    *qi -= alpha[k] * yi;
                }
            }
            let gamma = match (s_hist.last(), y_hist.last()) {
                (Some(s), Some(y)) => {
                    let ydy: f64 = y.iter().zip(weight).map(|(a, w)| a * a * w).sum();
                    dot(s, y) / ydy
                }
                _ => {
                    // first step: move the worst node by about 1 % of its
                    // shortest edge scale
                    let gmax = g
                        .iter()
                        .zip(weight)
                        .fold(0.0f64, |a, (b, w)| a.max((b * w).abs()));
                    if gmax > 0.0 { 0.01 * hmin / gmax } else { 0.0 }
                }
            };
            q.iter_mut().zip(weight).for_each(|(v, w)| *v *= gamma * w);
            for k in 0..s_hist.len() {
                let rho = 1.0 / dot(&y_hist[k], &s_hist[k]);
                let beta = rho * dot(&y_hist[k], &q);
                for (qi, si) in q.iter_mut().zip(&s_hist[k]) {
                    *qi += (alpha[k] - beta) * si;
                }
            }
            let mut dir: Vec<f64> = q.iter().map(|v| -v).collect();
            let mut slope = dot(&g, &dir);
            if slope.is_nan() || slope >= 0.0 {
                dir = g
                    .iter()
                    .zip(weight)
                    .map(|(v, w)| -v * w * gamma.abs().max(1e-30))
                    .collect();
                slope = dot(&g, &dir);
                s_hist.clear();
                y_hist.clear();
            }
            if slope.is_nan() || slope >= 0.0 {
                break;
            }
            let mut step = 1.0;
            let mut accepted = None;
            for _ in 0..40 {
                let trial: Vec<f64> = u.iter().zip(&dir).map(|(a, d)| a + step * d).collect();
                let (e, gt, dt) = problem.evaluate(&trial, eps);
                if e.is_finite() && e <= energy + 1e-4 * step * slope {
                    accepted = Some((trial, e, gt, dt));
                    break;
                }
                step *= 0.5;
            }
            iterations += 1;
            inner += 1;
            progress(&Step {
                iterations,
                max_iterations: limits.max_iterations,
                outer_steps: outer,
                min_det: accepted.as_ref().map_or(dmin, |a| a.3),
            });
            let Some((trial, e, gt, dt)) = accepted else {
                // a stale curvature model: restart from steepest descent
                // once before giving up on this ε
                if s_hist.is_empty() {
                    break;
                }
                s_hist.clear();
                y_hist.clear();
                if problem.stale_tangents() {
                    // the tangents of curved entities may be stale too
                    u = problem.rebase(&u);
                    (energy, g, dmin) = problem.evaluate(&u, eps);
                }
                continue;
            };
            let s: Vec<f64> = trial.iter().zip(&u).map(|(a, b)| a - b).collect();
            let y: Vec<f64> = gt.iter().zip(&g).map(|(a, b)| a - b).collect();
            let sy = dot(&s, &y);
            let small = energy - e <= 1e-10 * energy.abs();
            u = trial;
            g = gt;
            energy = e;
            dmin = dt;
            if sy > 1e-16 * dot(&y, &y).sqrt() * dot(&s, &s).sqrt() {
                s_hist.push(s);
                y_hist.push(y);
                if s_hist.len() > MEMORY {
                    s_hist.remove(0);
                    y_hist.remove(0);
                }
            }
            stalled = if small { stalled + 1 } else { 0 };
            if stalled >= STALL_STEPS {
                break;
            }
        }
        // ε update (eq. 6 of the paper)
        if let Some(least) = limits.unfold {
            if dmin >= least {
                converged = true;
                break;
            }
            // what the fixed nodes fold stays folded
            if opened.0 == f64::NEG_INFINITY || dmin > opened.0 + 0.01 * opened.0.abs() {
                opened = (dmin, outer);
            } else if outer >= opened.1 + UNFOLD_STALL {
                break;
            }
        }
        let sigma = (1.0 - energy / start_energy).max(0.1);
        let decrease = (start_energy - energy) / start_energy.abs().max(f64::MIN_POSITIVE);
        let barrier = BARRIER * dmin.min(1.0);
        // done once valid, behind a thin barrier, and settled
        if dmin > 0.0 && eps <= barrier * (1.0 + 1e-9) && decrease < limits.tolerance {
            converged = true;
            break;
        }
        let new_eps = if dmin < 0.0 {
            let r = (dmin * dmin + eps * eps).sqrt();
            (1.0 - sigma * r / (dmin.abs() + r)) * eps
        } else {
            (1.0 - sigma) * eps
        };
        // a valid grid keeps a thin barrier
        eps = if limits.unfold.is_some() {
            by_fold(dmin)
        } else if dmin > 0.0 {
            new_eps.max(barrier)
        } else {
            new_eps
        };
        u = problem.rebase(&u);
        let (e, gn, dn) = problem.evaluate(&u, eps);
        energy = e;
        g = gn;
        dmin = dn;
    }
    Outcome {
        u,
        iterations,
        outer_steps: outer,
        converged,
        energy_before,
        energy_after: energy,
        min_det_before: d0,
        epsilon: eps,
    }
}
