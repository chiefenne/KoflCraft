//! Edge curves and node distributions (BS-06).
//!
//! The two-sided stretching is Vinokur's (M. Vinokur, "On one-dimensional
//! stretching functions for finite-difference calculations", J. Comput.
//! Phys. 50, 1983): u(ξ) = ½ (1 + tanh(δ (ξ − ½)) / tanh(δ/2)) and
//! s = u / (A + (1 − A) u), with sinh δ / δ = 1 / (N √(Δs₀ Δs₁)) and
//! A = √(Δs₁ / Δs₀). The slopes match the requested spacings; the achieved
//! first and last cell lengths are reported, not assumed.

use mesh_core::block::{Curve, Distribution, EdgeEnd};
use mesh_core::geometry::Vec3;

/// A curve between two points, evaluated at the fraction of its length.
#[derive(Clone, Debug)]
pub enum Evaluator {
    Line {
        a: Vec3,
        b: Vec3,
    },
    Arc {
        centre: Vec3,
        radius: f64,
        e1: Vec3,
        e2: Vec3,
        angle: f64,
    },
    Spline(Spline),
}

/// A natural cubic spline in the chord-length parameter, with a table of
/// arc length against parameter for evaluation by length.
#[derive(Clone, Debug)]
pub struct Spline {
    knots: Vec<f64>,
    points: Vec<Vec3>,
    /// Second derivatives at the knots.
    second: Vec<Vec3>,
    /// (parameter, arc length) samples, increasing.
    table: Vec<(f64, f64)>,
}

/// Samples of the arc-length table per spline segment.
const SPLINE_SAMPLES: usize = 64;

impl Spline {
    fn new(points: Vec<Vec3>) -> Result<Self, String> {
        let n = points.len();
        let mut knots = vec![0.0; n];
        for i in 1..n {
            let h = (points[i] - points[i - 1]).length();
            if h.is_nan() || h <= 0.0 {
                return Err("a spline repeats a point".into());
            }
            knots[i] = knots[i - 1] + h;
        }
        // natural spline: tridiagonal system for the second derivatives
        let mut second = vec![Vec3::ZERO; n];
        if n > 2 {
            let m = n - 2;
            let (mut diag, mut rhs) = (vec![0.0; m], vec![Vec3::ZERO; m]);
            let mut upper = vec![0.0; m];
            for r in 0..m {
                let i = r + 1;
                let (h0, h1) = (knots[i] - knots[i - 1], knots[i + 1] - knots[i]);
                diag[r] = 2.0 * (h0 + h1);
                upper[r] = h1;
                rhs[r] =
                    ((points[i + 1] - points[i]) / h1 - (points[i] - points[i - 1]) / h0) * 6.0;
            }
            // Thomas algorithm (the matrix is symmetric, lower = upper shifted)
            for r in 1..m {
                let w = upper[r - 1] / diag[r - 1];
                diag[r] -= w * upper[r - 1];
                rhs[r] = rhs[r] - rhs[r - 1] * w;
            }
            let mut x = vec![Vec3::ZERO; m];
            x[m - 1] = rhs[m - 1] / diag[m - 1];
            for r in (0..m - 1).rev() {
                x[r] = (rhs[r] - x[r + 1] * upper[r]) / diag[r];
            }
            second[1..n - 1].copy_from_slice(&x);
        }
        let mut s = Self {
            knots,
            points,
            second,
            table: Vec::new(),
        };
        let total = s.knots[n - 1];
        let samples = SPLINE_SAMPLES * (n - 1);
        let mut prev = s.eval(0.0);
        let mut length = 0.0;
        s.table.push((0.0, 0.0));
        for q in 1..=samples {
            let t = total * q as f64 / samples as f64;
            let p = s.eval(t);
            length += (p - prev).length();
            prev = p;
            s.table.push((t, length));
        }
        Ok(s)
    }

    fn eval(&self, t: f64) -> Vec3 {
        let n = self.knots.len();
        let i = match self.knots.partition_point(|&k| k <= t) {
            0 => 0,
            k if k >= n => n - 2,
            k => k - 1,
        };
        let (t0, t1) = (self.knots[i], self.knots[i + 1]);
        let h = t1 - t0;
        let (a, b) = ((t1 - t) / h, (t - t0) / h);
        self.points[i] * a
            + self.points[i + 1] * b
            + (self.second[i] * (a * a * a - a) + self.second[i + 1] * (b * b * b - b))
                * (h * h / 6.0)
    }

    fn length(&self) -> f64 {
        self.table[self.table.len() - 1].1
    }

    fn at(&self, s: f64) -> Vec3 {
        let target = s * self.length();
        let k = self
            .table
            .partition_point(|&(_, l)| l < target)
            .clamp(1, self.table.len() - 1);
        let ((t0, l0), (t1, l1)) = (self.table[k - 1], self.table[k]);
        let t = t0 + (t1 - t0) * ((target - l0) / (l1 - l0)).clamp(0.0, 1.0);
        self.eval(t)
    }
}

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

impl Evaluator {
    pub fn new(a: Vec3, b: Vec3, curve: &Curve) -> Result<Self, String> {
        if (b - a).length() <= 0.0 {
            return Err("an edge joins two coincident vertices".into());
        }
        match curve {
            Curve::Line => Ok(Self::Line { a, b }),
            Curve::Spline { through } => {
                if through.iter().any(|p| !p.is_finite()) {
                    return Err("a spline point is not finite".into());
                }
                let mut points = Vec::with_capacity(through.len() + 2);
                points.push(a);
                points.extend_from_slice(through);
                points.push(b);
                Ok(Self::Spline(Spline::new(points)?))
            }
            &Curve::Arc { through: p } => {
                let ab = b - a;
                let ap = p - a;
                let n = ab.cross(ap);
                let n2 = n.dot(n);
                if n2.is_nan() || n2 <= 1e-24 * ab.dot(ab) * ap.dot(ap) {
                    return Err("an arc's through-point is on the line of its ends".into());
                }
                // circumcentre relative to a
                let rel = (n.cross(ab) * ap.dot(ap) + ap.cross(n) * ab.dot(ab)) / (2.0 * n2);
                let centre = a + rel;
                let radius = rel.length();
                let e1 = unit(a - centre).ok_or("degenerate arc")?;
                // a → p → b turns positively about (p − a) × (b − a)
                let axis = unit(ap.cross(ab)).ok_or("degenerate arc")?;
                let e2 = axis.cross(e1);
                let angle_of = |q: Vec3| {
                    let d = q - centre;
                    let t = d.dot(e2).atan2(d.dot(e1));
                    if t < 0.0 {
                        t + std::f64::consts::TAU
                    } else {
                        t
                    }
                };
                let (tp, tb) = (angle_of(p), angle_of(b));
                if !(tp > 0.0 && tp < tb) {
                    return Err("an arc's through-point is not between its ends".into());
                }
                Ok(Self::Arc {
                    centre,
                    radius,
                    e1,
                    e2,
                    angle: tb,
                })
            }
        }
    }

    pub fn length(&self) -> f64 {
        match *self {
            Self::Line { a, b } => (b - a).length(),
            Self::Arc { radius, angle, .. } => radius * angle,
            Self::Spline(ref s) => s.length(),
        }
    }

    /// The point at fraction `s` of the length; exact at 0 and 1 only up to
    /// rounding, so callers place the end vertices themselves.
    pub fn at(&self, s: f64) -> Vec3 {
        match *self {
            Self::Line { a, b } => a + (b - a) * s,
            Self::Arc {
                centre,
                radius,
                e1,
                e2,
                angle,
            } => {
                let t = s * angle;
                centre + (e1 * t.cos() + e2 * t.sin()) * radius
            }
            Self::Spline(ref sp) => sp.at(s),
        }
    }

    /// The unit tangent at the start (`s = 0`) pointing along the curve,
    /// or at the end pointing back along it.
    pub fn end_tangent(&self, at_start: bool) -> Vec3 {
        let eps = 1e-6;
        let (p, q) = if at_start {
            (self.at(0.0), self.at(eps))
        } else {
            (self.at(1.0), self.at(1.0 - eps))
        };
        let d = q - p;
        d / d.length()
    }
}

/// Fractions s₀ = 0 < s₁ < … < s_n = 1 of the edge length for `n` cells.
pub fn fractions(law: &Distribution, n: usize, length: f64) -> Result<Vec<f64>, String> {
    if n == 0 {
        return Err("an edge needs at least one cell".into());
    }
    let uniform = || (0..=n).map(|k| k as f64 / n as f64).collect::<Vec<_>>();
    let s = match law {
        Distribution::Uniform => uniform(),
        &Distribution::Geometric { spacing, at } => {
            let h = positive(spacing, "geometric spacing")? / length;
            if h >= 1.0 {
                return Err(format!(
                    "the first spacing {spacing:e} is not shorter than the edge ({length:e})"
                ));
            }
            let r = growth_ratio(h, n)?;
            let mut s = Vec::with_capacity(n + 1);
            let (mut x, mut d) = (0.0, h);
            s.push(0.0);
            for _ in 0..n {
                x += d;
                d *= r;
                s.push(x);
            }
            let total = x;
            let mut s: Vec<f64> = s.into_iter().map(|v| v / total).collect();
            if at == EdgeEnd::End {
                s = s.iter().rev().map(|v| 1.0 - v).collect();
            }
            s
        }
        &Distribution::Tanh { first, last } => {
            let d0 = positive(first, "first spacing")? / length;
            let d1 = positive(last, "last spacing")? / length;
            if d0 + d1 >= 1.0 {
                return Err("the end spacings are longer than the edge together".into());
            }
            two_sided(d0, d1, n)?
        }
        Distribution::Growth { .. } => growth_law(law, n, length)?.0,
        Distribution::Tabulated { fractions } => {
            if fractions.len() != n + 1 {
                return Err(format!(
                    "a table of {} node positions gives {} cells, the edge has {n}",
                    fractions.len(),
                    fractions.len().saturating_sub(1)
                ));
            }
            let (a, z) = (fractions[0], fractions[n]);
            if a.abs() > 1e-9 || (z - 1.0).abs() > 1e-9 {
                return Err(format!(
                    "a table of node positions must run from 0 to 1, not from {a} to {z}"
                ));
            }
            fractions.to_vec()
        }
    };
    if s.windows(2).any(|w| w[1] <= w[0]) || s.iter().any(|v| !v.is_finite()) {
        return Err("the distribution is not strictly increasing at this precision".into());
    }
    let mut s = s;
    s[0] = 0.0;
    s[n] = 1.0;
    Ok(s)
}

fn positive(v: f64, what: &str) -> Result<f64, String> {
    if v.is_finite() && v > 0.0 {
        Ok(v)
    } else {
        Err(format!("{what} must be positive and finite"))
    }
}

/// Vinokur's two-sided stretching (J. Comput. Phys. 50, 1983) whose first
/// and last cells are `d0` and `d1` (fractions of the length). Vinokur's
/// end spacings are slopes of the stretching function, not cell lengths:
/// on a strongly stretched edge the end cells come out longer than the
/// slopes (0.0064 for 0.005 on 16 cells over 0.5). So the slopes are
/// corrected until the cells have the lengths asked for (a fixed point:
/// each slope scaled by the ratio of the cell asked to the cell made, to
/// 1e-12, at most 100 steps); where that cannot be reached (two cells
/// cannot have two free end cells) the closest distribution made is kept.
fn two_sided(d0: f64, d1: f64, n: usize) -> Result<Vec<f64>, String> {
    let mut s = vinokur(d0, d1, n)?;
    if n < 3 {
        return Ok(s);
    }
    let miss = |s: &[f64]| {
        (s[1] / d0 - 1.0)
            .abs()
            .max(((1.0 - s[n - 1]) / d1 - 1.0).abs())
    };
    let (mut f, mut l, mut worst) = (d0, d1, miss(&s));
    for _ in 0..100 {
        if worst < 1e-12 {
            break;
        }
        f *= d0 / s[1];
        l *= d1 / (1.0 - s[n - 1]);
        if !(f.is_finite() && l.is_finite()) || f + l >= 1.0 {
            break;
        }
        let Ok(next) = vinokur(f, l, n) else {
            break;
        };
        let m = miss(&next);
        if m.is_nan() || m >= worst {
            break;
        }
        (s, worst) = (next, m);
    }
    Ok(s)
}

/// Vinokur's two-sided stretching with end slopes `d0` and `d1`.
pub(crate) fn vinokur(d0: f64, d1: f64, n: usize) -> Result<Vec<f64>, String> {
    let b = 1.0 / (n as f64 * (d0 * d1).sqrt());
    let a = (d1 / d0).sqrt();
    let u: Box<dyn Fn(f64) -> f64> = if (b - 1.0).abs() < 1e-9 {
        Box::new(|x| x)
    } else if b > 1.0 {
        let delta = solve_increasing(|d| d.sinh() / d, b, 1e-12, 1.0)?;
        Box::new(move |x| 0.5 * (1.0 + (delta * (x - 0.5)).tanh() / (0.5 * delta).tanh()))
    } else {
        // sin δ / δ decreases from 1 to 0 on (0, π)
        let delta = solve_increasing(|d| -(d.sin() / d), -b, 1e-12, std::f64::consts::PI - 1e-12)?;
        Box::new(move |x| 0.5 * (1.0 + (delta * (x - 0.5)).tan() / (0.5 * delta).tan()))
    };
    let s: Vec<f64> = (0..=n)
        .map(|k| {
            if k == 0 {
                0.0
            } else if k == n {
                1.0
            } else {
                let u = u(k as f64 / n as f64);
                u / (a + (1.0 - a) * u)
            }
        })
        .collect();
    if s.windows(2).any(|w| w[1] <= w[0]) || s.iter().any(|v| !v.is_finite()) {
        return Err("the distribution is not strictly increasing at this precision".into());
    }
    Ok(s)
}

/// What a law could not hold on an edge of `n` cells and `length`, in
/// words for the report: only the growth law gives way (BS-06).
pub fn law_note(law: &Distribution, n: usize, length: f64) -> Option<String> {
    match law {
        Distribution::Growth { .. } => growth_law(law, n, length).ok()?.1,
        _ => None,
    }
}

/// The growth law (BS-06, the maintainer's rule of 2026-12-19): from each
/// end that has a first cell, cells grow by that end's ratio; no cell is
/// longer than the largest cell, and where the two growths and the cap
/// leave room the cells are even. Cell k of n is
///
/// ```text
/// c_k = min(h₁ r₁^(t k), h₂ r₂^(t (n−1−k)), m)
/// ```
///
/// with t = 1 and the even cell m (between the larger end cell and the
/// largest cell) solved so that the cells fill the edge. Where no such m
/// exists the cells give way in this order: too long → t lowered below 1
/// (the ratios drop); too short → m above the largest cell, then t raised
/// above 1. Where not even equal end cells fit, the two-sided law (both
/// ends) or the geometric law (one end) is used. Each of these is named
/// in the note. Our own law: ICEM CFD's BiGeometric is described only in
/// words (two growths, an even middle) in its public help; no code or
/// formula of it was used.
fn growth_law(
    law: &Distribution,
    n: usize,
    length: f64,
) -> Result<(Vec<f64>, Option<String>), String> {
    let &Distribution::Growth {
        first,
        first_ratio,
        last,
        last_ratio,
        largest,
    } = law
    else {
        return Err("not a growth law".into());
    };
    for (r, what) in [(first_ratio, "first ratio"), (last_ratio, "last ratio")] {
        if !(r.is_finite() && r >= 1.0) {
            return Err(format!("the {what} must be at least 1, not {r}"));
        }
    }
    let rel = |v: Option<f64>, what: &str| -> Result<Option<f64>, String> {
        v.map(|v| positive(v, what).map(|v| v / length)).transpose()
    };
    let h1 = rel(first, "first cell")?;
    let h2 = rel(last, "last cell")?;
    let cap = rel(largest, "largest cell")?;
    let uniform: Vec<f64> = (0..=n).map(|k| k as f64 / n as f64).collect();
    let even = 1.0 / n as f64;
    let mut notes: Vec<String> = Vec::new();
    let lo = match (h1, h2) {
        (None, None) => {
            if cap.is_some_and(|c| c < even * (1.0 - 1e-12)) {
                notes.push(format!(
                    "the largest cell {:.4e} is shorter than the even cell {:.4e}; even cells kept",
                    cap.unwrap_or(even) * length,
                    even * length
                ));
            }
            return Ok((uniform, join(notes)));
        }
        (a, b) => a.unwrap_or(0.0).max(b.unwrap_or(0.0)),
    };
    if h1.unwrap_or(0.0) + h2.unwrap_or(0.0) > 1.0 || lo >= 1.0 {
        return Err("the end cells are longer than the edge".into());
    }
    if n == 1 {
        return Ok((vec![0.0, 1.0], None));
    }
    let (g1, g2) = (first_ratio.ln(), last_ratio.ln());
    let sizes = |t: f64, m: f64| -> Vec<f64> {
        (0..n)
            .map(|k| {
                let a = h1.map_or(f64::INFINITY, |h| h * (t * g1 * k as f64).exp());
                let b = h2.map_or(f64::INFINITY, |h| h * (t * g2 * (n - 1 - k) as f64).exp());
                a.min(b).min(m)
            })
            .collect()
    };
    let total = |t: f64, m: f64| sizes(t, m).iter().sum::<f64>();
    let mut cap = cap.unwrap_or(f64::INFINITY);
    if cap < lo {
        notes.push(format!(
            "the largest cell {:.4e} is shorter than an end cell; raised to {:.4e}",
            cap * length,
            lo * length
        ));
        cap = lo;
    }
    // the longest cell the two growths reach without a cap
    let top = sizes(1.0, f64::INFINITY).into_iter().fold(0.0, f64::max);
    let m_hi = cap.min(top);
    let fill = |c: Vec<f64>| -> Vec<f64> {
        let sum: f64 = c.iter().sum();
        let mut s = Vec::with_capacity(n + 1);
        let mut acc = 0.0;
        s.push(0.0);
        for h in &c[..n - 1] {
            acc += h;
            s.push(acc / sum);
        }
        s.push(1.0);
        s
    };
    let (t, m) = if total(1.0, lo) <= 1.0 && total(1.0, m_hi) >= 1.0 {
        (1.0, bisect(|m| total(1.0, m), 1.0, lo, m_hi))
    } else if total(1.0, m_hi) < 1.0 {
        // too short: first the cap gives way, then the ratios rise
        if m_hi < top && total(1.0, top) >= 1.0 {
            let m = bisect(|m| total(1.0, m), 1.0, m_hi, top);
            notes.push(format!(
                "cells up to {:.4e} needed to fill the edge, longer than the largest cell {:.4e}",
                m * length,
                cap * length
            ));
            (1.0, m)
        } else {
            let mut hi = 2.0;
            while total(hi, f64::INFINITY) < 1.0 && hi < 1e6 {
                hi *= 2.0;
            }
            if g1.max(g2) <= 0.0 || total(hi, f64::INFINITY) < 1.0 {
                return fallback(law, h1, h2, n, length, notes, "too short");
            }
            let t = bisect(|t| total(t, f64::INFINITY), 1.0, 1.0, hi);
            if cap.is_finite() {
                notes.push(format!(
                    "the largest cell {:.4e} cannot be held with {n} cells",
                    cap * length
                ));
            }
            notes.push(format!(
                "ratios raised to {:.4} and {:.4} to fill the edge",
                (t * g1).exp(),
                (t * g2).exp()
            ));
            (t, f64::INFINITY)
        }
    } else {
        // too long: the ratios drop
        if total(0.0, cap) > 1.0 {
            return fallback(law, h1, h2, n, length, notes, "too long");
        }
        let t = bisect(|t| total(t, cap), 1.0, 0.0, 1.0);
        notes.push(format!(
            "ratios lowered to {:.4} and {:.4} to fit {n} cells",
            (t * g1).exp(),
            (t * g2).exp()
        ));
        (t, cap)
    };
    let s = fill(sizes(t, m));
    for (h, cell, end) in [(h1, s[1], "first"), (h2, 1.0 - s[n - 1], "last")] {
        if let Some(h) = h
            && (cell - h).abs() > 1e-6 * h
        {
            notes.push(format!(
                "the {end} cell is {:.4e}, not {:.4e}: the growth from the other end stays shorter",
                cell * length,
                h * length
            ));
        }
    }
    Ok((s, join(notes)))
}

/// The growth law where not even equal end cells fit `n` cells.
fn fallback(
    law: &Distribution,
    h1: Option<f64>,
    h2: Option<f64>,
    n: usize,
    length: f64,
    mut notes: Vec<String>,
    why: &str,
) -> Result<(Vec<f64>, Option<String>), String> {
    let _ = law;
    let (s, used) = match (h1, h2) {
        (Some(a), Some(b)) => (two_sided(a, b, n)?, "the two-sided (tanh) law"),
        (Some(a), None) => (
            fractions(
                &Distribution::Geometric {
                    spacing: a * length,
                    at: EdgeEnd::Start,
                },
                n,
                length,
            )?,
            "the geometric law",
        ),
        (None, Some(b)) => (
            fractions(
                &Distribution::Geometric {
                    spacing: b * length,
                    at: EdgeEnd::End,
                },
                n,
                length,
            )?,
            "the geometric law",
        ),
        (None, None) => ((0..=n).map(|k| k as f64 / n as f64).collect(), "even cells"),
    };
    notes.push(format!(
        "{n} cells growing from the end cells are {why} for the edge; {used} keeps the end cells"
    ));
    Ok((s, join(notes)))
}

fn join(notes: Vec<String>) -> Option<String> {
    (!notes.is_empty()).then(|| notes.join("; "))
}

/// Bisection for f(x) = target with f non-decreasing on [lo, hi].
fn bisect(f: impl Fn(f64) -> f64, target: f64, lo: f64, hi: f64) -> f64 {
    let (mut lo, mut hi) = (lo, hi);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The ratio r with h (rⁿ − 1)/(r − 1) = 1 (fractions of the length).
fn growth_ratio(h: f64, n: usize) -> Result<f64, String> {
    let sum = |r: f64| (0..n).fold((0.0, 1.0), |(s, p), _| (s + p, p * r)).0 * h;
    if (sum(1.0) - 1.0).abs() < 1e-14 {
        return Ok(1.0);
    }
    let mut hi = 2.0;
    while sum(hi) < 1.0 {
        hi *= 2.0;
        if hi > 1e6 {
            return Err("the spacing is too small for the cell count".into());
        }
    }
    solve_increasing(sum, 1.0, 1e-300, hi)
}

/// Bisection for f(x) = target with f increasing on [lo, hi].
fn solve_increasing(f: impl Fn(f64) -> f64, target: f64, lo: f64, hi: f64) -> Result<f64, String> {
    let (mut lo, mut hi) = (lo, hi);
    let mut hi_v = f(hi);
    while hi_v < target {
        hi *= 2.0;
        hi_v = f(hi);
        if !hi_v.is_finite() {
            return Err("no stretching parameter matches the spacings".into());
        }
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(0.5 * (lo + hi))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: a geometric law gives the requested first spacing and a
    /// constant ratio. A wrong ratio solve breaks it; the grid tests would
    /// only see a different but valid grid.
    #[test]
    fn geometric_hits_the_first_spacing() {
        let s = fractions(
            &Distribution::Geometric {
                spacing: 0.01,
                at: EdgeEnd::Start,
            },
            20,
            2.0,
        )
        .unwrap();
        assert!((s[1] * 2.0 - 0.01).abs() < 1e-12);
        let r0 = (s[2] - s[1]) / s[1];
        let r1 = (s[20] - s[19]) / (s[19] - s[18]);
        assert!((r0 - r1).abs() < 1e-9);
        let e = fractions(
            &Distribution::Geometric {
                spacing: 0.01,
                at: EdgeEnd::End,
            },
            20,
            2.0,
        )
        .unwrap();
        assert!(((1.0 - e[19]) * 2.0 - 0.01).abs() < 1e-12);
    }

    /// Invariant: the two-sided law makes its first and last cells as long
    /// as asked (to 1e-9 of the cell) and stays monotone: strong and mild
    /// stretching, unequal ends, and the weak branch (end cells longer than
    /// the uniform cell). Dropping the correction of Vinokur's end slopes
    /// breaks it (end cells 12 % to 90 % too long on these edges); the grid
    /// tests would only see a different, valid grid.
    #[test]
    fn tanh_hits_both_end_cells() {
        for (first, last, n, length) in [
            (0.001, 0.004, 40, 1.0),
            (0.005, 0.005, 16, 0.5),
            (0.005, 0.0257, 13, 0.35),
            (0.04, 0.04, 10, 1.0),
            (0.15, 0.12, 10, 1.0),
        ] {
            let s = fractions(&Distribution::Tanh { first, last }, n, length).unwrap();
            let (a, z) = (s[1] * length, (1.0 - s[n - 1]) * length);
            assert!((a / first - 1.0).abs() < 1e-9, "{first} {n}: first {a}");
            assert!((z / last - 1.0).abs() < 1e-9, "{last} {n}: last {z}");
            assert!(s.windows(2).all(|w| w[1] > w[0]));
        }
        // two cells cannot take two end cells: the plain law, still valid
        let two = fractions(
            &Distribution::Tanh {
                first: 0.1,
                last: 0.3,
            },
            2,
            1.0,
        )
        .unwrap();
        assert!(two[1] > 0.0 && two[1] < 1.0);
    }

    #[test]
    fn arc_through_a_quarter() {
        let e = Evaluator::new(
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            &Curve::Arc {
                through: Vec3::new(0.5f64.sqrt(), 0.5f64.sqrt(), 0.0),
            },
        )
        .unwrap();
        assert!((e.length() - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
        let m = e.at(0.5);
        assert!((m.length() - 1.0).abs() < 1e-12 && (m.x - m.y).abs() < 1e-12);
        assert!(
            Evaluator::new(
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                &Curve::Arc {
                    through: Vec3::new(2.0, -1.0, 0.0)
                }
            )
            .is_err()
        );
    }

    /// Invariant: a spline through points of a circle follows the circle
    /// closely and is evaluated by arc length.
    #[test]
    fn spline_through_a_half_circle() {
        let through: Vec<Vec3> = (1..40)
            .map(|i| {
                let t = std::f64::consts::PI * i as f64 / 40.0;
                Vec3::new(t.cos(), t.sin(), 0.0)
            })
            .collect();
        let e = Evaluator::new(
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
            &Curve::Spline { through },
        )
        .unwrap();
        assert!((e.length() - std::f64::consts::PI).abs() < 1e-3);
        for k in 1..10 {
            let p = e.at(k as f64 / 10.0);
            assert!((p.length() - 1.0).abs() < 1e-4, "{k}: {}", p.length());
            let angle = p.y.atan2(p.x) / std::f64::consts::PI;
            assert!((angle - k as f64 / 10.0).abs() < 1e-3);
        }
        let t = e.end_tangent(true);
        assert!(t.y > 0.999);
    }

    fn cells(s: &[f64], length: f64) -> Vec<f64> {
        s.windows(2).map(|w| (w[1] - w[0]) * length).collect()
    }

    fn growth(
        first: Option<f64>,
        first_ratio: f64,
        last: Option<f64>,
        last_ratio: f64,
        largest: Option<f64>,
    ) -> Distribution {
        Distribution::Growth {
            first,
            first_ratio,
            last,
            last_ratio,
            largest,
        }
    }

    /// Invariant: where they fit, the growth law holds both end cells,
    /// grows from each end by at most its own ratio, keeps every cell at or
    /// below the largest cell, and is even between, with no note. Breaking
    /// change: one shared ratio (the smoother's two-end law), a missing cap
    /// or a sum that does not fill the edge. No other test builds this law.
    #[test]
    fn growth_holds_cells_ratios_and_largest_cell() {
        let (n, length) = (40, 2.0);
        let law = growth(Some(0.01), 1.2, Some(0.02), 1.1, Some(0.08));
        let s = fractions(&law, n, length).unwrap();
        assert_eq!(law_note(&law, n, length), None);
        let c = cells(&s, length);
        assert!(
            (c[0] - 0.01).abs() < 1e-9 && (c[n - 1] - 0.02).abs() < 1e-9,
            "{c:?}"
        );
        assert!(c.iter().all(|&h| h <= 0.08 * (1.0 + 1e-9)), "{c:?}");
        let top = c.iter().copied().fold(0.0, f64::max);
        let even = c.iter().filter(|&&h| (h - top).abs() < 1e-9 * top).count();
        assert!(even >= 3, "an even middle: {c:?}");
        for k in 1..n {
            let r = c[k] / c[k - 1];
            assert!(
                (1.0 / 1.1 - 1e-9..=1.2 + 1e-9).contains(&r),
                "cell {k}: {r}"
            );
        }
        // reading the law from the other end gives the mirrored nodes
        let back = fractions(&law.reversed(), n, length).unwrap();
        for (a, b) in s.iter().zip(back.iter().rev()) {
            assert!((a - (1.0 - b)).abs() < 1e-12);
        }
    }

    /// Invariant: too many cells for the growths lower the ratios (named
    /// in the note) and keep the end cells; too few let the cells grow
    /// past the largest cell (named) and keep the end cells and ratios.
    /// Breaking change: a silent change of an end cell. No other test
    /// reaches these branches.
    #[test]
    fn growth_gives_way_in_the_agreed_order() {
        // many cells and no cap: the even middle takes them, no note
        let law = growth(Some(0.01), 1.3, Some(0.01), 1.3, None);
        assert_eq!(law_note(&law, 60, 1.0), None);
        // cells growing to the larger end cell overfill the edge
        let law = growth(Some(0.01), 1.3, Some(0.05), 1.3, None);
        let (n, length) = (30, 1.0);
        let c = cells(&fractions(&law, n, length).unwrap(), length);
        let note = law_note(&law, n, length).unwrap();
        assert!(note.contains("ratios lowered"), "{note}");
        assert!(
            (c[0] - 0.01).abs() < 1e-9 && (c[n - 1] - 0.05).abs() < 1e-9,
            "{c:?}"
        );
        let capped = growth(Some(0.05), 1.3, None, 1.0, Some(0.08));
        let (n, length) = (10, 1.0);
        let c = cells(&fractions(&capped, n, length).unwrap(), length);
        let note = law_note(&capped, n, length).unwrap();
        assert!(note.contains("longer than the largest cell"), "{note}");
        assert!(!note.contains("ratios"), "{note}");
        assert!(
            (c[0] - 0.05).abs() < 1e-9 && (c[1] / c[0] - 1.3).abs() < 1e-9,
            "{c:?}"
        );
        // still too short without the cap: the ratio rises
        let short = growth(Some(0.01), 1.2, None, 1.0, Some(0.05));
        let c = cells(&fractions(&short, n, length).unwrap(), length);
        let note = law_note(&short, n, length).unwrap();
        assert!(note.contains("ratios raised"), "{note}");
        assert!((c[0] - 0.01).abs() < 1e-9, "{c:?}");
        // even cells of the end size are too long: the tanh law keeps them
        let fall = growth(Some(0.2), 1.2, Some(0.2), 1.2, None);
        let c = cells(&fractions(&fall, 8, 1.0).unwrap(), 1.0);
        let note = law_note(&fall, 8, 1.0).unwrap();
        assert!(note.contains("two-sided"), "{note}");
        assert!(
            (c[0] - 0.2).abs() < 1e-6 && (c[7] - 0.2).abs() < 1e-6,
            "{c:?}"
        );
    }

    /// Invariant: a free end grows from the other end only, and a ratio
    /// below 1 is refused. Breaking change: a free end read as a zero cell.
    #[test]
    fn growth_with_one_free_end() {
        let law = growth(None, 1.0, Some(0.005), 1.15, None);
        let c = cells(&fractions(&law, 20, 1.0).unwrap(), 1.0);
        assert!((c[19] - 0.005).abs() < 1e-9, "{c:?}");
        assert!(c[0] > c[19]);
        let bad = growth(Some(0.01), 0.9, None, 1.0, None);
        assert!(fractions(&bad, 10, 1.0).is_err());
    }

    /// Invariant: a table gives its own nodes, reversed reads it from the
    /// other end, and a table of the wrong size or range is refused.
    /// Breaking change: the table resampled or its count ignored. No other
    /// test reads a table.
    #[test]
    fn tabulated_gives_its_nodes() {
        let law = Distribution::Tabulated {
            fractions: vec![0.0, 0.1, 0.35, 1.0].into(),
        };
        assert_eq!(fractions(&law, 3, 5.0).unwrap(), vec![0.0, 0.1, 0.35, 1.0]);
        let back = fractions(&law.reversed(), 3, 5.0).unwrap();
        assert!((back[1] - 0.65).abs() < 1e-12 && (back[2] - 0.9).abs() < 1e-12);
        assert!(fractions(&law, 4, 5.0).is_err());
        let off = Distribution::Tabulated {
            fractions: vec![0.0, 0.5, 0.9].into(),
        };
        assert!(fractions(&off, 2, 1.0).is_err());
        let back = Distribution::Tabulated {
            fractions: vec![0.0, 0.6, 0.4, 1.0].into(),
        };
        assert!(fractions(&back, 3, 1.0).is_err());
    }
}
