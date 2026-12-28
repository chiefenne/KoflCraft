//! Lines and arcs found again in a polygon (PL-05): the outline of an STL
//! is a polygon of facet edges, and its arcs and straight runs are what
//! the designer drew.
//!
//! A run of at least three pieces whose corners all lie on one circle,
//! within the tolerance, is an arc (the circle by a least-squares fit:
//! Kasa, "A circle fitting procedure and its error analysis", IEEE Trans.
//! Instrum. Meas. 25, 1976). What is left between the arcs is cut at its
//! corners; a piece of it that is straight is a line, and a piece that
//! bends gently at every corner is a smooth curve through its points.

use super::{Curve, P2, cross, dist, dot, sub};

/// What was found, and how far it is from the polygon.
#[derive(Clone, Debug)]
pub struct Recognised {
    /// The curves in order round the polygon; the end of each is the start
    /// of the next, within `corner_error`.
    pub curves: Vec<Curve>,
    pub lines: usize,
    pub arcs: usize,
    pub smooth: usize,
    /// The largest distance of a corner of the polygon from its curve.
    pub corner_error: f64,
    /// The largest distance of the middle of a piece of the polygon from
    /// its curve: how far the facets are from the shape found.
    pub facet_error: f64,
}

/// A circle through points by least squares: centre and radius.
pub fn fit_circle(points: &[P2]) -> Option<(P2, f64)> {
    let n = points.len() as f64;
    if points.len() < 3 {
        return None;
    }
    let mean = [
        points.iter().map(|p| p[0]).sum::<f64>() / n,
        points.iter().map(|p| p[1]).sum::<f64>() / n,
    ];
    let (mut sxx, mut sxy, mut syy, mut sxz, mut syz, mut sz) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for p in points {
        let (x, y) = (p[0] - mean[0], p[1] - mean[1]);
        let z = x * x + y * y;
        sxx += x * x;
        sxy += x * y;
        syy += y * y;
        sxz += x * z;
        syz += y * z;
        sz += z;
    }
    let det = sxx * syy - sxy * sxy;
    if det.abs() <= 1e-14 * (sxx + syy).powi(2) {
        return None;
    }
    let cx = 0.5 * (sxz * syy - syz * sxy) / det;
    let cy = 0.5 * (syz * sxx - sxz * sxy) / det;
    let r = (cx * cx + cy * cy + sz / n).sqrt();
    r.is_finite().then_some(([mean[0] + cx, mean[1] + cy], r))
}

/// The turn at corner b from a to c, in radians, left positive.
fn turn(a: P2, b: P2, c: P2) -> f64 {
    let (u, v) = (sub(b, a), sub(c, b));
    cross(u, v).atan2(dot(u, v))
}

/// The arc through the points i..=j of the closed polygon (indices taken
/// round it), when they lie on one circle within the tolerance and turn
/// one way.
fn arc_through(p: &[P2], i: usize, count: usize, tolerance: f64) -> Option<(P2, f64)> {
    let n = p.len();
    let run: Vec<P2> = (0..count).map(|k| p[(i + k) % n]).collect();
    let (centre, radius) = fit_circle(&run)?;
    if !run.iter().all(|&q| (dist(q, centre) - radius).abs() <= tolerance) {
        return None;
    }
    let side = turn(run[0], run[1], run[2]).signum();
    for w in run.windows(3) {
        let t = turn(w[0], w[1], w[2]);
        // one way round, and no piece longer than a third of a turn
        if t * side <= 0.0 || t.abs() > 2.1 {
            return None;
        }
    }
    Some((centre, radius))
}

/// The curves of a closed polygon. `tolerance` is how far a corner may lie
/// from its arc or line; a corner that turns by more than `corner` radians
/// ends a smooth curve.
pub fn closed_polygon(points: &[P2], tolerance: f64, corner: f64) -> Option<Recognised> {
    // without repeated points
    let mut p: Vec<P2> = Vec::with_capacity(points.len());
    for &q in points {
        if p.last().is_none_or(|&l| dist(l, q) > tolerance) {
            p.push(q);
        }
    }
    while p.len() > 1 && dist(p[0], p[p.len() - 1]) <= tolerance {
        p.pop();
    }
    let n = p.len();
    if n < 3 {
        return None;
    }
    // the arc each piece belongs to: pieces are numbered by their first
    // corner
    let mut arc_of: Vec<Option<usize>> = vec![None; n];
    let mut arcs: Vec<(usize, usize, P2, f64)> = Vec::new();
    // the whole polygon one circle
    if n >= 6
        && let Some((centre, radius)) = arc_through(&p, 0, n, tolerance)
        && turn(p[n - 2], p[n - 1], p[0]) * turn(p[0], p[1], p[2]) > 0.0
        && turn(p[n - 1], p[0], p[1]) * turn(p[0], p[1], p[2]) > 0.0
    {
        let ccw = turn(p[0], p[1], p[2]) > 0.0;
        let curve = Curve::arc(centre, p[0], p[0], ccw);
        let facet_error = (0..n)
            .map(|i| {
                let m = [0.5 * (p[i][0] + p[(i + 1) % n][0]), 0.5 * (p[i][1] + p[(i + 1) % n][1])];
                (dist(m, centre) - radius).abs()
            })
            .fold(0.0, f64::max);
        let corner_error = p
            .iter()
            .map(|&q| (dist(q, centre) - radius).abs())
            .fold(0.0, f64::max);
        return Some(Recognised {
            curves: vec![curve],
            lines: 0,
            arcs: 1,
            smooth: 0,
            corner_error,
            facet_error,
        });
    }
    // start where no arc passes: at the sharpest corner
    let start = (0..n)
        .max_by(|&a, &b| {
            let t = |i: usize| turn(p[(i + n - 1) % n], p[i], p[(i + 1) % n]).abs();
            t(a).total_cmp(&t(b))
        })
        .unwrap_or(0);
    let mut k = 0;
    while k + 3 <= n {
        let i = (start + k) % n;
        // the longest run of corners from i on one circle
        let most = n - k + 1;
        let mut count = 4;
        let mut best = None;
        while count <= most {
            match arc_through(&p, i, count, tolerance) {
                Some(found) => best = Some((count, found)),
                None => break,
            }
            count += 1;
        }
        match best {
            Some((count, (centre, radius))) => {
                let id = arcs.len();
                arcs.push((i, count, centre, radius));
                for j in 0..count - 1 {
                    arc_of[(i + j) % n] = Some(id);
                }
                k += count - 1;
            }
            None => k += 1,
        }
    }
    let mut out = Recognised {
        curves: Vec::new(),
        lines: 0,
        arcs: 0,
        smooth: 0,
        corner_error: 0.0,
        facet_error: 0.0,
    };
    // round the polygon from the start: arcs, and the pieces between
    let mut k = 0;
    while k < n {
        let i = (start + k) % n;
        if let Some(id) = arc_of[i] {
            let (first, count, centre, radius) = arcs[id];
            let (a, b) = (p[first], p[(first + count - 1) % n]);
            let ccw = turn(a, p[(first + 1) % n], p[(first + 2) % n]) > 0.0;
            // the ends stay the polygon's corners: the arc about the
            // fitted centre from the one to the other
            let radius_a = dist(a, centre);
            out.corner_error = out.corner_error.max((dist(b, centre) - radius_a).abs());
            for j in 0..count - 1 {
                let (u, v) = (p[(first + j) % n], p[(first + j + 1) % n]);
                let m = [0.5 * (u[0] + v[0]), 0.5 * (u[1] + v[1])];
                out.facet_error = out.facet_error.max((dist(m, centre) - radius).abs());
                out.corner_error = out.corner_error.max((dist(u, centre) - radius).abs());
            }
            out.curves.push(Curve::arc(centre, a, b, ccw));
            out.arcs += 1;
            k += count - 1;
            continue;
        }
        // pieces up to the next arc or the end of the round
        let mut run = vec![p[i]];
        let mut j = 0;
        while k + j < n && arc_of[(i + j) % n].is_none() {
            run.push(p[(i + j + 1) % n]);
            j += 1;
        }
        k += j;
        // cut at the corners
        let mut from = 0;
        for c in 1..run.len() {
            let last = c + 1 == run.len();
            if !last && turn(run[c - 1], run[c], run[c + 1]).abs() <= corner {
                continue;
            }
            let piece = &run[from..=c];
            let (a, b) = (piece[0], piece[piece.len() - 1]);
            let straight = piece
                .iter()
                .all(|&q| super::curve::segment_distance(q, a, b) <= tolerance);
            if straight {
                out.curves.push(Curve::line(a, b));
                out.lines += 1;
            } else {
                // straight stretches inside a gentle curve are lines of
                // their own
                let mut s = 0;
                while s + 1 < piece.len() {
                    let mut e = s + 1;
                    while e + 1 < piece.len()
                        && (s..=e + 1).all(|m| {
                            super::curve::segment_distance(piece[m], piece[s], piece[e + 1])
                                <= tolerance
                        })
                    {
                        e += 1;
                    }
                    if e > s + 1 {
                        out.curves.push(Curve::line(piece[s], piece[e]));
                        out.lines += 1;
                        s = e;
                        continue;
                    }
                    // a bent stretch up to the next straight one
                    let mut e = s + 1;
                    while e + 1 < piece.len() {
                        let straight_ahead = e + 2 < piece.len()
                            && (e..=e + 2).all(|m| {
                                super::curve::segment_distance(piece[m], piece[e], piece[e + 2])
                                    <= tolerance
                            });
                        if straight_ahead {
                            break;
                        }
                        e += 1;
                    }
                    if e == s + 1 {
                        out.curves.push(Curve::line(piece[s], piece[e]));
                        out.lines += 1;
                    } else if let Some(c) = Curve::smooth(piece[s..=e].to_vec()) {
                        out.curves.push(c);
                        out.smooth += 1;
                    }
                    s = e;
                }
            }
            from = c;
        }
    }
    (!out.curves.is_empty()).then_some(out)
}

/// The curve through samples of one edge, taken in order along it: a line
/// when they lie on one, an arc when they lie on a circle, else a smooth
/// curve through them. `tolerance` as in [`closed_polygon`].
pub fn edge(samples: &[P2], tolerance: f64) -> Option<Curve> {
    let (a, b) = (*samples.first()?, *samples.last()?);
    if samples
        .iter()
        .all(|&q| super::curve::segment_distance(q, a, b) <= tolerance)
        && dist(a, b) > tolerance
    {
        return Some(Curve::line(a, b));
    }
    if samples.len() >= 4
        && let Some((centre, radius)) = fit_circle(samples)
        && samples
            .iter()
            .all(|&q| (dist(q, centre) - radius).abs() <= tolerance)
    {
        let ccw = turn(samples[0], samples[1], samples[2]) > 0.0;
        return Some(Curve::arc(centre, a, b, ccw));
    }
    Curve::smooth(samples.to_vec())
}
