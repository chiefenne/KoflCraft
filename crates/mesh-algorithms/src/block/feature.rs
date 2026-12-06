//! Feature curves of triangle surfaces (B2 part 3, BS-07).
//!
//! A sharp crease inside one surface (the ridge of a pent roof, the edge
//! of a chamfer, a closed trailing edge) is a curve that grid nodes on it
//! must stay on while they slide: a node on the crease moves along it, not
//! across it, and not off it into the tangent plane of either side.
//!
//! **Detection.** An edge of the triangles is a feature edge when its two
//! triangles meet at more than the sharp angle (the angle at which the
//! surface already keeps one normal per side, `attach::SHARP_DEG`), or when
//! more than two triangles share it. Feature edges are chained into curves
//! through the vertices with exactly two of them; a vertex with one or
//! three and more ends its curves (a corner), and a chain that comes back
//! to its start is closed. A chain also ends where it turns by more than
//! the sharp angle, so a curve is smooth between its ends.
//!
//! **Shape.** The chain's vertices lie on the crease; between them the
//! curve is a cubic (Bézier) segment with the tangents of the circles
//! through three neighbouring vertices at its ends and handles of length
//! (2/3) L tan(θ/4) / sin(θ/2), L the chord and θ the turn of the tangents:
//! the standard cubic of a circular arc, so a circular crease (a flange
//! rim, a valve seat) is followed to fourth order between its vertices,
//! where the chords are off by the sag. That is the curve counterpart of
//! the Phong surfaces of `attach` (exact to second order on arcs).
//!
//! **Closest point.** Each segment is sampled for a start and refined by
//! Newton steps on (B(t) − p)·B′(t) = 0 in [0, 1]; segments whose control
//! polygon box is farther than the best point so far are skipped (convex
//! hull property).
//!
//! Textbook geometry (the circle through three points; the cubic of an
//! arc, e.g. Riškus 2006, *Approximation of a cubic Bézier curve by
//! circular arcs and vice versa*; feature edges by dihedral angle as in
//! Hubeli and Gross 2001, *Multiresolution feature extraction for
//! unstructured meshes*), built clean room (LIC-03).

use std::collections::HashMap;
use std::sync::Arc;

use mesh_core::block::{ExactChain, ExactCurve};
use mesh_core::geometry::Vec3;

use super::attach::unit;

/// Samples per segment for the Newton start.
const SAMPLES: usize = 8;

/// Newton steps of a closest point on one segment at most.
const NEWTON_STEPS: usize = 12;

/// A smooth curve through points: cubic segments between them; or a chain
/// of exact CAD edges, one segment each.
#[derive(Clone, Debug)]
pub struct FeatureCurve {
    /// The Bézier control points of each segment.
    segments: Vec<[Vec3; 4]>,
    /// The exact edges, each with `true` where the curve runs it from the
    /// start of its domain; empty for a curve through points.
    exact: Vec<(Arc<dyn ExactCurve>, bool)>,
    /// The box of each segment's control points.
    boxes: Vec<(Vec3, Vec3)>,
    pub closed: bool,
}

/// The closest point of a curve to a point.
#[derive(Clone, Copy, Debug)]
pub struct CurvePoint {
    pub point: Vec3,
    /// The unit tangent there.
    pub tangent: Vec3,
    /// At an end of an open curve.
    pub at_end: bool,
}

fn vmin(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x.min(b.x), a.y.min(b.y), a.z.min(b.z))
}

fn vmax(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x.max(b.x), a.y.max(b.y), a.z.max(b.z))
}

fn box_sq(q: Vec3, min: Vec3, max: Vec3) -> f64 {
    let d = |v: f64, lo: f64, hi: f64| (lo - v).max(v - hi).max(0.0);
    let (x, y, z) = (
        d(q.x, min.x, max.x),
        d(q.y, min.y, max.y),
        d(q.z, min.z, max.z),
    );
    x * x + y * y + z * z
}

/// The unit tangent at `p` of the circle through `a`, `p`, `b` (in this
/// order along the curve), or the chord direction when they are collinear.
fn circle_tangent_mid(a: Vec3, p: Vec3, b: Vec3) -> Option<Vec3> {
    let (u, w) = (a - p, b - p);
    let n = u.cross(w);
    let nn = n.dot(n);
    let chord = unit(b - a)?;
    if nn <= 1e-24 * u.dot(u) * w.dot(w) {
        return Some(chord);
    }
    // centre of the circle relative to p
    let c = (w * u.dot(u) - u * w.dot(w)).cross(n) / (2.0 * nn);
    let t = unit(n.cross(c * -1.0))?;
    Some(if t.dot(chord) < 0.0 { t * -1.0 } else { t })
}

/// The unit tangent at `a` of the circle through `a`, `p`, `b` (`a` an end
/// of the curve, the curve running towards `p`).
fn circle_tangent_end(a: Vec3, p: Vec3, b: Vec3) -> Option<Vec3> {
    let (u, w) = (p - a, b - a);
    let n = u.cross(w);
    let nn = n.dot(n);
    let towards = unit(u)?;
    if nn <= 1e-24 * u.dot(u) * w.dot(w) {
        return Some(towards);
    }
    let c = (w * u.dot(u) - u * w.dot(w)).cross(n) / (2.0 * nn);
    let t = unit(n.cross(c * -1.0))?;
    Some(if t.dot(towards) < 0.0 { t * -1.0 } else { t })
}

impl FeatureCurve {
    /// The smooth curve through `points` (at least two; `closed`: the last
    /// point joins the first, which is not repeated).
    pub fn new(points: &[Vec3], closed: bool) -> Option<Self> {
        let m = points.len();
        if m < 2 || (closed && m < 3) {
            return None;
        }
        let at = |i: isize| points[i.rem_euclid(m as isize) as usize];
        let mut tangents = Vec::with_capacity(m);
        for i in 0..m {
            let k = i as isize;
            let t = if closed || (i > 0 && i + 1 < m) {
                circle_tangent_mid(at(k - 1), at(k), at(k + 1))
            } else if m == 2 {
                unit(points[1] - points[0])
            } else if i == 0 {
                circle_tangent_end(points[0], points[1], points[2])
            } else {
                circle_tangent_end(points[m - 1], points[m - 2], points[m - 3]).map(|t| t * -1.0)
            };
            tangents.push(t?);
        }
        let count = if closed { m } else { m - 1 };
        let mut segments = Vec::with_capacity(count);
        let mut boxes = Vec::with_capacity(count);
        for i in 0..count {
            let j = (i + 1) % m;
            let (p0, p3) = (points[i], points[j]);
            let (t0, t3) = (tangents[i], tangents[j]);
            let l = (p3 - p0).length();
            let theta = t0.dot(t3).clamp(-1.0, 1.0).acos();
            let k = if theta < 1e-6 {
                l / 3.0
            } else {
                (2.0 / 3.0) * l * (theta / 4.0).tan() / (theta / 2.0).sin()
            };
            let s = [p0, p0 + t0 * k, p3 - t3 * k, p3];
            let (mut lo, mut hi) = (s[0], s[0]);
            for q in &s[1..] {
                lo = vmin(lo, *q);
                hi = vmax(hi, *q);
            }
            segments.push(s);
            boxes.push((lo, hi));
        }
        Some(Self {
            segments,
            exact: Vec::new(),
            boxes,
            closed,
        })
    }

    /// The curve of a chain of exact edges (CAD edges of a STEP model):
    /// its segment i is edge i, parameter u ∈ [i, i + 1] mapped linearly
    /// onto the edge's domain in the chain's direction.
    pub fn exact(chain: ExactChain) -> Option<Self> {
        let (edges, closed) = chain;
        if edges.is_empty() {
            return None;
        }
        let mut boxes = Vec::with_capacity(edges.len());
        for (c, _) in &edges {
            let (a, b) = c.domain();
            let first = c.eval(a).0;
            let (mut lo, mut hi) = (first, first);
            for k in 1..=32 {
                let q = c.eval(a + (b - a) * k as f64 / 32.0).0;
                lo = vmin(lo, q);
                hi = vmax(hi, q);
            }
            // the bulge of the curve between the samples
            let pad = 0.05 * (hi - lo).length();
            let pad = Vec3::new(pad, pad, pad);
            boxes.push((lo - pad, hi + pad));
        }
        Some(Self {
            segments: Vec::new(),
            exact: edges,
            boxes,
            closed,
        })
    }

    /// The point and first derivative (by the local parameter) of segment
    /// `i` at local parameter t ∈ [0, 1].
    fn segment_eval(&self, i: usize, t: f64) -> (Vec3, Vec3) {
        match self.exact.get(i) {
            Some((c, forward)) => {
                let (a, b) = c.domain();
                let (x, dx) = if *forward {
                    c.eval(a + (b - a) * t)
                } else {
                    c.eval(b - (b - a) * t)
                };
                (x, dx * if *forward { b - a } else { a - b })
            }
            None => {
                let (x, d, _) = Self::eval(&self.segments[i], t);
                (x, d)
            }
        }
    }

    /// The closest point of segment `i`: (local parameter, squared distance).
    fn segment_closest(&self, i: usize, p: Vec3) -> (f64, f64) {
        match self.exact.get(i) {
            Some((c, forward)) => {
                let (a, b) = c.domain();
                let s = ((c.closest(p) - a) / (b - a)).clamp(0.0, 1.0);
                let t = if *forward { s } else { 1.0 - s };
                let d = (self.segment_eval(i, t).0 - p).length();
                (t, d * d)
            }
            None => Self::closest_on(&self.segments[i], p),
        }
    }

    fn eval(s: &[Vec3; 4], t: f64) -> (Vec3, Vec3, Vec3) {
        let u = 1.0 - t;
        let p = s[0] * (u * u * u)
            + s[1] * (3.0 * u * u * t)
            + s[2] * (3.0 * u * t * t)
            + s[3] * (t * t * t);
        let d = (s[1] - s[0]) * (3.0 * u * u)
            + (s[2] - s[1]) * (6.0 * u * t)
            + (s[3] - s[2]) * (3.0 * t * t);
        let dd = (s[2] - s[1] * 2.0 + s[0]) * (6.0 * u) + (s[3] - s[2] * 2.0 + s[1]) * (6.0 * t);
        (p, d, dd)
    }

    /// The closest point of one segment to `p`: (parameter, squared distance).
    fn closest_on(s: &[Vec3; 4], p: Vec3) -> (f64, f64) {
        let mut best = (0.0, f64::INFINITY);
        for k in 0..=SAMPLES {
            let t = k as f64 / SAMPLES as f64;
            let d = (Self::eval(s, t).0 - p).length();
            if d * d < best.1 {
                best = (t, d * d);
            }
        }
        let mut t = best.0;
        for _ in 0..NEWTON_STEPS {
            let (q, d, dd) = Self::eval(s, t);
            let f = (q - p).dot(d);
            let df = d.dot(d) + (q - p).dot(dd);
            if df <= 0.0 || !df.is_finite() {
                break;
            }
            let next = (t - f / df).clamp(0.0, 1.0);
            let done = (next - t).abs() < 1e-14;
            t = next;
            if done {
                break;
            }
        }
        let d = (Self::eval(s, t).0 - p).length();
        if d * d < best.1 {
            best = (t, d * d);
        }
        best
    }

    /// The closest point of the curve to `p`.
    pub fn closest(&self, p: Vec3) -> Option<CurvePoint> {
        let mut best: Option<(usize, f64, f64)> = None;
        for i in 0..self.segment_count() {
            let (lo, hi) = self.boxes[i];
            if best.is_some_and(|b| box_sq(p, lo, hi) >= b.2) {
                continue;
            }
            let (t, d) = self.segment_closest(i, p);
            if best.is_none_or(|b| d < b.2) {
                best = Some((i, t, d));
            }
        }
        let (i, t, _) = best?;
        let (point, d) = self.segment_eval(i, t);
        let tangent =
            unit(d).or_else(|| unit(self.segment_eval(i, 1.0).0 - self.segment_eval(i, 0.0).0))?;
        let last = self.segment_count() - 1;
        let at_end = !self.closed && ((i == 0 && t <= 0.0) || (i == last && t >= 1.0));
        Some(CurvePoint {
            point,
            tangent,
            at_end,
        })
    }

    /// The number of cubic segments.
    pub fn segment_count(&self) -> usize {
        if self.exact.is_empty() {
            self.segments.len()
        } else {
            self.exact.len()
        }
    }

    /// The parameter u (segment index plus the local parameter) of the
    /// closest point to `p`, and its distance.
    pub fn locate(&self, p: Vec3) -> Option<(f64, f64)> {
        let mut best: Option<(usize, f64, f64)> = None;
        for i in 0..self.segment_count() {
            let (lo, hi) = self.boxes[i];
            if best.is_some_and(|b| box_sq(p, lo, hi) >= b.2) {
                continue;
            }
            let (t, d) = self.segment_closest(i, p);
            if best.is_none_or(|b| d < b.2) {
                best = Some((i, t, d));
            }
        }
        best.map(|(i, t, d)| (i as f64 + t, d.sqrt()))
    }

    /// The point at parameter `u` (wrapped on a closed curve, clamped on
    /// an open one).
    pub fn at(&self, u: f64) -> Vec3 {
        let n = self.segment_count();
        let u = if self.closed {
            u.rem_euclid(n as f64)
        } else {
            u.clamp(0.0, n as f64)
        };
        let i = (u.floor() as usize).min(n - 1);
        self.segment_eval(i, u - i as f64).0
    }

    /// Points along the curve from parameter `u0` to `u1`, `per_segment`
    /// samples per segment, in the direction `forward` (increasing u; on a
    /// closed curve either way round, on an open one the way that joins
    /// them).
    pub fn path(&self, u0: f64, u1: f64, forward: bool, per_segment: usize) -> Vec<Vec3> {
        let n = self.segment_count() as f64;
        let span = if self.closed {
            if forward {
                (u1 - u0).rem_euclid(n)
            } else {
                -(u0 - u1).rem_euclid(n)
            }
        } else {
            u1 - u0
        };
        let steps = ((span.abs() * per_segment as f64).ceil() as usize).max(1);
        (0..=steps)
            .map(|k| self.at(u0 + span * k as f64 / steps as f64))
            .collect()
    }
}

/// The feature curves of a triangle surface on welded `vertices`: chains of
/// edges whose triangles meet at more than `sharp_deg` (or that more than
/// two triangles share), split where they turn by more than `sharp_deg`.
/// Returned as vertex chains with a closed flag.
pub fn feature_chains(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    sharp_deg: f64,
) -> Vec<(Vec<usize>, bool)> {
    let sharp = sharp_deg.to_radians().cos();
    let normals: Vec<Option<Vec3>> = triangles
        .iter()
        .map(|t| unit((vertices[t[1]] - vertices[t[0]]).cross(vertices[t[2]] - vertices[t[0]])))
        .collect();
    let mut by_edge: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (k, t) in triangles.iter().enumerate() {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            if a != b {
                by_edge.entry((a.min(b), a.max(b))).or_default().push(k);
            }
        }
    }
    let mut feature: Vec<(usize, usize)> = by_edge
        .iter()
        .filter(|(_, ts)| match ts.as_slice() {
            [a, b] => match (normals[*a], normals[*b]) {
                (Some(m), Some(n)) => m.dot(n) < sharp,
                _ => false,
            },
            [_] => false,
            _ => true,
        })
        .map(|(e, _)| *e)
        .collect();
    feature.sort_unstable();
    let mut adj: HashMap<usize, Vec<usize>> = HashMap::new();
    for &(a, b) in &feature {
        adj.entry(a).or_default().push(b);
        adj.entry(b).or_default().push(a);
    }
    for list in adj.values_mut() {
        list.sort_unstable();
    }
    // a vertex where the chain turns sharply ends it, like a corner
    let turn = |prev: usize, v: usize, next: usize| match (
        unit(vertices[v] - vertices[prev]),
        unit(vertices[next] - vertices[v]),
    ) {
        (Some(a), Some(b)) => a.dot(b) < sharp,
        _ => true,
    };
    let is_end = |v: usize| {
        let n = &adj[&v];
        n.len() != 2 || turn(n[0], v, n[1])
    };
    let mut used: HashMap<(usize, usize), bool> = HashMap::new();
    let mut chains = Vec::new();
    let walk = |start: usize, first: usize, used: &mut HashMap<(usize, usize), bool>| {
        let mut chain = vec![start, first];
        used.insert((start.min(first), start.max(first)), true);
        let (mut prev, mut v) = (start, first);
        while !is_end(v) {
            let n = &adj[&v];
            let next = if n[0] == prev { n[1] } else { n[0] };
            let key = (v.min(next), v.max(next));
            if used.contains_key(&key) {
                break;
            }
            used.insert(key, true);
            if next == start {
                return (chain, true);
            }
            chain.push(next);
            prev = v;
            v = next;
        }
        (chain, false)
    };
    let mut starts: Vec<usize> = adj.keys().copied().collect();
    starts.sort_unstable();
    for &s in &starts {
        if !is_end(s) {
            continue;
        }
        for &n in &adj[&s] {
            if used.contains_key(&(s.min(n), s.max(n))) {
                continue;
            }
            chains.push(walk(s, n, &mut used));
        }
    }
    // closed loops without an end
    for &s in &starts {
        for &n in &adj[&s] {
            if used.contains_key(&(s.min(n), s.max(n))) {
                continue;
            }
            chains.push(walk(s, n, &mut used));
        }
    }
    chains
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: the curve through points of a circle is the circle to
    /// fourth order between them (a quarter circle in 6 points: off by
    /// less than 1e-6 of the radius where the chords are off by 1.2e-2),
    /// its tangents are the circle's, and the closest point of a point
    /// off the circle is on the circle at the right angle. Tangents from
    /// the neighbouring chords' bisector or handles of a third of the chord
    /// with the angle ignored miss by orders of magnitude more.
    #[test]
    fn a_curve_through_circle_points_is_the_circle() {
        let r = 2.0;
        let pts: Vec<Vec3> = (0..6)
            .map(|i| {
                let a = std::f64::consts::FRAC_PI_2 * i as f64 / 5.0;
                Vec3::new(r * a.cos(), r * a.sin(), 0.5)
            })
            .collect();
        let c = FeatureCurve::new(&pts, false).unwrap();
        assert_eq!(c.segment_count(), 5);
        let mut off = 0.0f64;
        for k in 0..=200 {
            let a = std::f64::consts::FRAC_PI_2 * k as f64 / 200.0;
            let p = Vec3::new(1.3 * r * a.cos(), 1.3 * r * a.sin(), 0.5);
            let q = c.closest(p).unwrap();
            let rq = (q.point.x * q.point.x + q.point.y * q.point.y).sqrt();
            off = off.max((rq - r).abs());
            // at the same angle as p
            let aq = q.point.y.atan2(q.point.x);
            assert!((aq - a).abs() < 1e-6, "{aq} {a}");
            let t = Vec3::new(-a.sin(), a.cos(), 0.0);
            assert!(q.tangent.dot(t).abs() > 1.0 - 1e-6);
        }
        let sag = r * (1.0 - (std::f64::consts::FRAC_PI_2 / 10.0).cos());
        assert!(off < 1e-6 * r, "off {off:e}, chord sag {sag:e}");
        // beyond the ends: the ends
        let q = c.closest(Vec3::new(3.0, -1.0, 0.5)).unwrap();
        assert!(q.at_end && (q.point - pts[0]).length() < 1e-12);
    }

    /// Invariant: a closed circle of 12 points is closed and has no end.
    #[test]
    fn a_closed_curve_has_no_end() {
        let pts: Vec<Vec3> = (0..12)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / 12.0;
                Vec3::new(a.cos(), a.sin(), 0.0)
            })
            .collect();
        let c = FeatureCurve::new(&pts, true).unwrap();
        assert_eq!(c.segment_count(), 12);
        for k in 0..100 {
            let a = std::f64::consts::TAU * k as f64 / 100.0;
            let q = c
                .closest(Vec3::new(0.5 * a.cos(), 0.5 * a.sin(), 0.3))
                .unwrap();
            assert!(!q.at_end);
            let rq = q.point.length();
            assert!((rq - 1.0).abs() < 2e-5, "{rq}");
        }
    }

    /// Invariant: the faceted roof of two planes meeting at 50° has one
    /// feature curve, the ridge, from end to end; the flat facets' own
    /// diagonals and the open border are no feature. A cube's surface has
    /// twelve feature curves (its edges, split at the corners).
    #[test]
    fn creases_are_chained_between_corners() {
        let (nx, ny) = (4, 6);
        let mut v = Vec::new();
        for j in 0..=ny {
            for i in 0..=2 * nx {
                let x = i as f64 / nx as f64 - 1.0;
                v.push(Vec3::new(
                    x,
                    j as f64,
                    (1.0 - x.abs()) * 25f64.to_radians().tan(),
                ));
            }
        }
        let id = |i: usize, j: usize| i + (2 * nx + 1) * j;
        let mut t = Vec::new();
        for j in 0..ny {
            for i in 0..2 * nx {
                t.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)]);
                t.push([id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
            }
        }
        let chains = feature_chains(&v, &t, 30.0);
        assert_eq!(chains.len(), 1, "{chains:?}");
        let (c, closed) = &chains[0];
        assert!(!closed && c.len() == ny + 1);
        assert!(c.iter().all(|&k| v[k].x.abs() < 1e-12));
        // a cube
        let p: Vec<Vec3> = (0..8)
            .map(|k| Vec3::new((k & 1) as f64, ((k >> 1) & 1) as f64, ((k >> 2) & 1) as f64))
            .collect();
        let quads = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ];
        let tri: Vec<[usize; 3]> = quads
            .iter()
            .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
            .collect();
        let chains = feature_chains(&p, &tri, 30.0);
        assert_eq!(chains.len(), 12);
        assert!(chains.iter().all(|(c, closed)| c.len() == 2 && !closed));
    }
}
