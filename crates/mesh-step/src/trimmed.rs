//! Trimmed CAD faces and sets of them: the exact geometry block grid nodes
//! attach to on a STEP model (B2, BS-07, STP-07).
//!
//! **A trimmed face** is a piece of an exact surface ([`CadSurface`])
//! bounded by loops of exact edge curves. Its closest point to a point is
//! the foot on the surface when the foot lies inside the loops, else the
//! closest point of its boundary curves.
//!
//! **Inside the loops** is decided in the surface's parameter plane, as CAD
//! kernels classify points on faces: the loops are sampled, their points
//! put on the surface's parameters, and the angles of periodic directions
//! unwrapped along each loop. A loop then either closes in the parameter
//! plane or wraps once around a periodic direction (a seamless cylinder
//! band, the circle that bounds a sphere cap, a tube circle of a torus
//! segment). The point is classified by the signed crossings of a ray along
//! the other direction (the winding number of Hormann and Agathos, *The
//! point in polygon problem for arbitrary polygons*, CGTA 20(3), 2001,
//! written for loops that wrap): every surface parameterisation here is
//! right-handed with respect to its normal, so the face lies left of its
//! loops when its outward normal is the surface's (STEP `same_sense`), and
//! right of them otherwise. The winding number at the end of the ray (a
//! pole, or the cut of a periodic direction) is read off the loop at the
//! extreme point.
//!
//! **A face set** is the faces a `surfaces` entry names; its closest point
//! is that of the nearest face (boxes prune the search). Its edges are
//! those between two of its faces, each with the angle the faces meet at,
//! its length and the widths of its faces, from which `block::edges` in
//! `mesh-algorithms` decides whether the grid keeps it exact or crosses it
//! (virtual topology). Kept edges are chained between corners like the
//! creases of an STL (`block::feature`).
//!
//! Written from the cited paper, the STEP schema (ISO 10303-42) and
//! textbook geometry (clean room, LIC-03).

use std::collections::HashMap;
use std::sync::Arc;

use crate::Vec3;
use crate::exact::{CadEdge, EdgeChain, ExactCurve, ExactSurface, NEAR_PIECES, NearHint};

use crate::cad::{CadSurface, NurbsCurve, NurbsSurface};
use crate::plane::{Pole, over_poles, poles_of, whole_range};
use crate::step::StepBrep;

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

/// Points sampled along a curve: a few per knot span and degree, so a
/// polygon of them follows a circle to 1e-3 of its radius.
fn curve_samples(c: &NurbsCurve) -> usize {
    let spans = c.knots.windows(2).filter(|w| w[1] > w[0]).count().max(1);
    (spans * c.degree * 12).clamp(16, 2048)
}

impl ExactCurve for NurbsCurve {
    fn domain(&self) -> (f64, f64) {
        NurbsCurve::domain(self)
    }

    fn eval(&self, t: f64) -> (Vec3, Vec3) {
        let (p, d, _) = NurbsCurve::eval(self, t);
        (p, d)
    }

    fn closest(&self, p: Vec3) -> f64 {
        NurbsCurve::closest(self, p).parameter
    }
}

/// The closest point of a face: the point, the outward unit normal, and
/// whether it is on the face's boundary (the foot fell outside its loops).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FacePoint {
    pub point: Vec3,
    pub normal: Vec3,
    pub on_boundary: bool,
}

/// The foot of a point on a face's surface ([`TrimmedFace::foot`]).
enum Foot {
    /// Inside the loops: the face's closest point.
    Inside(FacePoint),
    /// Outside: a distance no point of the face undercuts (the foot's, less
    /// how far the boundary curves stray from the surface) and the foot's
    /// parameters.
    Outside { distance: f64, uv: (f64, f64) },
}

/// The box of a curve's control points, or all space where a weight is not
/// positive (the convex hull property does not hold then).
fn hull_box(c: &NurbsCurve) -> (Vec3, Vec3) {
    let all = (
        Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
    );
    if c.points.is_empty() || c.weights.iter().any(|&w| w.is_nan() || w <= 0.0) {
        return all;
    }
    let mut min = all.1;
    let mut max = all.0;
    for q in &c.points {
        min = Vec3::new(min.x.min(q.x), min.y.min(q.y), min.z.min(q.z));
        max = Vec3::new(max.x.max(q.x), max.y.max(q.y), max.z.max(q.z));
    }
    (min, max)
}

/// A face of an exact surface bounded by loops of exact curves.
#[derive(Clone, Debug)]
pub struct TrimmedFace {
    pub surface: CadSurface,
    /// +1 where the outward normal is the surface's, −1 where it is reversed.
    pub sign: f64,
    /// The boundary curves (each once).
    pub boundary: Vec<NurbsCurve>,
    /// A box round each boundary curve: its control points' (a NURBS curve
    /// with positive weights lies in their convex hull), to skip a curve
    /// that cannot come closer than a point found already.
    boundary_boxes: Vec<(Vec3, Vec3)>,
    /// How far the boundary curves stray from the surface (the largest
    /// distance of their loop samples to their feet, twice): a boundary
    /// point can be that much nearer than the foot of a point on the
    /// surface.
    gap: f64,
    /// The loops in the parameter plane, unwrapped, closed (last = first,
    /// shifted by a period where the loop wraps), in the direction with
    /// the face on their left.
    loops: Vec<Vec<[f64; 2]>>,
    periods: [Option<f64>; 2],
    /// The parameter the classifying ray runs along (0 = u, 1 = v).
    ray: usize,
    /// The winding number at the end of the ray.
    beyond: i32,
    /// For a periodic ray direction: where its window starts.
    cut: f64,
    /// A shift of the query across the ray, far below any useful length
    /// (1e-9 of the loops' extent): a ray through a loop vertex exactly
    /// (a point on a seam at ±π) would cross both segments there or none,
    /// and an ulp-slanted seam would count as a crossing.
    nudge: f64,
    /// False where the loops could not be classified: the whole surface
    /// within the box counts.
    trimmed: bool,
    /// The loop segments by where they lie across the ray, for faces with
    /// many segments.
    slabs: Option<Slabs>,
    pub min: Vec3,
    pub max: Vec3,
    /// Parameters and points inside the face, to start a NURBS inversion.
    samples: Vec<([f64; 2], Vec3)>,
}

/// Wrap `d` into (−p/2, p/2].
fn wrap(d: f64, p: f64) -> f64 {
    d - p * (d / p).round()
}

impl TrimmedFace {
    /// A face on `surface` (outward normal the surface's when `same_sense`)
    /// bounded by `loops`: each the curves in order, with `true` where the
    /// loop runs a curve from its start to its end. Also returns why the
    /// loops could not be used, when they could not (the face then counts
    /// as its whole surface inside the box of its boundary).
    pub fn new(
        surface: CadSurface,
        same_sense: bool,
        loops: &[Vec<(&NurbsCurve, bool)>],
    ) -> (Self, Option<String>) {
        let sign = if same_sense { 1.0 } else { -1.0 };
        let periods = Self::periods_of(&surface);
        let poles = poles_of(&surface);
        let mut boundary: Vec<NurbsCurve> = Vec::new();
        let mut min = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut max = Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        let mut uv_loops = Vec::new();
        let mut problem = None;
        let mut wraps = Vec::new();
        let mut gap: f64 = 0.0;
        for lp in loops {
            let mut pts: Vec<Vec3> = Vec::new();
            // a closed curve (a full circle) need not start at its vertex
            // (STEP converts it from the curve's parameter origin): run it
            // from where the loop meets it, the end of the curve before
            let closed = |c: &NurbsCurve| {
                let (a, b) = c.domain();
                let (p, q) = (c.point(a), c.point(b));
                let size = (c.point(0.5 * (a + b)) - p).length();
                (p - q).length() <= 1e-9 * size.max(f64::MIN_POSITIVE)
            };
            let open_end = lp.iter().rev().find(|(c, _)| !closed(c)).map(|(c, fw)| {
                let (a, b) = c.domain();
                c.point(if *fw { b } else { a })
            });
            for (c, forward) in lp {
                if !boundary.iter().any(|b| b == *c) {
                    boundary.push((*c).clone());
                }
                let (a, b) = c.domain();
                let ring = closed(c);
                let phase = if ring {
                    pts.last()
                        .copied()
                        .or(open_end)
                        .map_or(0.0, |p| c.closest(p).parameter - a)
                } else {
                    0.0
                };
                let n = curve_samples(c);
                for k in 0..=n {
                    if k == 0 && !pts.is_empty() {
                        continue;
                    }
                    let f = k as f64 / n as f64;
                    let t = match (ring, *forward) {
                        (true, true) => a + (phase + (b - a) * f).rem_euclid(b - a),
                        (true, false) => a + (phase - (b - a) * f).rem_euclid(b - a),
                        (false, true) => a + (b - a) * f,
                        (false, false) => b - (b - a) * f,
                    };
                    let p = c.point(t);
                    min = vmin(min, p);
                    max = vmax(max, p);
                    pts.push(p);
                }
            }
            if pts.len() < 3 {
                continue;
            }
            let span = (max - min).length().max(f64::MIN_POSITIVE);
            if (pts[0] - pts[pts.len() - 1]).length() > 1e-4 * span {
                problem = Some("a boundary loop does not close".to_string());
                continue;
            }
            let (uv, stray) = Self::unwrap(&surface, &pts, periods);
            gap = gap.max(2.0 * stray);
            // a loop through a pole runs along the pole's whole row
            let near = |i: usize| {
                let on = |p: &&Pole| (pts[i % uv.len()] - p.point).length() <= 1e-6 * span;
                poles.iter().find(on).copied()
            };
            let last = uv.len() - 1;
            let uv = if uv.len() == pts.len() && (0..last).any(|i| near(i).is_some()) {
                let numbered = uv
                    .iter()
                    .enumerate()
                    .map(|(i, &q)| (if i == last { 0 } else { i }, q))
                    .collect();
                over_poles(numbered, &near, periods, sign > 0.0, 5.0)
                    .into_iter()
                    .map(|p| p.1)
                    .collect()
            } else {
                uv
            };
            let d = [
                uv[uv.len() - 1][0] - uv[0][0],
                uv[uv.len() - 1][1] - uv[0][1],
            ];
            let w: [i64; 2] = std::array::from_fn(|i| match periods[i] {
                Some(p) => (d[i] / p).round() as i64,
                None => 0,
            });
            wraps.push(w);
            uv_loops.push(uv);
        }
        let wrap_u = wraps.iter().any(|w| w[0] != 0);
        let wrap_v = wraps.iter().any(|w| w[1] != 0);
        if wrap_u && wrap_v {
            problem = Some("its loops wrap around both directions of the surface".to_string());
        }
        // the ray runs along the direction the loops do not wrap around
        let ray = if wrap_v { 0 } else { 1 };
        let boundary_boxes = boundary.iter().map(hull_box).collect();
        let mut face = Self {
            surface,
            sign,
            boundary,
            boundary_boxes,
            gap,
            loops: uv_loops,
            periods,
            ray,
            beyond: 0,
            cut: 0.0,
            nudge: 0.0,
            trimmed: problem.is_none(),
            slabs: None,
            min,
            max,
            samples: Vec::new(),
        };
        let whole = whole_range(&face.surface, periods, &poles);
        if face.loops.is_empty() {
            face.trimmed = false;
            if whole.is_none() {
                problem.get_or_insert_with(|| "it has no boundary loop".to_string());
            }
        }
        if face.trimmed {
            face.place_loops();
            face.slabs = face.slabs();
        }
        face.sample_inside(whole, &poles);
        (face, problem)
    }

    /// The periods of the surface's parameters; a NURBS that closes on
    /// itself along a direction (a B-spline cylinder) is periodic there.
    pub(crate) fn periods_of(s: &CadSurface) -> [Option<f64>; 2] {
        let CadSurface::Nurbs(n) = s else {
            return s.periods();
        };
        let ((u0, u1), (v0, v1)) = n.domain();
        let scale = {
            let (a, b) = (n.eval(u0, v0)[0], n.eval(u1, v1)[0]);
            let c = n.eval(0.5 * (u0 + u1), 0.5 * (v0 + v1))[0];
            (a - c)
                .length()
                .max((b - c).length())
                .max(f64::MIN_POSITIVE)
        };
        let closes = |along_u: bool| {
            (0..=8).all(|k| {
                let f = k as f64 / 8.0;
                let (p, q) = if along_u {
                    let v = v0 + (v1 - v0) * f;
                    (n.eval(u0, v)[0], n.eval(u1, v)[0])
                } else {
                    let u = u0 + (u1 - u0) * f;
                    (n.eval(u, v0)[0], n.eval(u, v1)[0])
                };
                (p - q).length() <= 1e-9 * scale
            })
        };
        [
            closes(true).then_some(u1 - u0),
            closes(false).then_some(v1 - v0),
        ]
    }

    /// The parameters of loop points, unwrapped along the loop; at a
    /// point where a parameter does not move the surface (a pole, a cone's
    /// apex) the angle of the previous point is kept.
    /// The parameters of loop points `pts`, unwrapped along the loop, and
    /// the largest distance of a point to its foot.
    pub(crate) fn unwrap(
        s: &CadSurface,
        pts: &[Vec3],
        periods: [Option<f64>; 2],
    ) -> (Vec<[f64; 2]>, f64) {
        let mut out: Vec<[f64; 2]> = Vec::with_capacity(pts.len());
        let mut stray: f64 = 0.0;
        let mut hint = None;
        let size = pts
            .iter()
            .map(|p| (*p - pts[0]).length())
            .fold(0.0, f64::max);
        for &p in pts {
            // a loop point lies on the surface: a start from the previous
            // point that ends off it (Newton stopped at the end of a
            // B-spline's domain across its seam) starts again from samples
            let found = s
                .locate(p, hint)
                .filter(|(q, ..)| hint.is_none() || (*q - p).length() <= 1e-6 * size)
                .or_else(|| s.locate(p, None));
            let Some((q, _, (u, v))) = found else {
                continue;
            };
            hint = Some((u, v));
            stray = stray.max((p - q).length());
            let mut uv = [u, v];
            let scale = (p - q).length().max(1e-9 * p.length().max(1.0));
            for i in 0..2 {
                let Some(per) = periods[i] else { continue };
                // a pole does not move either way; one step alone can end
                // past the end of a closed B-spline's domain, clamped back
                // onto the point itself (a seam point is no pole)
                let h = 1e-3 * per;
                let moved = |h: f64| {
                    if i == 0 {
                        s.at(u + h, v).map(|(r, _)| (r - q).length())
                    } else {
                        s.at(u, v + h).map(|(r, _)| (r - q).length())
                    }
                };
                let still = |m: Option<f64>| m.is_some_and(|m| m <= scale * 1e-3);
                let singular = still(moved(h)) && still(moved(-h));
                if let Some(prev) = out.last() {
                    uv[i] = if singular {
                        prev[i]
                    } else {
                        prev[i] + wrap(uv[i] - prev[i], per)
                    };
                }
            }
            out.push(uv);
        }
        if let CadSurface::Nurbs(n) = s
            && out.len() == pts.len()
        {
            Self::choose_ends(n, pts, periods, 1e-6 * size, &mut out);
        }
        (out, stray)
    }

    /// A B-spline surface can close on itself along a part of its border
    /// only (a loft from a circle to an open profile). A loop point there
    /// has two places in the parameter plane, one at either end of the
    /// domain: it takes the one next to the loop point before it.
    fn choose_ends(
        s: &NurbsSurface,
        pts: &[Vec3],
        periods: [Option<f64>; 2],
        tol: f64,
        uv: &mut [[f64; 2]],
    ) {
        let (du, dv) = s.domain();
        let last = uv.len() - 1;
        for (i, (lo, hi)) in [du, dv].into_iter().enumerate() {
            if periods[i].is_some() {
                continue;
            }
            let near = 1e-6 * (hi - lo);
            for k in 1..=last {
                let mut other = uv[k];
                if (uv[k][i] - lo).abs() <= near {
                    other[i] = hi;
                } else if (uv[k][i] - hi).abs() <= near {
                    other[i] = lo;
                } else {
                    continue;
                }
                let before = uv[k - 1][i];
                if (other[i] - before).abs() < (uv[k][i] - before).abs()
                    && (s.eval(other[0], other[1])[0] - pts[k]).length() <= tol
                {
                    uv[k] = other;
                }
            }
            // the loop starts where it ends
            if (pts[0] - pts[last]).length() <= tol
                && ((uv[0][i] - uv[last][i]).abs() - (hi - lo)).abs() <= 2.0 * near
            {
                uv[0] = uv[last];
            }
        }
    }

    /// Shift loops along a periodic ray direction into one window, and
    /// read the winding number at the end of the ray.
    fn place_loops(&mut self) {
        let a = self.ray;
        let b = 1 - a;
        if let Some(per) = self.periods[a] {
            let low = |l: &Vec<[f64; 2]>| l.iter().map(|p| p[a]).fold(f64::INFINITY, f64::min);
            let start = low(&self.loops[0]);
            for l in &mut self.loops {
                let shift = per * ((low(l) - start) / per).floor();
                for p in l.iter_mut() {
                    p[a] -= shift;
                }
            }
            self.cut = start;
        }
        // the extreme point: the highest along the ray (the end of an open
        // direction) or the lowest (a periodic one, its window's end lies
        // just below it)
        let periodic = self.periods[a].is_some();
        let mut best: Option<(usize, usize, f64)> = None;
        for (li, l) in self.loops.iter().enumerate() {
            for (k, p) in l.iter().enumerate() {
                let key = if periodic { -p[a] } else { p[a] };
                if best.is_none_or(|x| key > x.2) {
                    best = Some((li, k, key));
                }
            }
        }
        let (lo, hi) = self
            .loops
            .iter()
            .flatten()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p[b]), hi.max(p[b]))
            });
        self.nudge = 1.234_567e-9 * self.periods[b].unwrap_or(0.0).max(hi - lo);
        let Some((li, k, _)) = best else { return };
        let l = &self.loops[li];
        let n = l.len() - 1; // closed: l[n] is l[0] (maybe shifted)
        // the loop point `j` steps on from the extreme one, round the loop
        let turn = l[n][b] - l[0][b];
        let at = |j: i64| {
            let i = (k % n) as i64 + j;
            l[i.rem_euclid(n as i64) as usize][b] + turn * i.div_euclid(n as i64) as f64
        };
        // the extreme point may be the tip of a line the loop runs out and
        // back on (a seam that ends at a pole inside the face): such a
        // line has no side, and the loop's direction is that of the first
        // points off it
        let (mut prev, mut next) = (at(-1), at(1));
        let mut j = 1;
        while (next - prev).abs() <= self.nudge && 2 * j < n as i64 {
            j += 1;
            (prev, next) = (at(-j), at(j));
        }
        let db = (next - prev) * self.sign;
        // the face lies left of a loop (for sign +1): beyond the highest
        // point along v it lies where the loop runs +u there; along u where
        // it runs −v; below the lowest point the opposite
        let inside = match (a, periodic) {
            (1, false) => db > 0.0,
            (0, false) => db < 0.0,
            (1, true) => db < 0.0,
            _ => db > 0.0,
        };
        self.beyond = i32::from(inside);
    }

    /// Whether parameters (u, v) lie inside the loops.
    pub fn contains(&self, u: f64, v: f64) -> bool {
        if !self.trimmed {
            return true;
        }
        let a = self.ray;
        let b = 1 - a;
        let mut q = [u, v];
        q[b] += self.nudge;
        let qa = match self.periods[a] {
            Some(per) => self.cut + (q[a] - self.cut).rem_euclid(per),
            None => q[a],
        };
        // the crossing of the ray with the segment from s0 to s1: +1
        // entering, -1 leaving, 0 none
        let crossing = |s0: [f64; 2], s1: [f64; 2]| -> i32 {
            let (b0, b1) = (s0[b], s1[b]);
            if b0 == b1 {
                return 0;
            }
            let qb = match self.periods[b] {
                Some(per) => q[b] + per * ((b0.min(b1) - q[b]) / per).ceil(),
                None => q[b],
            };
            if !((b0 <= qb && qb < b1) || (b1 <= qb && qb < b0)) {
                return 0;
            }
            let (a0, a1) = (s0[a], s1[a]);
            let ac = a0 + (a1 - a0) * (qb - b0) / (b1 - b0);
            if ac <= qa {
                return 0;
            }
            let db = (b1 - b0) * self.sign;
            // entering the face when moving back from the end of the
            // ray across the loop
            let enter = if a == 1 { db < 0.0 } else { db > 0.0 };
            if enter { 1 } else { -1 }
        };
        let mut w = self.beyond;
        match &self.slabs {
            // only the segments of the query's slab can cross its ray
            Some(slabs) => {
                for &(l, k) in slabs.at(q[b]) {
                    let l = &self.loops[l as usize];
                    w += crossing(l[k as usize], l[k as usize + 1]);
                }
            }
            None => {
                for l in &self.loops {
                    for s in l.windows(2) {
                        w += crossing(s[0], s[1]);
                    }
                }
            }
        }
        w > 0
    }

    /// The loop segments binned across the ray ([`Slabs`]); none for a
    /// few segments, where the plain scan is as fast.
    fn slabs(&self) -> Option<Slabs> {
        let b = 1 - self.ray;
        let mut segments = Vec::new();
        for (li, l) in self.loops.iter().enumerate() {
            for (k, s) in l.windows(2).enumerate() {
                let (b0, b1) = (s[0][b], s[1][b]);
                if b0 != b1 {
                    segments.push((li as u32, k as u32, b0.min(b1), b0.max(b1)));
                }
            }
        }
        if segments.len() < 32 {
            return None;
        }
        let count = (segments.len() / 4).clamp(8, 4096);
        let lo = segments.iter().fold(f64::INFINITY, |m, s| m.min(s.2));
        let hi = segments.iter().fold(f64::NEG_INFINITY, |m, s| m.max(s.3));
        let (start, extent) = match self.periods[b] {
            Some(per) => (lo, per),
            None => (lo, hi - lo),
        };
        if !(extent > 0.0 && extent.is_finite()) {
            return None;
        }
        let width = extent / count as f64;
        // far above the rounding of the bin arithmetic, far below a slab
        let margin = 1e-9 * extent;
        let mut bins = vec![Vec::new(); count];
        for &(l, k, s0, s1) in &segments {
            let (first, last) = match self.periods[b] {
                Some(per) => {
                    if s1 - s0 >= per - 2.0 * margin {
                        (0, count as i64 - 1)
                    } else {
                        let c = (s0 - start).rem_euclid(per);
                        let first = ((c - margin) / width).floor() as i64;
                        let last = ((c + (s1 - s0) + margin) / width).floor() as i64;
                        (first, last.min(first + count as i64 - 1))
                    }
                }
                None => (
                    ((s0 - margin - start) / width).floor() as i64,
                    ((s1 + margin - start) / width).floor() as i64,
                ),
            };
            for i in first..=last {
                let i = match self.periods[b] {
                    Some(_) => i.rem_euclid(count as i64),
                    None => i.clamp(0, count as i64 - 1),
                };
                let bin: &mut Vec<(u32, u32)> = &mut bins[i as usize];
                if bin.last() != Some(&(l, k)) {
                    bin.push((l, k));
                }
            }
        }
        Some(Slabs {
            start,
            width,
            period: self.periods[b],
            bins,
        })
    }

    /// Whether the face goes on past its loops up to the pole `p` all
    /// round (a cap).
    fn reaches(&self, p: &Pole) -> bool {
        let i = p.across;
        let far = |x: f64, y: f64| if p.high { x.max(y) } else { x.min(y) };
        let start = if p.high {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
        let end = self.loops.iter().flatten().map(|q| q[i]).fold(start, far);
        let Some(first) = self.loops.first().and_then(|l| l.first()) else {
            return false;
        };
        if !end.is_finite() || (end - p.at).abs() <= 1e-9 * (1.0 + p.at.abs()) {
            return false;
        }
        let mut near = *first;
        near[i] = 0.5 * (end + p.at);
        self.contains(near[0], near[1])
    }

    /// Fill the box and the start samples from points inside the loops:
    /// over the parameters the loops span, and where the face goes on past
    /// them (a cap up to a pole, a surface that closes on itself but for
    /// holes) over all it can reach.
    fn sample_inside(&mut self, whole: Option<[[f64; 2]; 2]>, poles: &[Pole]) {
        let n = 24;
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in self.loops.iter().flatten() {
            for i in 0..2 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
        if let Some(range) = whole {
            let inner = |p: &[f64; 2]| (0..2).all(|i| lo[i] <= p[i] && p[i] <= hi[i]);
            let outside = (0..64)
                .map(|k| {
                    let at =
                        |r: [f64; 2], k: i32| r[0] + (r[1] - r[0]) * (f64::from(k) + 0.5) / 8.0;
                    [at(range[0], k / 8), at(range[1], k % 8)]
                })
                .any(|p| !inner(&p) && self.contains(p[0], p[1]));
            if outside {
                for i in 0..2 {
                    lo[i] = range[i][0];
                    hi[i] = range[i][1];
                }
            }
        }
        for p in poles {
            let i = p.across;
            if self.trimmed && self.reaches(p) {
                if p.high {
                    hi[i] = p.at;
                } else {
                    lo[i] = p.at;
                }
            }
        }
        if !(lo[0].is_finite() && lo[1].is_finite()) {
            return;
        }
        for i in 0..=n {
            for j in 0..=n {
                let u = lo[0] + (hi[0] - lo[0]) * i as f64 / n as f64;
                let v = lo[1] + (hi[1] - lo[1]) * j as f64 / n as f64;
                if !self.contains(u, v) {
                    continue;
                }
                if let Some((p, _)) = self.surface.at(u, v) {
                    self.min = vmin(self.min, p);
                    self.max = vmax(self.max, p);
                    self.samples.push(([u, v], p));
                }
            }
        }
        // the sag of the surface between samples
        let pad = 0.05 * (self.max - self.min).length();
        let pad = Vec3::new(pad, pad, pad);
        self.min = self.min - pad;
        self.max = self.max + pad;
    }

    /// The width of the face, 2 × area / perimeter: the width of a strip
    /// (a narrow chamfer or fillet), the radius of a disc. The area is
    /// the loops' area in the parameter plane (Green's theorem, written for
    /// loops that wrap: ∮ −v du along a wrapping u) times the mean area
    /// element |S_u × S_v| at the loop points and samples; the perimeter is
    /// the length of the boundary curves. A face whose loops were not used
    /// counts as wide (its box diagonal).
    pub fn width(&self) -> f64 {
        let diagonal = (self.max - self.min).length();
        if !self.trimmed || self.loops.is_empty() {
            return diagonal;
        }
        let wrap_u = self
            .loops
            .iter()
            .any(|l| (l[l.len() - 1][0] - l[0][0]).abs() > 1e-9);
        // a cap between one wrapping loop and a pole: its area up to the
        // pole's row; a whole surface but for holes counts as wide
        let turns = |i: usize| {
            self.loops
                .iter()
                .filter(|l| (l[l.len() - 1][i] - l[0][i]).abs() > 1e-9)
                .count()
        };
        let mut area_uv = 0.0;
        if turns(0) + turns(1) == 1 {
            let i = usize::from(turns(1) == 1);
            let tip = poles_of(&self.surface)
                .into_iter()
                .find(|p| p.across != i && self.reaches(p));
            match tip {
                Some(p) => {
                    let turn: f64 = self.loops.iter().map(|l| l[l.len() - 1][i] - l[0][i]).sum();
                    area_uv = if i == 0 { p.at * turn } else { -p.at * turn };
                }
                None => return diagonal,
            }
        } else if turns(0) + turns(1) == 0 && self.beyond > 0 {
            return diagonal;
        }
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for l in &self.loops {
            for w in l.windows(2) {
                area_uv += if wrap_u {
                    -0.5 * (w[0][1] + w[1][1]) * (w[1][0] - w[0][0])
                } else {
                    0.5 * (w[0][0] + w[1][0]) * (w[1][1] - w[0][1])
                };
            }
            for q in l {
                for i in 0..2 {
                    lo[i] = lo[i].min(q[i]);
                    hi[i] = hi[i].max(q[i]);
                }
            }
        }
        let h: [f64; 2] = std::array::from_fn(|i| 1e-6 * (hi[i] - lo[i]).max(1e-12));
        // unwrapped loop parameters run past a periodic B-spline's domain:
        // put them back into it
        let element = |u: f64, v: f64| -> Option<f64> {
            if let CadSurface::Nurbs(n) = &self.surface {
                let ((u0, u1), (v0, v1)) = n.domain();
                let back = |x: f64, a: f64, b: f64, per: Option<f64>| match per {
                    Some(p) if p > 0.0 => a + (x - a).rem_euclid(p),
                    _ => x.clamp(a, b),
                };
                let u = back(u, u0, u1, self.periods[0]);
                let v = back(v, v0, v1, self.periods[1]);
                let [_, du, dv, ..] = n.eval(u, v);
                return Some(du.cross(dv).length());
            }
            let p = self.surface.at(u, v)?.0;
            let su = self.surface.at(u + h[0], v)?.0 - p;
            let sv = self.surface.at(u, v + h[1])?.0 - p;
            Some(su.cross(sv).length() / (h[0] * h[1]))
        };
        let (mut sum, mut count) = (0.0, 0usize);
        let points = self
            .loops
            .iter()
            .flatten()
            .copied()
            .chain(self.samples.iter().map(|s| s.0));
        for [u, v] in points {
            if let Some(e) = element(u, v).filter(|e| e.is_finite()) {
                sum += e;
                count += 1;
            }
        }
        let perimeter: f64 = self
            .boundary
            .iter()
            .map(|c| {
                let (a, b) = c.domain();
                (0..64)
                    .map(|k| {
                        let t = |k: usize| a + (b - a) * k as f64 / 64.0;
                        (c.point(t(k + 1)) - c.point(t(k))).length()
                    })
                    .sum::<f64>()
            })
            .sum();
        if count == 0 || perimeter <= 0.0 {
            return diagonal;
        }
        2.0 * area_uv.abs() * (sum / count as f64) / perimeter
    }

    /// Points inside the face, on its surface (none for a face whose loops
    /// were not used).
    pub fn inside_points(&self) -> impl Iterator<Item = Vec3> + '_ {
        self.samples.iter().map(|s| s.1)
    }

    /// A point inside the face (on its surface), if its loops hold one of
    /// the samples.
    pub fn inside_point(&self) -> Option<Vec3> {
        self.samples.get(self.samples.len() / 2).map(|s| s.1)
    }

    /// The squared distance from `p` to the face's box.
    pub fn box_distance_sq(&self, p: Vec3) -> f64 {
        box_sq(p, self.min, self.max)
    }

    /// The closest point of the face to `p`.
    pub fn closest(&self, p: Vec3) -> Option<FacePoint> {
        match self.foot(p)? {
            Foot::Inside(fp) => Some(fp),
            Foot::Outside { uv, .. } => self.boundary_point(p, uv, f64::INFINITY),
        }
    }

    /// The foot of `p` on the face's surface: the face's closest point when
    /// it lies inside the loops; else a distance no point of the face
    /// undercuts, and the foot's parameters.
    fn foot(&self, p: Vec3) -> Option<Foot> {
        let hint = if matches!(self.surface, CadSurface::Nurbs(_)) {
            let mut best = (f64::INFINITY, None);
            for s in &self.samples {
                let d = s.1 - p;
                let d2 = d.dot(d);
                if d2 < best.0 {
                    best = (d2, Some((s.0[0], s.0[1])));
                }
            }
            best.1
        } else {
            None
        };
        let (q, n, (u, v)) = self.surface.locate(p, hint)?;
        if self.contains(u, v) {
            return Some(Foot::Inside(FacePoint {
                point: q,
                normal: n * self.sign,
                on_boundary: false,
            }));
        }
        Some(Foot::Outside {
            distance: (q - p).length() - self.gap,
            uv: (u, v),
        })
    }

    /// The closest point of the boundary curves to `p` (the foot on the
    /// surface at `uv` fell outside the loops), if one is closer than
    /// `bound`. Curves whose boxes lie farther are skipped.
    fn boundary_point(&self, p: Vec3, uv: (f64, f64), bound: f64) -> Option<FacePoint> {
        let mut best: Option<(Vec3, f64)> = None;
        for (c, &(lo, hi)) in self.boundary.iter().zip(&self.boundary_boxes) {
            let limit = best.map_or(bound, |b| b.1.min(bound));
            if box_sq(p, lo, hi) >= limit * limit {
                continue;
            }
            let e = c.closest(p).point;
            let d = (e - p).length();
            if d < limit {
                best = Some((e, d));
            }
        }
        let (e, _) = best?;
        let (_, n, _) = self.surface.locate(e, Some(uv))?;
        Some(FacePoint {
            point: e,
            normal: n * self.sign,
            on_boundary: true,
        })
    }
}

/// The segments of a face's loops binned by where they lie across the
/// classifying ray (Preparata and Shamos, *Computational Geometry*, 1985,
/// slab method): the ray of a query crosses only segments whose range
/// across it holds the query, and those lie in the query's slab. Each
/// segment sits in every slab its range touches, widened by far more than
/// the rounding of the bin arithmetic, so a slab holds every segment the
/// plain scan would count, and the same crossings are summed.
#[derive(Clone, Debug)]
struct Slabs {
    /// Where the first slab starts across the ray, and the width of one; a
    /// periodic direction: the slabs fill one period from `start`.
    start: f64,
    width: f64,
    period: Option<f64>,
    /// The segments (loop, first point) of each slab.
    bins: Vec<Vec<(u32, u32)>>,
}

impl Slabs {
    /// The segments of the slab of `x` (across the ray).
    fn at(&self, x: f64) -> &[(u32, u32)] {
        let n = self.bins.len() as i64;
        let c = match self.period {
            Some(per) => (x - self.start).rem_euclid(per),
            None => x - self.start,
        };
        let i = (c / self.width).floor();
        let i = if i.is_finite() {
            (i as i64).clamp(0, n - 1)
        } else {
            0
        };
        &self.bins[i as usize]
    }
}

/// The faces of a `surfaces` entry on a STEP model, with the edges
/// between them.
#[derive(Debug)]
pub struct FaceSet {
    pub faces: Vec<TrimmedFace>,
    /// The file's numbers of the faces.
    pub numbers: Vec<usize>,
    /// Edges bounding two faces of the set: the file's number, the curve
    /// and the two faces (positions in `faces`).
    inner_edges: Vec<(usize, Arc<NurbsCurve>, [usize; 2])>,
    /// The width of each face, 2 × area / perimeter.
    widths: Vec<f64>,
    /// Why some faces' loops were not used (face number, reason).
    pub warnings: Vec<(usize, String)>,
}

impl FaceSet {
    /// The faces numbered `faces` of a B-rep.
    pub fn new(brep: &StepBrep, faces: &[usize]) -> Self {
        let mut out = Self {
            faces: Vec::new(),
            numbers: Vec::new(),
            inner_edges: Vec::new(),
            widths: Vec::new(),
            warnings: Vec::new(),
        };
        let mut position = HashMap::new();
        for &f in faces {
            let Some(face) = brep.faces.get(f) else {
                continue;
            };
            let (t, problem) = brep.trimmed(face);
            if let Some(why) = problem {
                out.warnings.push((f, why));
            }
            position.insert(f, out.faces.len());
            out.faces.push(t);
            out.numbers.push(f);
        }
        let mut seen = std::collections::HashSet::new();
        for &f in faces {
            let Some(face) = brep.faces.get(f) else {
                continue;
            };
            for &e in &face.edges {
                if !seen.insert(e) {
                    continue;
                }
                let on: Vec<usize> = brep.edges[e]
                    .faces
                    .iter()
                    .filter_map(|g| position.get(g).copied())
                    .collect();
                if let [a, b] = on[..] {
                    out.inner_edges
                        .push((e, Arc::new(brep.edges[e].curve.clone()), [a, b]));
                }
            }
        }
        out.widths = out.faces.iter().map(TrimmedFace::width).collect();
        out
    }

    /// The closest point of the set to `p`: the feet on the faces'
    /// surfaces first, nearest boxes first; then the boundary curves of the
    /// faces whose feet fell outside their loops, only where the foot (less
    /// the boundary's stray from the surface) is nearer than the point
    /// found: it bounds the face's distance from below.
    pub fn closest_point(&self, p: Vec3) -> Option<FacePoint> {
        self.nearest(p, 0..self.faces.len()).map(|b| b.0)
    }

    /// [`Self::closest_point`] with the face it lies on (an index into
    /// `faces`).
    pub fn closest_with_face(&self, p: Vec3) -> Option<(FacePoint, usize)> {
        self.nearest(p, 0..self.faces.len()).map(|b| (b.0, b.2))
    }

    /// The closest point of face `face` alone.
    pub fn closest_on(&self, face: usize, p: Vec3) -> Option<FacePoint> {
        self.nearest(p, std::iter::once(face)).map(|b| b.0)
    }

    /// [`Self::closest_point`] over the faces `among`, with its distance
    /// and face. Over a subset that holds the closest face it finds what
    /// the search over all faces finds: the other faces only add
    /// candidates that lose.
    fn nearest(
        &self,
        p: Vec3,
        among: impl Iterator<Item = usize>,
    ) -> Option<(FacePoint, f64, usize)> {
        let mut order: Vec<(f64, usize)> = among
            .filter_map(|i| self.faces.get(i).map(|f| (f.box_distance_sq(p), i)))
            .collect();
        order.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut best: Option<(FacePoint, f64, usize)> = None;
        let mut outside: Vec<(f64, usize, (f64, f64))> = Vec::new();
        for (d2, i) in order {
            if best.as_ref().is_some_and(|b| d2 >= b.1 * b.1) {
                break;
            }
            match self.faces[i].foot(p) {
                Some(Foot::Inside(fp)) => {
                    let d = (fp.point - p).length();
                    if best.as_ref().is_none_or(|b| d < b.1) {
                        best = Some((fp, d, i));
                    }
                }
                Some(Foot::Outside { distance, uv }) => outside.push((distance, i, uv)),
                None => {}
            }
        }
        outside.sort_by(|x, y| x.0.total_cmp(&y.0));
        for (below, i, uv) in outside {
            let bound = best.as_ref().map_or(f64::INFINITY, |b| b.1);
            if below >= bound {
                break;
            }
            if let Some(fp) = self.faces[i].boundary_point(p, uv, bound) {
                let d = (fp.point - p).length();
                best = Some((fp, d, i));
            }
        }
        best
    }

    /// The faces nearest to `p`: the closest face, and further faces in
    /// order of distance while the next one lies within `reach` (a point on
    /// an edge between faces), at most [`NEAR_PIECES`]; and how near any
    /// other face comes to `p`.
    pub fn hint(&self, p: Vec3, reach: f64) -> Option<NearHint> {
        // the faces' feet and boundary points stand for the faces within
        // their boundaries' stray: take it off
        let stray = self.faces.iter().fold(0.0f64, |s, f| s.max(f.gap));
        let mut pieces = [0; NEAR_PIECES];
        let mut count = 0;
        let mut clearance = f64::INFINITY;
        while let Some((_, d, face)) = self.nearest(
            p,
            (0..self.faces.len()).filter(|i| !pieces[..count].contains(i)),
        ) {
            if count > 0 && (d > reach || count == NEAR_PIECES) {
                clearance = d - stray;
                break;
            }
            pieces[count] = face;
            count += 1;
        }
        Some(NearHint {
            at: p,
            pieces,
            count,
            clearance,
        })
        .filter(|h| h.count > 0)
    }

    /// [`Self::closest_point`] of `p` near the point of `hint`. Every other
    /// face is at least the clearance less the way from the hint's point
    /// away (triangle inequality), so a point of the hinted faces nearer
    /// than that is the closest point, the one the search over all faces
    /// finds; else the search over all faces.
    pub fn closest_point_near(&self, p: Vec3, hint: &NearHint) -> Option<FacePoint> {
        let pieces = &hint.pieces[..hint.count.min(NEAR_PIECES)];
        if let Some((fp, d, _)) = self.nearest(p, pieces.iter().copied())
            && d < hint.clearance - (p - hint.at).length()
        {
            return Some(fp);
        }
        self.closest_point(p)
    }

    /// A few points of every face (for boxes and scales).
    pub fn sample_points(&self) -> Vec<Vec3> {
        let mut out = Vec::new();
        for f in &self.faces {
            out.extend(f.samples.iter().map(|s| s.1));
            for c in &f.boundary {
                let (a, b) = c.domain();
                out.extend((0..=8).map(|k| c.point(a + (b - a) * k as f64 / 8.0)));
            }
        }
        out
    }

    /// Whether faces `f` and `g` (positions) lie on one surface: points
    /// of each lie on the other's untrimmed surface (a cylinder split in
    /// two halves, a plane split by a line).
    fn same_surface(&self, f: usize, g: usize) -> bool {
        let on = |a: &TrimmedFace, b: &TrimmedFace| {
            let size = (b.max - b.min).length().max(f64::MIN_POSITIVE);
            let pts: Vec<Vec3> = b.samples.iter().step_by(7).map(|s| s.1).take(12).collect();
            !pts.is_empty()
                && pts.iter().all(|&p| {
                    a.surface
                        .locate(p, None)
                        .is_some_and(|(q, ..)| (q - p).length() <= 1e-7 * size)
                })
        };
        let (a, b) = (&self.faces[f], &self.faces[g]);
        a.surface.kind() == b.surface.kind() && on(a, b) && on(b, a)
    }

    /// The largest angle between the two faces' outward normals along an
    /// inner edge (degrees), from points along it.
    fn dihedral(&self, e: usize) -> f64 {
        let (_, c, [f, g]) = &self.inner_edges[e];
        let (a, b) = c.domain();
        let mut worst: f64 = 0.0;
        for k in 1..8 {
            let p = c.point(a + (b - a) * k as f64 / 8.0);
            let n = |i: usize| {
                let t = &self.faces[i];
                t.surface.locate(p, None).map(|(_, n, _)| n * t.sign)
            };
            if let (Some(m), Some(n)) = (n(*f), n(*g)) {
                worst = worst.max(m.dot(n).clamp(-1.0, 1.0).acos().to_degrees());
            }
        }
        worst
    }
}

impl ExactSurface for FaceSet {
    fn closest(&self, p: Vec3) -> Option<(Vec3, Vec3)> {
        self.closest_point(p).map(|f| (f.point, f.normal))
    }

    fn hint(&self, p: Vec3, reach: f64) -> Option<NearHint> {
        FaceSet::hint(self, p, reach)
    }

    fn closest_near(&self, p: Vec3, hint: &NearHint) -> Option<(Vec3, Vec3)> {
        self.closest_point_near(p, hint)
            .map(|f| (f.point, f.normal))
    }

    fn edges(&self) -> Vec<CadEdge> {
        (0..self.inner_edges.len())
            .map(|e| {
                let (id, c, [f, g]) = &self.inner_edges[e];
                let (a, b) = c.domain();
                let pts: Vec<Vec3> = (0..=64)
                    .map(|k| c.point(a + (b - a) * k as f64 / 64.0))
                    .collect();
                let length = pts.windows(2).map(|w| (w[1] - w[0]).length()).sum();
                CadEdge {
                    id: *id,
                    faces: [self.numbers[*f], self.numbers[*g]],
                    angle_deg: self.dihedral(e),
                    length,
                    same_surface: self.same_surface(*f, *g),
                    widths: [self.widths[*f], self.widths[*g]],
                    ends: [pts[0], pts[64]],
                    mid: pts[32],
                }
            })
            .collect()
    }

    fn curve(&self, id: usize) -> Option<Arc<dyn ExactCurve>> {
        self.inner_edges
            .iter()
            .find(|e| e.0 == id)
            .map(|e| e.1.clone() as Arc<dyn ExactCurve>)
    }

    fn chains(&self, ids: &[usize]) -> Vec<EdgeChain> {
        let chosen: Vec<usize> = (0..self.inner_edges.len())
            .filter(|&e| ids.contains(&self.inner_edges[e].0))
            .collect();
        // vertices: curve ends merged within a small fraction of the edges
        let ends = |e: usize| {
            let c = &self.inner_edges[e].1;
            let (a, b) = c.domain();
            [c.point(a), c.point(b)]
        };
        let scale = chosen
            .iter()
            .map(|&e| {
                let [p, q] = ends(e);
                (p - q).length()
            })
            .fold(0.0, f64::max);
        let tol = 1e-6 * scale.max(f64::MIN_POSITIVE);
        let mut vertices: Vec<Vec3> = Vec::new();
        let mut vertex = |p: Vec3| {
            if let Some(i) = vertices.iter().position(|v| (*v - p).length() <= tol) {
                return i;
            }
            vertices.push(p);
            vertices.len() - 1
        };
        let edge_ends: Vec<[usize; 2]> = chosen.iter().map(|&e| ends(e).map(&mut vertex)).collect();
        let mut at: HashMap<usize, Vec<usize>> = HashMap::new();
        for (k, ev) in edge_ends.iter().enumerate() {
            for &v in ev {
                at.entry(v).or_default().push(k);
            }
        }
        let through = |v: usize| at.get(&v).is_some_and(|l| l.len() == 2);
        let mut used = vec![false; chosen.len()];
        let mut chains = Vec::new();
        // open chains start at a vertex that is not a pass-through; closed
        // ones are what is left
        let mut starts: Vec<(usize, usize)> = Vec::new();
        for (k, ev) in edge_ends.iter().enumerate() {
            for (side, &v) in ev.iter().enumerate() {
                if !through(v) {
                    starts.push((k, side));
                }
            }
        }
        starts.extend((0..chosen.len()).map(|k| (k, 0)));
        for (k0, side0) in starts {
            if used[k0] {
                continue;
            }
            let mut chain: Vec<(usize, bool)> = Vec::new();
            let (mut k, mut forward) = (k0, side0 == 0);
            let first = edge_ends[k0][side0];
            let closed = loop {
                used[k] = true;
                chain.push((self.inner_edges[chosen[k]].0, forward));
                let end = edge_ends[k][usize::from(forward)];
                if end == first {
                    break true;
                }
                if !through(end) {
                    break false;
                }
                let Some(&next) = at[&end].iter().find(|&&j| j != k && !used[j]) else {
                    break false;
                };
                forward = edge_ends[next][0] == end;
                k = next;
            };
            chains.push((chain, closed));
        }
        chains
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cad::{Frame, NurbsSurface};
    use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

    /// The full circle of `radius` about `frame.z` at height `z`, as a
    /// rational quadratic with four quarter arcs, run counter-clockwise
    /// about z.
    fn circle(frame: &Frame, radius: f64, z: f64) -> NurbsCurve {
        let w = FRAC_1_SQRT_2;
        let xy = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let points = xy
            .iter()
            .map(|&(x, y)| frame.global(Vec3::new(radius * x, radius * y, z)))
            .collect();
        let weights = (0..9).map(|k| if k % 2 == 1 { w } else { 1.0 }).collect();
        let knots = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        NurbsCurve::new(2, points, weights, knots).unwrap()
    }

    /// The chains of the edges sharper than `deg`.
    fn sharp_chains(set: &FaceSet, deg: f64) -> Vec<crate::exact::ExactChain> {
        let ids: Vec<usize> = set
            .edges()
            .iter()
            .filter(|e| e.angle_deg > deg)
            .map(|e| e.id)
            .collect();
        set.curve_chains(&ids)
    }

    fn line(a: Vec3, b: Vec3) -> NurbsCurve {
        NurbsCurve::new(1, vec![a, b], vec![1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]).unwrap()
    }

    fn frame() -> Frame {
        Frame::from_axes(
            Vec3::new(0.3, -0.2, 0.1),
            Vec3::new(0.2, 0.3, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// Invariant: a planar square with a round hole holds the points
    /// between its rim and the hole and none in the hole or outside the
    /// square, whichever side its normal faces (the loops of a reversed
    /// face run the other way); a point above the hole goes to the hole's
    /// rim, flagged as boundary.
    #[test]
    fn a_square_with_a_hole_holds_its_ring() {
        let f = frame();
        let g = |x: f64, y: f64| f.global(Vec3::new(x, y, 0.0));
        let square = [
            line(g(-1.0, -1.0), g(1.0, -1.0)),
            line(g(1.0, -1.0), g(1.0, 1.0)),
            line(g(1.0, 1.0), g(-1.0, 1.0)),
            line(g(-1.0, 1.0), g(-1.0, -1.0)),
        ];
        let hole = circle(&f, 0.5, 0.0);
        for same_sense in [true, false] {
            // seen from the outward normal: outer loop counter-clockwise,
            // the hole clockwise
            let fw = same_sense;
            let mut outer: Vec<(&NurbsCurve, bool)> = square.iter().map(|c| (c, fw)).collect();
            if !fw {
                outer.reverse();
            }
            let inner = vec![(&hole, !fw)];
            let surface = CadSurface::Plane {
                frame: if same_sense {
                    f
                } else {
                    // a reversed face on the same plane
                    f
                },
            };
            let (t, problem) = TrimmedFace::new(surface, same_sense, &[outer, inner]);
            assert!(problem.is_none(), "{problem:?}");
            for (x, y, inside) in [
                (0.75, 0.0, true),
                (0.0, -0.8, true),
                (-0.9, 0.9, true),
                (0.0, 0.0, false),
                (0.3, 0.2, false),
                (1.2, 0.0, false),
                (0.0, -1.5, false),
            ] {
                assert_eq!(t.contains(x, y), inside, "{same_sense} ({x}, {y})");
            }
            let above_hole = f.global(Vec3::new(0.1, 0.0, 0.3));
            let fp = t.closest(above_hole).unwrap();
            assert!(fp.on_boundary);
            assert!((fp.point - g(0.5, 0.0)).length() < 1e-9);
        }
    }

    /// Invariant: a seamless cylinder band (two full circles, no seam
    /// edge) holds the band and nothing above or below it, at every angle
    /// across the seam at ±π; a sphere cap bounded by one circle holds its
    /// pole side only; a torus segment between two tube circles holds the
    /// angles between them, not the rest of the ring. These are the loops
    /// that wrap around a periodic direction.
    #[test]
    fn wrapping_loops_bound_bands_caps_and_segments() {
        let f = frame();
        let z0 = |z: f64| circle(&f, 0.7, z);
        let (bottom, top) = (z0(-0.5), z0(0.5));
        let band = TrimmedFace::new(
            CadSurface::Cylinder {
                frame: f,
                radius: 0.7,
            },
            true,
            // the face left of its loops seen from outside: the bottom
            // circle runs +u, the top one −u
            &[vec![(&bottom, true)], vec![(&top, false)]],
        );
        assert!(band.1.is_none(), "{:?}", band.1);
        for u in [-PI + 1e-3, -1.0, 0.0, 2.0, PI - 1e-3, 5.0] {
            assert!(band.0.contains(u, 0.0), "{u}");
            assert!(band.0.contains(u, 0.49), "{u}");
            assert!(!band.0.contains(u, 0.6), "{u}");
            assert!(!band.0.contains(u, -0.7), "{u}");
        }
        // sphere cap above latitude 30°: the circle at that latitude, +u
        let lat = 30f64.to_radians();
        let r = 0.9 * lat.cos();
        let rim = circle(&f, r, 0.9 * lat.sin());
        let cap = TrimmedFace::new(
            CadSurface::Sphere {
                frame: f,
                radius: 0.9,
            },
            true,
            &[vec![(&rim, true)]],
        );
        assert!(cap.1.is_none());
        assert!(cap.0.contains(1.0, 1.2) && cap.0.contains(-3.0, 0.6));
        assert!(!cap.0.contains(1.0, 0.4) && !cap.0.contains(2.0, -1.0));
        // its complement: the same circle run the other way
        let rest = TrimmedFace::new(
            CadSurface::Sphere {
                frame: f,
                radius: 0.9,
            },
            true,
            &[vec![(&rim, false)]],
        );
        assert!(!rest.0.contains(1.0, 1.2) && rest.0.contains(2.0, -1.0));
        // torus segment between the tube circles at u = 0 and u = π/2
        let (major, minor) = (1.0, 0.25);
        let tube = |u: f64| {
            let fr = Frame::from_axes(
                f.global(Vec3::new(major * u.cos(), major * u.sin(), 0.0)),
                f.direction(Vec3::new(-u.sin(), u.cos(), 0.0)),
                f.direction(Vec3::new(u.cos(), u.sin(), 0.0)),
            )
            .unwrap();
            circle(&fr, minor, 0.0)
        };
        let (c0, c1) = (tube(0.0), tube(0.5 * PI));
        let surface = CadSurface::Torus {
            frame: f,
            major,
            minor,
        };
        // which way each tube circle runs in v decides the side; try both
        // pairings and keep the one that holds u = π/4
        let mut held = None;
        for (s0, s1) in [(true, false), (false, true)] {
            let t = TrimmedFace::new(surface.clone(), true, &[vec![(&c0, s0)], vec![(&c1, s1)]]);
            assert!(t.1.is_none(), "{:?}", t.1);
            if t.0.contains(0.25 * PI, 0.3) {
                held = Some(t.0);
            }
        }
        let seg = held.expect("one pairing holds the segment");
        for v in [-3.0, -1.0, 0.0, 1.5, 3.1] {
            assert!(seg.contains(0.1, v) && seg.contains(1.4, v), "{v}");
            assert!(!seg.contains(2.0, v) && !seg.contains(-1.0, v), "{v}");
            assert!(!seg.contains(TAU - 0.2, v), "{v}");
        }
    }

    /// Invariant: a tube swept from a closed B-spline circle (a B-spline
    /// surface closed in u, seam at the ends of its u domain) with a seam
    /// edge in its loop holds every angle, both sides of the seam
    /// included, and a point on the tube next to the seam is its own
    /// closest point. A seam point stepped past the end of the domain was
    /// taken for a pole (the clamped step does not move): the loop's
    /// second seam then kept the previous sample's angle and cut a sliver
    /// one sample wide off the face (0.8 mm off on an engine port). The
    /// band test above has no seam edge and an analytic cylinder.
    #[test]
    fn a_swept_b_spline_tube_holds_both_sides_of_its_seam() {
        let f = frame();
        let (bottom, top) = (circle(&f, 0.7, -0.5), circle(&f, 0.7, 0.5));
        let seam = line(bottom.point(0.0), top.point(0.0));
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..9 {
            for c in [&bottom, &top] {
                points.push(c.points[i]);
                weights.push(c.weights[i]);
            }
        }
        let tube = NurbsSurface::new(
            2,
            1,
            9,
            2,
            points,
            weights,
            bottom.knots.clone(),
            vec![0.0, 0.0, 1.0, 1.0],
        )
        .unwrap();
        let (t, problem) = TrimmedFace::new(
            CadSurface::Nurbs(Box::new(tube)),
            true,
            &[vec![
                (&bottom, true),
                (&seam, true),
                (&top, false),
                (&seam, false),
            ]],
        );
        assert!(problem.is_none(), "{problem:?}");
        for u in [0.001, 0.01, 0.03, 0.5, 0.97, 0.99, 0.999] {
            assert!(t.contains(u, 0.5), "{u}");
            assert!(!t.contains(u, 1.2) && !t.contains(u, -0.2), "{u}");
        }
        for deg in [-5.0f64, -1.0, -0.1, 0.1, 1.0, 5.0] {
            let a = deg.to_radians();
            let p = f.global(Vec3::new(0.7 * a.cos(), 0.7 * a.sin(), 0.2));
            let fp = t.closest(p).unwrap();
            assert!(!fp.on_boundary, "{deg}");
            assert!(
                (fp.point - p).length() < 1e-9,
                "{deg}: {}",
                (fp.point - p).length()
            );
        }
    }

    /// Invariant: a point on a face has its closest point of that face at
    /// itself. On the heat exchanger the blend between an air nozzle and
    /// the housing is a B-spline closed round the nozzle whose loop starts
    /// on the seam and is unwrapped a period on: its starts for the
    /// inversion were evaluated there, clamped to the seam, and the closest
    /// point of the face came out up to 31 mm away, on the seam. Broken by
    /// evaluating a closed B-spline outside its domain without wrapping. No
    /// other test asks a closed B-spline face with such a loop for a
    /// closest point.
    #[test]
    fn a_point_of_a_heat_exchanger_face_is_its_own_closest_point() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/heat-exchanger/SHELL_TUBE_HX.step"
        );
        let Ok(bytes) = std::fs::read(path) else {
            panic!("fixture {path} missing");
        };
        let brep = crate::step::read_step(&bytes).unwrap();
        let options = crate::tessellate::TessOptions {
            chord: 2e-4,
            angle_deg: 15.0,
            max_edge: Some(0.02),
        };
        let mesh = crate::tessellate::tessellate(&brep, &[], &options);
        let mut worst: (f64, usize) = (0.0, 0);
        let mut splines = 0;
        for f in 0..brep.faces.len() {
            let set = FaceSet::new(&brep, &[f]);
            splines += usize::from(brep.faces[f].surface.kind() == "bspline");
            for (k, t) in mesh.triangles.iter().enumerate() {
                if mesh.face_of[k] != f {
                    continue;
                }
                let c = (mesh.points[t[0]] + mesh.points[t[1]] + mesh.points[t[2]]) / 3.0;
                let d = set
                    .closest_point(c)
                    .map_or(f64::INFINITY, |q| (q.point - c).length());
                if d > worst.0 {
                    worst = (d, f);
                }
            }
        }
        assert!(splines > 0 && mesh.triangles.len() > 10_000);
        // a centroid lies off its face by the chord of its triangle at most
        assert!(
            worst.0 <= 2.0 * options.chord,
            "face {}: {}",
            worst.1,
            worst.0
        );
    }

    /// Invariant: on the heat-exchanger STEP, every face holds the side of
    /// each of its edges that it lies on and not the other: a point just off
    /// the middle of an edge, across it within the face's surface, is
    /// inside the face on exactly one side. No face's loops are refused.
    #[test]
    fn heat_exchanger_faces_hold_one_side_of_each_edge() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/heat-exchanger/SHELL_TUBE_HX.step"
        );
        let Ok(bytes) = std::fs::read(path) else {
            panic!("fixture {path} missing");
        };
        let brep = crate::step::read_step(&bytes).unwrap();
        let all: Vec<usize> = (0..brep.faces.len()).collect();
        let set = FaceSet::new(&brep, &all);
        assert!(set.warnings.is_empty(), "{:?}", set.warnings);
        let mut checked = 0;
        for (i, t) in set.faces.iter().enumerate() {
            let number = set.numbers[i];
            for &e in &brep.faces[number].edges {
                // seams bound the same face on both sides
                let uses = brep.faces[number]
                    .loops
                    .iter()
                    .flatten()
                    .filter(|x| x.0 == e)
                    .count();
                if uses != 1 {
                    continue;
                }
                let c = &brep.edges[e].curve;
                let (a, b) = c.domain();
                let (m, d, _) = c.eval(0.5 * (a + b));
                let Some((_, n, _)) = t.surface.locate(m, None) else {
                    continue;
                };
                let Some(across) = n.cross(d).length().gt(&0.0).then(|| {
                    let x = n.cross(d);
                    x / x.length()
                }) else {
                    continue;
                };
                let step = 1e-3 * (t.max - t.min).length();
                // the side off the face, and whether the surface goes on
                // there (a B-spline's domain may end at the edge)
                let side = |s: f64| {
                    let p = m + across * (s * step);
                    let (q, _, (u, v)) = t.surface.locate(p, None).unwrap();
                    ((q - p).length() < 0.5 * step).then(|| t.contains(u, v))
                };
                let (plus, minus) = (side(1.0), side(-1.0));
                if plus.is_none() || minus.is_none() {
                    assert!(
                        plus.unwrap_or(true) && minus.unwrap_or(true),
                        "face {number} edge {e}"
                    );
                    checked += 1;
                    continue;
                }
                assert!(
                    plus != minus,
                    "face {number} ({}) edge {e}: {:?} {:?}",
                    t.surface.kind(),
                    plus,
                    minus
                );
                checked += 1;
            }
        }
        assert!(checked > 300, "{checked}");
    }

    /// Invariant: the elbow benchmark's STEP solid (seamless cylinders and
    /// torus, in millimetres) reads as one body of five faces, and the
    /// closest point of its three lateral faces is the elbow's own: on the
    /// inlet cylinder before x = 0, on the torus in the bend, on the outlet
    /// cylinder past y = 0.15, at radius 0.05 m from the pipe's axis to
    /// 1e-12 m, with the outward normal. A wrong loop direction or a wrong
    /// unit puts points on the wrong piece or off by a factor of 1000.
    #[test]
    fn the_elbow_faces_are_the_elbow() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/block-bench/elbow.step"
        );
        let brep = crate::step::read_step(&std::fs::read(path).unwrap()).unwrap();
        assert_eq!(brep.bodies.len(), 1);
        assert_eq!(brep.faces.len(), 5);
        let set = FaceSet::new(&brep, &[0, 1, 2]);
        assert!(set.warnings.is_empty(), "{:?}", set.warnings);
        let creases = sharp_chains(&set, 30.0);
        assert!(creases.is_empty(), "the seams are smooth");
        // the pipe's axis point nearest to p and its direction
        let axis = |p: Vec3| -> (Vec3, Vec3) {
            if p.x <= 0.0 {
                (Vec3::new(p.x, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
            } else if p.y >= 0.15 {
                (Vec3::new(0.15, p.y, 0.0), Vec3::new(0.0, 1.0, 0.0))
            } else {
                let d = Vec3::new(p.x, p.y - 0.15, 0.0);
                let d = d / d.length();
                (
                    Vec3::new(0.0, 0.15, 0.0) + d * 0.15,
                    Vec3::new(-d.y, d.x, 0.0),
                )
            }
        };
        for k in 0..200 {
            let t = k as f64 * 0.1;
            // along the pipe: inlet leg, bend, outlet leg
            let s = -0.12 + 0.47 * (k as f64 / 199.0);
            let centre = if s <= 0.0 {
                Vec3::new(s, 0.0, 0.0)
            } else if s <= 0.15 * std::f64::consts::FRAC_PI_2 {
                let a = s / 0.15 - std::f64::consts::FRAC_PI_2;
                Vec3::new(0.15 * a.cos(), 0.15 + 0.15 * a.sin(), 0.0)
            } else {
                Vec3::new(0.15, 0.15 + s - 0.15 * std::f64::consts::FRAC_PI_2, 0.0)
            };
            let off = Vec3::new(0.0, 0.0, 1.0) * (0.03 * t.cos())
                + Vec3::new(1.0, 1.0, 0.0) * (0.02 * t.sin());
            let p = centre + off;
            let fp = set.closest_point(p).unwrap();
            let (c, dir) = axis(fp.point);
            let radial = fp.point - c;
            assert!(radial.dot(dir).abs() < 1e-12, "{k} {p:?}");
            assert!(
                (radial.length() - 0.05).abs() < 1e-12,
                "{k} {p:?} {:?}",
                fp.point
            );
            assert!(
                (fp.normal - radial / radial.length()).length() < 1e-9,
                "{k}"
            );
            assert!(!fp.on_boundary, "{k}");
        }
    }

    /// Invariant: the barrel chamber's six faces (a cylinder roof over a
    /// box, in metres) have twelve sharp edges, each its own crease
    /// between two corners (three edges meet at every corner); the arcs
    /// where the roof meets the end walls are exact circles; a point inside
    /// the chamber goes to the nearest wall, never to a plane or the
    /// cylinder beyond its face. A loop run the wrong way holds the outside
    /// of its face and sends points past the edges.
    #[test]
    fn the_barrel_chamber_has_twelve_sharp_edges() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/block-bench/barrel_chamber.step"
        );
        let brep = crate::step::read_step(&std::fs::read(path).unwrap()).unwrap();
        assert_eq!(brep.faces.len(), 6);
        let set = FaceSet::new(&brep, &[0, 1, 2, 3, 4, 5]);
        assert!(set.warnings.is_empty(), "{:?}", set.warnings);
        let creases = sharp_chains(&set, 30.0);
        assert_eq!(creases.len(), 12);
        assert!(creases.iter().all(|c| c.0.len() == 1 && !c.1));
        let (h, a) = (0.6, 0.15);
        let r = (0.25 + a * a) / (2.0 * a);
        let zc = h + a - r;
        let roof = |y: f64| zc + (r * r - (y - 0.5) * (y - 0.5)).sqrt();
        let mut arcs = 0;
        for (chain, _) in &creases {
            let (c, _) = &chain[0];
            let (t0, t1) = c.domain();
            let p0 = c.eval(t0).0;
            let p1 = c.eval(t1).0;
            if (p0.z - h).abs() < 1e-12 && (p1.z - h).abs() < 1e-12 && (p0.x - p1.x).abs() < 1e-12 {
                arcs += 1;
                for k in 0..=10 {
                    let q = c.eval(t0 + (t1 - t0) * k as f64 / 10.0).0;
                    assert!((q.z - roof(q.y)).abs() < 1e-12, "{q:?}");
                }
            }
        }
        assert_eq!(arcs, 2);
        for k in 0..300 {
            let t = k as f64;
            let p = Vec3::new(
                1.0 + 0.95 * (0.37 * t).sin(),
                0.5 + 0.45 * (0.53 * t).cos(),
                0.35 + 0.3 * (0.71 * t).sin(),
            );
            let fp = set.closest_point(p).unwrap();
            // the nearest of the six walls by hand
            let mut best = (f64::INFINITY, Vec3::ZERO);
            let mut consider = |q: Vec3| {
                let d = (q - p).length();
                if d < best.0 {
                    best = (d, q);
                }
            };
            consider(Vec3::new(p.x, p.y, 0.0));
            consider(Vec3::new(p.x, 0.0, p.z.min(h)));
            consider(Vec3::new(p.x, 1.0, p.z.min(h)));
            consider(Vec3::new(0.0, p.y, p.z.min(roof(p.y))));
            consider(Vec3::new(2.0, p.y, p.z.min(roof(p.y))));
            let (dy, dz) = (p.y - 0.5, p.z - zc);
            let l = dy.hypot(dz);
            let on = Vec3::new(p.x, 0.5 + r * dy / l, zc + r * dz / l);
            if on.z >= h {
                consider(on);
            }
            assert!(
                (fp.point - best.1).length() < 1e-12,
                "{k} {p:?} {:?} {:?}",
                fp.point,
                best.1
            );
        }
    }

    /// Invariant: the edges of a face set carry what their keep-or-relax
    /// class is decided from. In the split chamber the roof's split line
    /// (two cylinder faces) and the floor's (two planes) meet at 0° on one
    /// surface; the chamfer is a face 10 mm × √2 wide (2 × area /
    /// perimeter of a 14.14 mm × 2 m strip, 14.04 mm) with 45° edges along
    /// it and two 14 mm edges at its ends; the box edges meet at 90°. The
    /// elbow's seams meet at 0° but on a cylinder and a torus, not one
    /// surface, and its cylinder legs are as wide as they are long (150
    /// mm). A width from the parameter area without the metric, or a
    /// same-surface test that only compares kinds, would call the elbow's
    /// seams split lines or miss the narrow chamfer.
    #[test]
    fn edges_carry_angles_lengths_widths_and_split_lines() {
        let read = |name: &str| {
            let path = format!(
                "{}/../../test-fixtures/block-bench/{name}",
                env!("CARGO_MANIFEST_DIR")
            );
            crate::step::read_step(&std::fs::read(path).unwrap()).unwrap()
        };
        let brep = read("split_chamber.step");
        let all: Vec<usize> = (0..brep.faces.len()).collect();
        let set = FaceSet::new(&brep, &all);
        assert!(set.warnings.is_empty(), "{:?}", set.warnings);
        let edges = set.edges();
        assert_eq!(edges.len(), 21);
        let between = |f: usize, g: usize| {
            edges
                .iter()
                .find(|e| e.faces == [f, g] || e.faces == [g, f])
                .unwrap_or_else(|| panic!("no edge {f}-{g}"))
        };
        for (f, g) in [(0, 1), (2, 3)] {
            let e = between(f, g);
            assert!(e.angle_deg < 1e-6 && e.same_surface, "{e:?}");
        }
        let chamfer_width =
            2.0 * (0.01 * 2f64.sqrt() * 2.0) / (2.0 * 2.0 + 2.0 * 0.01 * 2f64.sqrt());
        for (f, g, angle, length) in [
            (2, 4, 45.0, 1.0),
            (4, 5, 45.0, 2.0),
            (4, 7, 90.0, 0.01 * 2f64.sqrt()),
        ] {
            let e = between(f, g);
            assert!((e.angle_deg - angle).abs() < 1e-6, "{e:?}");
            assert!((e.length - length).abs() < 1e-6 * length.max(1.0), "{e:?}");
            assert!(!e.same_surface);
            let w = e.widths[usize::from(e.faces[1] == 4)];
            assert!(
                (w - chamfer_width).abs() < 1e-3 * chamfer_width,
                "{w} {chamfer_width}"
            );
        }
        assert!((between(5, 7).angle_deg - 90.0).abs() < 1e-6);
        let brep = read("elbow.step");
        let set = FaceSet::new(&brep, &[0, 1, 2]);
        let edges = set.edges();
        assert_eq!(edges.len(), 2);
        for e in &edges {
            assert!(e.angle_deg < 1e-6 && !e.same_surface, "{e:?}");
        }
        assert!(
            (set.faces[0].width() - 0.15).abs() < 1e-3,
            "{}",
            set.faces[0].width()
        );
    }

    /// Invariant: the closest point of a face set is the nearest of its
    /// faces' closest points, also where the set skips faces: on the engine
    /// head's STEP (B-spline lofts of the ports whose boxes overlap, planes,
    /// cylinders, cones), points near every face, on it and up to 3 mm off,
    /// find the same distance as asking every face. A foot on a surface
    /// that is not a lower bound of the face's distance, or a curve box that
    /// misses its curve, would skip the face or curve that holds the
    /// closest point.
    #[test]
    fn a_face_set_finds_the_nearest_face_it_skips_to() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/engine-head/head.step"
        );
        let brep = crate::step::read_step(&std::fs::read(path).unwrap()).unwrap();
        let all: Vec<usize> = (0..brep.faces.len()).collect();
        let set = FaceSet::new(&brep, &all);
        let mut checked = 0;
        // a fixed sequence in [−1, 1)
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        for face in &set.faces {
            for s in face.samples.iter().step_by(37) {
                let off = 0.003 * next().abs();
                let p = s.1 + Vec3::new(next(), next(), next()) * off;
                let fast = set.closest_point(p).unwrap();
                let slow = set
                    .faces
                    .iter()
                    .filter_map(|f| f.closest(p))
                    .map(|f| (f.point - p).length())
                    .fold(f64::INFINITY, f64::min);
                let d = (fast.point - p).length();
                assert!((d - slow).abs() <= 1e-12 + 1e-9 * slow, "{p:?}: {d} {slow}");
                checked += 1;
            }
        }
        assert!(checked > 500, "{checked}");
    }

    /// The faces of the engine head (120, B-spline lofts, cylinders,
    /// planes, cones; loops that wrap round periodic directions).
    fn head_faces() -> FaceSet {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/engine-head/head.step"
        );
        let brep = crate::step::read_step(&std::fs::read(path).unwrap()).unwrap();
        let all: Vec<usize> = (0..brep.faces.len()).collect();
        FaceSet::new(&brep, &all)
    }

    /// A fixed sequence in [−1, 1).
    fn sequence() -> impl FnMut() -> f64 {
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        }
    }

    // Keep (SW-18): the slabs only skip loop segments; a segment missing
    // from a slab it touches (a margin too thin, a periodic range not
    // wrapped) classifies points near it wrongly, and the smoother's
    // nodes would leave the faces without any other test noticing.
    #[test]
    fn slabs_classify_every_point_as_the_plain_scan_does() {
        let set = head_faces();
        let mut next = sequence();
        let mut with_slabs = 0;
        let mut checked = 0;
        for face in &set.faces {
            let Some(_) = &face.slabs else { continue };
            with_slabs += 1;
            let plain = TrimmedFace {
                slabs: None,
                ..face.clone()
            };
            let (lo, hi) = face.loops.iter().flatten().fold(
                ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]),
                |(lo, hi), p| {
                    (
                        [lo[0].min(p[0]), lo[1].min(p[1])],
                        [hi[0].max(p[0]), hi[1].max(p[1])],
                    )
                },
            );
            let mut points: Vec<[f64; 2]> = Vec::new();
            // random points over the loops' box and a period beyond it
            for _ in 0..400 {
                let at = |i: usize, x: f64| {
                    let span = face.periods[i].unwrap_or(hi[i] - lo[i]);
                    lo[i] - 0.2 * span + 1.4 * span * (0.5 + 0.5 * x)
                };
                points.push([at(0, next()), at(1, next())]);
            }
            // the loop vertices and points on and beside the segments
            for l in &face.loops {
                for s in l.windows(2) {
                    points.push(s[0]);
                    let t = 0.5 + 0.5 * next();
                    let m = [
                        s[0][0] + (s[1][0] - s[0][0]) * t,
                        s[0][1] + (s[1][1] - s[0][1]) * t,
                    ];
                    points.push(m);
                    points.push([m[0] + 1e-9 * next(), m[1] + 1e-9 * next()]);
                }
            }
            for q in points {
                assert_eq!(
                    face.contains(q[0], q[1]),
                    plain.contains(q[0], q[1]),
                    "{q:?}"
                );
                checked += 1;
            }
        }
        assert!(
            with_slabs > 10 && checked > 20_000,
            "{with_slabs} faces, {checked} points"
        );
    }

    // Keep (SW-18): a hinted query must give the very point of the search
    // over all faces (the smoother's grid stays the same to the bit); a
    // clearance without the boundaries' stray, a hint kept beyond its
    // reach or a subset search that differs from the whole one fails here.
    #[test]
    fn a_hinted_query_finds_the_point_of_the_whole_search() {
        let set = head_faces();
        let mut next = sequence();
        let (mut near, mut edges, mut checked) = (0, 0, 0);
        let mut starts: Vec<Vec3> = Vec::new();
        for face in &set.faces {
            starts.extend(face.samples.iter().step_by(29).map(|s| s.1));
            // points on the face's edges, where two faces are equally near
            for c in &face.boundary {
                let (a, b) = c.domain();
                starts.push(c.point(a + (b - a) * (0.5 + 0.5 * next())));
            }
        }
        for start in starts {
            let Some(at) = set.closest_point(start) else {
                continue;
            };
            let reach = 0.5e-3;
            let Some(hint) = set.hint(at.point, reach) else {
                continue;
            };
            edges += usize::from(hint.count > 1);
            for size in [1e-6, 1e-4, 0.4e-3, 2e-3] {
                let p = at.point + Vec3::new(next(), next(), next()) * size;
                let whole = set.closest_point(p);
                let hinted = set.closest_point_near(p, &hint);
                assert_eq!(hinted, whole, "{p:?} from {:?}, {hint:?}", at.point);
                let pieces = &hint.pieces[..hint.count];
                near += usize::from(
                    set.nearest(p, pieces.iter().copied())
                        .is_some_and(|b| b.1 < hint.clearance - (p - hint.at).length()),
                );
                checked += 1;
            }
        }
        // most queries take the short way; some at every size of move
        assert!(
            checked > 2_000 && near > checked / 2 && edges > 100,
            "{checked} {near} {edges}"
        );
    }
}
