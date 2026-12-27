//! Laying the loops of a face out in the parameter plane of its surface, for
//! the triangulation of [`crate::tessellate`]: the rows of the plane that are
//! one point in space (the poles of a sphere, the apex of a cone, the
//! collapsed end of a B-spline), the lines a face without a border of its own
//! in some direction is cut along, and a way round the holes for such a cut.
//!
//! A face lies left of its loops, seen from outside (ISO 10303-42). That
//! decides everything here: on which side of a loop round a cylinder, a cone
//! or a sphere the face lies, which way a loop turns at a pole, and whether a
//! loop on a closed surface is the border of a small face or of a hole in a
//! large one.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use crate::Vec3;
use crate::cad::CadSurface;
use crate::planar::{CORNERS, Cdt, P2, Refused, orient};

/// A boundary point of a face: its point number and its (u, v).
pub(crate) type LoopPoint = (usize, [f64; 2]);

/// The plane a face is triangulated in.
///
/// Mostly the parameters, each times the mean stretch of the surface along
/// it. A face that reaches one pole is laid out round that pole instead, as
/// a map of the arctic is: the parameter that runs round the pole is the
/// angle, the one that runs up to it the distance. The pole then is a point
/// of the plane like any other and a cap needs no cut; in the parameters a
/// whole row is that point, and triangles near the tip of a cone, wide in
/// the parameters and narrow in space, fold over.
#[derive(Clone, Copy, Debug)]
pub(crate) enum PlaneMap {
    Scaled([f64; 2]),
    Round {
        pole: Pole,
        /// The angle per unit of the parameter that runs round, and the
        /// value it is measured from.
        turn: f64,
        from: f64,
        /// The distance per unit of the parameter that runs to the pole.
        reach: f64,
        /// −1 where the map would mirror the plane.
        side: f64,
    },
}

impl PlaneMap {
    /// The plane round `pole` of a face with boundary parameters `at`,
    /// whose stretches are `scale`.
    pub(crate) fn round(
        pole: Pole,
        at: &[[f64; 2]],
        scale: [f64; 2],
        periods: [Option<f64>; 2],
    ) -> Self {
        let (j, i) = (pole.across, 1 - pole.across);
        let far = at.iter().map(|p| (p[j] - pole.at).abs()).sum::<f64>() / at.len().max(1) as f64;
        let far = far.max(f64::MIN_POSITIVE);
        let [lo, hi] = at
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], p| {
                [lo.min(p[i]), hi.max(p[i])]
            });
        let (turn, reach) = match periods[i] {
            // as wide round as in space at the mean distance
            Some(p) => {
                let turn = std::f64::consts::TAU / p;
                (turn, scale[i] / (turn * far))
            }
            // a sector as wide as in space, at most most of a turn
            None => {
                let most = 5.5 / (hi - lo).max(f64::MIN_POSITIVE);
                ((scale[i] / (scale[j] * far)).min(most), scale[j])
            }
        };
        Self::Round {
            pole,
            turn,
            from: if periods[i].is_some() {
                0.0
            } else {
                0.5 * (lo + hi)
            },
            reach,
            side: if (i == 0) == pole.high { 1.0 } else { -1.0 },
        }
    }

    pub(crate) fn to(&self, uv: [f64; 2]) -> P2 {
        match *self {
            Self::Scaled(s) => [uv[0] * s[0], uv[1] * s[1]],
            Self::Round {
                pole,
                turn,
                from,
                reach,
                side,
            } => {
                let r = (uv[pole.across] - pole.at).abs() * reach;
                let (sin, cos) = ((uv[1 - pole.across] - from) * turn).sin_cos();
                [r * cos, side * r * sin]
            }
        }
    }

    pub(crate) fn back(&self, q: P2) -> [f64; 2] {
        match *self {
            Self::Scaled(s) => [q[0] / s[0], q[1] / s[1]],
            Self::Round {
                pole,
                turn,
                from,
                reach,
                side,
            } => {
                let r = q[0].hypot(q[1]) / reach;
                let mut uv = [if pole.high { pole.at - r } else { pole.at + r }; 2];
                uv[1 - pole.across] = from + (side * q[1]).atan2(q[0]) / turn;
                uv
            }
        }
    }
}

/// A row of the parameter plane that is one point of the surface.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Pole {
    /// The parameter that is fixed on the row (0 = u, 1 = v).
    pub across: usize,
    /// Its value there.
    pub at: f64,
    /// Whether the surface ends there upwards (at the largest value).
    pub high: bool,
    pub point: Vec3,
}

/// The poles of a surface.
pub(crate) fn poles_of(s: &CadSurface) -> Vec<Pole> {
    let half = std::f64::consts::FRAC_PI_2;
    match s {
        CadSurface::Sphere { frame, radius } => [(-half, false), (half, true)]
            .map(|(at, high)| Pole {
                across: 1,
                at,
                high,
                point: frame.origin + frame.z * (*radius * at.signum()),
            })
            .to_vec(),
        CadSurface::Cone {
            radius, semi_angle, ..
        } => {
            let sa = semi_angle.sin();
            if sa.abs() < 1e-9 {
                return Vec::new();
            }
            let at = -radius / sa;
            s.at(0.0, at)
                .map(|(point, _)| Pole {
                    across: 1,
                    at,
                    high: sa < 0.0,
                    point,
                })
                .into_iter()
                .collect()
        }
        CadSurface::Nurbs(n) => {
            let ((u0, u1), (v0, v1)) = n.domain();
            let at = |u: f64, v: f64| n.eval(u, v)[0];
            let middle = at(0.5 * (u0 + u1), 0.5 * (v0 + v1));
            let mut out = Vec::new();
            for (across, fixed, high) in
                [(0, u0, false), (0, u1, true), (1, v0, false), (1, v1, true)]
            {
                let row = |f: f64| {
                    if across == 0 {
                        at(fixed, v0 + (v1 - v0) * f)
                    } else {
                        at(u0 + (u1 - u0) * f, fixed)
                    }
                };
                let point = row(0.0);
                let size = (point - middle).length();
                if size > 0.0
                    && (1..=8).all(|k| (row(f64::from(k) / 8.0) - point).length() <= 1e-9 * size)
                {
                    out.push(Pole {
                        across,
                        at: fixed,
                        high,
                        point,
                    });
                }
            }
            out
        }
        _ => Vec::new(),
    }
}

/// Whether a row at a border of the plane is run in the direction of its
/// free parameter: the face lies left of it (`ccw`: left in the plane is
/// left seen from outside).
fn row_forward(across: usize, high: bool, ccw: bool) -> bool {
    // the row at the top of v is run towards smaller u, the one at the end
    // of u towards larger v
    ccw == if across == 1 { !high } else { high }
}

/// Whether the face lies on the side of larger values of the other parameter
/// of a loop that runs `turns` times round parameter `along`.
pub(crate) fn face_above(along: usize, turns: i64, ccw: bool) -> bool {
    (ccw == (turns > 0)) == (along == 0)
}

/// The points of a pole's row between two values of its free parameter.
pub(crate) fn pole_row(id: usize, pole: &Pole, from: f64, to: f64, step: f64) -> Vec<LoopPoint> {
    let n = ((to - from).abs() / step.max(f64::MIN_POSITIVE))
        .ceil()
        .clamp(1.0, 720.0) as usize;
    (0..=n)
        .map(|k| {
            let mut uv = [pole.at; 2];
            uv[1 - pole.across] = from + (to - from) * k as f64 / n as f64;
            (id, uv)
        })
        .collect()
}

/// A closed loop (last point = first, shifted by a period where it wraps)
/// that runs through poles: at each, the pole's row between the parameter
/// the loop arrives with and the one it leaves with. `is_pole` names the
/// pole a point is.
pub(crate) fn over_poles(
    l: Vec<LoopPoint>,
    is_pole: &dyn Fn(usize) -> Option<Pole>,
    periods: [Option<f64>; 2],
    ccw: bool,
    turn_deg: f64,
) -> Vec<LoopPoint> {
    let n = l.len().saturating_sub(1);
    let on: Vec<Option<Pole>> = l[..n].iter().map(|p| is_pole(p.0)).collect();
    let Some(start) = on.iter().position(|p| p.is_none()) else {
        return l;
    };
    if on.iter().all(|p| p.is_none()) {
        return l;
    }
    let round = [l[n].1[0] - l[0].1[0], l[n].1[1] - l[0].1[1]];
    // from `start` once round, back to it
    let at = |k: usize| {
        let i = (start + k) % n;
        let mut p = l[i];
        if start + k >= n {
            p.1 = [p.1[0] + round[0], p.1[1] + round[1]];
        }
        (p, on[i])
    };
    let mut out: Vec<LoopPoint> = vec![l[start]];
    let mut shift = [0.0; 2];
    let mut pending: Option<(usize, Pole)> = None;
    for k in 1..=n {
        let ((id, mut uv), pole) = at(k);
        if let Some(p) = pole {
            pending = Some((id, p));
            continue;
        }
        for i in 0..2 {
            uv[i] += shift[i];
        }
        if let Some((pid, pole)) = pending.take() {
            let a = 1 - pole.across;
            let (last_id, last) = out[out.len() - 1];
            let raw = uv[a] - last[a];
            let (jump, step) = match periods[a] {
                Some(per) => {
                    let forward = row_forward(pole.across, pole.high, ccw);
                    let r = raw.rem_euclid(per);
                    let still = r < 1e-6 * per || r > (1.0 - 1e-6) * per;
                    let jump = match (still, forward) {
                        // up a seam and down again: once round
                        (true, true) if last_id == id => per,
                        (true, false) if last_id == id => -per,
                        (true, _) => 0.0,
                        (false, true) => r,
                        (false, false) => r - per,
                    };
                    (jump, per * turn_deg / 360.0)
                }
                None => (raw, raw.abs() / 8.0),
            };
            out.extend(pole_row(pid, &pole, last[a], last[a] + jump, step));
            shift[a] += jump - raw;
            uv[a] = last[a] + jump;
        }
        out.push((id, uv));
    }
    out
}

/// The poles that end a surface along the parameter other than `along`:
/// at its smallest and at its largest value.
pub(crate) fn tips(poles: &[Pole], along: usize) -> [Option<Pole>; 2] {
    [false, true].map(|high| {
        poles
            .iter()
            .find(|p| p.across != along && p.high == high)
            .copied()
    })
}

/// Whether a surface closes on itself without a border: periodic one way
/// between two poles (a sphere) or both ways (a torus).
pub(crate) fn is_closed(periods: [Option<f64>; 2], poles: &[Pole]) -> bool {
    (periods[0].is_some() && periods[1].is_some())
        || (0..2).any(|i| periods[i].is_some() && tips(poles, i).iter().all(Option::is_some))
}

/// The parameters of a surface that closes on itself: one period, or from
/// pole to pole, each way.
pub(crate) fn whole_range(
    s: &CadSurface,
    periods: [Option<f64>; 2],
    poles: &[Pole],
) -> Option<[[f64; 2]; 2]> {
    if !is_closed(periods, poles) {
        return None;
    }
    let start = match s {
        CadSurface::Nurbs(n) => {
            let ((u0, _), (v0, _)) = n.domain();
            [u0, v0]
        }
        _ => [0.0, 0.0],
    };
    let mut out = [[0.0; 2]; 2];
    for i in 0..2 {
        out[i] = match (periods[i], tips(poles, 1 - i)) {
            (Some(p), _) => [start[i], start[i] + p],
            (None, [Some(low), Some(high)]) => [low.at, high.at],
            _ => return None,
        };
    }
    Some(out)
}

/// The middle of the widest gap the loops leave along the periodic
/// parameter `i`, if they leave one.
pub(crate) fn gap(loops: &[Vec<LoopPoint>], i: usize, period: f64) -> Option<f64> {
    let spans: Vec<[f64; 2]> = loops
        .iter()
        .map(|l| {
            l.iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], p| {
                    [lo.min(p.1[i]), hi.max(p.1[i])]
                })
        })
        .collect();
    if spans.is_empty() {
        return Some(0.0);
    }
    // from the end of each loop to the next start, unless another covers it
    let after = |x: f64, to: f64| (to - x).rem_euclid(period);
    spans
        .iter()
        .filter(|s| {
            !spans
                .iter()
                .any(|t| after(t[0], s[1]) < t[1] - t[0] && t[1] != s[1])
        })
        .map(|s| {
            let width = spans
                .iter()
                .map(|t| after(s[1], t[0]))
                .fold(period, f64::min);
            (width, s[1] + 0.5 * width)
        })
        .filter(|g| g.0 > 1e-6 * period)
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map(|g| g.1)
}

/// Twice the signed area of a closed loop of the plane.
pub(crate) fn area2(l: &[LoopPoint]) -> f64 {
    l.windows(2)
        .map(|w| w[0].1[0] * w[1].1[1] - w[1].1[0] * w[0].1[1])
        .sum()
}

/// Even–odd: whether `p` lies inside the closed polygons `loops`.
pub(crate) fn inside(loops: &[Vec<P2>], p: P2) -> bool {
    let mut odd = false;
    for l in loops {
        let n = l.len();
        for i in 0..n {
            let (a, b) = (l[i], l[(i + 1) % n]);
            if (a[1] > p[1]) != (b[1] > p[1]) {
                let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
                if x > p[0] {
                    odd = !odd;
                }
            }
        }
    }
    odd
}

/// Whether the closed segments a–b and c–d meet.
fn meet(a: P2, b: P2, c: P2, d: P2) -> bool {
    let (o1, o2) = (orient(a, b, c), orient(a, b, d));
    let (o3, o4) = (orient(c, d, a), orient(c, d, b));
    if o1 == Ordering::Equal && o2 == Ordering::Equal {
        // on one line: by their extents
        return (0..2)
            .all(|k| a[k].min(b[k]) <= c[k].max(d[k]) && c[k].min(d[k]) <= a[k].max(b[k]));
    }
    o1 != o2 && o3 != o4
}

fn moved(p: P2, i: usize, by: f64) -> P2 {
    let mut q = p;
    q[i] += by;
    q
}

/// Whether the straight cut from `a` to `b` meets one of `holes`, wherever
/// they lie along the periodic parameter `i`.
pub(crate) fn blocked(a: P2, b: P2, holes: &[Vec<LoopPoint>], i: usize, period: f64) -> bool {
    holes.iter().any(|h| {
        let low = h.iter().map(|p| p.1[i]).fold(f64::INFINITY, f64::min);
        let near = ((a[i].min(b[i]) - low) / period).floor();
        (-1..=2).any(|k| {
            let by = (near + f64::from(k)) * period;
            h.windows(2)
                .any(|w| meet(a, b, moved(w[0].1, i, by), moved(w[1].1, i, by)))
        })
    })
}

/// A cut from the loop `a` to the loop `b` that goes round `holes`: a
/// polyline that starts at the first point of `a` and ends at a point of
/// `b`, with that point's index. `a` and `b` wrap once round the periodic
/// parameter `i`; `to_plane` scales the parameters to lengths.
///
/// The strip between the two loops, three periods long, is triangulated with
/// the holes as constraints; the cut is the shortest way through the middles
/// of the free edges (Dijkstra), so each piece lies inside one triangle and
/// touches no hole.
pub(crate) fn way_round(
    a: &[LoopPoint],
    b: &[LoopPoint],
    holes: &[Vec<LoopPoint>],
    i: usize,
    period: f64,
    to_plane: &dyn Fn([f64; 2]) -> P2,
) -> Option<(Vec<[f64; 2]>, usize)> {
    let start = a[0].1[i];
    // three copies of a loop, in one chain
    let chain = |l: &[LoopPoint]| -> Vec<(usize, [f64; 2])> {
        let turn = if l[l.len() - 1].1[i] >= l[0].1[i] {
            period
        } else {
            -period
        };
        (-1..=1)
            .flat_map(|k| {
                l[..l.len() - 1]
                    .iter()
                    .enumerate()
                    .map(move |(j, p)| (j, moved(p.1, i, f64::from(k) * turn)))
            })
            .collect()
    };
    // `b` moved next to `a`
    let middle = |l: &[LoopPoint]| 0.5 * (l[0].1[i] + l[l.len() - 1].1[i]);
    let by = period * ((middle(a) - middle(b)) / period).round();
    let b: Vec<LoopPoint> = b.iter().map(|&(id, p)| (id, moved(p, i, by))).collect();
    let (ca, cb) = (chain(a), chain(&b));
    let window = [start - 1.25 * period, start + 1.25 * period];
    let mut chains: Vec<(Vec<[f64; 2]>, bool)> = vec![
        (ca.iter().map(|x| x.1).collect(), false),
        (cb.iter().map(|x| x.1).collect(), false),
    ];
    for h in holes {
        let low = h.iter().map(|p| p.1[i]).fold(f64::INFINITY, f64::min);
        let near = ((start - low) / period).floor();
        for k in -2..=2 {
            let by = (near + f64::from(k)) * period;
            chains.push((
                h[..h.len() - 1].iter().map(|p| moved(p.1, i, by)).collect(),
                true,
            ));
        }
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in chains.iter().flat_map(|c| &c.0) {
        let q = to_plane(*p);
        for k in 0..2 {
            lo[k] = lo[k].min(q[k]);
            hi[k] = hi[k].max(q[k]);
        }
    }
    let mut cdt = Cdt::new(lo, hi);
    let mut vertices: Vec<Vec<usize>> = Vec::new();
    for (c, _) in &chains {
        let mut v = Vec::with_capacity(c.len());
        for p in c {
            match cdt.insert(to_plane(*p)) {
                Ok(x) | Err(Refused::Duplicate(x)) => v.push(x),
                Err(_) => return None,
            }
        }
        vertices.push(v);
    }
    for (v, (_, closed)) in vertices.iter().zip(&chains) {
        for w in v.windows(2) {
            if w[0] != w[1] {
                cdt.constrain(w[0], w[1]).ok()?;
            }
        }
        if *closed && v.len() > 2 && v[0] != v[v.len() - 1] {
            cdt.constrain(v[v.len() - 1], v[0]).ok()?;
        }
    }
    // the strip as one polygon: along `a`, back along `b`
    let mut strip: Vec<P2> = ca.iter().map(|x| to_plane(x.1)).collect();
    let mut back: Vec<P2> = cb.iter().map(|x| to_plane(x.1)).collect();
    let rising = |l: &[P2]| l[l.len() - 1][i] > l[0][i];
    if rising(&strip) == rising(&back) {
        back.reverse();
    }
    strip.extend(back);
    let strip = [strip];
    let walls: Vec<Vec<P2>> = chains[2..]
        .iter()
        .map(|(c, _)| c.iter().map(|p| to_plane(*p)).collect())
        .collect();
    let free: Vec<bool> = (0..cdt.tris.len())
        .map(|t| {
            if !cdt.alive[t] || cdt.tris[t].iter().any(|&v| v < CORNERS) {
                return false;
            }
            let [x, y, z] = cdt.tris[t].map(|v| cdt.points[v]);
            let c = [(x[0] + y[0] + z[0]) / 3.0, (x[1] + y[1] + z[1]) / 3.0];
            inside(&strip, c) && !walls.iter().any(|w| inside(std::slice::from_ref(w), c))
        })
        .collect();
    let from = vertices[0][a.len() - 1];
    // the points of `b` a cut may end at, by vertex
    let ends: std::collections::BTreeMap<usize, (usize, [f64; 2])> = vertices[1]
        .iter()
        .zip(&cb)
        .filter(|(_, x)| x.1[i] > window[0] && x.1[i] < window[1])
        .map(|(&v, &x)| (v, x))
        .collect();
    let plane_window = {
        let mut p = a[0].1;
        p[i] = window[0];
        let l = to_plane(p)[i];
        p[i] = window[1];
        [l, to_plane(p)[i]]
    };
    let mid = |cdt: &Cdt, t: usize, k: usize| {
        let [x, y] = cdt.edge(t, k).map(|v| cdt.points[v]);
        [0.5 * (x[0] + y[0]), 0.5 * (x[1] + y[1])]
    };
    // nodes: an edge of a triangle, entered into that triangle
    #[derive(PartialEq)]
    struct Step(f64, usize, usize);
    impl Eq for Step {}
    impl PartialOrd for Step {
        fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
            Some(self.cmp(o))
        }
    }
    impl Ord for Step {
        fn cmp(&self, o: &Self) -> Ordering {
            o.0.total_cmp(&self.0)
                .then(o.1.cmp(&self.1))
                .then(o.2.cmp(&self.2))
        }
    }
    let mut best: Vec<[f64; 3]> = vec![[f64::INFINITY; 3]; cdt.tris.len()];
    let mut came: Vec<[Option<(usize, usize)>; 3]> = vec![[None; 3]; cdt.tris.len()];
    let mut heap = BinaryHeap::new();
    let cross = |cdt: &Cdt, t: usize, k: usize| -> Option<(usize, usize, P2)> {
        let [x, y] = cdt.edge(t, k);
        let n = cdt.neighbour(t, k);
        if n == crate::planar::NONE || !free[n] || cdt.is_constrained(x, y) {
            return None;
        }
        let m = mid(cdt, t, k);
        if m[i] < plane_window[0].min(plane_window[1])
            || m[i] > plane_window[0].max(plane_window[1])
        {
            return None;
        }
        let j = (0..3).find(|&j| cdt.neighbour(n, j) == t)?;
        Some((n, j, m))
    };
    let origin = cdt.points[from];
    for t in cdt.around(from) {
        if !free[t] {
            continue;
        }
        let Some(k) = (0..3).find(|&k| cdt.tris[t][k] == from) else {
            continue;
        };
        // the two loops already meet in one triangle
        for v in cdt.edge(t, k) {
            if let Some(&(j, uv)) = ends.get(&v) {
                return Some((vec![a[0].1, uv], j));
            }
        }
        if let Some((n, j, m)) = cross(&cdt, t, k) {
            let d = crate::planar::distance(origin, m);
            if d < best[n][j] {
                best[n][j] = d;
                heap.push(Step(d, n, j));
            }
        }
    }
    let unplane = {
        // the scale is linear: read it off two points
        let one = to_plane([1.0, 1.0]);
        move |q: P2| [q[0] / one[0], q[1] / one[1]]
    };
    while let Some(Step(d, t, j)) = heap.pop() {
        if d > best[t][j] {
            continue;
        }
        if let Some(&(end, uv)) = ends.get(&cdt.tris[t][j]) {
            let mut path = vec![uv];
            let mut at = Some((t, j));
            while let Some((t, j)) = at {
                path.push(unplane(mid(&cdt, t, j)));
                at = came[t][j];
            }
            path.push(a[0].1);
            path.reverse();
            return Some((path, end));
        }
        let here = mid(&cdt, t, j);
        for k in (0..3).filter(|&k| k != j) {
            if let Some((n, e, m)) = cross(&cdt, t, k) {
                let to = d + crate::planar::distance(here, m);
                if to < best[n][e] {
                    best[n][e] = to;
                    came[n][e] = Some((t, j));
                    heap.push(Step(to, n, e));
                }
            }
        }
    }
    None
}
