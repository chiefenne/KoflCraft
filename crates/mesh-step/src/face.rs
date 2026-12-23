//! One CAD face as triangles in a plane of its own, for
//! [`crate::tessellate`]: how the face is laid out there, a constrained
//! Delaunay triangulation of its boundary points, and its refinement until
//! every triangle lies on the surface.
//!
//! Mostly the plane is the surface's parameters. Where the loops do not go
//! round the face there, it is cut open: a band between two loops round a
//! cylinder along a line that misses the holes, a torus along two. A face
//! that reaches a pole (the tip of a cone, the end of a capsule, the corner
//! of a filleted box) is laid out round it like a map of the arctic; one
//! that reaches both poles is cut in two between them, or, on a sphere,
//! turned until one pole lies outside it ([`PlaneMap`]).

use std::hash::{BuildHasherDefault, DefaultHasher};

/// A fixed hasher: the same triangles in every run (see
/// [`crate::tessellate`]).
type HashMap<K, V> = std::collections::HashMap<K, V, BuildHasherDefault<DefaultHasher>>;
type HashSet<T> = std::collections::HashSet<T, BuildHasherDefault<DefaultHasher>>;

use crate::Vec3;
use crate::cad::{CadSurface, Frame};
use crate::planar::{CORNERS, Cdt, P2, Refused, distance};
use crate::plane::{
    LoopPoint, PlaneMap, Pole, area2, blocked, face_above, gap, inside, over_poles, pole_row,
    poles_of, tips, way_round, whole_range,
};
use crate::step::StepBrep;
use crate::tessellate::{TessOptions, Tessellation, angle_between};
use crate::trimmed::TrimmedFace;

/// The edges round a face or one of its holes, each with whether it runs
/// forward.
type EdgeLoop = Vec<(usize, bool)>;

/// A triangulation gets no more points than this for one face.
const BUDGET: usize = 200_000;

/// The point and normal of `s` at (u, v), a periodic parameter of a
/// B-spline surface wrapped into its domain first (its evaluation clamps).
pub(crate) fn surface_at(
    s: &CadSurface,
    periods: [Option<f64>; 2],
    u: f64,
    v: f64,
) -> Option<(Vec3, Vec3)> {
    if let CadSurface::Nurbs(n) = s {
        let ((u0, _), (v0, _)) = n.domain();
        let w = |x: f64, x0: f64, p: Option<f64>| match p {
            Some(p) if p > 0.0 => x0 + (x - x0).rem_euclid(p),
            _ => x,
        };
        return s.at(w(u, u0, periods[0]), w(v, v0, periods[1]));
    }
    s.at(u, v)
}

/// The surface's stretch along u and v near parameters `uv`: the lengths
/// of its parameter derivatives, by central differences.
fn stretch(
    s: &CadSurface,
    periods: [Option<f64>; 2],
    uv: [f64; 2],
    h: [f64; 2],
) -> Option<[f64; 2]> {
    let p = |u: f64, v: f64| surface_at(s, periods, u, v).map(|x| x.0);
    let du = (p(uv[0] + h[0], uv[1])? - p(uv[0] - h[0], uv[1])?).length() / (2.0 * h[0]);
    let dv = (p(uv[0], uv[1] + h[1])? - p(uv[0], uv[1] - h[1])?).length() / (2.0 * h[1]);
    Some([du, dv])
}

/// The loops of a face without its seams, the edges it runs along twice in
/// opposite directions, and those seams.
pub(crate) fn without_seams(loops: &[EdgeLoop]) -> (Vec<EdgeLoop>, Vec<usize>) {
    let (mut out, mut seams) = (Vec::new(), Vec::new());
    let mut todo: Vec<EdgeLoop> = loops.iter().rev().cloned().collect();
    while let Some(l) = todo.pop() {
        let twice = (0..l.len()).find_map(|i| {
            let j = (i + 1..l.len()).find(|&j| l[j].0 == l[i].0 && l[j].1 != l[i].1)?;
            Some((i, j))
        });
        match twice {
            Some((i, j)) => {
                todo.push(l[i + 1..j].to_vec());
                todo.push([&l[j + 1..], &l[..i]].concat());
                seams.push(l[i].0);
            }
            None if !l.is_empty() => out.push(l),
            None => {}
        }
    }
    (out, seams)
}

/// Loops of edges as point numbers, each closed (last = first).
fn loops_of(edges: &[EdgeLoop], out: &Tessellation) -> Vec<Vec<usize>> {
    let mut loops: Vec<Vec<usize>> = Vec::new();
    for lp in edges {
        let mut ids: Vec<usize> = Vec::new();
        for (k, &(e, forward)) in lp.iter().enumerate() {
            let pts = &out.edge_points[e];
            let mut run: Vec<usize> = if forward {
                pts.clone()
            } else {
                pts.iter().rev().copied().collect()
            };
            if run.len() > 2 && run.first() == run.last() {
                // a closed edge: start where the loop enters it, the end of
                // the edge before (cyclically)
                let (pe, pf) = lp[(k + lp.len() - 1) % lp.len()];
                let prev = &out.edge_points[pe];
                let entry = ids
                    .last()
                    .copied()
                    .or(if pf { prev.last() } else { prev.first() }.copied());
                run.pop();
                if let Some(at) = entry.and_then(|v| run.iter().position(|&x| x == v)) {
                    run.rotate_left(at);
                }
                run.push(run[0]);
            }
            for (k, id) in run.into_iter().enumerate() {
                if k == 0 && ids.last() == Some(&id) {
                    continue;
                }
                ids.push(id);
            }
        }
        if ids.len() < 3 {
            continue;
        }
        if ids.first() != ids.last() {
            ids.push(ids[0]);
        }
        loops.push(ids);
    }
    loops
}

/// How often a closed loop runs round each periodic parameter.
fn turns_of(l: &[LoopPoint], periods: [Option<f64>; 2]) -> [i64; 2] {
    std::array::from_fn(|i| match periods[i] {
        Some(p) => ((l[l.len() - 1].1[i] - l[0].1[i]) / p).round() as i64,
        None => 0,
    })
}

/// A loop that wraps round parameter `i`, starting at its `k`-th point.
fn started_at(l: &[LoopPoint], k: usize) -> Vec<LoopPoint> {
    let n = l.len() - 1;
    let round = [l[n].1[0] - l[0].1[0], l[n].1[1] - l[0].1[1]];
    l[k..n]
        .iter()
        .copied()
        .chain(
            l[..=k]
                .iter()
                .map(|&(id, uv)| (id, [uv[0] + round[0], uv[1] + round[1]])),
        )
        .collect()
}

/// Lays out one polygon round a face whose loops alone do not: a band
/// between two loops round a cylinder, a cap up to a pole, a surface that
/// closes on itself.
struct Layout<'a> {
    s: &'a CadSurface,
    periods: [Option<f64>; 2],
    o: &'a TessOptions,
    /// Lengths per parameter: the scaled plane the triangulation works in.
    scale: [f64; 2],
    /// Points made here (the cut lines' and the poles no loop runs
    /// through); the j-th has the number `usize::MAX - 1 - j` until the
    /// face is written out.
    made: Vec<(Vec3, [f64; 2])>,
}

impl Layout<'_> {
    fn make(&mut self, p: Vec3, uv: [f64; 2]) -> LoopPoint {
        self.made.push((p, uv));
        (usize::MAX - self.made.len(), uv)
    }

    fn at(&self, uv: [f64; 2]) -> Option<Vec3> {
        surface_at(self.s, self.periods, uv[0], uv[1]).map(|x| x.0)
    }

    /// The points between `from` and `to` on a straight line of the plane,
    /// cut like an edge curve: halved until each piece lies within the
    /// chord, the turn and the longest piece.
    fn seam(&mut self, from: [f64; 2], to: [f64; 2]) -> Vec<LoopPoint> {
        let lerp = |f: f64| {
            [
                from[0] + (to[0] - from[0]) * f,
                from[1] + (to[1] - from[1]) * f,
            ]
        };
        let mut fs = vec![0.0];
        let mut stack = vec![(0.0f64, 1.0f64, 0usize)];
        while let Some((x, y, depth)) = stack.pop() {
            let m = 0.5 * (x + y);
            let at = |f: f64| self.at(lerp(f));
            let split = match (at(x), at(m), at(y), at(0.5 * (x + m)), at(0.5 * (m + y))) {
                (Some(px), Some(pm), Some(py), Some(q1), Some(q3)) => {
                    let chord = (pm - (px + py) * 0.5)
                        .length()
                        .max((q1 - (px * 0.75 + py * 0.25)).length())
                        .max((q3 - (px * 0.25 + py * 0.75)).length());
                    let turn = angle_between(q1 - px, py - q3);
                    let long = self.o.max_edge.is_some_and(|l| (py - px).length() > l);
                    chord > self.o.chord || turn > self.o.angle_deg || long || depth < 1
                }
                _ => false,
            };
            if split && depth < 16 {
                stack.push((m, y, depth + 1));
                stack.push((x, m, depth + 1));
            } else {
                fs.push(y);
            }
        }
        let mut pts = Vec::new();
        for &f in &fs[1..fs.len() - 1] {
            let uv = lerp(f);
            if let Some(p) = self.at(uv) {
                pts.push(self.make(p, uv));
            }
        }
        pts
    }

    /// A line of points all round parameter `i`, at the value `line` of the
    /// other, from `start` on.
    fn ring(
        &mut self,
        i: usize,
        line: f64,
        start: f64,
        period: f64,
    ) -> Result<Vec<LoopPoint>, String> {
        let at = |x: f64| {
            let mut uv = [line; 2];
            uv[i] = x;
            uv
        };
        let p = self
            .at(at(start))
            .ok_or("its surface cannot be evaluated on a cut line")?;
        let first = self.make(p, at(start));
        let mut out = vec![first];
        out.extend(self.seam(at(start), at(start + period)));
        out.push((first.0, at(start + period)));
        Ok(out)
    }

    /// The points between the ends of a cut along `path`.
    fn cut(&mut self, path: &[[f64; 2]]) -> Vec<LoopPoint> {
        let mut out = Vec::new();
        for (k, w) in path.windows(2).enumerate() {
            out.extend(self.seam(w[0], w[1]));
            if k + 2 < path.len()
                && let Some(p) = self.at(w[1])
            {
                let made = self.make(p, w[1]);
                out.push(made);
            }
        }
        out
    }

    /// The polygon round the band between two loops that run round
    /// parameter `i` in opposite directions: `a`, a cut to `b`, `b`, and
    /// back along the same cut one period over. The cut is a line of
    /// constant parameter where one misses the holes, else a way round them.
    fn band(
        &mut self,
        a: &[LoopPoint],
        b: &[LoopPoint],
        i: usize,
        holes: &[Vec<LoopPoint>],
    ) -> Result<Vec<LoopPoint>, String> {
        let period = self.periods[i].unwrap_or(0.0);
        let round = |d: f64| period * (d / period).round();
        // `b` from its point `k`, with that point next to `c`
        let place = |k: usize, c: f64| {
            let mut b = started_at(b, k);
            for j in 1..b.len() {
                let d = b[j].1[i] - b[j - 1].1[i];
                b[j].1[i] = b[j - 1].1[i] + d - round(d);
            }
            let shift = round(c - b[0].1[i]);
            for p in &mut b {
                p.1[i] += shift;
            }
            b
        };
        let nearest = |c: f64| {
            let off = |x: usize| {
                let d = b[x].1[i] - c;
                (d - round(d)).abs()
            };
            (0..b.len() - 1)
                .min_by(|&x, &y| off(x).total_cmp(&off(y)))
                .unwrap_or(0)
        };
        let n = a.len() - 1;
        let straight = (0..n).step_by((n / 64).max(1)).find_map(|k| {
            let a = started_at(a, k);
            let end = a[n].1;
            let b = place(nearest(a[0].1[i]), end[i]);
            (!blocked(end, b[0].1, holes, i, period)).then_some((a, b))
        });
        let (a, b, path) = match straight {
            Some((a, b)) => {
                let path = vec![a[n].1, b[0].1];
                (a, b, path)
            }
            None => {
                let sc = self.scale;
                let to_plane = |uv: [f64; 2]| [uv[0] * sc[0], uv[1] * sc[1]];
                let (mut path, k) = way_round(a, b, holes, i, period, &to_plane)
                    .ok_or("no cut from one of its wrapping loops to the other misses its holes")?;
                let turn = a[n].1[i] - a[0].1[i];
                for p in &mut path {
                    p[i] += turn;
                }
                let end = path[path.len() - 1];
                (a.to_vec(), place(k, end[i]), path)
            }
        };
        let turn = a[n].1[i] - a[0].1[i];
        if ((b[b.len() - 1].1[i] - b[0].1[i]) + turn).abs() > 1e-6 * period {
            return Err("its wrapping loops do not run in opposite directions".into());
        }
        let cut = self.cut(&path);
        let first = a[0];
        let mut merged = a;
        merged.extend(cut.iter().copied());
        merged.extend(b);
        merged.extend(cut.iter().rev().map(|&(id, mut uv)| {
            uv[i] -= turn;
            (id, uv)
        }));
        merged.push(first);
        Ok(merged)
    }

    /// The polygon round a whole surface that closes on itself, cut where
    /// its holes leave room; `ends` gives the poles.
    fn whole(
        &mut self,
        range: [[f64; 2]; 2],
        ends: &dyn Fn(usize) -> [Option<(Pole, usize)>; 2],
        holes: &[Vec<LoopPoint>],
    ) -> Result<Vec<LoopPoint>, String> {
        let step = self.o.angle_deg / 360.0;
        for (i, start) in range.iter().map(|r| r[0]).enumerate() {
            let (Some(period), [Some(low), Some(high)]) = (self.periods[i], ends(i)) else {
                continue;
            };
            let c = gap(holes, i, period).unwrap_or(start);
            let row = |(pole, id): (Pole, usize), from: f64, to: f64| {
                pole_row(id, &pole, from, to, period * step)
            };
            let (a, b) = (row(low, c, c + period), row(high, c + period, c));
            return self.band(&a, &b, i, holes);
        }
        // round both ways: first a line round one way that misses the holes
        for (i, start) in range.iter().map(|r| r[0]).enumerate() {
            let j = 1 - i;
            let (Some(pi), Some(pj)) = (self.periods[i], self.periods[j]) else {
                break;
            };
            let Some(line) = gap(holes, j, pj) else {
                continue;
            };
            let c = gap(holes, i, pi).unwrap_or(start);
            let a = self.ring(i, line, c, pi)?;
            let b: Vec<LoopPoint> = a
                .iter()
                .rev()
                .map(|&(id, mut uv)| {
                    uv[j] += pj;
                    (id, uv)
                })
                .collect();
            // the holes between the line and its copy one period over
            let holes: Vec<Vec<LoopPoint>> = holes
                .iter()
                .map(|h| {
                    let low = h.iter().map(|p| p.1[j]).fold(f64::INFINITY, f64::min);
                    let by = pj * ((low - line) / pj).floor();
                    h.iter()
                        .map(|&(id, mut uv)| {
                            uv[j] -= by;
                            (id, uv)
                        })
                        .collect()
                })
                .collect();
            return self.band(&a, &b, i, &holes);
        }
        Err("its holes leave no room for a cut".into())
    }
}

/// A part of a face that is triangulated in one plane.
struct Piece {
    loops: Vec<Vec<LoopPoint>>,
    map: PlaneMap,
    /// The pole inside a cap.
    tip: Option<LoopPoint>,
    /// Points inside the face that it must have: those of its seams, where
    /// the layout does without them.
    loose: Vec<LoopPoint>,
}

/// How a face is laid out.
struct Plan {
    /// The surface the parameters below are of: the face's, or the same
    /// sphere turned.
    s: CadSurface,
    periods: [Option<f64>; 2],
    /// The poles with their point numbers.
    poles: Vec<(Pole, usize)>,
    /// Whether the surface's normal is S_u × S_v (+1) or its opposite (−1):
    /// the side a counter-clockwise triangle of the plane faces.
    nsign: f64,
    /// Whether a counter-clockwise triangle of the plane faces outward.
    ccw: bool,
    pieces: Vec<Piece>,
    /// Whether a pole's row is part of a border: triangles beside it are
    /// wide in the plane and narrow in space.
    along_rows: bool,
    /// The points made for the layout ([`Layout::made`]).
    made: Vec<(Vec3, [f64; 2])>,
}

/// The mean stretch of a surface over the parameters `at`, and which side
/// S_u × S_v points to (+1 the normal's, −1 the other).
fn measure(
    s: &CadSurface,
    periods: [Option<f64>; 2],
    poles: &[Pole],
    at: &[[f64; 2]],
) -> Result<([f64; 2], f64), String> {
    let extent = |i: usize| {
        let (lo, hi) = at
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p[i]), hi.max(p[i]))
            });
        let size = (hi - lo).max(periods[i].unwrap_or(0.0));
        // a boundary along one parallel spans nothing the other way: the
        // way to the pole then
        let far = poles
            .iter()
            .filter(|p| p.across == i)
            .map(|p| (p.at - lo).abs())
            .fold(0.0, f64::max);
        1e-4 * if size > 1e-6 * far { size } else { far }.max(1e-12)
    };
    let h = [extent(0), extent(1)];
    let mut scale = [0.0, 0.0];
    let mut n = 0.0;
    for p in at {
        if let Some([a, b]) = stretch(s, periods, *p, h)
            && a.is_finite()
            && b.is_finite()
        {
            scale[0] += a;
            scale[1] += b;
            n += 1.0;
        }
    }
    if n == 0.0 {
        return Err("its surface cannot be evaluated at its boundary".into());
    }
    let scale = scale.map(|x| x / n);
    let mut nsign = 0.0;
    let mut best = 0.0;
    for p in at {
        let at = |u: f64, v: f64| surface_at(s, periods, u, v).map(|x| x.0);
        let (Some(a), Some(b), Some(c), Some(d), Some((_, nrm))) = (
            at(p[0] + h[0], p[1]),
            at(p[0] - h[0], p[1]),
            at(p[0], p[1] + h[1]),
            at(p[0], p[1] - h[1]),
            surface_at(s, periods, p[0], p[1]),
        ) else {
            continue;
        };
        let cross = (a - b).cross(c - d);
        let size = cross.length();
        if size > best {
            best = size;
            nsign = if cross.dot(nrm) >= 0.0 { 1.0 } else { -1.0 };
        }
    }
    if nsign == 0.0 {
        return Err("its surface has no normal at its boundary".into());
    }
    // a stretch of 0 everywhere would collapse the plane
    let floor = 1e-9 * scale[0].max(scale[1]).max(f64::MIN_POSITIVE);
    Ok((scale.map(|x| x.max(floor)), nsign))
}

/// The middle of the widest gap the loops leave between `low` and `high`
/// along parameter `j`, if there is room for a line.
fn gap_between(loops: &[Vec<LoopPoint>], j: usize, low: f64, high: f64) -> Option<f64> {
    let mut spans: Vec<[f64; 2]> = loops
        .iter()
        .map(|l| {
            l.iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], p| {
                    [lo.min(p.1[j]), hi.max(p.1[j])]
                })
        })
        .collect();
    if spans.is_empty() {
        return Some(0.5 * (low + high));
    }
    spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut best = (0.0, None);
    let mut reach = low;
    for [lo, hi] in spans.into_iter().chain([[high, high]]) {
        if lo - reach > best.0 {
            best = (lo - reach, Some(0.5 * (lo + reach)));
        }
        reach = reach.max(hi);
    }
    best.1.filter(|_| best.0 > 0.02 * (high - low))
}

impl Plan {
    /// Lay out a face on `s` with the loops `ids`; `tol` is how far a loop
    /// point may lie from a pole it is.
    fn new(
        s: &CadSurface,
        same_sense: bool,
        ids: &[Vec<usize>],
        o: &TessOptions,
        tol: f64,
        points: &[Vec3],
    ) -> Result<Self, String> {
        let periods = TrimmedFace::periods_of(s);
        let poles = poles_of(s);
        let mut loops: Vec<Vec<LoopPoint>> = Vec::with_capacity(ids.len());
        for l in ids {
            let pts: Vec<Vec3> = l.iter().map(|&i| points[i]).collect();
            let (uv, _) = TrimmedFace::unwrap(s, &pts, periods);
            if uv.len() != pts.len() {
                return Err("a boundary point has no parameters on the surface".into());
            }
            loops.push(l.iter().copied().zip(uv).collect());
        }
        // the poles the loops run through
        let on_loop: Vec<Option<usize>> = poles
            .iter()
            .map(|p| {
                let near = |i: &&usize| (points[**i] - p.point).length() <= tol;
                ids.iter().flatten().find(near).copied()
            })
            .collect();
        let is_pole = |id: usize| {
            on_loop
                .iter()
                .position(|&p| p == Some(id))
                .map(|k| poles[k])
        };
        // where the surface is measured: the boundary points; without a
        // boundary, a few points all over it
        let range = whole_range(s, periods, &poles);
        let mut at: Vec<[f64; 2]> = loops
            .iter()
            .flatten()
            .filter(|p| is_pole(p.0).is_none())
            .map(|p| p.1)
            .collect();
        if at.is_empty() {
            let Some([u, v]) = range else {
                return Err("it has no boundary loop".into());
            };
            let along = |r: [f64; 2], k: i32| r[0] + (r[1] - r[0]) * (f64::from(k) + 0.5) / 8.0;
            at = (0..64)
                .map(|k| [along(u, k / 8), along(v, k % 8)])
                .collect();
        }
        let (scale, nsign) = measure(s, periods, &poles, &at)?;
        let ccw = same_sense == (nsign > 0.0);
        // the loops as they run in the parameters, along the rows of the
        // poles they pass
        let rows: Vec<Vec<LoopPoint>> = loops
            .iter()
            .map(|l| over_poles(l.clone(), &is_pole, periods, ccw, o.angle_deg))
            .collect();
        let wraps: Vec<[i64; 2]> = rows.iter().map(|l| turns_of(l, periods)).collect();
        let wrapping =
            |i: usize| -> Vec<usize> { (0..loops.len()).filter(|&k| wraps[k][i] != 0).collect() };
        let (wrap_u, wrap_v) = (wrapping(0), wrapping(1));
        if !wrap_u.is_empty() && !wrap_v.is_empty() {
            return Err("its loops wrap around both directions of its surface".into());
        }
        let i = usize::from(!wrap_v.is_empty());
        let round = if i == 0 { wrap_u } else { wrap_v };
        if round.len() > 2 {
            return Err(format!(
                "{} of its loops wrap around its surface (2 are handled)",
                round.len()
            ));
        }
        let mut lay = Layout {
            s,
            periods,
            o,
            scale,
            made: Vec::new(),
        };
        // the poles' points: a loop's where one runs through, else made here
        let poles: Vec<(Pole, usize)> = poles
            .iter()
            .zip(&on_loop)
            .map(|(p, id)| {
                let mut uv = [0.0; 2];
                uv[p.across] = p.at;
                (*p, id.unwrap_or_else(|| lay.make(p.point, uv).0))
            })
            .collect();
        let numbered = |t: Pole| {
            let same = |p: &&(Pole, usize)| p.0.across == t.across && p.0.high == t.high;
            poles.iter().find(same).copied()
        };
        let ends = |along: usize| {
            tips(&poles.iter().map(|p| p.0).collect::<Vec<_>>(), along)
                .map(|t| t.and_then(numbered))
        };
        // one loop round the surface: the face is a cap up to a pole
        let tip =
            match round[..] {
                [k] => Some(ends(i)[usize::from(face_above(i, wraps[k][i], ccw))].ok_or(
                    "one loop wraps around its surface, which does not close on that side",
                )?),
                _ => None,
            };
        // only holes in a surface that closes on itself: the face is all of
        // it but them; a loop that is a hole runs clockwise
        let whole =
            range.filter(|_| round.is_empty() && rows.iter().all(|l| (area2(l) > 0.0) != ccw));
        if whole.is_none() && loops.is_empty() {
            return Err("it has no boundary loop".into());
        }
        let mut pieces = Vec::new();
        let mut along_rows = false;
        let reached: Vec<(Pole, usize)> = poles
            .iter()
            .zip(&on_loop)
            .filter(|(p, on)| on.is_some() || tip.is_some_and(|t| t.1 == p.1))
            .map(|(p, _)| *p)
            .collect();
        let point = |(p, id): (Pole, usize)| -> LoopPoint {
            let mut uv = [0.0; 2];
            uv[p.across] = p.at;
            (id, uv)
        };
        let split = whole.and_then(|range| {
            (0..2).find_map(|i| match (periods[i], ends(i)) {
                (Some(period), [Some(low), Some(high)]) => {
                    let line = gap_between(&loops, 1 - i, low.0.at, high.0.at)?;
                    Some((i, period, low, high, line, range[i][0]))
                }
                _ => None,
            })
        });
        if let Some((i, period, low, high, line, start)) = split {
            // all round between two poles: a ring cuts it into two caps
            let ring = lay.ring(i, line, start, period)?;
            for (pole, above) in [(low, false), (high, true)] {
                let mut part: Vec<Vec<LoopPoint>> = loops
                    .iter()
                    .filter(|l| (l[0].1[1 - i] > line) == above)
                    .cloned()
                    .collect();
                part.insert(0, ring.clone());
                let at: Vec<[f64; 2]> = part.iter().flatten().map(|p| p.1).collect();
                let bare: Vec<Pole> = poles.iter().map(|p| p.0).collect();
                let (scale, _) = measure(s, periods, &bare, &at)?;
                pieces.push(Piece {
                    loops: part,
                    map: PlaneMap::round(pole.0, &at, scale, periods),
                    tip: Some(point(pole)),
                    loose: Vec::new(),
                });
            }
        } else if let ([pole], None) = (&reached[..], whole) {
            pieces.push(Piece {
                map: PlaneMap::round(pole.0, &at, scale, periods),
                loops,
                tip: tip.map(point),
                loose: Vec::new(),
            });
        } else {
            // in the parameters; a face its loops do not go round there is
            // cut open
            along_rows = !reached.is_empty();
            let mut loops = rows;
            let outer = match round[..] {
                [] => match whole {
                    Some(range) => {
                        along_rows |= !poles.is_empty();
                        Some(lay.whole(range, &|i| ends(i), &loops)?)
                    }
                    None => None,
                },
                [k] => {
                    let a = loops.remove(k);
                    let (pole, id) = tip.ok_or("its surface has no pole there")?;
                    let period = periods[i].unwrap_or(0.0);
                    let (from, to) = (a[a.len() - 1].1[i], a[0].1[i]);
                    let b = pole_row(id, &pole, from, to, period * o.angle_deg / 360.0);
                    Some(lay.band(&a, &b, i, &loops)?)
                }
                [ka, kb, ..] => {
                    let mut b = loops.remove(kb);
                    let a = loops.remove(ka);
                    // round both ways (a part of a torus): the face lies on
                    // one side of `a`, up to the next copy of `b` there
                    if let Some(per) = periods[1 - i] {
                        let middle = |l: &[LoopPoint]| {
                            l.iter().map(|p| p.1[1 - i]).sum::<f64>() / l.len() as f64
                        };
                        let d = middle(&b) - middle(&a);
                        let up = d.rem_euclid(per);
                        let to = if !face_above(i, wraps[ka][i], ccw) {
                            up - per
                        } else if up <= 1e-9 * per {
                            // the same circle twice: once all round
                            per
                        } else {
                            up
                        };
                        for p in &mut b {
                            p.1[1 - i] += to - d;
                        }
                        // the holes into that part
                        let period = periods[i].unwrap_or(per);
                        for h in &mut loops {
                            let at = h[0].1;
                            let ends = [&a, &b].map(|l| level(l, i, period, at[i]));
                            let low = ends[0].min(ends[1]);
                            let by = per * ((at[1 - i] - low) / per).floor();
                            for p in h.iter_mut() {
                                p.1[1 - i] -= by;
                            }
                        }
                    }
                    Some(lay.band(&a, &b, i, &loops)?)
                }
            };
            let cut_open = outer.is_some();
            if let Some(outer) = outer {
                loops.insert(0, outer);
            }
            into_one_turn(&mut loops, periods, cut_open);
            pieces.push(Piece {
                loops,
                map: PlaneMap::Scaled(scale),
                tip: None,
                loose: Vec::new(),
            });
        }
        Ok(Self {
            s: s.clone(),
            periods,
            poles,
            nsign,
            ccw,
            pieces,
            along_rows,
            made: lay.made,
        })
    }
}

/// Where a loop round the parameter `i` lies in the other one at the value
/// `x`: the mean, where it passes there more than once.
fn level(l: &[LoopPoint], i: usize, period: f64, x: f64) -> f64 {
    let (mut sum, mut n) = (0.0, 0.0);
    for w in l.windows(2) {
        let (a, b) = (w[0].1, w[1].1);
        let d = b[i] - a[i];
        // `x` in the turn of this piece
        let to = (x - a[i]) - period * ((x - 0.5 * (a[i] + b[i])) / period).round();
        let t = if d == 0.0 { f64::NAN } else { to / d };
        if (0.0..=1.0).contains(&t) {
            sum += a[1 - i] + t * (b[1 - i] - a[1 - i]);
            n += 1.0;
        }
    }
    if n > 0.0 { sum / n } else { l[0].1[1 - i] }
}

/// Each loop was unwrapped on its own: bring the holes into the turn of the
/// outer loop, the one that spans the most. Beside a cut that is not
/// straight (`cut_open`) a hole may lie a turn further.
fn into_one_turn(loops: &mut [Vec<LoopPoint>], periods: [Option<f64>; 2], cut_open: bool) {
    for (i, period) in periods.iter().enumerate() {
        let Some(period) = *period else { continue };
        let range = |l: &[LoopPoint]| {
            l.iter()
                .map(|p| p.1[i])
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                    (lo.min(x), hi.max(x))
                })
        };
        let (start, _) = loops
            .iter()
            .map(|l| range(l))
            .max_by(|a, b| (a.1 - a.0).total_cmp(&(b.1 - b.0)))
            .unwrap_or_default();
        for l in loops.iter_mut() {
            let turns = ((range(l).0 - start) / period + 1e-9).floor();
            for p in l.iter_mut() {
                p.1[i] -= turns * period;
            }
        }
    }
    if !cut_open {
        return;
    }
    let (outer, holes) = loops.split_at_mut(1);
    let outer: Vec<P2> = outer[0].iter().map(|p| p.1).collect();
    for h in holes {
        let held = |by: [f64; 2]| {
            let within = |p: &&LoopPoint| {
                inside(
                    std::slice::from_ref(&outer),
                    [p.1[0] + by[0], p.1[1] + by[1]],
                )
            };
            h.iter().filter(within).count()
        };
        let mut best = (held([0.0; 2]), [0.0; 2]);
        for (i, period) in periods.iter().enumerate() {
            for turn in [-1.0, 1.0] {
                if let Some(p) = period
                    && 2 * best.0 < h.len()
                {
                    let mut by = [0.0; 2];
                    by[i] = turn * p;
                    let count = held(by);
                    if count > best.0 {
                        best = (count, by);
                    }
                }
            }
        }
        for p in h.iter_mut() {
            p.1[0] += best.1[0];
            p.1[1] += best.1[1];
        }
    }
}

/// The sphere of a face turned so that a pole lies outside the face, in the
/// middle of the side of a loop it is not on; the larger sides first.
fn turned(
    s: &CadSurface,
    same_sense: bool,
    ids: &[Vec<usize>],
    points: &[Vec3],
) -> Vec<CadSurface> {
    let CadSurface::Sphere { frame, radius } = s else {
        return Vec::new();
    };
    let mut areas: Vec<Vec3> = ids
        .iter()
        .map(|l| {
            l.windows(2)
                .map(|w| (points[w[0]] - frame.origin).cross(points[w[1]] - frame.origin))
                .fold(Vec3::ZERO, |a, b| a + b)
        })
        .collect();
    areas.sort_by(|a, b| b.length().total_cmp(&a.length()));
    areas
        .into_iter()
        .filter_map(|a| {
            // seen from outside, the face lies left of its loops when its
            // normal is the sphere's
            let up = if same_sense { a } else { a * -1.0 };
            let side = [frame.x, frame.y, frame.z]
                .into_iter()
                .min_by(|p, q| p.dot(up).abs().total_cmp(&q.dot(up).abs()))?;
            Some(CadSurface::Sphere {
                frame: Frame::from_axes(frame.origin, up, side)?,
                radius: *radius,
            })
        })
        .collect()
}

/// Triangulate face `f` into `out`, or say why it cannot be; `tol` is how
/// far a loop point may lie from a pole it is.
pub(crate) fn face(
    brep: &StepBrep,
    f: usize,
    o: &TessOptions,
    tol: f64,
    out: &mut Tessellation,
) -> Result<(), String> {
    let face = &brep.faces[f];
    let lay_out = |s: &CadSurface, ids: &[Vec<usize>]| {
        Plan::new(s, face.same_sense, ids, o, tol, &out.points)
    };
    let mut plan = lay_out(&face.surface, &loops_of(&face.loops, out))?;
    let mut own = None;
    if plan.along_rows {
        let (loops, seams) = without_seams(&face.loops);
        let ids = loops_of(&loops, out);
        let better = turned(&face.surface, face.same_sense, &ids, &out.points)
            .iter()
            .filter_map(|s| lay_out(s, &ids).ok())
            .find(|p| !p.along_rows && p.pieces.len() == 1);
        if let Some(mut better) = better {
            let on_loops: HashSet<usize> = ids.into_iter().flatten().collect();
            for piece in &mut better.pieces {
                for &id in seams.iter().flat_map(|&e| &out.edge_points[e]) {
                    if !on_loops.contains(&id)
                        && let Some((.., (u, v))) = better.s.locate(out.points[id], None)
                    {
                        piece.loose.push((id, [u, v]));
                    }
                }
            }
            // the parameters written out are the face's own
            own = Some(plan);
            plan = better;
        }
    }
    let known = out.points.len();
    let before = out.triangles.len();
    let mut worst = 0.0f64;
    let mut numbers = HashMap::default();
    for piece in &plan.pieces {
        match plan.triangulate(piece, own.as_ref(), f, o, known, &mut numbers, out) {
            Ok(d) => worst = worst.max(d),
            Err(e) => {
                out.points.truncate(known);
                out.vertex_of.truncate(known);
                out.triangles.truncate(before);
                out.uv.truncate(before);
                out.face_of.truncate(before);
                return Err(e);
            }
        }
    }
    out.deviation[f] = worst;
    Ok(())
}

impl Plan {
    /// The corners' parameters of one triangle in one turn, a pole's
    /// between those of the other two corners.
    fn settle(&self, ids: [usize; 3], uvs: &mut [[f64; 2]; 3]) {
        let pole_at = |k: usize| self.poles.iter().find(|p| p.1 == ids[k]).map(|p| p.0);
        let tip = (0..3).find(|&k| pole_at(k).is_some());
        let base = usize::from(tip == Some(0));
        for i in 0..2 {
            if let Some(period) = self.periods[i] {
                let at = uvs[base][i];
                for uv in uvs.iter_mut() {
                    uv[i] += period * ((at - uv[i]) / period).round();
                }
            }
        }
        if let Some(k) = tip
            && let Some(pole) = pole_at(k)
        {
            let i = 1 - pole.across;
            uvs[k][i] = 0.5 * (uvs[(k + 1) % 3][i] + uvs[(k + 2) % 3][i]);
        }
    }

    /// Triangulate one piece into `out`; the largest distance of a
    /// triangle's centre from the surface. `own` gives the face's own
    /// parameters where the plan uses others, `known` is how many points
    /// there were before this face and `numbers` the numbers its new points
    /// got.
    #[allow(clippy::too_many_arguments)]
    fn triangulate(
        &self,
        piece: &Piece,
        own: Option<&Plan>,
        f: usize,
        o: &TessOptions,
        known: usize,
        numbers: &mut HashMap<(u8, usize), usize>,
        out: &mut Tessellation,
    ) -> Result<f64, String> {
        let (s, periods, nsign) = (&self.s, self.periods, self.nsign);
        let map = piece.map;
        let about_pole = matches!(map, PlaneMap::Round { .. });
        // constrained Delaunay in the plane
        let (mut min, mut max) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in piece.loops.iter().flatten() {
            let q = map.to(p.1);
            for k in 0..2 {
                min[k] = min[k].min(q[k]);
                max[k] = max[k].max(q[k]);
            }
        }
        let mut cdt = Cdt::new(min, max);
        // what each triangulation vertex is: a point number (or a number of
        // the layout's points, or usize::MAX inside the face) and its (u, v)
        let mut what: Vec<LoopPoint> = vec![(usize::MAX, [0.0; 2]); CORNERS];
        let note = |what: &mut Vec<LoopPoint>, v: usize, is: LoopPoint| {
            if what.len() <= v {
                what.resize(v + 1, (usize::MAX, [0.0; 2]));
            }
            what[v] = is;
        };
        let mut borders: Vec<Vec<P2>> = Vec::new();
        for l in &piece.loops {
            let mut verts = Vec::with_capacity(l.len());
            for &(id, uv) in &l[..l.len() - 1] {
                let v = match cdt.insert(map.to(uv)) {
                    Ok(v) => {
                        note(&mut what, v, (id, uv));
                        v
                    }
                    Err(Refused::Duplicate(v)) => {
                        if what[v].0 != id {
                            return Err("two boundary points meet in its parameter plane".into());
                        }
                        v
                    }
                    Err(_) => return Err("a boundary point could not be placed".into()),
                };
                verts.push(v);
            }
            for k in 0..verts.len() {
                let (a, b) = (verts[k], verts[(k + 1) % verts.len()]);
                if a != b {
                    cdt.constrain(a, b).map_err(|e| {
                        format!("its boundary crosses itself in its parameter plane ({e})")
                    })?;
                }
            }
            borders.push(l.iter().map(|p| map.to(p.1)).collect());
        }
        // the pole of a cap, unless a loop runs through it
        if let Some(tip) = piece.tip
            && let Ok(v) = cdt.insert(map.to(tip.1))
        {
            note(&mut what, v, tip);
        }
        for &(id, uv) in &piece.loose {
            // in the turn of the loops
            let turn = |i: usize| periods[i].map_or(vec![0.0], |p| vec![0.0, -p, p]);
            let copies = turn(0)
                .into_iter()
                .flat_map(|u| turn(1).into_iter().map(move |v| [uv[0] + u, uv[1] + v]));
            let here = copies.into_iter().find(|&uv| inside(&borders, map.to(uv)));
            if let Some(uv) = here
                && let Ok(v) = cdt.insert(map.to(uv))
            {
                note(&mut what, v, (id, uv));
            }
        }
        cdt.label_regions();
        let centroid = |cdt: &Cdt, t: [usize; 3]| {
            let [a, b, c] = t.map(|v| cdt.points[v]);
            [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0]
        };
        let mut region_in: HashMap<usize, bool> = HashMap::default();
        for t in 0..cdt.tris.len() {
            if cdt.alive[t] && !region_in.contains_key(&cdt.region[t]) {
                let corner = cdt.tris[t].iter().any(|&v| v < CORNERS);
                let r = !corner && inside(&borders, centroid(&cdt, cdt.tris[t]));
                region_in.insert(cdt.region[t], r);
            }
        }
        let made = |id: usize| {
            let k = (usize::MAX - 1).checked_sub(id)?;
            self.made.get(k).map(|x| x.0)
        };
        // a vertex in space, and the surface's point with its parameters:
        // a file may have its edges a little off its faces
        let place = |(id, uv): LoopPoint, points: &[Vec3]| -> [Vec3; 2] {
            let foot = surface_at(s, periods, uv[0], uv[1]).map(|x| x.0);
            let own = points.get(id).copied().or_else(|| made(id));
            let p = own
                .or(foot)
                .unwrap_or(Vec3::new(f64::NAN, f64::NAN, f64::NAN));
            [p, foot.unwrap_or(p)]
        };
        let mut at: Vec<[Vec3; 2]> = vec![[Vec3::ZERO; 2]; CORNERS];
        at.extend(what[CORNERS..].iter().map(|&w| place(w, &out.points)));
        // a triangle with one point at two corners (a piece of a pole's
        // row) is no triangle in space
        let collapsed = |what: &[LoopPoint], t: [usize; 3]| {
            let [a, b, c] = t.map(|v| what[v].0);
            let same = |x: usize, y: usize| x == y && x != usize::MAX;
            same(a, b) || same(b, c) || same(c, a)
        };
        // the parameters of a triangle's centre on the surface: a pole's
        // place on its row says nothing about the triangle, so the other
        // two corners give that parameter
        let middle = |cdt: &Cdt, what: &[LoopPoint], t: [usize; 3]| {
            if about_pole {
                return map.back(centroid(cdt, t));
            }
            let mut uv = [0, 1].map(|i| t.iter().map(|&v| what[v].1[i]).sum::<f64>() / 3.0);
            for (pole, id) in &self.poles {
                let i = 1 - pole.across;
                let others = t.iter().filter(|&&v| what[v].0 != *id);
                if others.clone().count() == 2 {
                    uv[i] = 0.5 * others.map(|&v| what[v].1[i]).sum::<f64>();
                }
            }
            uv
        };
        // refine: a point at the centre of every triangle too far from the
        // surface, too long or turning too much
        // Boundary points on a line of the parameter plane but for rounding
        // give triangles without an area there: a point at the centre of one
        // would only make thinner ones, and it faces nowhere.
        let flat = |[a, b, c]: [P2; 3]| {
            let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
            let long = distance(a, b).max(distance(b, c)).max(distance(c, a));
            area.abs() <= 1e-9 * long * long
        };
        let floor = 1e-2 * o.chord;
        let mut worst = 0.0f64;
        let mut mended = 0;
        // the triangles that were fine in a round before, with their
        // distances
        let mut fine: Vec<([usize; 3], f64)> = Vec::new();
        for _round in 0..64 {
            let mut bad: Vec<P2> = Vec::new();
            worst = 0.0;
            for t in 0..cdt.tris.len() {
                if !cdt.alive[t]
                    || !region_in.get(&cdt.region[t]).copied().unwrap_or(false)
                    || collapsed(&what, cdt.tris[t])
                {
                    continue;
                }
                if let Some((same, d)) = fine.get(t)
                    && *same == cdt.tris[t]
                {
                    worst = worst.max(*d);
                    continue;
                }
                // the triangle between the surface points of its corners:
                // no point inside brings an edge that lies off the face
                // back to it
                let [a, b, c] = cdt.tris[t].map(|v| at[v][1]);
                let uv = middle(&cdt, &what, cdt.tris[t]);
                let Some((sp, sn)) = surface_at(s, periods, uv[0], uv[1]) else {
                    continue;
                };
                // round a pole a straight piece of the border lies beside
                // the surface point with its parameters: along the normal is
                // how far it is off the surface
                let off = sp - (a + b + c) * (1.0 / 3.0);
                let d = if about_pole {
                    off.dot(sn).abs()
                } else {
                    off.length()
                };
                let normal = (b - a).cross(c - a);
                // round the tip of a cone the normal turns however small the
                // triangles are: right at it only their distance counts, and
                // that none folds over
                let turn = angle_between(normal, sn * nsign);
                let at_tip = self
                    .poles
                    .iter()
                    .any(|p| (sp - p.0.point).length() <= 4.0 * o.chord);
                let turn = if at_tip && turn < 90.0 { 0.0 } else { turn };
                let edge = (b - a).length().max((c - b).length()).max((a - c).length());
                let long = o.max_edge.is_some_and(|l| edge > l);
                // a triangle far below the chord is not split again: near a
                // singular point of the surface its normal is noise
                let split = edge >= floor && !flat(cdt.tris[t].map(|v| cdt.points[v]));
                // a triangle shorter than the chord turns as it likes: it is
                // nowhere farther off than that
                let bent = turn > o.angle_deg && edge > o.chord;
                let coarse = split && (d > o.chord || long || bent);
                if coarse {
                    bad.push(centroid(&cdt, cdt.tris[t]));
                }
                // one that stays is as far off as its centre is from the
                // surface, whatever its parameters say
                let sum = |k: usize| {
                    let [a, b, c] = cdt.tris[t].map(|v| at[v][k]);
                    a + b + c
                };
                let d = d + (sum(0) - sum(1)).length() / 3.0;
                let d = if !coarse && d > o.chord {
                    let m = sum(0) * (1.0 / 3.0);
                    s.locate(m, None).map_or(d, |x| d.min((x.0 - m).length()))
                } else {
                    d
                };
                worst = worst.max(d);
                if !coarse {
                    if fine.len() <= t {
                        fine.resize(cdt.tris.len(), ([usize::MAX; 3], 0.0));
                    }
                    fine[t] = (cdt.tris[t], d);
                }
            }
            if bad.is_empty() || cdt.points.len() > BUDGET {
                // one pair of points joined twice, by way of two copies of a
                // cut or pole point: a point between them
                bad = joined_twice(&cdt, &what, &region_in, &collapsed);
                mended += 1;
                if mended > 8 {
                    break;
                }
            }
            let mut added = 0;
            for q in bad {
                if let Ok(v) = cdt.insert(q) {
                    let new = (usize::MAX, map.back(q));
                    note(&mut what, v, new);
                    at.push(place(new, &out.points));
                    added += 1;
                }
            }
            if added == 0 {
                break;
            }
        }
        // the triangles, oriented to the face's outside; a triangle turned
        // against the others is a fold of the parametrisation
        let tris: Vec<[usize; 3]> = (0..cdt.tris.len())
            .filter(|&t| {
                cdt.alive[t]
                    && region_in.get(&cdt.region[t]).copied().unwrap_or(false)
                    && !collapsed(&what, cdt.tris[t])
            })
            .map(|t| cdt.tris[t])
            .collect();
        if tris.is_empty() {
            return Err("no triangle lies inside its loops".into());
        }
        let mut folds = 0usize;
        for t in &tris {
            let [a, b, c] = t.map(|v| at[v][0]);
            let q = middle(&cdt, &what, *t);
            let n = (b - a).cross(c - a);
            let edge = (b - a).length().max((c - b).length()).max((a - c).length());
            // beside an edge that lies off the face a triangle smaller than
            // that may turn over
            let off = t.map(|v| (at[v][0] - at[v][1]).length());
            if edge >= off.into_iter().fold(floor, f64::max)
                && !flat(t.map(|v| cdt.points[v]))
                && surface_at(s, periods, q[0], q[1]).is_some_and(|x| n.dot(x.1 * nsign) < 0.0)
            {
                folds += 1;
            }
        }
        if folds > 0 {
            return Err(format!(
                "{folds} of its {} triangles fold over in its parameter plane",
                tris.len()
            ));
        }
        // into the tessellation
        for t in tris {
            let mut ids = [0usize; 3];
            let mut uvs = [[0.0; 2]; 3];
            for k in 0..3 {
                let v = t[k];
                let (id, uv) = what[v];
                uvs[k] = uv;
                ids[k] = if id < known {
                    id
                } else {
                    // a cut-line point is one point on both sides of the
                    // cut; a point inside the face belongs to its piece
                    let key = if id == usize::MAX {
                        (2 + u8::from(piece.is_upper()), v)
                    } else {
                        (1, id)
                    };
                    *numbers.entry(key).or_insert_with(|| {
                        out.points.push(at[v][0]);
                        out.vertex_of.push(None);
                        out.points.len() - 1
                    })
                };
            }
            if let Some(own) = own {
                for k in 0..3 {
                    if let Some((.., (u, v))) = own.s.locate(out.points[ids[k]], None) {
                        uvs[k] = [u, v];
                    }
                }
                own.settle(t.map(|v| what[v].0), &mut uvs);
            } else if about_pole {
                self.settle(t.map(|v| what[v].0), &mut uvs);
            }
            if !self.ccw {
                ids.swap(1, 2);
                uvs.swap(1, 2);
            }
            out.triangles.push(ids);
            out.uv.push(uvs);
            out.face_of.push(f);
        }
        Ok(worst)
    }
}

impl Piece {
    /// Whether this is the upper of two caps.
    fn is_upper(&self) -> bool {
        matches!(self.map, PlaneMap::Round { pole, .. } if pole.high)
    }
}

/// The middles of the edges that join a pair of points a second time, by
/// way of two copies of a point (both sides of a cut, two places on a
/// pole's row): in space they would be one edge of four triangles.
fn joined_twice(
    cdt: &Cdt,
    what: &[LoopPoint],
    region_in: &HashMap<usize, bool>,
    collapsed: &dyn Fn(&[LoopPoint], [usize; 3]) -> bool,
) -> Vec<P2> {
    // the triangles of every edge, by what its ends are in space
    let node = |v: usize| match what[v].0 {
        usize::MAX => (0u8, v),
        id => (1, id),
    };
    type Edge = [(u8, usize); 2];
    let mut used: HashMap<Edge, (usize, [usize; 2])> = HashMap::default();
    let mut out = Vec::new();
    for t in 0..cdt.tris.len() {
        if !cdt.alive[t]
            || !region_in.get(&cdt.region[t]).copied().unwrap_or(false)
            || collapsed(what, cdt.tris[t])
        {
            continue;
        }
        for i in 0..3 {
            let [a, b] = cdt.edge(t, i);
            let (x, y) = (node(a), node(b));
            let entry = used.entry([x.min(y), x.max(y)]).or_insert((0, [a, b]));
            entry.0 += 1;
            if entry.0 > 2 {
                let [c, d] = entry.1;
                let first = [a, b] == [c, d] || [a, b] == [d, c];
                if !first && !cdt.is_constrained(a, b) {
                    let (p, q) = (cdt.points[a], cdt.points[b]);
                    out.push([0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])]);
                }
            }
        }
    }
    out
}
