//! The revolved stretch of a part with openings (BS-24, BS-25): the
//! stretch along the axis its walls turn about in which every facet turns
//! about that axis, cut off from the rest of the part by planes square to
//! the axis and closed by flat caps, so that it is blocked round its axis
//! as a whole part of revolution while the pieces beyond (bends, branches,
//! swirlers) keep the route of their pipes.
//!
//! A pipe sweep takes a section that changes smoothly along it; a sudden
//! step out to a chamber, or a step back in, has no smooth sections, and a
//! flow potential cuts the chamber into pieces whose ends are curved. Round
//! its axis the same chamber is one region whose meridional section has
//! the steps as corners ([`super::sector`], [`super::cross_field`]).
//!
//! The stretch is found in four steps ([`revolved_stretch`]):
//!
//! 1. the axis the walls turn about ([`super::sector::axis_of_revolution`]),
//!    which more than half of the walls that can tell must turn about
//!    ([`super::sector::HALF_TURNED`]);
//! 2. the facets that do not turn about it ([`super::sector`]'s test of a
//!    round facet; an opening counts as round only where it is the end of
//!    the part, square to the axis) block the stretch of the axis they
//!    span, and the stretches between are free;
//! 3. the longest free stretch with a step in it (a wall facet square to
//!    the axis): without one, a pipe sweep blocks it as well;
//! 4. its ends: the part's own end where the free stretch reaches it, else
//!    the ring of facet corners nearest the blocking facets where the
//!    plane square to the axis cuts no facet, holds none, and meets the
//!    part in one loop round the axis that every ray from the axis crosses
//!    once, so that a fan of triangles from the axis closes it.
//!
//! The cut runs along facet edges only: the facets of the stretch and of
//! the pieces are the part's own, and a bend whose first facets still turn
//! about the axis by less than [`super::sector::REVOLVED_DEG`] (a bend's
//! first few degrees do) is not cut into, because rings of corners square
//! to the axis end where the bend begins.

use std::collections::HashMap;

use mesh_core::geometry::Vec3;

use super::sector::{self, AxisFit};

/// Corners closer to a plane than this share of the part's size lie in it.
const TOUCH: f64 = 1e-6;

/// A revolved stretch of a part ([`revolved_stretch`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stretch {
    /// The axis its walls turn about.
    pub fit: AxisFit,
    /// Its two ends, the lower first: distances along `fit.axis` from
    /// `fit.origin`.
    pub levels: [f64; 2],
    /// Per end: the part is cut there (a cap closes the stretch and the
    /// piece beyond); else the stretch reaches the part's own end.
    pub cut: [bool; 2],
}

/// A closed piece of a part cut at the ends of its stretch ([`cut`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Piece {
    pub vertices: Vec<Vec3>,
    pub triangles: Vec<[usize; 3]>,
    /// Per triangle: the facet of the part it is, or the end of the
    /// stretch (0 the lower, 1 the upper) whose cap it belongs to.
    pub from: Vec<Source>,
}

/// Where a triangle of a [`Piece`] comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Source {
    Facet(usize),
    Cap(usize),
}

/// A part cut at the ends of its stretch: the stretch closed by its caps,
/// and the piece beyond each end that is cut.
#[derive(Clone, Debug, PartialEq)]
pub struct Cut {
    pub stretch: Piece,
    /// Below the lower end, above the upper one.
    pub beyond: [Option<Piece>; 2],
}

/// The revolved stretch of a part with openings, as the module describes
/// it. `walls[f]` says whether facet `f` is a wall (else an opening).
/// `None` when the walls turn about no axis, too little of them turns
/// about it, no free stretch has a step, or a free stretch with a step has
/// no ring to cut at.
pub fn revolved_stretch(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    walls: &[bool],
) -> Option<Stretch> {
    let wall: Vec<[usize; 3]> = triangles
        .iter()
        .zip(walls)
        .filter(|(_, w)| **w)
        .map(|(t, _)| *t)
        .collect();
    let mut fit = sector::axis_of_revolution(vertices, &wall)?;
    if fit.turned < sector::HALF_TURNED {
        return None;
    }
    let used: Vec<Vec3> = triangles.iter().flatten().map(|&i| vertices[i]).collect();
    let (lo, hi) = used.iter().fold(
        (
            Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(lo, hi), p| {
            (
                Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
            )
        },
    );
    let size = (hi - lo).length();
    if !(size > 0.0 && size.is_finite()) {
        return None;
    }
    let tol = TOUCH * size;
    // the pieces beyond the stretch pull the axis of all the walls off
    // (a bend's first degrees turn about it nearly, so the stretch takes
    // them in): it is fitted again to the walls between its first and its
    // last step, until it stands
    let mut free = None;
    for _ in 0..ROUNDS {
        let found = free_stretch(vertices, triangles, walls, &fit, tol)?;
        let level = |p: Vec3| (p - fit.origin).dot(fit.axis);
        let between = found.steps.0 - tol..=found.steps.1 + tol;
        let inside: Vec<[usize; 3]> = wall
            .iter()
            .filter(|t| t.iter().all(|&i| between.contains(&level(vertices[i]))))
            .copied()
            .collect();
        free = Some(found);
        let Some(next) = sector::axis_of_revolution(vertices, &inside) else {
            break;
        };
        let moved = (next.origin - fit.origin).cross(fit.axis).length();
        let turned = next.axis.cross(fit.axis).length();
        fit = AxisFit {
            // the shares of all the walls, not of the stretch alone
            revolved: fit.revolved,
            turned: fit.turned,
            ..next
        };
        if moved <= tol && turned <= 1e-9 {
            free = Some(free_stretch(vertices, triangles, walls, &fit, tol)?);
            break;
        }
    }
    let free = free?;
    let (q, d) = (fit.origin, fit.axis);
    let level = |p: Vec3| (p - q).dot(d);
    let rings = Rings::new(vertices, triangles, &free.spans, level, tol);
    // the ends: the part's own, else the ring nearest the blocking facets
    // between them and the steps
    let low = if free.own[0] {
        Some((free.from, false))
    } else {
        rings
            .levels
            .iter()
            .copied()
            .filter(|&t| t >= free.from - tol && t < free.steps.0 - tol)
            .find(|&t| rings.cuts(t, q, d))
            .map(|t| (t, true))
    }?;
    let high = if free.own[1] {
        Some((free.to, false))
    } else {
        rings
            .levels
            .iter()
            .rev()
            .copied()
            .filter(|&t| t <= free.to + tol && t > free.steps.1 + tol)
            .find(|&t| rings.cuts(t, q, d))
            .map(|t| (t, true))
    }?;
    Some(Stretch {
        fit,
        levels: [low.0, high.0],
        cut: [low.1, high.1],
    })
}

/// The axis is fitted again to the walls of the stretch at most this
/// often ([`revolved_stretch`]).
const ROUNDS: usize = 4;

/// The longest free stretch with a step about the axis of `fit`
/// ([`revolved_stretch`], steps 2 and 3).
struct Free {
    from: f64,
    to: f64,
    /// Whether each end is the part's own.
    own: [bool; 2],
    /// The lowest and the highest level of the steps inside.
    steps: (f64, f64),
    /// Per facet: its lowest and highest level.
    spans: Vec<(f64, f64)>,
}

fn free_stretch(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    walls: &[bool],
    fit: &AxisFit,
    tol: f64,
) -> Option<Free> {
    let (q, d) = (fit.origin, fit.axis);
    let level = |p: Vec3| (p - q).dot(d);
    let (first, last) = triangles
        .iter()
        .flatten()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &i| {
            (a.min(level(vertices[i])), b.max(level(vertices[i])))
        });
    let off = sector::REVOLVED_DEG.to_radians().sin();
    let on_axis = 1e-3 * tol;
    // per facet: its lowest and highest level, whether it turns about the
    // axis (free) and whether it is a wall square to the axis (a step)
    let mut spans: Vec<(f64, f64)> = Vec::with_capacity(triangles.len());
    let mut blocked: Vec<(f64, f64)> = Vec::new();
    let mut steps: Vec<(f64, f64)> = Vec::new();
    for (t, &is_wall) in triangles.iter().zip(walls) {
        let x = t.map(|i| vertices[i]);
        let (a, b) = x
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &p| {
                (a.min(level(p)), b.max(level(p)))
            });
        spans.push((a, b));
        let twice = (x[1] - x[0]).cross(x[2] - x[0]);
        let l = twice.length();
        if !(l > 0.0 && l.is_finite()) {
            continue;
        }
        let lie = sector::lie(&x, twice / l, q, d, on_axis);
        let square = lie.is_none();
        let free = if is_wall {
            sector::round(lie, off)
        } else {
            // an opening is the end of the stretch, or none of it
            square && ((a - first).abs() <= tol || (b - last).abs() <= tol)
        };
        if !free {
            blocked.push((a, b));
        } else if is_wall && square {
            steps.push((a, b));
        }
    }
    // the free stretches between the blocked ones
    blocked.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut free: Vec<(f64, f64, [bool; 2])> = Vec::new();
    let mut at = (first, true);
    for &(a, b) in &blocked {
        if a > at.0 + tol {
            free.push((at.0, a, [at.1, false]));
        }
        if b > at.0 {
            at = (b, false);
        }
    }
    if last > at.0 + tol {
        free.push((at.0, last, [at.1, true]));
    }
    let within = |a: f64, b: f64| {
        steps
            .iter()
            .filter(move |&&(s, t)| s > a + tol && t < b - tol)
            .copied()
    };
    // the longest with a step inside
    let (from, to, own) = free
        .into_iter()
        .filter(|&(a, b, _)| within(a, b).next().is_some())
        .max_by(|x, y| (x.1 - x.0).total_cmp(&(y.1 - y.0)))?;
    let steps = within(from, to).fold((f64::INFINITY, f64::NEG_INFINITY), |(x, y), (s, t)| {
        (x.min(s), y.max(t))
    });
    Some(Free {
        from,
        to,
        own,
        steps,
        spans,
    })
}

/// The levels of a part's corners and the planes square to the axis that
/// cut it along facet edges alone.
struct Rings<'a, F: Fn(Vec3) -> f64> {
    vertices: &'a [Vec3],
    triangles: &'a [[usize; 3]],
    level: F,
    tol: f64,
    /// The corners' levels, rising, those within `tol` taken as one.
    levels: Vec<f64>,
    /// The open stretches of the axis the facets span, merged where they
    /// overlap, rising: a plane inside one cuts a facet.
    spanned: Vec<(f64, f64)>,
    /// The levels of the facets square to the axis, rising.
    flat: Vec<f64>,
    /// Per directed edge: its facet.
    edges: HashMap<(usize, usize), usize>,
}

impl<'a, F: Fn(Vec3) -> f64> Rings<'a, F> {
    fn new(
        vertices: &'a [Vec3],
        triangles: &'a [[usize; 3]],
        spans: &[(f64, f64)],
        level: F,
        tol: f64,
    ) -> Self {
        let mut levels: Vec<f64> = triangles
            .iter()
            .flatten()
            .map(|&i| level(vertices[i]))
            .collect();
        levels.sort_by(f64::total_cmp);
        levels.dedup_by(|b, a| *b - *a <= tol);
        let mut open: Vec<(f64, f64)> = spans
            .iter()
            .filter(|(a, b)| b - a > 2.0 * tol)
            .map(|&(a, b)| (a + tol, b - tol))
            .collect();
        open.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut spanned: Vec<(f64, f64)> = Vec::new();
        for (a, b) in open {
            match spanned.last_mut() {
                Some(s) if a < s.1 => s.1 = s.1.max(b),
                _ => spanned.push((a, b)),
            }
        }
        let mut flat: Vec<f64> = spans
            .iter()
            .filter(|(a, b)| b - a <= 2.0 * tol)
            .map(|&(a, b)| 0.5 * (a + b))
            .collect();
        flat.sort_by(f64::total_cmp);
        let mut edges = HashMap::new();
        for (f, t) in triangles.iter().enumerate() {
            for e in 0..3 {
                edges.insert((t[e], t[(e + 1) % 3]), f);
            }
        }
        Self {
            vertices,
            triangles,
            level,
            tol,
            levels,
            spanned,
            flat,
            edges,
        }
    }

    /// The plane at the level `t` cuts no facet and holds none.
    fn clean(&self, t: f64) -> bool {
        let i = self.spanned.partition_point(|s| s.0 < t);
        let inside = i > 0 && t < self.spanned[i - 1].1;
        let j = self.flat.partition_point(|&f| f < t - self.tol);
        let holds = self.flat.get(j).is_some_and(|&f| f <= t + self.tol);
        !inside && !holds
    }

    /// The edges of the part in the plane at the level `t` between a facet
    /// below it and one above, as the facets below run them.
    fn loop_edges(&self, t: f64) -> Vec<(usize, usize)> {
        let on = |i: usize| ((self.level)(self.vertices[i]) - t).abs() <= self.tol;
        let side = |f: usize| {
            let x = self.triangles[f].map(|i| (self.level)(self.vertices[i]));
            (x[0] + x[1] + x[2]) / 3.0 - t
        };
        let mut out = Vec::new();
        for (f, tri) in self.triangles.iter().enumerate() {
            if side(f) >= 0.0 {
                continue;
            }
            for e in 0..3 {
                let (u, v) = (tri[e], tri[(e + 1) % 3]);
                if on(u) && on(v) && self.edges.get(&(v, u)).is_some_and(|&g| side(g) > 0.0) {
                    out.push((u, v));
                }
            }
        }
        out
    }

    /// The plane at the level `t` is a cut ([`revolved_stretch`], step
    /// 4): clean, and it meets the part in one loop round the axis through
    /// `q` along `d` that every ray from the axis crosses once.
    fn cuts(&self, t: f64, q: Vec3, d: Vec3) -> bool {
        if !self.clean(t) {
            return false;
        }
        let edges = self.loop_edges(t);
        let Some(order) = one_loop(&edges) else {
            return false;
        };
        // the angles round the axis: every step turns the same way, and
        // the loop goes round once
        let centre = q + d * t;
        let e1 = unit_across(d);
        let e2 = d.cross(e1);
        let angle = |i: usize| {
            let r = self.vertices[i] - centre;
            (r.dot(e2), r.dot(e1))
        };
        let mut sum = 0.0;
        let mut sign = 0.0f64;
        for k in 0..order.len() {
            let (a, b) = (angle(order[k]), angle(order[(k + 1) % order.len()]));
            let (ra, rb) = (
                (a.0 * a.0 + a.1 * a.1).sqrt(),
                (b.0 * b.0 + b.1 * b.1).sqrt(),
            );
            if ra <= self.tol || rb <= self.tol {
                return false;
            }
            let turn = (a.1 * b.0 - a.0 * b.1).atan2(a.1 * b.1 + a.0 * b.0);
            if turn == 0.0 || (sign != 0.0 && turn.signum() != sign) {
                return false;
            }
            sign = turn.signum();
            sum += turn;
        }
        (sum.abs() - std::f64::consts::TAU).abs() < 1e-6
    }
}

/// A unit vector square to the unit vector `d`.
fn unit_across(d: Vec3) -> Vec3 {
    let a = if d.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let v = a - d * a.dot(d);
    v / v.length()
}

/// The corners of directed edges that make one simple loop, in its order;
/// `None` for none, several loops, or a corner with two edges out.
fn one_loop(edges: &[(usize, usize)]) -> Option<Vec<usize>> {
    let mut next: HashMap<usize, usize> = HashMap::new();
    for &(u, v) in edges {
        if next.insert(u, v).is_some() {
            return None;
        }
    }
    let &(start, _) = edges.first()?;
    let mut order = vec![start];
    let mut at = start;
    loop {
        at = *next.get(&at)?;
        if at == start {
            break;
        }
        if order.len() > edges.len() {
            return None;
        }
        order.push(at);
    }
    (order.len() == edges.len()).then_some(order)
}

/// The part cut at the ends of its stretch: the facets between the two
/// levels and a fan cap at each end that is cut, from the point of the
/// axis at that level; beyond each cut end the facets there with the same
/// cap the other way round. A facet lies on the side of a plane its
/// centroid lies on: the cut levels cut no facet ([`revolved_stretch`]).
pub fn cut(vertices: &[Vec3], triangles: &[[usize; 3]], stretch: &Stretch) -> Cut {
    let (q, d) = (stretch.fit.origin, stretch.fit.axis);
    let level = |p: Vec3| (p - q).dot(d);
    let mut sizes = vertices.iter().fold(
        (
            Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(lo, hi), p| {
            (
                Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
            )
        },
    );
    sizes.0 = sizes.1 - sizes.0;
    let tol = TOUCH * sizes.0.length();
    // 0 below, 1 the stretch, 2 above
    let side = |t: &[usize; 3]| {
        let c = t.iter().map(|&i| level(vertices[i])).sum::<f64>() / 3.0;
        if stretch.cut[0] && c < stretch.levels[0] {
            0
        } else if stretch.cut[1] && c > stretch.levels[1] {
            2
        } else {
            1
        }
    };
    let sides: Vec<usize> = triangles.iter().map(side).collect();
    let mut edges = HashMap::new();
    for (f, t) in triangles.iter().enumerate() {
        for e in 0..3 {
            edges.insert((t[e], t[(e + 1) % 3]), f);
        }
    }
    // the loop at each cut end, as the facets on its lower side run it
    let loops: [Vec<(usize, usize)>; 2] = [0, 1].map(|end| {
        if !stretch.cut[end] {
            return Vec::new();
        }
        let (below, above) = (end, end + 1);
        let on = |i: usize| (level(vertices[i]) - stretch.levels[end]).abs() <= tol;
        let mut out = Vec::new();
        for (f, t) in triangles.iter().enumerate() {
            if sides[f] != below {
                continue;
            }
            for e in 0..3 {
                let (u, v) = (t[e], t[(e + 1) % 3]);
                if on(u) && on(v) && edges.get(&(v, u)).is_some_and(|&g| sides[g] == above) {
                    out.push((u, v));
                }
            }
        }
        out
    });
    let piece = |which: usize| -> Piece {
        let mut p = Piece::default();
        let mut index: HashMap<usize, usize> = HashMap::new();
        let mut at = |p: &mut Piece, i: usize| {
            *index.entry(i).or_insert_with(|| {
                p.vertices.push(vertices[i]);
                p.vertices.len() - 1
            })
        };
        for (f, t) in triangles.iter().enumerate() {
            if sides[f] == which {
                let t = t.map(|i| at(&mut p, i));
                p.triangles.push(t);
                p.from.push(Source::Facet(f));
            }
        }
        // the caps: below a loop its edges as they run, above it the other
        // way round, each closed by the point of the axis
        for (end, edges) in loops.iter().enumerate() {
            let below = which == end;
            if edges.is_empty() || (!below && which != end + 1) {
                continue;
            }
            let centre = p.vertices.len();
            p.vertices.push(q + d * stretch.levels[end]);
            for &(u, v) in edges {
                let (u, v) = (at(&mut p, u), at(&mut p, v));
                p.triangles.push(if below {
                    [v, u, centre]
                } else {
                    [u, v, centre]
                });
                p.from.push(Source::Cap(end));
            }
        }
        p
    };
    Cut {
        stretch: piece(1),
        beyond: [
            stretch.cut[0].then(|| piece(0)),
            stretch.cut[1].then(|| piece(2)),
        ],
    }
}

/// An edge of a piece between a wall facet and a face that is no wall (a
/// cap, or an opening at the part's own end), with the plane of that
/// face ([`rims`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rim {
    pub a: Vec3,
    pub b: Vec3,
    /// A point of the face that is no wall, and its unit normal.
    pub point: Vec3,
    pub normal: Vec3,
}

/// The rims of a piece: its edges between a wall facet and a face that is
/// no wall, as `wall` tells them. A point of the meridional section on a
/// rim lies on the chord of the flat face, while the wall the grid sees is
/// curved (Phong) beyond it; the blocks' corners there are taken onto the
/// wall and back into the face's plane.
pub fn rims(piece: &Piece, wall: impl Fn(Source) -> bool) -> Vec<Rim> {
    let mut edges = HashMap::new();
    for (f, t) in piece.triangles.iter().enumerate() {
        for e in 0..3 {
            edges.insert((t[e], t[(e + 1) % 3]), f);
        }
    }
    let mut out = Vec::new();
    for (f, t) in piece.triangles.iter().enumerate() {
        if wall(piece.from[f]) {
            continue;
        }
        let x = t.map(|i| piece.vertices[i]);
        let n = (x[1] - x[0]).cross(x[2] - x[0]);
        let l = n.length();
        if !(l > 0.0 && l.is_finite()) {
            continue;
        }
        for e in 0..3 {
            let (u, v) = (t[e], t[(e + 1) % 3]);
            if edges.get(&(v, u)).is_some_and(|&g| wall(piece.from[g])) {
                out.push(Rim {
                    a: piece.vertices[u],
                    b: piece.vertices[v],
                    point: x[0],
                    normal: n / l,
                });
            }
        }
    }
    out
}

// the ducts load the sections that the tests of `sector` load too
#[cfg(test)]
#[allow(clippy::duplicate_mod)]
#[path = "../../../../test-fixtures/ducts.rs"]
mod ducts;

#[cfg(test)]
mod tests {
    use super::*;

    fn walls(d: &ducts::Duct) -> Vec<bool> {
        d.roles.iter().map(|&r| r == 0).collect()
    }

    /// Every directed edge of a piece has its twin: the piece is closed.
    fn closed(p: &Piece) -> bool {
        let mut edges = std::collections::HashSet::new();
        for t in &p.triangles {
            for e in 0..3 {
                if !edges.insert((t[e], t[(e + 1) % 3])) {
                    return false;
                }
            }
        }
        edges.iter().all(|&(u, v)| edges.contains(&(v, u)))
    }

    /// The facets between rings of corners of one count, ring after ring
    /// (no caps), and their levels along x.
    fn prism(rings: &[Vec<Vec3>]) -> (Vec<Vec3>, Vec<[usize; 3]>) {
        let n = rings[0].len();
        let vertices: Vec<Vec3> = rings.iter().flatten().copied().collect();
        let mut triangles = Vec::new();
        for j in 0..rings.len() - 1 {
            for i in 0..n {
                let at = |j: usize, i: usize| j * n + i % n;
                let (a, b, c, e) = (at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j + 1, i));
                triangles.extend([[a, b, c], [a, c, e]]);
            }
        }
        (vertices, triangles)
    }

    /// A ring of corners at the level `x` through the points `(r, angle)`
    /// about the x axis.
    fn ring(x: f64, polar: &[(f64, f64)]) -> Vec<Vec3> {
        polar
            .iter()
            .map(|&(r, a)| Vec3::new(x, r * a.cos(), r * a.sin()))
            .collect()
    }

    fn circle(x: f64, r: f64, n: usize) -> Vec<Vec3> {
        let polar: Vec<(f64, f64)> = (0..n)
            .map(|i| (r, std::f64::consts::TAU * i as f64 / n as f64))
            .collect();
        ring(x, &polar)
    }

    /// Whether the plane x = `t` cuts the facets as [`revolved_stretch`]
    /// takes a cut.
    fn cuts_at(vertices: &[Vec3], triangles: &[[usize; 3]], t: f64) -> bool {
        let level = |p: Vec3| p.x;
        let spans: Vec<(f64, f64)> = triangles
            .iter()
            .map(|tri| {
                tri.iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &i| {
                        (a.min(vertices[i].x), b.max(vertices[i].x))
                    })
            })
            .collect();
        let rings = Rings::new(vertices, triangles, &spans, level, 1e-9);
        rings.cuts(t, Vec3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
    }

    fn volume(p: &Piece) -> f64 {
        p.triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| p.vertices[i]);
                a.dot(b.cross(c)) / 6.0
            })
            .sum()
    }

    // Invariant (BS-24, BS-25): the revolved stretch of a stepped chamber
    // between two bends runs from where the one bend ends to where the
    // other begins, cut at both, and the cut gives three closed pieces
    // whose volumes add up to the part's. Breaking change: ends taken at
    // the first facets that do not turn about the axis (a bend's first
    // degrees do turn about it within the limit, so the cut would lie
    // inside the bend), or caps that do not close the pieces. No other
    // test looks at the levels or the pieces themselves.
    #[test]
    fn the_stretch_of_a_stepped_chamber_ends_where_its_bends_begin() {
        let part = ducts::stepped_chamber(true, 48);
        let s = revolved_stretch(&part.vertices, &part.triangles, &walls(&part)).unwrap();
        assert!(s.fit.axis.x.abs() > 1.0 - 1e-9, "{:?}", s.fit);
        let at = |t: f64| (s.fit.origin + s.fit.axis * t).x;
        let (lo, hi) = (at(s.levels[0]), at(s.levels[1]));
        assert!(lo.abs() < 1e-9 && (hi - 7.0).abs() < 1e-9, "{lo} {hi}");
        assert_eq!(s.cut, [true, true]);
        let c = cut(&part.vertices, &part.triangles, &s);
        let pieces = [
            &c.stretch,
            c.beyond[0].as_ref().unwrap(),
            c.beyond[1].as_ref().unwrap(),
        ];
        for p in pieces {
            assert!(closed(p));
        }
        let whole = Piece {
            vertices: part.vertices.clone(),
            triangles: part.triangles.clone(),
            from: Vec::new(),
        };
        let sum: f64 = pieces.iter().map(|p| volume(p)).sum();
        assert!((sum - volume(&whole)).abs() < 1e-9 * volume(&whole));
        // the caps: one fan of 48 at each end of the stretch
        let caps =
            |p: &Piece, end: usize| p.from.iter().filter(|&&f| f == Source::Cap(end)).count();
        assert_eq!((caps(&c.stretch, 0), caps(&c.stretch, 1)), (48, 48));
        assert_eq!(caps(pieces[1], 0), 48);
        assert_eq!(caps(pieces[2], 1), 48);
    }

    // Invariant (BS-24): where the free stretch reaches the part's own end
    // (an opening square to the axis), the stretch ends there and is not
    // cut, at either end of the axis. Breaking change: an opening counted
    // as a facet that does not turn about the axis (at the upper end it
    // closes the free stretch there, and a cut is sought one ring before
    // the port), or a cut sought where none is needed. No other test has a
    // stretch that reaches the end of the part.
    #[test]
    fn a_stretch_reaches_an_opening_square_to_the_axis_at_the_end_of_the_part() {
        let mut part = ducts::stepped_chamber(false, 48);
        for round in 0..2 {
            let s = revolved_stretch(&part.vertices, &part.triangles, &walls(&part)).unwrap();
            // the port at x = 0: the lower end, then (turned round) the upper
            let end = if s.fit.axis.x > 0.0 { round } else { 1 - round };
            assert!(!s.cut[end] && s.cut[1 - end], "{s:?}");
            let port = (s.fit.origin + s.fit.axis * s.levels[end]).x;
            assert!(port.abs() < 1e-9, "{port}");
            let c = cut(&part.vertices, &part.triangles, &s);
            assert!(c.beyond[end].is_none() && closed(&c.stretch));
            for v in &mut part.vertices {
                v.x = -v.x;
            }
            for t in &mut part.triangles {
                t.swap(1, 2);
            }
        }
    }

    // Invariant (BS-24): a cut is one simple loop of edges, so that one fan
    // closes it: two loops (the two walls of an annulus) and a loop that
    // touches itself (two edges out of one corner) are none. Breaking
    // change: the first loop taken and the rest dropped, which leaves the
    // pieces open. The parts of the other tests are cut in one loop.
    #[test]
    fn a_cut_is_one_simple_loop() {
        assert_eq!(one_loop(&[(0, 1), (1, 2), (2, 0)]), Some(vec![0, 1, 2]));
        assert_eq!(
            one_loop(&[(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)]),
            None
        );
        assert_eq!(
            one_loop(&[(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]),
            None
        );
        assert_eq!(one_loop(&[(0, 1), (1, 2)]), None);
        assert_eq!(one_loop(&[]), None);
    }

    // Invariant (BS-24): a part whose round stretch has no step is left to
    // the pipe sweep. Breaking change: the step rule taken out, which takes
    // the round pipe before its square end round its axis (cut where it
    // turns square). The square keeps the walls' axis on the pipe's own by
    // symmetry, so the axis needs no refit between steps (a bend would pull
    // it off, and the stretch would find no clean ring for that reason
    // alone). No other test has a round stretch without a step; in the bent
    // pipe of the fixtures every facet spans the whole stretch of whichever
    // axis the walls give, and nothing is free.
    #[test]
    fn a_bent_pipe_has_no_revolved_stretch() {
        let part = ducts::bent_pipe();
        assert_eq!(
            revolved_stretch(&part.vertices, &part.triangles, &walls(&part)),
            None
        );
        // a pipe of radius 0.5 along x from 0 to 8 that turns square in
        // section for 1 more (the corners of its last rings moved out onto
        // a square), so that its last facets do not turn about x
        let (y, z) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let rings: Vec<(Vec3, Vec3, Vec3, f64)> = (0..=90u32)
            .map(|j| (Vec3::new(0.1 * f64::from(j), 0.0, 0.0), y, z, 0.5))
            .collect();
        let mut squared = ducts::stepped_tube(&rings, 48);
        for v in &mut squared.vertices[81 * 48..91 * 48] {
            let out = v.y.abs().max(v.z.abs()) / 0.5;
            (v.y, v.z) = (v.y / out, v.z / out);
        }
        let wall: Vec<[usize; 3]> = squared
            .triangles
            .iter()
            .zip(&squared.roles)
            .filter(|(_, r)| **r == 0)
            .map(|(t, _)| *t)
            .collect();
        let fit = sector::axis_of_revolution(&squared.vertices, &wall).expect("an axis");
        assert!(
            fit.axis.cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-9
                && fit.turned >= sector::HALF_TURNED
                && fit.revolved < 0.95,
            "{fit:?}"
        );
        assert_eq!(
            revolved_stretch(&squared.vertices, &squared.triangles, &walls(&squared)),
            None
        );
    }

    // Invariant (BS-24): a plane is a cut only where it cuts no facet and
    // holds none. Breaking change: the clean test taken out, so that the
    // outer wall of an annulus gives the one loop while the inner tube's
    // facets cross the plane or end in it, and the pieces cut there are not
    // closed. No other test has a second wall inside the stretch.
    #[test]
    fn a_plane_that_cuts_or_holds_a_facet_is_no_cut() {
        let outer = prism(&[
            circle(0.0, 1.0, 24),
            circle(1.0, 1.0, 24),
            circle(2.0, 1.0, 24),
        ]);
        assert!(cuts_at(&outer.0, &outer.1, 1.0));
        let with = |inner: (Vec<Vec3>, Vec<[usize; 3]>), flat: bool| {
            let (mut v, mut t) = outer.clone();
            let base = v.len();
            t.extend(inner.1.iter().map(|tri| tri.map(|i| i + base)));
            v.extend(inner.0);
            if flat {
                // a flat end of the inner tube at x = 1, a fan from its centre
                let centre = v.len();
                v.push(Vec3::new(1.0, 0.0, 0.0));
                for i in 0..12 {
                    t.push([centre, base + 12 + (i + 1) % 12, base + 12 + i]);
                }
            }
            cuts_at(&v, &t, 1.0)
        };
        // an inner tube with no ring at x = 1: its facets cross the plane
        assert!(!with(
            prism(&[circle(0.0, 0.4, 12), circle(1.5, 0.4, 12)]),
            false
        ));
        // an inner tube that ends at x = 1: its end lies in the plane
        assert!(!with(
            prism(&[circle(0.0, 0.4, 12), circle(1.0, 0.4, 12)]),
            true
        ));
    }

    // Invariant (BS-24): a cut is one loop that every ray from the axis
    // crosses once, so that a fan from the axis closes it without folds.
    // Breaking change: the test that every step of the loop turns the same
    // way round the axis taken out; the loop with a hook still goes round
    // once. No other test has a loop round the axis that is not star-shaped.
    #[test]
    fn a_loop_that_a_ray_from_the_axis_crosses_more_than_once_is_no_cut() {
        let d = |deg: f64| deg.to_radians();
        let star: Vec<(f64, f64)> = (0..36).map(|i| (1.0, d(10.0 * i as f64))).collect();
        // the same loop with a hook between 20° and 30°: out to 1.5, back
        // to 5°, out to 2 and on to 30°, so the ray at 10° crosses it three
        // times
        let mut hook: Vec<(f64, f64)> = vec![(1.0, 0.0), (1.0, d(10.0)), (1.0, d(20.0))];
        hook.extend([(1.5, d(20.0)), (1.5, d(5.0)), (2.0, d(5.0)), (2.0, d(30.0))]);
        hook.extend((3..36).map(|i| (1.0, d(10.0 * i as f64))));
        for (polar, expected) in [(star, true), (hook, false)] {
            let (v, t) = prism(&[ring(0.0, &polar), ring(1.0, &polar), ring(2.0, &polar)]);
            assert_eq!(cuts_at(&v, &t, 1.0), expected);
        }
    }

    // Invariant (BS-24): the stretch holds its steps; its cut ends lie
    // between the facets that do not turn about the axis and the first and
    // last step. Breaking change: the search for the lower cut not stopped
    // at the first step, so that a pipe whose facets give no clean ring
    // (corners off its rings, as in a CAD tessellation) is cut past the
    // step, inside the chamber. No other test has a free stretch without a
    // clean ring before its first step.
    #[test]
    fn the_stretch_holds_its_steps() {
        let (y, z) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        // square from x 0 to 1, a round pipe of radius 0.5 to 2 whose
        // corners lie 0.03 off their rings, one way and the other in turn,
        // a chamber of radius 1.2 to 4 and a pipe of 0.5 to 5
        let mut rings: Vec<(Vec3, Vec3, Vec3, f64)> = Vec::new();
        for j in 0..=20u32 {
            rings.push((Vec3::new(0.1 * f64::from(j), 0.0, 0.0), y, z, 0.5));
        }
        for j in 20..=40u32 {
            rings.push((Vec3::new(0.1 * f64::from(j), 0.0, 0.0), y, z, 1.2));
        }
        for j in 40..=50u32 {
            rings.push((Vec3::new(0.1 * f64::from(j), 0.0, 0.0), y, z, 0.5));
        }
        let mut part = ducts::stepped_tube(&rings, 48);
        for j in 0..=20 {
            for (i, v) in part.vertices[j * 48..(j + 1) * 48].iter_mut().enumerate() {
                if j <= 10 {
                    let out = v.y.abs().max(v.z.abs()) / 0.5;
                    (v.y, v.z) = (v.y / out, v.z / out);
                } else if j < 20 {
                    v.x += if i % 2 == 0 { 0.03 } else { -0.03 };
                }
            }
        }
        assert_eq!(
            revolved_stretch(&part.vertices, &part.triangles, &walls(&part)),
            None
        );
        // the same part the other way round: the upper cut stops at the
        // last step
        for v in &mut part.vertices {
            v.x = 5.0 - v.x;
        }
        for t in &mut part.triangles {
            t.swap(1, 2);
        }
        assert_eq!(
            revolved_stretch(&part.vertices, &part.triangles, &walls(&part)),
            None
        );
    }

    // Invariant (BS-24): of two free stretches with steps the longer is
    // taken, whichever way the axis points. Breaking change: the first
    // along the axis taken, the short chamber before the square piece.
    // No other test has two free stretches with steps.
    #[test]
    fn the_longest_free_stretch_with_a_step_is_taken() {
        let (y, z) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        // pipe 0.5 from x 0 to 1, chamber 1.0 to 2, pipe 0.5 to 4, square
        // from 3 to 4, pipe 0.5 to 5, chamber 1.2 to 9, pipe 0.5 to 10
        let mut rings: Vec<(Vec3, Vec3, Vec3, f64)> = Vec::new();
        for (from, to, r) in [
            (0, 10, 0.5),
            (10, 20, 1.0),
            (20, 50, 0.5),
            (50, 90, 1.2),
            (90, 100, 0.5),
        ] {
            for j in from..=to {
                rings.push((Vec3::new(0.1 * f64::from(j), 0.0, 0.0), y, z, r));
            }
        }
        let mut part = ducts::stepped_tube(&rings, 48);
        let rings_count = rings.len();
        for v in &mut part.vertices[..rings_count * 48] {
            if v.x > 3.05 && v.x < 4.05 {
                let out = v.y.abs().max(v.z.abs()) / 0.5;
                (v.y, v.z) = (v.y / out, v.z / out);
            }
        }
        let s = revolved_stretch(&part.vertices, &part.triangles, &walls(&part)).unwrap();
        let at = |t: f64| (s.fit.origin + s.fit.axis * t).x;
        let mut ends = [at(s.levels[0]), at(s.levels[1])];
        ends.sort_by(f64::total_cmp);
        assert!(
            (ends[0] - 4.1).abs() < 1e-9 && (ends[1] - 10.0).abs() < 1e-9,
            "{ends:?}"
        );
    }
}
