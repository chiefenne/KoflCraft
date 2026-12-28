//! The cross field of the inside of a 2D part: the second way to lay its
//! blocks, beside the blocks along the centre lines (PL-19, ALG-16;
//! research/mesher-2d.md, step 2 part 3b).
//!
//! The inside is what the wall layers leave ([`block_quads::inside`]):
//! one loop round it and one round every body in the flow, each with the
//! corners the blocks along the centre lines get too. The field
//! ([`cross_field::Field::with_holes`]) lies along all of them; its
//! singular points are the inner nodes a block layout along it has where
//! three or five blocks meet.
//!
//! [`block_quads::inside`]: super::block_quads::inside
//! [`cross_field::Field::with_holes`]: crate::block::cross_field::Field::with_holes

use std::f64::consts::{FRAC_PI_2, PI};

use super::P2;
use super::block_quads::Inside;
use crate::block::cross_field::{Field, Hole, Options, Singular};
use crate::block::propose::NEAR_WALL;

fn area(p: &[P2]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|i| p[i][0] * p[(i + 1) % n][1] - p[(i + 1) % n][0] * p[i][1])
        .sum::<f64>()
}

/// A point of a loop where the wall turns within less than this many
/// mesh sizes of the field in radius lies on a rounding the field does
/// not resolve: the singular points beside it would lie on the wall.
pub const TIGHT: f64 = 3.0;

/// Two tight points less than this many mesh sizes apart along the wall
/// belong to one rounding.
const GAP: f64 = 1.0;

/// A point where the wall turns by more than this is a corner by itself
/// and no point of a rounding: 50°, more than a sector of a fan of the
/// wall layers (45° at most).
const CORNER: f64 = 50.0 * PI / 180.0;

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn norm(a: P2) -> f64 {
    a[0].hypot(a[1])
}

fn turned(d: P2, angle: f64) -> P2 {
    let (s, c) = angle.sin_cos();
    [c * d[0] - s * d[1], s * d[0] + c * d[1]]
}

/// Where the line through `a` along `d` meets the one through `b` along `e`.
fn meet(a: P2, d: P2, b: P2, e: P2) -> Option<P2> {
    let det = d[0] * e[1] - d[1] * e[0];
    if det.abs() < 1e-9 {
        return None;
    }
    let w = sub(b, a);
    let t = (w[0] * e[1] - w[1] * e[0]) / det;
    Some([a[0] + t * d[0], a[1] + t * d[1]])
}

/// A loop of the inside as the field gets it, for a field with the mesh
/// size `h`: its points and the corners among them.
///
/// A rounding the field does not resolve is replaced by corners. The
/// field would put its singular points beside such a rounding closer to
/// the wall than its mesh is fine (0.13 radii off a round body), and a
/// block layout has a corner on the wall there: at the fan the wall
/// layers leave round a corner of the part, at the end of a vane, round
/// a trailing edge. A point is *tight* when the wall turns there, by no
/// more than 50°, within a radius of [`TIGHT`] mesh sizes (the shorter
/// of its two edges over the turn). Tight points side by side with an
/// edge as short between them, or less than a mesh size apart, are one
/// stretch. A stretch that turns by
/// about q quarter turns is replaced by the q corners of the polygon
/// around it: its first side runs on along the wall before the stretch,
/// its last along the wall after it, and the sides between touch the
/// stretch. A point that turns by more than 50° is a corner as it is,
/// marked or not. A loop that is tight all the way round (a round body
/// smaller than the field resolves) becomes the box around it. The loop
/// that comes back may start at another of its points.
pub fn sharpened(points: &[P2], sharp: &[bool], h: f64) -> (Vec<P2>, Vec<usize>) {
    let n = points.len();
    let edge = |i: usize| sub(points[(i + 1) % n], points[i]);
    let length: Vec<f64> = (0..n).map(|i| norm(edge(i))).collect();
    let turn: Vec<f64> = (0..n)
        .map(|i| {
            let (a, b) = (edge((i + n - 1) % n), edge(i));
            (a[0] * b[1] - a[1] * b[0]).atan2(a[0] * b[0] + a[1] * b[1])
        })
        .collect();
    // on a rounding: the wall turns at the point within its shorter edge
    let tight: Vec<usize> = (0..n)
        .filter(|&i| {
            let t = turn[i].abs();
            t > 0.02 && t <= CORNER && length[(i + n - 1) % n].min(length[i]) < TIGHT * h * t
        })
        .collect();
    let marked = |v: usize| sharp[v] || turn[v].abs() > CORNER;
    if tight.is_empty() {
        return (points.to_vec(), (0..n).filter(|&v| marked(v)).collect());
    }
    // whether a tight point and the next one belong to one stretch
    let m = tight.len();
    let joined: Vec<bool> = (0..m)
        .map(|k| {
            let (a, b) = (tight[k], tight[(k + 1) % m]);
            if m == 1 {
                return false;
            }
            let steps = (b + n - a) % n;
            let apart: f64 = (0..steps).map(|e| length[(a + e) % n]).sum();
            // neighbours on one rounding: the edge between them is as
            // short against the turn as a tight point asks
            let on_one = steps == 1 && apart < TIGHT * h * turn[a].abs().max(turn[b].abs());
            apart < GAP * h || on_one
        })
        .collect();
    let Some(open) = (0..m).find(|&k| !joined[k]) else {
        return boxed(points);
    };
    let mut out: Vec<P2> = Vec::new();
    let mut corners: Vec<usize> = Vec::new();
    let mut k = 0;
    while k < m {
        // the stretch from this tight point to the last one joined to it
        let from = (open + 1 + k) % m;
        let mut count = 1;
        while k + count < m && joined[(from + count - 1) % m] {
            count += 1;
        }
        let (first, last) = (tight[from], tight[(from + count - 1) % m]);
        let run: Vec<usize> = (0..=(last + n - first) % n)
            .map(|e| (first + e) % n)
            .collect();
        let total: f64 = run.iter().map(|&v| turn[v]).sum();
        let quarters = (total.abs() / FRAC_PI_2).round() as usize;
        match corners_around(points, &run, total, quarters) {
            Some(made) => {
                for c in made {
                    corners.push(out.len());
                    out.push(c);
                }
            }
            // a stretch that makes no quarter turn stays as it is
            None => {
                for &v in &run {
                    if marked(v) {
                        corners.push(out.len());
                    }
                    out.push(points[v]);
                }
            }
        }
        // the wall up to the next stretch
        let next = tight[(from + count) % m];
        let mut v = (last + 1) % n;
        while v != next {
            if marked(v) {
                corners.push(out.len());
            }
            out.push(points[v]);
            v = (v + 1) % n;
        }
        k += count;
    }
    (out, corners)
}

/// The corners of the polygon around a stretch that turns by `total`:
/// its first side runs on along the wall before the stretch, its last
/// along the wall after it, the others touch the stretch between.
fn corners_around(points: &[P2], run: &[usize], total: f64, quarters: usize) -> Option<Vec<P2>> {
    if quarters == 0 {
        return None;
    }
    let n = points.len();
    let (first, last) = (run[0], run[run.len() - 1]);
    let along = |i: usize| {
        let d = sub(points[(i + 1) % n], points[i]);
        let l = norm(d);
        [d[0] / l, d[1] / l]
    };
    let before = along((first + n - 1) % n);
    // the stretch lies on the inner side of every side of the polygon
    let outward = |d: P2| {
        if total < 0.0 {
            [-d[1], d[0]]
        } else {
            [d[1], -d[0]]
        }
    };
    let mut sides: Vec<(P2, P2)> = vec![(points[first], before)];
    for j in 1..quarters {
        let d = turned(before, total * j as f64 / quarters as f64);
        let out = outward(d);
        let reach = |p: &P2| p[0] * out[0] + p[1] * out[1];
        let touch = run
            .iter()
            .map(|&v| points[v])
            .max_by(|a, b| reach(a).total_cmp(&reach(b)))?;
        sides.push((touch, d));
    }
    sides.push((points[last], along(last)));
    // two sides in a row differ by 45° to 135° in direction
    sides
        .windows(2)
        .map(|pair| meet(pair[0].0, pair[0].1, pair[1].0, pair[1].1))
        .collect()
}

/// The box around a loop that is tight all the way round (a body
/// smaller than the field resolves), along its longer direction; its
/// corners in the sense of the loop.
fn boxed(points: &[P2]) -> (Vec<P2>, Vec<usize>) {
    let n = points.len() as f64;
    let centre = points
        .iter()
        .fold([0.0, 0.0], |c, p| [c[0] + p[0] / n, c[1] + p[1] / n]);
    let (mut xx, mut xy, mut yy) = (0.0, 0.0, 0.0);
    for p in points {
        let d = sub(*p, centre);
        xx += d[0] * d[0];
        xy += d[0] * d[1];
        yy += d[1] * d[1];
    }
    let angle = 0.5 * (2.0 * xy).atan2(xx - yy);
    let (u, v) = ([angle.cos(), angle.sin()], [-angle.sin(), angle.cos()]);
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in points {
        let d = sub(*p, centre);
        let (a, b) = (d[0] * u[0] + d[1] * u[1], d[0] * v[0] + d[1] * v[1]);
        lo = [lo[0].min(a), lo[1].min(b)];
        hi = [hi[0].max(a), hi[1].max(b)];
    }
    let at = |a: f64, b: f64| {
        [
            centre[0] + a * u[0] + b * v[0],
            centre[1] + a * u[1] + b * v[1],
        ]
    };
    let mut corners = vec![
        at(lo[0], lo[1]),
        at(hi[0], lo[1]),
        at(hi[0], hi[1]),
        at(lo[0], hi[1]),
    ];
    if area(points) < 0.0 {
        corners.reverse();
    }
    (corners, vec![0, 1, 2, 3])
}

/// A singular point of the field closer to a wall than this many cells
/// of the mesh there is a corner on that wall ([`of`]): a block between
/// the point and the wall would have no room for a cell.
pub const ROOM: f64 = 1.0;

/// The most rounds in which [`of`] takes points of the field onto the
/// walls.
const MOST_ROUNDS: usize = 8;

/// The point of a loop nearest to `p`: the edge it lies on, the point
/// and its distance.
fn nearest(points: &[P2], p: P2) -> (usize, P2, f64) {
    let n = points.len();
    (0..n)
        .map(|i| {
            let (a, d) = (points[i], sub(points[(i + 1) % n], points[i]));
            let w = sub(p, a);
            let t = ((w[0] * d[0] + w[1] * d[1]) / (d[0] * d[0] + d[1] * d[1])).clamp(0.0, 1.0);
            let foot = [a[0] + t * d[0], a[1] + t * d[1]];
            (i, foot, norm(sub(p, foot)))
        })
        .min_by(|a, b| a.2.total_cmp(&b.2))
        .unwrap_or((0, p, f64::INFINITY))
}

/// The walls a field is laid on: every loop as the wall layers left it,
/// as the field gets it ([`sharpened`]: its points and the corners
/// among them), and the corners that were put on it for points of the
/// field (a point of the loop with its quarter turns).
pub struct Walls<'a> {
    pub given: &'a [Vec<P2>],
    pub loops: &'a [(Vec<P2>, Vec<usize>)],
    pub onto: &'a [Vec<(usize, i32)>],
}

/// The singular points of a field that go onto a wall, the closest
/// first: which point, its loop and the point of the loop that becomes
/// the corner.
///
/// A point where five blocks meet goes onto the wall nearest to it when
/// it is closer than [`ROOM`] cells (a cell is as long as the edge of
/// the loop there, as the wall layers left it: the mesh at twice the
/// size) or closer than the field tells from the wall (`resolved`,
/// [`NEAR_WALL`] mesh sizes of the field). The corner is the point of
/// the loop nearest to its place on the wall; three blocks meet the
/// wall there, each with a third of the half turn. A point whose corner
/// would lie within that reach of another corner of the loop (one of
/// the part, or one put there for a closer point) stays in the flow.
/// So does a point where three blocks meet: on a wall that does not
/// turn, its one block would have a corner of a half turn, and where
/// the wall turns within a few cells [`sharpened`] has made the corner.
pub fn without_room(walls: &Walls, singular: &[Singular], resolved: f64) -> Vec<[usize; 3]> {
    // how close, the reach, which point, its loop, the point of the loop
    let mut close: Vec<(f64, f64, [usize; 3])> = Vec::new();
    for (which, s) in singular.iter().enumerate() {
        if s.index >= 0 {
            continue;
        }
        let Some((k, (edge, foot, distance))) = (0..walls.loops.len())
            .map(|k| (k, nearest(&walls.loops[k].0, s.at)))
            .min_by(|a, b| a.1.2.total_cmp(&b.1.2))
        else {
            continue;
        };
        let given = &walls.given[k];
        let at = nearest(given, foot).0;
        let cell = norm(sub(given[(at + 1) % given.len()], given[at]));
        let reach = (ROOM * cell).max(resolved);
        if distance < reach {
            let points = &walls.loops[k].0;
            let next = (edge + 1) % points.len();
            let v = if norm(sub(points[edge], foot)) <= norm(sub(points[next], foot)) {
                edge
            } else {
                next
            };
            close.push((distance, reach, [which, k, v]));
        }
    }
    close.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out: Vec<[usize; 3]> = Vec::new();
    for (_, reach, [which, k, v]) in close {
        let points = &walls.loops[k].0;
        let clear = |c: usize| norm(sub(points[c], points[v])) > reach;
        let taken = out.iter().filter(|o| o[1] == k).all(|o| clear(o[2]));
        if walls.loops[k].1.iter().all(|&c| clear(c))
            && walls.onto[k].iter().all(|e| clear(e.0))
            && taken
        {
            out.push([which, k, v]);
        }
    }
    out
}

/// The loops of an inside in the order a field has them: the loop round
/// the inside (the one with the largest area) first, then the bodies in
/// the order they are given.
pub fn order(inside: &Inside) -> Vec<usize> {
    let outer = (0..inside.loops.len()).max_by(|&a, &b| {
        area(&inside.loops[a])
            .abs()
            .total_cmp(&area(&inside.loops[b]).abs())
    });
    outer
        .into_iter()
        .chain((0..inside.loops.len()).filter(|&k| Some(k) != outer))
        .collect()
}

/// The cross field of the inside of a part: the loop that holds the most
/// area is its outline, every other loop a body in it. Tight roundings
/// are corners of the field ([`sharpened`]).
///
/// A singular point the field then leaves with no room for a cell
/// between it and a wall ([`without_room`]) is taken onto that wall: a
/// point of the loop becomes a corner of the layout where the wall
/// itself does not turn, with three blocks at the wall. The field is
/// laid again from the points that stay, until no such point is left.
///
/// The loops of the field are those of the inside in the order of
/// [`order`].
pub fn of(inside: &Inside, o: &Options) -> Result<Field, String> {
    let outer = *order(inside)
        .first()
        .ok_or("the part has no inside to lay a field in")?;
    let total: f64 = inside
        .loops
        .iter()
        .map(|l| {
            (0..l.len())
                .map(|i| norm(sub(l[(i + 1) % l.len()], l[i])))
                .sum::<f64>()
        })
        .sum();
    let h = total / o.wall_points.max(8) as f64;
    let loops: Vec<(Vec<P2>, Vec<usize>)> = inside
        .loops
        .iter()
        .zip(&inside.sharp)
        .map(|(points, sharp)| sharpened(points, sharp, h))
        .collect();
    // the field with these corners on the walls: from a start, or from
    // the points of the field before that stay in the flow
    let lay = |onto: &[Vec<(usize, i32)>], stay: Option<&[Singular]>| {
        let holes: Vec<Hole<'_>> = (0..loops.len())
            .filter(|&k| k != outer)
            .map(|k| Hole {
                points: &loops[k].0,
                corners: &loops[k].1,
                rounded: &onto[k],
            })
            .collect();
        let (points, corners) = (&loops[outer].0, &loops[outer].1);
        match stay {
            Some(stay) => Field::with_points(points, corners, &onto[outer], &holes, stay, o),
            None => Field::with_holes(points, corners, &onto[outer], &holes, o),
        }
    };
    let mut onto: Vec<Vec<(usize, i32)>> = vec![Vec::new(); loops.len()];
    let mut field = lay(&onto, None)?;
    for _ in 0..MOST_ROUNDS {
        let walls = Walls {
            given: &inside.loops,
            loops: &loops,
            onto: &onto,
        };
        let go = without_room(&walls, &field.singular, NEAR_WALL * field.mesh_size());
        if go.is_empty() {
            break;
        }
        let mut stay: Vec<Singular> = Vec::new();
        for (which, s) in field.singular.iter().enumerate() {
            match go.iter().find(|g| g[0] == which) {
                Some(&[_, k, v]) => onto[k].push((v, s.index)),
                None => stay.push(*s),
            }
        }
        field = lay(&onto, Some(&stay))?;
    }
    Ok(field)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    fn near(a: P2, b: P2) -> bool {
        norm(sub(a, b)) < 1e-9
    }

    /// The points of `got`, from the one nearest to the first of `want`
    /// on, against `want`.
    fn same_loop(got: &[P2], want: &[P2]) -> bool {
        let Some(start) = (0..got.len()).find(|&i| near(got[i], want[0])) else {
            return false;
        };
        got.len() == want.len()
            && (0..want.len()).all(|i| near(got[(start + i) % got.len()], want[i]))
    }

    /// An arc round `centre` from the angle `from` by `sweep`, in
    /// `pieces` chords, with both ends.
    fn arc(centre: P2, radius: f64, from: f64, sweep: f64, pieces: usize) -> Vec<P2> {
        (0..=pieces)
            .map(|k| {
                let a = from + sweep * k as f64 / pieces as f64;
                [centre[0] + radius * a.cos(), centre[1] + radius * a.sin()]
            })
            .collect()
    }

    /// Keeps: the fan the wall layers leave round a corner of the part is
    /// one corner of the field, where the layer tops on its two sides
    /// meet. An L-shape whose re-entrant corner is rounded by a fan of two
    /// sectors (three marked points, as `block_quads::inside` gives them)
    /// comes back as the L-shape with its six corners.
    /// Breaks when: the points of a fan are not taken as one stretch (its
    /// ends turn by 22.5° beside a long edge), a stretch of one quarter
    /// turn gets no corner, or the corner is not put where the wall
    /// before and the wall after the stretch meet.
    /// No other test sees it: the test outlines have such a fan, but only
    /// the count of the field's points depends on it there, not the place
    /// of the corner.
    #[test]
    fn a_fan_round_a_corner_becomes_the_corner() {
        let t = 0.1;
        let mut points = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 2.0]];
        // round the corner (2, 2): the part's own corner is at (2 + t, 2 + t)
        points.extend(arc([2.0 + t, 2.0 + t], t, -0.5 * PI, -0.5 * PI, 2));
        points.extend([[2.0, 4.0], [0.0, 4.0]]);
        let (got, corners) = sharpened(&points, &[true; 8], 0.1);
        let want = [
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 2.0],
            [2.0, 2.0],
            [2.0, 4.0],
            [0.0, 4.0],
        ];
        assert!(same_loop(&got, &want), "{got:?}");
        assert_eq!(corners.len(), 6);
    }

    /// Keeps: the end of a thin body is two corners, and what the field
    /// resolves stays round. A body with half-circle ends of radius 0.1
    /// becomes the rectangle around it for a field with a mesh size of
    /// 0.1, corners in the sense the loop runs (clockwise, as a body is
    /// given); for a mesh size of 0.01 (the radius is ten mesh sizes) it
    /// stays as it is, without a corner.
    /// Breaks when: a half turn gets one corner or three, the side
    /// between the two corners does not touch the end, the corners come
    /// out on the inner side of the turn, or the limit of [`TIGHT`] mesh
    /// sizes is not applied.
    /// No other test sees it: the fan above makes one quarter turn and
    /// has no side between two corners.
    #[test]
    fn the_end_of_a_thin_body_is_two_corners_unless_the_field_resolves_it() {
        let r = 0.1;
        // clockwise: along the top to the right end, round it, back
        let mut points = arc([1.0, 0.0], r, 0.5 * PI, -PI, 6);
        points.extend(arc([-1.0, 0.0], r, -0.5 * PI, -PI, 6));
        let none = vec![false; points.len()];
        let (got, corners) = sharpened(&points, &none, 0.1);
        let want = [[1.0 + r, r], [1.0 + r, -r], [-1.0 - r, -r], [-1.0 - r, r]];
        assert!(same_loop(&got, &want), "{got:?}");
        assert_eq!(corners, vec![0, 1, 2, 3]);
        let (got, corners) = sharpened(&points, &none, 0.01);
        assert_eq!(got, points);
        assert!(corners.is_empty());
    }

    /// Keeps: two roundings with a long straight edge from one to the
    /// other stay two. A pin with a half-round end of radius 0.1 and one
    /// of radius 0.05, two apart, becomes the four-sided shape between
    /// its two straight sides, run on, and the lines across its two
    /// ends: narrow at the thin end, as the pin is.
    /// Breaks when: the last point of one end and the first point of the
    /// other are taken as neighbours on one rounding because no other
    /// point lies between them. The whole loop would be one stretch and
    /// the pin the box around it, twice as wide at the thin end as the
    /// pin is.
    /// No other test sees it: the body with two equal ends above has the
    /// same four corners either way, and on the test outlines the long
    /// sides of the thin bodies are curved and carry points of their own.
    #[test]
    fn two_ends_joined_by_straight_sides_are_not_one_rounding() {
        let (big, small) = (0.1, 0.05);
        // the straight sides lean by this angle against the axis
        let lean = ((big - small) / 2.0_f64).asin();
        // clockwise: round the thin end at the right, then the wide one
        let mut points = arc([1.0, 0.0], small, 0.5 * PI - lean, 2.0 * lean - PI, 6);
        points.extend(arc([-1.0, 0.0], big, lean - 0.5 * PI, -2.0 * lean - PI, 6));
        let (got, corners) = sharpened(&points, &vec![false; points.len()], 0.1);
        // the upper side as y(x): it touches both ends
        let upper = |x: f64| (big - lean.sin() * (1.0 + x)) / lean.cos();
        let (right, left) = (1.0 + small, -1.0 - big);
        let want = [
            [right, upper(right)],
            [right, -upper(right)],
            [left, -upper(left)],
            [left, upper(left)],
        ];
        assert!(same_loop(&got, &want), "{got:?}");
        assert_eq!(corners, vec![0, 1, 2, 3]);
        assert!(upper(right) < 0.5 * upper(left), "narrow at the thin end");
    }

    /// A square from the origin with `side` edges of `edge` on each
    /// side, counter-clockwise, and its four corners.
    fn square(side: usize, edge: f64) -> (Vec<P2>, Vec<usize>) {
        let l = side as f64 * edge;
        let mut points = Vec::new();
        for (from, along) in [
            ([0.0, 0.0], [1.0, 0.0]),
            ([l, 0.0], [0.0, 1.0]),
            ([l, l], [-1.0, 0.0]),
            ([0.0, l], [0.0, -1.0]),
        ] {
            for k in 0..side {
                let t = k as f64 * edge;
                points.push([from[0] + t * along[0], from[1] + t * along[1]]);
            }
        }
        (points, vec![0, side, 2 * side, 3 * side])
    }

    /// Keeps: which points of a field go onto a wall. In a square of ten
    /// cells a side with a square body (cells half as long), of eight
    /// points only three go: the one 0.25 below the body, onto the point
    /// of the body nearest to it, the one 0.3 above the lower wall, and
    /// the one 0.4 from the right wall, onto the 15th point of the
    /// square although the 14th point of the body is taken. The others
    /// stay: one that wants the same wall point as a closer
    /// one, one 1.5 cells from the wall, one whose place on the wall is
    /// a cell from a corner of the square, one where three blocks meet,
    /// and one 0.6 below the body (more than a cell of the body,
    /// although less than a cell of the square). A field that resolves
    /// 1.6 around a point takes the one 1.5 from the wall too, and then
    /// none at the body, whose corners are all within that reach. Where
    /// the wall layers left the square in cells of a quarter, the points
    /// 0.3 and 0.4 from its walls have room.
    /// Breaks when: the limit of [`ROOM`] cells is not applied or is
    /// taken from the loop as the field gets it and not as the layers
    /// left it, the cell is that of another loop than the nearest, a
    /// point of three blocks goes onto a wall, two points get one wall
    /// point or the further one gets it, a corner is put within reach of
    /// a corner of the part or of one put there before, a corner on one
    /// loop keeps a point off another loop, the reach of the field is
    /// left out, or the
    /// corner is not the point of the loop nearest to the place on the
    /// wall.
    /// No other test sees it: on the test outlines only the counts of
    /// points and lines depend on these rules, and no point there has a
    /// corner or a second point within its reach.
    #[test]
    fn a_point_with_no_room_for_a_cell_goes_onto_the_wall() {
        let (outline, corners) = square(10, 1.0);
        // the body, clockwise, in cells of a half
        let (mut body, _) = square(4, 0.5);
        for p in &mut body {
            *p = [4.0 + p[1], 4.0 + p[0]];
        }
        let loops = [
            (outline.clone(), corners),
            (body.clone(), vec![0, 4, 8, 12]),
        ];
        let given = [outline, body];
        let onto = [Vec::new(), Vec::new()];
        let at = |x: f64, y: f64, index: i32| Singular { at: [x, y], index };
        let singular = [
            at(5.2, 0.6, -1),
            at(4.9, 0.3, -1),
            at(7.0, 1.5, -1),
            at(9.3, 0.4, -1),
            at(2.0, 0.5, 1),
            at(5.1, 3.75, -1),
            at(5.0, 3.4, -1),
            at(9.6, 4.6, -1),
        ];
        let walls = Walls {
            given: &given,
            loops: &loops,
            onto: &onto,
        };
        // the point of the body at (5, 4) is its 14th, that of the
        // square at (5, 0) its 5th
        assert_eq!(loops[1].0[14], [5.0, 4.0]);
        assert_eq!(
            without_room(&walls, &singular, 0.0),
            vec![[5, 1, 14], [1, 0, 5], [7, 0, 15]]
        );
        assert_eq!(
            without_room(&walls, &singular, 1.6),
            vec![[1, 0, 5], [7, 0, 15], [2, 0, 7]]
        );
        // a corner put there before counts like a corner of the part
        let before = [vec![(6, -1)], Vec::new()];
        let walls = Walls {
            onto: &before,
            ..walls
        };
        assert_eq!(
            without_room(&walls, &singular, 0.0),
            vec![[5, 1, 14], [7, 0, 15]]
        );
        // the square as the layers left it: in cells of a quarter
        let fine = [square(40, 0.25).0, given[1].clone()];
        let walls = Walls {
            given: &fine,
            loops: &loops,
            onto: &onto,
        };
        assert_eq!(without_room(&walls, &singular, 0.0), vec![[5, 1, 14]]);
    }

    /// Keeps: a corner stays the corner it is, marked or not, also where
    /// the next corner is the next point of the loop and the edges are
    /// short: an L-shape given by its six corners comes back as it is,
    /// 4 across and 0.4 across (four mesh sizes).
    /// Breaks when: corners side by side are taken for one rounding (the
    /// small L-shape would become the box around it), or a corner
    /// without a mark is handed to the field as smooth wall.
    /// No other test sees it: in the loops of a meshed part two corners
    /// are never neighbours, and every corner is marked.
    #[test]
    fn corners_side_by_side_are_not_a_rounding() {
        let points = [
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 2.0],
            [2.0, 2.0],
            [2.0, 4.0],
            [0.0, 4.0],
        ];
        for scale in [1.0, 0.1] {
            let points: Vec<P2> = points
                .iter()
                .map(|p| [scale * p[0], scale * p[1]])
                .collect();
            for marks in [[true; 6], [false; 6]] {
                let (got, corners) = sharpened(&points, &marks, 0.1);
                assert!(same_loop(&got, &points), "{got:?}");
                assert_eq!(corners, vec![0, 1, 2, 3, 4, 5]);
            }
        }
    }

    /// Keeps: a body smaller than the field resolves is the box around
    /// it, along its longer direction, in the sense the loop runs; and a
    /// kink that makes no quarter turn is no corner of the field.
    /// Breaks when: a loop that is tight all the way round is left as it
    /// is (the field would be refused: its points lie in the body), the
    /// box is laid along the axes and not along the body, its corners
    /// run the other way round than the loop, or a turn of 30° gets a
    /// corner.
    /// No other test sees it: the wing has such bodies, but there only
    /// the count of the field's lines depends on them.
    #[test]
    fn a_small_body_is_its_box_and_a_flat_kink_is_no_corner() {
        // a small ellipse turned by 30°, clockwise: its flat sides turn
        // within 0.125, less than three mesh sizes
        let (a, b, tilt) = (0.05, 0.02, PI / 6.0);
        let points: Vec<P2> = (0..24)
            .map(|k| {
                let u = -TAU * k as f64 / 24.0;
                let (x, y) = (a * u.cos(), b * u.sin());
                [
                    1.0 + x * tilt.cos() - y * tilt.sin(),
                    2.0 + x * tilt.sin() + y * tilt.cos(),
                ]
            })
            .collect();
        let (got, corners) = sharpened(&points, &[false; 24], 0.1);
        assert_eq!(corners, vec![0, 1, 2, 3]);
        assert!(area(&got) < 0.0, "clockwise as the loop");
        let side = |i: usize| norm(sub(got[(i + 1) % 4], got[i]));
        let (long, short) = (side(0).max(side(1)), side(0).min(side(1)));
        assert!((long - 2.0 * a).abs() < 1e-9 && (short - 2.0 * b).abs() < 1e-9);
        let d = if side(0) > side(1) {
            sub(got[1], got[0])
        } else {
            sub(got[2], got[1])
        };
        let along = (d[1] / d[0]).atan();
        assert!((along - tilt).abs() < 1e-6, "{along}");
        // a square with a kink of 30° in one side
        let square = vec![
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 2.0],
            [1.0, 2.0],
            [0.5, 2.0 - 0.5 * (PI / 6.0).tan()],
            [0.0, 2.0 - 0.5 * (PI / 6.0).tan()],
        ];
        let marks = [true, true, true, true, true, true];
        let (got, corners) = sharpened(&square, &marks, 0.1);
        assert!(same_loop(&got, &square), "{got:?}");
        assert_eq!(corners.len(), 6, "the marks stay");
    }
}
