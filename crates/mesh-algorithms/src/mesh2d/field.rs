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
use crate::block::cross_field::{Field, Hole, Options};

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

/// The cross field of the inside of a part: the loop that holds the most
/// area is its outline, every other loop a body in it. Tight roundings
/// are corners of the field ([`sharpened`]).
pub fn of(inside: &Inside, o: &Options) -> Result<Field, String> {
    let outer = (0..inside.loops.len())
        .max_by(|&a, &b| {
            area(&inside.loops[a])
                .abs()
                .total_cmp(&area(&inside.loops[b]).abs())
        })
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
    let holes: Vec<Hole<'_>> = (0..loops.len())
        .filter(|&k| k != outer)
        .map(|k| Hole {
            points: &loops[k].0,
            corners: &loops[k].1,
            rounded: &[],
        })
        .collect();
    Field::with_holes(&loops[outer].0, &loops[outer].1, &[], &holes, o)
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
