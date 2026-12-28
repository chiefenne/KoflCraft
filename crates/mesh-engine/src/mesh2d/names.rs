//! Names for the boundaries of a section (PL-07): the tool proposes them,
//! the engineer confirms or changes them.
//!
//! * An **open end** is a straight edge of the outer loop that closes a
//!   duct: two parallel walls leave it at right angles, into the part,
//!   each longer than the end is wide. The narrowest open end is proposed
//!   as `inlet` (of equal ones the leftmost, then the lowest), the others
//!   as `outlet`.
//! * The rest of the outer loop is `walls`.
//! * Every inner loop is a body of its own: `tube` for a full circle,
//!   `vane` for bodies of one shape that come several times, else `body`;
//!   numbered from left to right when there are several of a kind.
//!
//! No body is proposed as moving: that is the engineer's word (PL-25).

use mesh_algorithms::mesh2d::Curve;

use super::Boundary;
use crate::patches::PatchRole;

/// Within this of a right angle (radians, 1°), walls leave an open end at
/// right angles.
const SQUARE: f64 = 0.0175;

fn turn(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] * b[1] - a[1] * b[0]).atan2(a[0] * b[0] + a[1] * b[1])
}

/// The open ends of the outer loop (counter-clockwise): the edge and its
/// width.
fn open_ends(outer: &[Curve]) -> Vec<(usize, f64)> {
    let n = outer.len();
    let mut out = Vec::new();
    if n < 4 {
        return out;
    }
    for e in 0..n {
        let (before, here, after) = (&outer[(e + n - 1) % n], &outer[e], &outer[(e + 1) % n]);
        let (Curve::Line { .. }, Curve::Line { .. }, Curve::Line { .. }) = (before, here, after)
        else {
            continue;
        };
        let width = here.length();
        // both corners turn left by a right angle: the walls run into
        // the part
        let square = |t: f64| (t - std::f64::consts::FRAC_PI_2).abs() <= SQUARE;
        if square(turn(before.tangent(1.0), here.tangent(0.0)))
            && square(turn(here.tangent(1.0), after.tangent(0.0)))
            && before.length() > width
            && after.length() > width
        {
            out.push((e, width));
        }
    }
    out
}

/// The length round a loop, its area and the number of its curves: loops
/// of one shape agree in these.
fn shape(l: &[Curve]) -> (f64, f64) {
    let length: f64 = l.iter().map(Curve::length).sum();
    let mut area = 0.0;
    let mut last: Option<[f64; 2]> = None;
    let mut first = None;
    for c in l {
        for t in c.sample(1e-6 * length, 0.0) {
            let q = c.point(t);
            if let Some(p) = last {
                area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
            }
            first.get_or_insert(q);
            last = Some(q);
        }
    }
    if let (Some(p), Some(q)) = (last, first) {
        area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
    }
    (length, area.abs())
}

fn full_circle(l: &[Curve]) -> bool {
    let Some(Curve::Arc { centre, radius, .. }) = l.first() else {
        return false;
    };
    let turned: f64 = l
        .iter()
        .map(|c| match c {
            Curve::Arc {
                centre: other,
                radius: r,
                sweep,
                ..
            } if (other[0] - centre[0]).hypot(other[1] - centre[1]) <= 1e-6 * radius
                && (r - radius).abs() <= 1e-6 * radius =>
            {
                *sweep
            }
            _ => f64::NAN,
        })
        .sum();
    (turned.abs() - std::f64::consts::TAU).abs() < 1e-6
}

/// The names proposed for the loops of a section: the outer loop first,
/// then the holes.
pub fn propose(loops: &[Vec<Curve>]) -> Vec<Boundary> {
    let mut out = Vec::new();
    let Some(outer) = loops.first() else {
        return out;
    };
    let ends = open_ends(outer);
    // the inlet: the narrowest, then the leftmost, then the lowest
    let middle = |e: usize| outer[e].point(0.5);
    let inlet = ends
        .iter()
        .copied()
        .min_by(|a, b| {
            let (ma, mb) = (middle(a.0), middle(b.0));
            // widths that differ by less than a thousandth are equal
            let wide = if (a.1 - b.1).abs() <= 1e-3 * a.1.max(b.1) {
                std::cmp::Ordering::Equal
            } else {
                a.1.total_cmp(&b.1)
            };
            wide.then(ma[0].total_cmp(&mb[0]))
                .then(ma[1].total_cmp(&mb[1]))
        })
        .map(|e| e.0);
    let outlets: Vec<usize> = ends
        .iter()
        .map(|e| e.0)
        .filter(|&e| Some(e) != inlet)
        .collect();
    // a part with one open end only: nothing says whether flow enters or
    // leaves there, so it stays the inlet and the engineer is told
    if let Some(e) = inlet {
        let why = if ends.len() == 1 {
            "the only open end: a straight edge with a wall at right angles on either side"
        } else if ends
            .iter()
            .all(|x| (x.1 - ends[0].1).abs() <= 1e-3 * ends[0].1)
        {
            "of the open ends of equal width the leftmost"
        } else {
            "the narrowest open end"
        };
        out.push(Boundary {
            name: "inlet".to_owned(),
            role: PatchRole::Inlet,
            moving: false,
            edges: vec![[0, e]],
            why: Some(why.to_owned()),
        });
    }
    for (k, &e) in outlets.iter().enumerate() {
        out.push(Boundary {
            name: if outlets.len() == 1 {
                "outlet".to_owned()
            } else {
                format!("outlet_{}", k + 1)
            },
            role: PatchRole::Outlet,
            moving: false,
            edges: vec![[0, e]],
            why: Some(
                "an open end: a straight edge with a wall at right angles on either side"
                    .to_owned(),
            ),
        });
    }
    let walls: Vec<[usize; 2]> = (0..outer.len())
        .filter(|&e| Some(e) != inlet && !outlets.contains(&e))
        .map(|e| [0, e])
        .collect();
    if !walls.is_empty() {
        out.push(Boundary {
            name: "walls".to_owned(),
            role: PatchRole::Wall,
            moving: false,
            edges: walls,
            why: Some(if ends.is_empty() {
                "the outer loop; no open end was found in it".to_owned()
            } else {
                "the outer loop without its open ends".to_owned()
            }),
        });
    }
    // the inner bodies
    let holes = &loops[1..];
    let shapes: Vec<(f64, f64)> = holes.iter().map(|l| shape(l)).collect();
    let same = |a: (f64, f64), b: (f64, f64)| {
        (a.0 - b.0).abs() <= 1e-4 * a.0.max(b.0) && (a.1 - b.1).abs() <= 1e-4 * a.1.max(b.1)
    };
    let kind: Vec<&str> = (0..holes.len())
        .map(|i| {
            if full_circle(&holes[i]) {
                "tube"
            } else if (0..holes.len()).any(|j| j != i && same(shapes[i], shapes[j])) {
                "vane"
            } else {
                "body"
            }
        })
        .collect();
    for (i, hole) in holes.iter().enumerate() {
        let of_kind = kind.iter().filter(|k| **k == kind[i]).count();
        let number = kind[..=i].iter().filter(|k| **k == kind[i]).count();
        let name = if of_kind == 1 {
            kind[i].to_owned()
        } else {
            format!("{}_{number}", kind[i])
        };
        let why = match kind[i] {
            "tube" => "an inner loop that is a full circle",
            "vane" => "an inner body whose shape comes several times; numbered from left to right",
            _ => "an inner body",
        };
        out.push(Boundary {
            name,
            role: PatchRole::Wall,
            moving: false,
            edges: (0..hole.len()).map(|e| [i + 1, e]).collect(),
            why: Some(why.to_owned()),
        });
    }
    out
}
