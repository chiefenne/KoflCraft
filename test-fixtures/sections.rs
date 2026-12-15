// Meridional sections of revolved parts as lists of (radius, height), for
// the sector fixtures of `ducts.rs` and for the unit tests of the section
// layouts, which read a section without the engine.
// Provenance (LIC-10): written for KoflCraft by its contributors, MIT like
// the repository; no tool, no third-party geometry. The dimensions are
// made up; no part is behind them.

#![allow(dead_code)]

/// The section of a thin disc whose rim is a half round, as (r, z): from
/// the axis at the top (0, 0) out to (3, 0), round a half circle of radius
/// 0.1 about (3, -0.1) and back in to the axis at (0, -0.2).
pub fn half_round_rim_section() -> Vec<(f64, f64)> {
    let mut s: Vec<(f64, f64)> = (0..12).map(|i| (3.0 * i as f64 / 12.0, 0.0)).collect();
    for i in 0..16 {
        let a = std::f64::consts::PI * i as f64 / 16.0;
        s.push((3.0 + 0.1 * a.sin(), -0.1 + 0.1 * a.cos()));
    }
    s.extend((0..=12).map(|i| (3.0 - 3.0 * i as f64 / 12.0, -0.2)));
    s
}

/// The meridional section of a re-entrant piston bowl as (r, z), from the
/// axis at the head round the wall to the axis at the bowl's centre: the
/// head (z = 0) out to a sharp rim at r = 4 where the wall turns back
/// under the head (75° inside), a rounding of 50° into the squish wall
/// that runs in under the head, a rounded lip that turns out by 95° into
/// the bowl (re-entrant), the bowl's torus of radius 0.8 that turns by
/// 130° over a sixth of the loop, and its floor as a cone up to the axis.
/// Every arc is drawn in pieces of at most 5°. The roundings stand for
/// those of a part as it is drawn: one beside a sharp corner, one
/// re-entrant, and one too wide to be a corner by its turn within a short
/// stretch of the loop.
pub fn reentrant_bowl_section() -> Vec<(f64, f64)> {
    let mut p: Vec<(f64, f64)> = (0..16).map(|i| (4.0 * i as f64 / 16.0, 0.0)).collect();
    // the pen: a point and a direction (degrees from +r, counter-clockwise)
    let mut at = (4.0f64, 0.0f64);
    let mut heading = 255.0f64;
    let line = |at: &mut (f64, f64), heading: f64, length: f64, p: &mut Vec<(f64, f64)>| {
        let pieces = (length / 0.25).ceil().max(1.0) as usize;
        let (c, s) = (heading.to_radians().cos(), heading.to_radians().sin());
        for i in 0..pieces {
            let t = length * i as f64 / pieces as f64;
            p.push((at.0 + c * t, at.1 + s * t));
        }
        *at = (at.0 + c * length, at.1 + s * length);
    };
    // an arc that turns by `turn` degrees (clockwise negative)
    let arc = |at: &mut (f64, f64),
               heading: &mut f64,
               radius: f64,
               turn: f64,
               p: &mut Vec<(f64, f64)>| {
        let side = turn.signum();
        let normal = |h: f64| {
            let (c, s) = (h.to_radians().cos(), h.to_radians().sin());
            (-s * side, c * side)
        };
        let n0 = normal(*heading);
        let centre = (at.0 + radius * n0.0, at.1 + radius * n0.1);
        let pieces = (turn.abs() / 5.0).ceil() as usize;
        for i in 0..pieces {
            let n = normal(*heading + turn * i as f64 / pieces as f64);
            p.push((centre.0 - radius * n.0, centre.1 - radius * n.1));
        }
        *heading += turn;
        let n = normal(*heading);
        *at = (centre.0 - radius * n.0, centre.1 - radius * n.1);
    };
    line(&mut at, heading, 0.2, &mut p);
    arc(&mut at, &mut heading, 0.25, -50.0, &mut p);
    line(&mut at, heading, 1.3, &mut p);
    arc(&mut at, &mut heading, 0.2, 95.0, &mut p);
    line(&mut at, heading, 0.2, &mut p);
    arc(&mut at, &mut heading, 0.8, -130.0, &mut p);
    // the floor: straight to the axis
    let length = at.0 / -heading.to_radians().cos();
    line(&mut at, heading, length, &mut p);
    p.push((0.0, at.1));
    p
}

/// The meridional section of a dome under a flat head: from the axis at
/// (0, 0) out along the head to (2, 0) and down a quarter of an ellipse to
/// the axis at (0, -`depth`). With a depth of 2 the dome is half a ball,
/// which turns about every line through its centre.
pub fn dome_section(depth: f64) -> Vec<(f64, f64)> {
    let mut s: Vec<(f64, f64)> = (0..12).map(|i| (2.0 * i as f64 / 12.0, 0.0)).collect();
    s.extend((0..=24).map(|i| {
        let a = std::f64::consts::FRAC_PI_2 * i as f64 / 24.0;
        (2.0 * a.cos(), -depth * a.sin())
    }));
    s
}
