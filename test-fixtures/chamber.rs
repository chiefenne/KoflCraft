// The engine chamber with a 45 degree valve seat of
// test-fixtures/engine-chamber/make_chamber.py, generated in code for the
// tests: the same arithmetic in the same order, so on one machine the
// facets are the same numbers as the script's. Only the seat chamber (not
// --flat, not --cylinder). Lengths in metres.
// Provenance (LIC-10): written for KoflCraft by its contributors, a port of
// make_chamber.py in this repository, MIT like the repository; no tool, no
// third-party geometry.

#![allow(dead_code)]

use std::f64::consts::PI;
use std::fmt::Write;

type P = [f64; 3];
type Tri = [P; 3];

const BORE: f64 = 0.086;
const VALVE_Y: f64 = 0.014;
const PORT_R: f64 = 0.014;
const VALVE_R: f64 = 0.017;
const STEM_R: f64 = 0.004;
const PORT_LENGTH: f64 = 0.030;
const SEAT: f64 = VALVE_R - PORT_R;
const MARGIN: f64 = 0.0015;
const FILLET: f64 = 0.003;
const N_FILLET: usize = 4;
const N_CYLINDER: usize = 64;
const N_VALVE: usize = 32;
const N_STEM: usize = 32;

fn ring(radius: f64, n: usize, x: f64, y0: f64) -> Vec<P> {
    (0..n)
        .map(|k| {
            let a = 2.0 * PI * k as f64 / n as f64;
            [x, y0 + radius * a.cos(), radius * a.sin()]
        })
        .collect()
}

/// The sum as Python's `sum` takes it (3.12 and later: Neumaier's
/// compensated sum), so the centres are the script's numbers.
fn sum(values: impl Iterator<Item = f64>) -> f64 {
    let mut total = 0.0;
    let mut c = 0.0;
    for (k, x) in values.enumerate() {
        if k == 0 {
            total = x;
            continue;
        }
        let t = total + x;
        if f64::abs(total) >= x.abs() {
            c += (total - t) + x;
        } else {
            c += (x - t) + total;
        }
        total = t;
    }
    if c != 0.0 && c.is_finite() {
        total += c;
    }
    total
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn facing(t: Tri, normal: P) -> Tri {
    let [a, b, c] = t;
    if dot(cross(sub(b, a), sub(c, a)), normal) > 0.0 {
        t
    } else {
        [a, c, b]
    }
}

fn disc(lp: &[P], normal: P) -> Vec<Tri> {
    let x = lp[0][0];
    let n = lp.len() as f64;
    let centre = [
        x,
        sum(lp.iter().map(|p| p[1])) / n,
        sum(lp.iter().map(|p| p[2])) / n,
    ];
    (0..lp.len())
        .map(|k| facing([centre, lp[k], lp[(k + 1) % lp.len()]], normal))
        .collect()
}

fn order(lp: &[P], cy: f64, cz: f64) -> (Vec<P>, Vec<f64>) {
    let angles: Vec<f64> = lp
        .iter()
        .map(|p| (p[2] - cz).atan2(p[1] - cy).rem_euclid(2.0 * PI))
        .collect();
    let mut first = 0;
    for k in 1..lp.len() {
        if angles[k] < angles[first] {
            first = k;
        }
    }
    let idx: Vec<usize> = (0..lp.len()).map(|k| (first + k) % lp.len()).collect();
    let mut ang: Vec<f64> = idx.iter().map(|&k| angles[k]).collect();
    for k in 1..ang.len() {
        while ang[k] < ang[k - 1] {
            ang[k] += 2.0 * PI;
        }
    }
    (idx.iter().map(|&k| lp[k]).collect(), ang)
}

fn between(outer: &[P], inner: &[P], normal: P) -> Vec<Tri> {
    let m = inner.len() as f64;
    let cy = sum(inner.iter().map(|p| p[1])) / m;
    let cz = sum(inner.iter().map(|p| p[2])) / m;
    let (o, mut oa) = order(outer, cy, cz);
    let (i, mut ia) = order(inner, cy, cz);
    let (n, m) = (o.len(), i.len());
    oa.push(oa[0] + 2.0 * PI);
    ia.push(ia[0] + 2.0 * PI);
    let mut tris = Vec::new();
    let (mut a, mut b) = (0, 0);
    while a < n || b < m {
        if b == m || (a < n && oa[a + 1] <= ia[b + 1]) {
            tris.push(facing([o[a % n], o[(a + 1) % n], i[b % m]], normal));
            a += 1;
        } else {
            tris.push(facing([o[a % n], i[(b + 1) % m], i[b % m]], normal));
            b += 1;
        }
    }
    tris
}

fn tube(lower: &[P], upper: &[P], outward: f64) -> Vec<Tri> {
    let n = lower.len();
    let cy = sum(lower.iter().map(|p| p[1])) / n as f64;
    let cz = sum(lower.iter().map(|p| p[2])) / n as f64;
    let mut tris = Vec::new();
    for k in 0..n {
        let (a, b, c, d) = (lower[k], lower[(k + 1) % n], upper[(k + 1) % n], upper[k]);
        let mid = ((a[1] + b[1]) / 2.0 - cy, (a[2] + b[2]) / 2.0 - cz);
        let normal = [0.0, outward * mid.0, outward * mid.1];
        tris.push(facing([a, b, c], normal));
        tris.push(facing([a, c, d], normal));
    }
    tris
}

fn column(radius: f64, n: usize, x0: f64, x1: f64, y0: f64) -> Vec<Vec<P>> {
    let count = ((x1 - x0).abs() / 0.002).round_ties_even().max(1.0) as usize;
    let mut rings: Vec<Vec<P>> = (0..count)
        .map(|k| ring(radius, n, x0 + (x1 - x0) * k as f64 / count as f64, y0))
        .collect();
    rings.push(ring(radius, n, x1, y0));
    rings
}

fn stack(rings: &[Vec<P>], outward: f64) -> Vec<Tri> {
    rings
        .windows(2)
        .flat_map(|w| tube(&w[0], &w[1], outward))
        .collect()
}

fn round(x_wall: f64, sign: f64) -> Vec<Vec<P>> {
    (0..=N_FILLET)
        .map(|k| {
            let phi = 0.5 * PI * k as f64 / N_FILLET as f64;
            let r = STEM_R + FILLET * (1.0 - phi.cos());
            let x = x_wall - sign * FILLET * (1.0 - phi.sin());
            ring(r, N_STEM, x, VALVE_Y)
        })
        .collect()
}

/// The seat chamber of `make_chamber.py OUT --height H --lift L`: the
/// patches in the script's order, each with its triangles.
pub fn seat_chamber(height: f64, lift: f64) -> Vec<(&'static str, Vec<Tri>)> {
    let r = BORE / 2.0;
    let top = ring(r, N_CYLINDER, 0.0, 0.0);
    let bottom = ring(r, N_CYLINDER, height, 0.0);
    let seat_top = ring(PORT_R, N_VALVE, -SEAT, VALVE_Y);
    let seat_head = ring(VALVE_R, N_VALVE, 0.0, VALVE_Y);
    let port_top = ring(PORT_R, N_VALVE, -PORT_LENGTH, VALVE_Y);
    let face = lift - SEAT;
    let valve_round = round(face, 1.0);
    let roof_round = round(-PORT_LENGTH, -1.0);
    let mut stem = column(
        STEM_R,
        N_STEM,
        -PORT_LENGTH + FILLET,
        face - FILLET,
        VALVE_Y,
    );
    let last = stem.len() - 1;
    stem[0] = roof_round[0].clone();
    stem[last] = valve_round[0].clone();
    let face_inner = ring(PORT_R, N_VALVE, face, VALVE_Y);
    let face_outer = ring(VALVE_R, N_VALVE, lift, VALVE_Y);
    let rim_lower = ring(VALVE_R, N_VALVE, lift + MARGIN, VALVE_Y);
    let roof_reversed: Vec<Vec<P>> = roof_round.iter().rev().cloned().collect();
    let mut port_roof = between(&port_top, &roof_round[N_FILLET], [-1.0, 0.0, 0.0]);
    port_roof.extend(stack(&roof_reversed, -1.0));
    let mut valve_head = stack(&valve_round, -1.0);
    valve_head.extend(between(
        &face_inner,
        &valve_round[N_FILLET],
        [1.0, 0.0, 0.0],
    ));
    valve_head.extend(tube(&face_inner, &face_outer, -1.0));
    valve_head.extend(tube(&face_outer, &rim_lower, -1.0));
    valve_head.extend(disc(&rim_lower, [-1.0, 0.0, 0.0]));
    vec![
        ("liner", tube(&top, &bottom, 1.0)),
        ("piston", disc(&bottom, [1.0, 0.0, 0.0])),
        ("head", between(&top, &seat_head, [-1.0, 0.0, 0.0])),
        ("valve_seat", tube(&seat_top, &seat_head, 1.0)),
        (
            "port_wall",
            stack(&column(PORT_R, N_VALVE, -PORT_LENGTH, -SEAT, VALVE_Y), 1.0),
        ),
        ("port_roof", port_roof),
        ("valve_stem", stack(&stem, -1.0)),
        ("valve_head", valve_head),
    ]
}

/// The ASCII STL of `patches` and the patch index of every facet.
pub fn stl(patches: &[(&str, Vec<Tri>)]) -> (Vec<u8>, Vec<usize>) {
    let mut text = String::from("solid chamber\n");
    let mut facet_patch = Vec::new();
    for (index, (_, tris)) in patches.iter().enumerate() {
        for &[a, b, c] in tris {
            let n = cross(sub(b, a), sub(c, a));
            let length = dot(n, n).sqrt();
            let _ = writeln!(
                text,
                " facet normal {:?} {:?} {:?}\n  outer loop",
                n[0] / length,
                n[1] / length,
                n[2] / length
            );
            for p in [a, b, c] {
                let _ = writeln!(text, "   vertex {:?} {:?} {:?}", p[0], p[1], p[2]);
            }
            text.push_str("  endloop\n endfacet\n");
            facet_patch.push(index);
        }
    }
    text.push_str("endsolid chamber\n");
    (text.into_bytes(), facet_patch)
}
