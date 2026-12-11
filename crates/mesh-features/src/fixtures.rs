//! Made-up broken shapes for the heal checks and repairs (test shapes
//! made up only: PM-13). Each returns the points and triangles of a
//! triangle soup; `examples/heal_fixtures.rs` writes them as STL files.
//!
//! All are built from the unit box [0, 1]^3 with outward normals.

use crate::surface::Point;

pub type Soup = (Vec<Point>, Vec<[u32; 3]>);

/// The closed unit box: 8 points, 12 triangles, outward.
pub fn unit_box() -> Soup {
    shifted_box([0.0; 3], 1.0)
}

/// A closed box of side `side` with its lowest corner at `at`.
pub fn shifted_box(at: Point, side: f64) -> Soup {
    let mut points = Vec::with_capacity(8);
    for i in 0..8u32 {
        points.push([
            at[0] + side * f64::from(i & 1),
            at[1] + side * f64::from((i >> 1) & 1),
            at[2] + side * f64::from((i >> 2) & 1),
        ]);
    }
    // faces as quads (outward), split into two triangles each
    let quads: [[u32; 4]; 6] = [
        [0, 2, 3, 1], // z = 0
        [4, 5, 7, 6], // z = 1
        [0, 1, 5, 4], // y = 0
        [2, 6, 7, 3], // y = 1
        [0, 4, 6, 2], // x = 0
        [1, 3, 7, 5], // x = 1
    ];
    let mut triangles = Vec::with_capacity(12);
    for q in quads {
        triangles.push([q[0], q[1], q[2]]);
        triangles.push([q[0], q[2], q[3]]);
    }
    (points, triangles)
}

/// The box without its top face (z = 1): a square hole, flat.
pub fn box_with_hole() -> Soup {
    let (p, mut t) = unit_box();
    t.drain(2..4);
    (p, t)
}

/// The box as an STL holds it (three points per triangle), with the
/// corner (1, 1, 1) moved by 1e-7 in the triangles of the face x = 1:
/// near-equal points, not equal.
pub fn box_with_near_points() -> Soup {
    let (p, t) = unit_box();
    let mut points = Vec::new();
    let mut triangles = Vec::new();
    for (k, tri) in t.iter().enumerate() {
        let mut out = [0u32; 3];
        for (i, &v) in tri.iter().enumerate() {
            let mut q = p[v as usize];
            if k >= 10 && v == 7 {
                q = [q[0] + 1e-7, q[1], q[2] - 1e-7];
            }
            out[i] = points.len() as u32;
            points.push(q);
        }
        triangles.push(out);
    }
    (points, triangles)
}

/// The box with every triangle wound inward.
pub fn inward_box() -> Soup {
    let (p, mut t) = unit_box();
    for tri in &mut t {
        tri.swap(1, 2);
    }
    (p, t)
}

/// The box with one triangle of the face y = 0 wound against the rest.
pub fn box_with_flipped_triangle() -> Soup {
    let (p, mut t) = unit_box();
    t[4].swap(1, 2);
    (p, t)
}

/// The box with a fin: a square sheet standing out of the top edge
/// y = 1, z = 1 (its edge has three triangles).
pub fn box_with_fin() -> Soup {
    let (mut p, mut t) = unit_box();
    let a = p.len() as u32;
    p.push([0.0, 1.0, 2.0]);
    p.push([1.0, 1.0, 2.0]);
    // the box edge between points 6 (0,1,1) and 7 (1,1,1)
    t.push([6, 7, a + 1]);
    t.push([6, a + 1, a]);
    (p, t)
}

/// Two boxes that cross each other: the second is the first moved by
/// (0.5, 0.5, 0.5).
pub fn crossing_boxes() -> Soup {
    let (mut p, mut t) = unit_box();
    let (q, s) = shifted_box([0.5, 0.5, 0.5], 1.0);
    let n = p.len() as u32;
    p.extend(q);
    t.extend(s.into_iter().map(|tri| tri.map(|v| v + n)));
    (p, t)
}

/// The box with a duplicate of one triangle.
pub fn box_with_duplicate() -> Soup {
    let (p, mut t) = unit_box();
    t.push(t[0]);
    (p, t)
}

/// The box with a small loose box beside it (side 0.05).
pub fn box_with_loose_piece() -> Soup {
    let (mut p, mut t) = unit_box();
    let (q, s) = shifted_box([2.0, 0.0, 0.0], 0.05);
    let n = p.len() as u32;
    p.extend(q);
    t.extend(s.into_iter().map(|tri| tri.map(|v| v + n)));
    (p, t)
}

/// The box with a small cavity inside, wound like the outside (it should
/// point into the cavity): an inward shell inside a solid.
pub fn box_with_wrong_cavity() -> Soup {
    let (mut p, mut t) = unit_box();
    let (q, s) = shifted_box([0.4, 0.4, 0.4], 0.2);
    let n = p.len() as u32;
    p.extend(q);
    t.extend(s.into_iter().map(|tri| tri.map(|v| v + n)));
    (p, t)
}

/// The box whose top corner (1, 1, 1) is lifted by 1e-4: the top face is
/// almost flat (with a patch per face for the planarity check).
pub fn box_with_almost_flat_top() -> (Vec<Point>, Vec<[u32; 3]>, Vec<i32>) {
    let (mut p, t) = unit_box();
    p[7][2] += 1e-4;
    let patches = (0..12).map(|k| k / 2).collect();
    (p, t, patches)
}

/// A closed sphere of radius 1 about the origin, `rings` from pole to
/// pole and `segments` round, outward.
pub fn uv_sphere(rings: u32, segments: u32) -> Soup {
    let mut points = vec![[0.0, 0.0, -1.0]];
    for i in 1..rings {
        let th =
            std::f64::consts::PI * f64::from(i) / f64::from(rings) - std::f64::consts::FRAC_PI_2;
        for j in 0..segments {
            let ph = std::f64::consts::TAU * f64::from(j) / f64::from(segments);
            points.push([th.cos() * ph.cos(), th.cos() * ph.sin(), th.sin()]);
        }
    }
    points.push([0.0, 0.0, 1.0]);
    let top = points.len() as u32 - 1;
    let at = |i: u32, j: u32| 1 + (i - 1) * segments + j % segments;
    let mut triangles = Vec::new();
    for j in 0..segments {
        triangles.push([0, at(1, j + 1), at(1, j)]);
        triangles.push([top, at(rings - 1, j), at(rings - 1, j + 1)]);
    }
    for i in 1..rings - 1 {
        for j in 0..segments {
            triangles.push([at(i, j), at(i, j + 1), at(i + 1, j + 1)]);
            triangles.push([at(i, j), at(i + 1, j + 1), at(i + 1, j)]);
        }
    }
    (points, triangles)
}

/// The sphere of [`uv_sphere`] (16 rings, 32 segments) with its top cap
/// above z = 0.8 cut away: a round hole on a curved wall.
pub fn sphere_with_hole() -> Soup {
    let (p, t) = uv_sphere(16, 32);
    let t = t
        .into_iter()
        .filter(|tri| tri.iter().map(|&v| p[v as usize][2]).sum::<f64>() / 3.0 < 0.8)
        .collect();
    (p, t)
}

/// Every fixture by name, for the example that writes them.
pub fn all() -> Vec<(&'static str, Soup)> {
    vec![
        ("box-with-hole", box_with_hole()),
        ("box-with-near-points", box_with_near_points()),
        ("inward-box", inward_box()),
        ("box-with-flipped-triangle", box_with_flipped_triangle()),
        ("box-with-fin", box_with_fin()),
        ("crossing-boxes", crossing_boxes()),
        ("box-with-duplicate", box_with_duplicate()),
        ("box-with-loose-piece", box_with_loose_piece()),
        ("box-with-wrong-cavity", box_with_wrong_cavity()),
        ("sphere-with-hole", sphere_with_hole()),
        ("box-with-almost-flat-top", {
            let (p, t, _) = box_with_almost_flat_top();
            (p, t)
        }),
    ]
}

/// A soup as an ASCII STL file (17 digits: it reads back exactly).
pub fn ascii_stl(name: &str, points: &[Point], triangles: &[[u32; 3]]) -> String {
    use std::fmt::Write as _;
    let mut s = format!("solid {name}\n");
    for t in triangles {
        let [a, b, c] = t.map(|v| points[v as usize]);
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt().max(1e-300);
        let _ = writeln!(
            s,
            "  facet normal {:e} {:e} {:e}",
            n[0] / l,
            n[1] / l,
            n[2] / l
        );
        s.push_str("    outer loop\n");
        for p in [a, b, c] {
            let _ = writeln!(s, "      vertex {:.17e} {:.17e} {:.17e}", p[0], p[1], p[2]);
        }
        s.push_str("    endloop\n  endfacet\n");
    }
    let _ = writeln!(s, "endsolid {name}");
    s
}
