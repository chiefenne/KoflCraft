//! The winding number, the signed distance and the crossings of a segment
//! against exact answers and against testing every triangle. The numbers
//! are those FoehnCraft's immersed bodies were accepted with.

mod common;
use common::{cube, icosphere, points, torus};
use mesh_query::{Surface, Triangle};

/// Invariant: the fast winding number is within 0.005 of the sum over all
/// triangles anywhere, that sum is 1 inside and 0 outside, and the hole of
/// a torus is outside. A far-field term with a wrong sign or a node opened
/// too late breaks it.
#[test]
fn fast_winding_numbers_match_the_exact_sum() {
    let s = Surface::new(&icosphere([0.1, -0.2, 0.05], 1.0, 4));
    let q = points(2000, -2.0, 2.0);
    let mut worst: f64 = 0.0;
    for &x in &q {
        let fast = s.winding_number(x);
        let exact = s.winding_number_exact(x);
        worst = worst.max((fast - exact).abs());
        // infinite ratio: the hierarchy sums every triangle exactly
        let all = s.winding_number_with(x, f64::INFINITY);
        assert!((all - exact).abs() < 1e-12);
        let r = ((x[0] - 0.1).powi(2) + (x[1] + 0.2).powi(2) + (x[2] - 0.05).powi(2)).sqrt();
        if r < 0.98 {
            assert!((exact - 1.0).abs() < 1e-9, "{exact} at {x:?}");
        } else if r > 1.02 {
            assert!(exact.abs() < 1e-9, "{exact} at {x:?}");
        }
    }
    assert!(worst < 5e-3, "fast against exact: {worst}");
    // torus: the hole is outside
    let t = Surface::new(&torus(1.0, 0.3, 64, 32));
    assert!(t.winding_number([0.0; 3]).abs() < 5e-3);
    assert!((t.winding_number([1.0, 0.0, 0.0]) - 1.0).abs() < 5e-3);
    assert!(t.inside([0.0, -1.05, 0.1]));
    assert!(!t.inside([0.0, -1.35, 0.0]));
}

/// Invariant: a hole, a doubled triangle or an inner overlapping shell
/// does not change what is inside. A test that counts the crossings of one
/// ray fails here.
#[test]
fn winding_numbers_tolerate_dirty_surfaces() {
    let tris = icosphere([0.0; 3], 1.0, 3);
    // a hole of about 2 % of the area
    let holed: Vec<Triangle> = tris
        .iter()
        .copied()
        .filter(|t| t.iter().map(|p| p[2]).sum::<f64>() / 3.0 < 0.97)
        .collect();
    assert!(holed.len() < tris.len());
    let s = Surface::new(&holed);
    let w = s.winding_number([0.0; 3]);
    assert!(w > 0.9 && w < 1.0, "{w}");
    assert!(s.inside([0.0, 0.0, 0.5]));
    assert!(!s.inside([0.0, 0.0, 1.5]));
    // duplicated triangles and an inner overlapping shell: the half-way
    // test still separates inside from outside
    let mut over = tris.clone();
    over.extend(icosphere([0.3, 0.0, 0.0], 0.5, 2));
    let s = Surface::new(&over);
    assert!(s.inside([0.0, 0.0, 0.0]));
    assert!(s.inside([-0.7, 0.0, 0.0]));
    assert!(!s.inside([1.5, 0.0, 0.0]));
}

/// Invariant: the distance is that of the nearest triangle, bit for bit,
/// and goes to the sphere's with the square of the edge length.
#[test]
fn signed_distance_converges_to_the_sphere() {
    let q = points(500, -1.6, 1.6);
    let mut last = f64::INFINITY;
    for level in 2..6 {
        let s = Surface::new(&icosphere([0.0; 3], 1.0, level));
        let mut worst: f64 = 0.0;
        for &x in &q {
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            let d = s.signed_distance(x);
            // exact closest point of the hierarchy against brute force
            let b = s.bvh().brute_force(x).unwrap().distance;
            assert_eq!(d.abs(), b);
            assert_eq!(d, s.signed_distance_clean(x));
            worst = worst.max((d - (r - 1.0)).abs());
        }
        // inscribed polyhedron: the error is the sagitta, h² / 8
        assert!(worst < 0.4 * last, "level {level}: {worst} after {last}");
        last = worst;
    }
    assert!(last < 2e-3, "{last}");
}

/// Invariant: a band cuts the distance and changes nothing inside it, and
/// any number of threads gives the same bits, tree included.
#[test]
fn the_band_and_the_threads_change_nothing() {
    let tris = icosphere([0.0; 3], 1.0, 6);
    assert!(tris.len() > 2 * (1 << 14), "enough for the parallel build");
    let s = Surface::new(&tris);
    let q = points(4000, -1.5, 1.5);
    let band = 0.1;
    let full = s.signed_distances(&q, None, 0);
    let banded = s.signed_distances(&q, Some(band), 0);
    for (f, b) in full.iter().zip(&banded) {
        assert_eq!(*b, f.clamp(-band, band));
    }
    let bits = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
    let one = Surface::indexed(s.vertices.clone(), s.triangles.clone(), 1);
    let want = (
        bits(one.signed_distances(&q, None, 1)),
        bits(one.winding_numbers(&q, 1)),
    );
    for threads in [2, 3, 8] {
        let t = Surface::indexed(s.vertices.clone(), s.triangles.clone(), threads);
        assert_eq!(t.bvh().order, one.bvh().order);
        assert_eq!(t.bvh().nodes.len(), one.bvh().nodes.len());
        assert_eq!(bits(t.signed_distances(&q, None, threads)), want.0);
        assert_eq!(bits(t.winding_numbers(&q, threads)), want.1);
    }
}

/// Invariant: a segment meets a surface where it does, to the last bit on
/// a cube, and an edge between two triangles counts once.
#[test]
fn crossings_find_the_exact_roots() {
    let s = Surface::new(&icosphere([0.0; 3], 1.0, 3));
    let c = s.crossings([-2.0, 0.013, 0.021], [2.0, 0.013, 0.021]);
    assert_eq!(c.len(), 2);
    assert!(c[0].entering && !c[1].entering);
    assert!(c[0].t < c[1].t);
    // the cube: a segment through an edge of two triangles (the side
    // diagonal) counts once, and the root is exact
    let s = Surface::new(&cube());
    let c = s.crossings([0.5, 0.5, -1.0], [0.5, 0.5, 0.5]);
    assert_eq!(c.len(), 1, "{c:?}");
    assert!(c[0].entering);
    assert_eq!(c[0].point[2], 0.0);
    let f = s
        .first_crossing([0.25, 0.5, 2.0], [0.25, 0.5, 0.5])
        .unwrap();
    assert!(f.entering);
    assert_eq!(f.point, [0.25, 0.5, 1.0]);
    assert_eq!(s.signed_distance([0.5, 0.5, 0.25]), -0.25);
    assert_eq!(s.signed_distance([0.5, 0.5, 1.5]), 0.5);
}
