//! The exact triangle test, and heights over a plane.

mod common;
use common::icosphere;
use mesh_query::meet::{degenerate, heights};
use mesh_query::{Surface, Triangle};

/// Invariant: whether two triangles meet is decided exactly, for corners
/// on faces, edges on edges, overlaps in one plane and shared corners and
/// edges.
#[test]
fn degenerate_contacts_are_exact() {
    let base: Triangle = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let pair = |b: Triangle| Surface::new(&[base, b]).meeting_pairs(|_| false, 0).len();
    // a corner exactly on the face
    assert_eq!(
        pair([[0.25, 0.25, 0.0], [0.3, 0.2, 1.0], [0.2, 0.3, 1.0]]),
        1
    );
    // a corner a hair above the face (1e-300 is exact in binary64)
    assert_eq!(
        pair([[0.25, 0.25, 1e-300], [0.3, 0.2, 1.0], [0.2, 0.3, 1.0]]),
        0
    );
    // coplanar overlap
    assert_eq!(pair([[0.2, 0.2, 0.0], [2.0, 0.2, 0.0], [0.2, 2.0, 0.0]]), 1);
    // coplanar, apart
    assert_eq!(pair([[1.0, 1.0, 0.0], [2.0, 1.0, 0.0], [1.0, 2.0, 0.0]]), 0);
    // an edge exactly through the edge of the other
    assert_eq!(
        pair([[0.5, -1.0, 0.0], [0.5, 1.0, 0.0], [0.5, 0.0, 1.0]]),
        1
    );
    // shared edge, folded onto each other
    assert_eq!(pair([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.1, 0.1, 0.0]]), 1);
    // shared edge, a proper neighbour
    assert_eq!(pair([[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]), 0);
    // shared corner, the other triangle pierces this one
    assert_eq!(
        pair([[0.0, 0.0, 0.0], [0.5, 0.3, -1.0], [0.3, 0.5, 1.0]]),
        1
    );
    // shared corner only
    assert_eq!(
        pair([[0.0, 0.0, 0.0], [-1.0, 0.0, 1.0], [0.0, -1.0, 1.0]]),
        0
    );
}

/// Invariant: a clean surface has no meeting pairs, and those of two
/// crossing spheres are the pairs a test of every pair finds.
#[test]
fn the_tree_finds_every_pair() {
    let one = icosphere([0.0; 3], 1.0, 2);
    assert!(Surface::new(&one).meeting_pairs(|_| false, 0).is_empty());
    let mut two = one.clone();
    two.extend(icosphere([1.2, 0.1, 0.05], 1.0, 2));
    let s = Surface::new(&two);
    let mut want = Vec::new();
    for i in 0..s.len() {
        for j in i + 1..s.len() {
            let (a, b) = (s.corners(i), s.corners(j));
            if mesh_query::meet::meet(&a, s.triangles[i], &b, s.triangles[j]) {
                want.push([i, j]);
            }
        }
    }
    assert!(!want.is_empty());
    assert_eq!(s.meeting_pairs(|_| false, 0), want);
    assert_eq!(s.meeting_pairs(|_| false, 1), want);
}

/// Invariant: the height of a point over the plane of a needle is right.
/// The needle here is 1 long and 1e-12 wide in a tilted plane far from the
/// origin; the rounded normal misses heights by more than half.
#[test]
fn heights_over_a_needle_are_right() {
    // the plane x + y + z = 3 in numbers a binary fraction holds exactly
    let h = 2f64.powi(-40);
    let t: Triangle = [[1.0, 1.0, 1.0], [2.0, 0.0, 1.0], [1.5 + h, 0.5, 1.0 - h]];
    let off = 2f64.powi(-20);
    let p = [
        [1.0 + off, 1.0 + off, 1.0 + off],
        [0.0, 0.0, 3.0],
        [5.0 - off, -1.0 - off, -1.0 - off],
    ];
    let n = heights(&t, &p).unwrap();
    // the normal (1, 1, 1) or its opposite
    let side = n[0].signum();
    let want = off * 3f64.sqrt();
    assert!((side * n[0] / want - 1.0).abs() < 1e-3, "{n:?}");
    assert_eq!(n[1], 0.0);
    assert!((side * n[2] / want + 1.0).abs() < 1e-3, "{n:?}");
    // a round triangle takes the short way
    let t: Triangle = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    assert_eq!(heights(&t, &[[9.0, 9.0, 2.0]; 3]), Some([2.0; 3]));
    // on one line there is no plane
    let t: Triangle = [[0.0; 3], [1.0, 1.0, 0.0], [2.0, 2.0, 0.0]];
    assert!(degenerate(&t) && heights(&t, &[[0.0; 3]; 3]).is_none());
}
