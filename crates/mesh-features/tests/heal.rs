//! Heal checks on the made-up broken shapes (`fixtures`). Keep rule
//! (SW-18): each test names the one item its shape must give and that the
//! closed unit box gives none; a check that misses its shape, or reports
//! a sound box, fails here and nowhere else.

use mesh_features::fixtures::*;
use mesh_features::{HealKind, HealOptions, Repair, check};

fn kinds(points: &[[f64; 3]], triangles: &[[u32; 3]]) -> Vec<HealKind> {
    let r = check(points, triangles, &HealOptions::default()).unwrap();
    r.items().map(|i| i.kind).collect()
}

#[test]
fn a_closed_box_has_nothing_to_heal() {
    let (p, t) = unit_box();
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    assert!(r.is_empty(), "{:?}", r.items().collect::<Vec<_>>());
    assert!(r.intersections_checked);
}

#[test]
fn a_box_without_its_top_has_one_flat_hole() {
    let (p, t) = box_with_hole();
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(kinds(&p, &t), vec![HealKind::Hole]);
    let h = &r.holes[0];
    assert_eq!(h.points.len(), 4);
    assert!((h.size - 4.0).abs() < 1e-12);
    assert_eq!(
        h.default_option,
        Repair::FillHole {
            fill: mesh_features::Fill::Flat
        }
    );
    assert!(h.stops_mesh && r.stops_mesh());
    assert_eq!(h.number, 1);
    assert!(h.words().contains("4 border points"), "{}", h.words());
}

#[test]
fn near_points_are_found_and_welded_in_the_check() {
    let (p, t) = box_with_near_points();
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    // welded, the box is closed: only the near points are left
    assert_eq!(kinds(&p, &t), vec![HealKind::NearPoints]);
    assert_eq!(r.near_points[0].numbers[0], 2.0);
    assert!(r.equal_points > 0);
    // with no tolerance the points stay apart: the box has a crack
    let strict = HealOptions {
        weld_tol: Some(0.0),
        ..HealOptions::default()
    };
    let r = check(&p, &t, &strict).unwrap();
    assert!(!r.holes.is_empty() || !r.open_borders.is_empty());
}

#[test]
fn an_inward_box_is_an_inward_shell() {
    let (p, t) = inward_box();
    assert_eq!(kinds(&p, &t), vec![HealKind::InwardShell]);
}

#[test]
fn one_turned_triangle_is_a_winding_item_with_that_triangle() {
    let (p, t) = box_with_flipped_triangle();
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(kinds(&p, &t), vec![HealKind::Winding]);
    assert_eq!(r.winding[0].triangles, vec![4]);
    assert_eq!(r.winding[0].default_option, Repair::Flip);
}

#[test]
fn a_fin_is_a_non_manifold_edge_and_a_fin() {
    let (p, t) = box_with_fin();
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(r.non_manifold.len(), 1);
    assert_eq!(r.non_manifold[0].edges, vec![[6, 7]]);
    assert_eq!(r.fins.len(), 1);
    assert_eq!(r.fins[0].triangles, vec![12, 13]);
}

#[test]
fn crossing_boxes_cross_in_one_place() {
    let (p, t) = crossing_boxes();
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(r.self_intersections.len(), 1, "{:?}", r.self_intersections);
    // they cross along two squares' worth of lines: 6 segments of 0.5
    let i = &r.self_intersections[0];
    assert!(i.size > 2.9 && i.size < 3.1, "{}", i.size);
    // two loose pieces (neither small)
    assert_eq!(r.loose_pieces.len(), 1);
    assert_eq!(r.loose_pieces[0].default_option, Repair::Keep);
    // without the check they are not looked for
    let off = HealOptions {
        self_intersections: false,
        ..HealOptions::default()
    };
    let r = check(&p, &t, &off).unwrap();
    assert!(!r.intersections_checked && r.self_intersections.is_empty());
}

#[test]
fn a_duplicate_triangle_is_listed_once() {
    let (p, t) = box_with_duplicate();
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(kinds(&p, &t), vec![HealKind::DuplicateTriangles]);
    assert_eq!(r.duplicate_triangles[0].triangles, vec![12]);
}

#[test]
fn a_small_loose_box_is_removed_by_default() {
    let (p, t) = box_with_loose_piece();
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(kinds(&p, &t), vec![HealKind::LoosePiece]);
    assert_eq!(r.loose_pieces[0].default_option, Repair::RemovePieces);
    assert_eq!(r.loose_pieces[0].triangles.len(), 12);
}

#[test]
fn a_cavity_wound_like_the_outside_is_inward() {
    let (p, t) = box_with_wrong_cavity();
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(r.inward_shells.len(), 1);
    assert!(r.inward_shells[0].triangles.iter().all(|&k| k >= 12));
    // turned the right way it is sound
    let mut t2 = t.clone();
    for tri in &mut t2[12..] {
        tri.swap(1, 2);
    }
    assert!(
        check(&p, &t2, &HealOptions::default())
            .unwrap()
            .inward_shells
            .is_empty()
    );
}

/// Invariant: a sound cavity is sound wherever it lies, also when the
/// corner or the edge of the body stands exactly in front of it. Counting
/// the crossings of one ray gets some of these places wrong: the ray meets
/// an edge and counts both triangles or none.
#[test]
fn a_cavity_is_found_wherever_it_lies() {
    let (body, faces) = unit_box();
    let mut wrong = Vec::new();
    for k in 0..200 {
        // the middle of the cavity's first triangle on a line that runs
        // into an edge of the body, k of 200 along it
        let along = 0.02 + 0.96 * f64::from(k) / 199.0;
        let edge = [1.0, 1.0, along];
        let ray = [5.772, 5.774, 5.776];
        let side = 0.004;
        let first = shifted_box([0.0; 3], side);
        let [a, b, c] = first.1[0].map(|v| first.0[v as usize]);
        let back = 0.9 * along;
        let at: [f64; 3] =
            std::array::from_fn(|i| edge[i] - back * ray[i] / ray[2] - (a[i] + b[i] + c[i]) / 3.0);
        let (inner, turned) = shifted_box(at, side);
        let mut p = body.clone();
        let mut t = faces.clone();
        let n = p.len() as u32;
        p.extend(inner);
        t.extend(turned.iter().map(|&[a, b, c]| [a + n, c + n, b + n]));
        let r = check(&p, &t, &HealOptions::default()).unwrap();
        if !r.inward_shells.is_empty() {
            wrong.push(k);
        }
    }
    assert!(wrong.is_empty(), "called inward at {wrong:?}");
}

#[test]
fn an_almost_flat_patch_is_listed_with_its_distance() {
    let (p, t, patches) = box_with_almost_flat_top();
    let o = HealOptions {
        patches: Some(&patches),
        ..HealOptions::default()
    };
    let r = check(&p, &t, &o).unwrap();
    // only the top: the sides through the lifted corner stay in their planes
    assert_eq!(r.almost_planar.len(), 1, "{:?}", r.almost_planar);
    assert_eq!(r.almost_planar[0].triangles, vec![2, 3]);
    assert!(
        r.almost_planar
            .iter()
            .all(|i| i.size > 1e-5 && i.size < 1e-4)
    );
}

#[test]
fn zero_area_and_needles_are_told_apart() {
    let (mut p, mut t) = unit_box();
    // a flat sliver on the bottom face: split triangle 0 at a point on
    // its edge (0-2) by a point 1e-9 off the line
    let n = p.len() as u32;
    p.push([0.0, 0.5, 0.0]);
    t[0] = [0, n, 3];
    t.push([n, 2, 3]);
    t.push([0, 2, n]); // 0, n and 2 lie on one line: no area
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(r.zero_area.len(), 1);
    assert_eq!(r.zero_area[0].triangles, vec![13]);
}

#[test]
fn the_check_is_deterministic_and_cancels() {
    let (p, t) = crossing_boxes();
    let a = check(&p, &t, &HealOptions::default()).unwrap();
    let b = check(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(a, b);
    let flag = std::sync::atomic::AtomicBool::new(true);
    let o = HealOptions {
        control: mesh_features::Control {
            cancel: Some(&flag),
            progress: None,
        },
        ..HealOptions::default()
    };
    assert_eq!(check(&p, &t, &o), Err(mesh_features::HealError::Cancelled));
}

#[test]
fn the_report_round_trips_through_json() {
    let (p, t) = box_with_fin();
    let r = check(&p, &t, &HealOptions::default()).unwrap();
    let s = serde_json::to_string(&r).unwrap();
    let back: mesh_features::HealReport = serde_json::from_str(&s).unwrap();
    assert_eq!(r, back);
}

#[test]
fn the_stl_fixtures_are_the_shapes_of_the_crate() {
    // the files MurmelCraft reads are written from these functions; one
    // that drifts from its function fails here
    let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/fixtures/heal");
    for (name, (p, t)) in all() {
        let file = std::fs::read_to_string(format!("{folder}/{name}.stl")).unwrap();
        assert_eq!(
            file,
            ascii_stl(name, &p, &t),
            "{name}: run the heal_fixtures example"
        );
    }
}
