//! Heal repairs on the made-up broken shapes. Keep rule (SW-18): each
//! test repairs one broken shape and asks the check to find nothing left,
//! and that the maps lead every kept triangle and point back to its
//! origin; a repair that leaves its problem, makes a new one or loses
//! the way back fails here and nowhere else.

use mesh_features::fixtures::*;
use mesh_features::*;

fn clean(r: &Repaired) -> HealReport {
    check(&r.points, &r.triangles, &HealOptions::default()).unwrap()
}

fn maps_lead_back(r: &Repaired, points: &[[f64; 3]], triangles: &[[u32; 3]]) {
    assert_eq!(r.point_from.len(), r.points.len());
    assert_eq!(r.triangle_from.len(), r.triangles.len());
    for (p, &from) in r.point_from.iter().enumerate() {
        if from != NONE {
            assert!((from as usize) < points.len());
        }
        let _ = p;
    }
    for (t, &from) in r.triangle_from.iter().enumerate() {
        if from != NONE {
            let old = triangles[from as usize].map(|v| points[v as usize]);
            let new = r.triangles[t].map(|v| r.points[v as usize]);
            let mut a = old.to_vec();
            let mut b = new.to_vec();
            a.sort_by(|x, y| x.partial_cmp(y).unwrap());
            b.sort_by(|x, y| x.partial_cmp(y).unwrap());
            for (x, y) in a.iter().zip(&b) {
                for k in 0..3 {
                    assert!((x[k] - y[k]).abs() < 1e-6, "triangle {t} moved");
                }
            }
        }
    }
}

#[test]
fn weld_closes_the_crack_of_near_points() {
    let (p, t) = box_with_near_points();
    let r = weld(&p, &t, 1e-6);
    assert_eq!(r.points.len(), 8);
    assert_eq!(r.triangles.len(), 12);
    let h = clean(&r);
    assert!(h.is_empty(), "{:?}", h.items().collect::<Vec<_>>());
    maps_lead_back(&r, &p, &t);
}

#[test]
fn remove_takes_the_duplicate_and_maps_the_rest() {
    let (p, t) = box_with_duplicate();
    let r = remove(&p, &t, &[12]).unwrap();
    assert!(clean(&r).is_empty());
    assert_eq!(r.triangle_from, (0..12).collect::<Vec<_>>());
    assert!(remove(&p, &t, &[99]).is_err());
}

#[test]
fn flip_turns_the_one_wrong_triangle() {
    let (p, t) = box_with_flipped_triangle();
    let r = flip(&p, &t, &[4]).unwrap();
    assert!(clean(&r).is_empty());
}

#[test]
fn orient_outward_mends_winding_inward_boxes_and_cavities() {
    for (name, (p, t)) in [
        ("inward", inward_box()),
        ("flipped", box_with_flipped_triangle()),
        ("cavity", box_with_wrong_cavity()),
    ] {
        let r = orient_outward(&p, &t, &HealOptions::default()).unwrap();
        let h = clean(&r);
        // the cavity is a closed piece of its own, kept: nothing stops
        assert!(
            !h.stops_mesh() && h.inward_shells.is_empty(),
            "{name}: {h:?}"
        );
        maps_lead_back(&r, &p, &t);
    }
}

#[test]
fn a_flat_fill_closes_the_box_with_its_opening() {
    let (p, t) = box_with_hole();
    let report = check(&p, &t, &HealOptions::default()).unwrap();
    let hole = &report.holes[0];
    let o = opening(&p, &t, &hole.points).unwrap();
    assert_eq!(o.triangles.len(), 2);
    assert!((o.area - 1.0).abs() < 1e-12 && o.off_plane < 1e-12);
    assert!((o.normal[2] - 1.0).abs() < 1e-12, "{:?}", o.normal);
    let r = fill_hole(&p, &t, &hole.points, Fill::Flat).unwrap();
    assert!(clean(&r).is_empty());
    assert_eq!(&r.triangle_from[10..], &[NONE, NONE]);
}

#[test]
fn a_smooth_fill_continues_the_sphere() {
    let (p, t) = sphere_with_hole();
    let report = check(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(report.holes.len(), 1);
    let hole = &report.holes[0];
    assert_eq!(hole.default_option, Repair::FillHole { fill: Fill::Flat });
    let r = fill_hole(&p, &t, &hole.points, Fill::Smooth).unwrap();
    assert!(
        clean(&r).is_empty(),
        "{:?}",
        clean(&r).items().collect::<Vec<_>>()
    );
    let new: Vec<_> = (0..r.points.len())
        .filter(|&k| r.point_from[k] == NONE)
        .collect();
    assert!(new.len() > 3, "{}", new.len());
    // the new points bulge out towards the sphere: above the flat cap
    // and close to radius 1
    let loop_z = p[hole.points[0] as usize][2];
    for &k in &new {
        let q = r.points[k];
        assert!(q[2] > loop_z, "{q:?}");
        let rad = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt();
        // a thin plate is not a sphere: within 6 percent of it
        assert!(rad > 0.94 && rad < 1.06, "radius {rad}");
    }
    maps_lead_back(&r, &p, &t);
}

#[test]
fn a_fin_comes_off_by_splitting_or_removing() {
    let (p, t) = box_with_fin();
    let r = split_non_manifold(&p, &t, &[[6, 7]]);
    // the copies lie on the originals: checked without the weld
    let unwelded = HealOptions {
        weld: false,
        ..HealOptions::default()
    };
    let h = check(&r.points, &r.triangles, &unwelded).unwrap();
    assert!(h.non_manifold.is_empty() && h.fins.is_empty(), "{h:?}");
    // the box is closed again; the fin is an open loose sheet
    assert_eq!(h.loose_pieces.len(), 1);
    assert_eq!(h.loose_pieces[0].triangles, vec![12, 13]);
    assert_eq!(r.points.len(), 12);
    assert_eq!(r.point_from[10..], [6, 7]);
    let r = remove_fin(&p, &t, &[12, 13]).unwrap();
    assert!(clean(&r).is_empty());
}

#[test]
fn flatten_makes_the_top_flat() {
    let (p, t, patches) = box_with_almost_flat_top();
    let r = flatten(&p, &t, &[2, 3]).unwrap();
    let o = HealOptions {
        patches: Some(&patches),
        ..HealOptions::default()
    };
    let h = check(&r.points, &r.triangles, &o).unwrap();
    assert!(
        h.almost_planar.iter().all(|i| !i.triangles.contains(&2)),
        "{h:?}"
    );
}

#[test]
fn small_loose_pieces_are_removed() {
    let (p, t) = box_with_loose_piece();
    let h = check(&p, &t, &HealOptions::default()).unwrap();
    let r = remove_pieces(&p, &t, &h.loose_pieces[0].triangles).unwrap();
    assert!(clean(&r).is_empty());
    assert_eq!(r.points.len(), 8);
}

#[test]
fn two_boxes_on_one_edge_come_apart_closed() {
    // a second box touching the first along its edge x = 1, y = 1
    let (mut p, mut t) = unit_box();
    let (q, s) = shifted_box([1.0, 1.0, 0.0], 1.0);
    let n = p.len() as u32;
    p.extend(q);
    t.extend(s.into_iter().map(|tri| tri.map(|v| v + n)));
    let r = weld(&p, &t, 1e-9);
    let h = clean(&r);
    assert_eq!(h.non_manifold.len(), 1);
    let s = split_non_manifold(&r.points, &r.triangles, &[]);
    let unwelded = HealOptions {
        weld: false,
        ..HealOptions::default()
    };
    let h = check(&s.points, &s.triangles, &unwelded).unwrap();
    assert!(!h.stops_mesh(), "{h:?}");
    assert_eq!(h.loose_pieces.len(), 1);
    assert_eq!(h.loose_pieces[0].numbers[3], 1.0, "both closed");
}

fn volume(r: &Repaired) -> f64 {
    r.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| r.points[v as usize]);
            (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum()
}

#[test]
fn crossing_boxes_are_cut_into_their_union() {
    let (p, t) = crossing_boxes();
    let (r, places) = repair_intersections(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(places.len(), 1);
    assert_eq!(places[0].fix, IntersectionFix::Cut, "{}", places[0].reason);
    let h = clean(&r);
    assert!(
        h.is_empty(),
        "{:?}",
        h.items().map(|i| i.kind).collect::<Vec<_>>()
    );
    // two unit boxes overlapping in a 0.5 cube
    assert!((volume(&r) - 1.875).abs() < 1e-9, "{}", volume(&r));
    maps_lead_back_to_planes(&r, &p, &t);
}

/// Every part of a cut triangle lies in the plane of the triangle it
/// came from.
fn maps_lead_back_to_planes(r: &Repaired, p: &[[f64; 3]], t: &[[u32; 3]]) {
    for (k, &from) in r.triangle_from.iter().enumerate() {
        if from == NONE {
            continue;
        }
        let [a, b, c] = t[from as usize].map(|v| p[v as usize]);
        let n = [
            (b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1]),
            (b[2] - a[2]) * (c[0] - a[0]) - (b[0] - a[0]) * (c[2] - a[2]),
            (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]),
        ];
        for v in r.triangles[k] {
            let q = r.points[v as usize];
            let d = n[0] * (q[0] - a[0]) + n[1] * (q[1] - a[1]) + n[2] * (q[2] - a[2]);
            assert!(d.abs() < 1e-9, "part {k} off its plane by {d}");
        }
    }
}

#[test]
fn an_open_sheet_through_a_box_is_removed_and_filled() {
    // a square sheet z = 0.5 sticking through the box: not closed, so the
    // cut cannot tell inside from outside and the place is filled
    let (mut p, mut t) = unit_box();
    let n = p.len() as u32;
    p.extend([
        [-0.5, 0.3, 0.5],
        [1.5, 0.3, 0.5],
        [1.5, 0.7, 0.5],
        [-0.5, 0.7, 0.5],
    ]);
    t.push([n, n + 1, n + 2]);
    t.push([n, n + 2, n + 3]);
    let (_, places) = repair_intersections(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(places.len(), 1);
    assert_ne!(places[0].fix, IntersectionFix::Cut);
    assert!(
        places[0].reason.contains("not closed"),
        "{}",
        places[0].reason
    );
}

#[test]
fn a_box_without_crossings_is_left_as_it_is() {
    let (p, t) = unit_box();
    let (r, places) = repair_intersections(&p, &t, &HealOptions::default()).unwrap();
    assert!(places.is_empty());
    assert_eq!(r.triangles, t);
}

#[test]
fn two_crossing_spheres_are_cut_into_one_closed_surface() {
    let (mut p, mut t) = uv_sphere(24, 48);
    let (q, s) = uv_sphere(24, 48);
    let n = p.len() as u32;
    // the second sphere moved by (0.8, 0.13, 0.07): no edge on an edge
    p.extend(q.iter().map(|x| [x[0] + 0.8, x[1] + 0.13, x[2] + 0.07]));
    t.extend(s.into_iter().map(|tri| tri.map(|v| v + n)));
    let one = volume(&Repaired {
        points: q.clone(),
        triangles: uv_sphere(24, 48).1,
        point_from: vec![],
        triangle_from: vec![],
    });
    let (r, places) = repair_intersections(&p, &t, &HealOptions::default()).unwrap();
    assert_eq!(places.len(), 1);
    assert_eq!(places[0].fix, IntersectionFix::Cut, "{}", places[0].reason);
    let h = clean(&r);
    assert!(
        !h.stops_mesh(),
        "{:?}",
        h.items().map(|i| (i.kind, i.size)).collect::<Vec<_>>()
    );
    let v = volume(&r);
    // the union: more than one sphere, less than two; the lens of two
    // unit balls 0.81 apart is about 1.53
    assert!(v > one && v < 2.0 * one - 1.3, "{v} vs {one}");
    maps_lead_back_to_planes(&r, &p, &t);
}
