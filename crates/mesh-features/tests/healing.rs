//! The healing chain on the made-up broken shapes. Keep rule (SW-18):
//! the single repairs are tested in `repair.rs`; here the order, the log
//! and the way back to the input's triangles are: a safe repair that
//! changes a shape, an order that mends one thing by breaking another, or
//! a patch lost on the way fails here and nowhere else.

use mesh_features::fixtures::*;
use mesh_features::*;

fn stl_soup((p, t): &(Vec<[f64; 3]>, Vec<[u32; 3]>)) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
    // three corners a facet, as an STL gives them
    let points = t.iter().flatten().map(|&v| p[v as usize]).collect();
    let triangles = (0..t.len() as u32)
        .map(|k| [3 * k, 3 * k + 1, 3 * k + 2])
        .collect();
    (points, triangles)
}

fn volume(h: &Healing) -> f64 {
    h.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| h.points[v as usize]);
            (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum()
}

/// What the safe repairs mend and what they must leave for a person.
#[test]
fn safe_repairs_mend_without_changing_the_shape() {
    let o = HealOptions::default();
    for (name, soup) in all() {
        let (p, t) = stl_soup(&soup);
        let mut h = Healing::new(&p, &t).unwrap();
        h.safe(&o).unwrap();
        let r = h.check(&o).unwrap();
        let left = match name {
            "box-with-hole" | "sphere-with-hole" => !r.holes.is_empty(),
            "box-with-fin" => !r.fins.is_empty(),
            "crossing-boxes" => !r.self_intersections.is_empty(),
            "box-with-loose-piece" => r.loose_pieces.len() == 1 && !r.stops_mesh(),
            // the cavity is a piece of its own, now wound the right way
            "box-with-wrong-cavity" => r.loose_pieces.len() == 1 && !r.stops_mesh(),
            _ => r.is_empty(),
        };
        assert!(
            left,
            "{name}: {:?}",
            r.items().map(|i| i.words()).collect::<Vec<_>>()
        );
        // a second run finds nothing more to do
        assert_eq!(h.safe(&o).unwrap(), 0, "{name}");
    }
}

#[test]
fn all_default_repairs_leave_nothing_that_stops_the_mesh() {
    let o = HealOptions::default();
    for (name, soup) in all() {
        let (p, t) = stl_soup(&soup);
        let mut h = Healing::new(&p, &t).unwrap();
        h.all(&o).unwrap();
        let r = h.check(&o).unwrap();
        assert!(
            !r.stops_mesh(),
            "{name}: {:?}",
            r.items().map(|i| i.words()).collect::<Vec<_>>()
        );
        assert!(volume(&h) > 0.0, "{name}");
        assert_eq!(h.source.len(), h.triangles.len());
        assert!(
            h.log
                .entries
                .iter()
                .enumerate()
                .all(|(i, e)| e.step as usize == i + 1 && !e.by_hand)
        );
    }
}

/// A corner on another triangle's edge makes a flat triangle; taking it
/// out by its triangle alone would leave a slit.
#[test]
fn a_flat_triangle_goes_without_opening_the_box() {
    let (mut p, mut t) = unit_box();
    // split the edge of triangle 0 at its middle, and fill the step with
    // a triangle that has no area
    let [a, b, c] = t[0];
    let m = p.len() as u32;
    let mid: [f64; 3] = std::array::from_fn(|k| 0.5 * (p[a as usize][k] + p[b as usize][k]));
    p.push(mid);
    t[0] = [a, m, c];
    t.push([m, b, c]);
    t.push([a, b, m]);
    let o = HealOptions::default();
    let before = check(&p, &t, &o).unwrap();
    assert_eq!(before.zero_area.len(), 1);
    assert!(before.holes.is_empty() && !before.stops_mesh());

    let mut h = Healing::new(&p, &t).unwrap();
    assert_eq!(h.safe(&o).unwrap(), 1);
    let r = h.check(&o).unwrap();
    assert!(
        r.is_empty(),
        "{:?}",
        r.items().map(|i| i.words()).collect::<Vec<_>>()
    );
    assert!((volume(&h) - 1.0).abs() < 1e-12);
    // removing it alone does open the surface: that is why
    let hole = remove(&p, &t, &[13]).unwrap();
    assert!(
        !check(&hole.points, &hole.triangles, &o)
            .unwrap()
            .holes
            .is_empty()
    );
}

#[test]
fn patches_follow_the_triangles_and_openings_get_their_own() {
    let o = HealOptions::default();
    let (p, t) = box_with_hole();
    let mut h = Healing::new(&p, &t).unwrap();
    let hole = h.check(&o).unwrap().holes[0].clone();
    assert_eq!(
        hole.choices(),
        [
            Repair::FillHole { fill: Fill::Flat },
            Repair::FillHole { fill: Fill::Smooth }
        ]
    );
    h.apply(&[hole.number], None, true, &o).unwrap();
    assert_eq!(h.openings(), 1);
    let input: Vec<u32> = (0..t.len() as u32).map(|k| k % 3).collect();
    let patches = h.patches(&input, 7);
    assert_eq!(patches[..t.len()], input[..]);
    assert!(patches[t.len()..].iter().all(|&k| k == 7));
    assert!(h.log.entries[0].by_hand);

    // filled as wall, the triangles join a patch beside them
    let mut h = Healing::new(&p, &t).unwrap();
    let smooth = Repair::FillHole { fill: Fill::Smooth };
    h.apply(&[hole.number], Some(smooth), true, &o).unwrap();
    assert_eq!(h.openings(), 0);
    assert!(h.patches(&input, 7).iter().all(|&k| k < 3));
}

#[test]
fn a_wrong_choice_is_refused_and_changes_nothing() {
    let o = HealOptions::default();
    let (p, t) = box_with_hole();
    let mut h = Healing::new(&p, &t).unwrap();
    let was = h.triangles.clone();
    assert_eq!(
        h.apply(&[99], None, true, &o),
        Err(HealingError::NoItem(99))
    );
    assert!(matches!(
        h.apply(&[1], Some(Repair::Flip), true, &o),
        Err(HealingError::NotFor { .. })
    ));
    assert_eq!(h.triangles, was);
    assert!(h.log.entries.is_empty());
}
