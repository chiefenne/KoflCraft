//! The cross field of the inside of a 2D part, the second way to lay its
//! blocks (requirements section 4h, PL-19), on made-up outlines.

use mesh_algorithms::block::cross_field::Options;
use mesh_algorithms::mesh2d::block_quads::{self, Inside};
use mesh_algorithms::mesh2d::{P2, field};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::cases;

/// The outlines whose field is not resolved yet: its singular points lie
/// closer to a wall than the mesh of the field is fine (beside the
/// rounding the wall layers leave at a step, at the ends of thin bodies).
const NOT_YET: [&str; 4] = ["channel", "backward step", "airfoil", "three-element wing"];

fn options() -> Options {
    Options {
        wall_points: 400,
        ..Options::default()
    }
}

fn distance(a: P2, b: P2) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt()
}

/// Keeps: the inside of a part gets one field for all its loops, the
/// outline and every body in the flow, and that field has four singular
/// points of index −1 for each round body (4 (1 − bodies) less the four
/// corners of the outline). Round the cylinder in the duct each of them
/// is off the ring of the body by less than a third of the ring's
/// radius, where the theory has them (0.13 radii off the ring of a body
/// in a wide section); between the holes of the plate, which lie close
/// together, they are shared out unevenly and only counted.
/// Breaks when: `field::of` leaves the bodies out (no point is called
/// for and none is found), leaves the corners of the outline out (four
/// more points are called for), takes another loop than the largest for
/// the outline (the mesh of the field cannot be made), or when
/// `block_quads::inside` hands on other loops than the rings of the wall
/// layers leave.
/// No other test sees it: the tests of the field itself give it its
/// outline and holes by hand; here they come from the wall layers of a
/// part, through `block_quads::inside` and `field::of`.
#[test]
fn the_inside_of_a_part_gets_one_field_for_its_outline_and_its_bodies() {
    for name in ["cylinder in a duct", "plate with holes"] {
        let (_, outline, mesh_options) = cases()
            .into_iter()
            .find(|case| case.0 == name)
            .expect("a test outline of this name");
        let inside = block_quads::inside(&outline, &mesh_options).expect("the inside");
        let bodies = inside.loops.len() - 1;
        assert_eq!(bodies, outline.loops.len() - 1, "{name}: a loop per body");
        let field = field::of(&inside, &options()).expect("the field");
        assert_eq!(field.holes(), bodies, "{name}");
        assert_eq!(field.singular.len(), 4 * bodies, "{name}");
        assert!(field.singular.iter().all(|s| s.index == -1), "{name}");
        if bodies > 1 {
            continue;
        }
        // the ring of the body, as the field has it
        let ring = field.outline().lap(1);
        let n = ring.len() as f64;
        let centre = ring
            .iter()
            .fold([0.0, 0.0], |c, p| [c[0] + p[0] / n, c[1] + p[1] / n]);
        let radius = ring.iter().map(|&p| distance(p, centre)).sum::<f64>() / n;
        for s in &field.singular {
            let off = (distance(s.at, centre) - radius) / radius;
            assert!(
                off > 0.0 && off < 1.0 / 3.0,
                "{name}: a point {off:.3} radii off the ring of the body"
            );
        }
    }
}

/// Keeps: the corners of a body are corners of its field, and the loops
/// of the inside may come in any order: a square body in a square
/// section needs no singular point at all (the four corners of the body
/// take the turn the field makes round it).
/// Breaks when: `field::of` hands on the body without its corners (four
/// points are called for and none is found: refused), or takes the first
/// loop for the outline (the body is given first here).
/// No other test sees it: the bodies of the test outlines the field can
/// resolve are round, and their outline comes first.
#[test]
fn the_corners_of_a_body_are_corners_of_its_field() {
    let inside = Inside {
        loops: vec![
            // the body, the section on its left
            vec![[-0.5, -0.5], [-0.5, 0.5], [0.5, 0.5], [0.5, -0.5]],
            vec![[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0]],
        ],
        sharp: vec![vec![true; 4], vec![true; 4]],
    };
    let field = field::of(&inside, &Options::default()).expect("the field");
    assert_eq!(field.holes(), 1);
    assert!(field.singular.is_empty(), "{:?}", field.singular);
}

/// Keeps: a field whose singular points do not add up to what its walls
/// call for is refused with the reason, not handed on as a layout: on
/// the outlines of `NOT_YET` the start of the field misses points that
/// lie closer to a wall than its mesh is fine. The list is the state of
/// the second layout: an outline leaves it when its field is resolved.
/// Breaks when: the check of the sum is left out (a field with too few
/// points comes back as if it were good), or a change resolves one of
/// these outlines (then take it off the list and measure it in
/// `examples/mesh2d_cross_field.rs`).
/// No other test sees it: the refusal of the field's own tests is for a
/// knife edge of one outline, without wall layers and without bodies.
#[test]
fn a_field_that_misses_points_at_the_walls_is_refused() {
    for (name, outline, mesh_options) in cases() {
        if !NOT_YET.contains(&name) {
            continue;
        }
        let inside = block_quads::inside(&outline, &mesh_options).expect("the inside");
        match field::of(&inside, &options()) {
            Ok(field) => panic!(
                "{name}: resolved with {} points; take it off the list",
                field.singular.len()
            ),
            Err(why) => assert!(
                why.contains("closer to a wall than its mesh resolves"),
                "{name}: {why}"
            ),
        }
    }
}
