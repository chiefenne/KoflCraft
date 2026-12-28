//! The cross field of the inside of a 2D part, the second way to lay its
//! blocks (requirements section 4h, PL-19), on made-up outlines.

use mesh_algorithms::block::cross_field::{End, Field, Options};
use mesh_algorithms::mesh2d::block_quads::{self, Inside};
use mesh_algorithms::mesh2d::{P2, field};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::cases;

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

/// Keeps: every test outline gets a field, because a rounding the field
/// does not resolve is a corner of it (`field::sharpened`): the fan the
/// wall layers leave at the step, the ends of the vanes, the trailing
/// edges and the noses. The field then has the lines of a hand blocking:
/// two lines from the corner of the step and no singular point (three
/// blocks); eight lines from four corners on the ring of the airfoil
/// (the H-grid); the same for each element of the wing, whose slat and
/// flap are smaller than the mesh of the field; four corners on each
/// vane of the channel, with one point of five blocks and one of three
/// left at its bend. Every line ends on a wall or at a point.
/// Breaks when: `field::of` hands the loops on as they are (four of the
/// six are refused: `without_its_corners_the_field_of_the_step_is_refused`),
/// a stretch gets a corner too few or too many (the points no longer add
/// up, or lines are missing), or a body with fewer than eight wall
/// points is refused (the wing).
/// No other test sees it: the tests of `sharpened` are on hand-made
/// loops, without the field; here the loops come from the wall layers.
#[test]
fn every_test_outline_gets_a_field_with_corners_at_its_tight_roundings() {
    let expected = [
        ("channel", 2, 48),
        ("cylinder in a duct", 4, 20),
        ("backward step", 0, 2),
        ("airfoil", 0, 8),
        ("plate with holes", 36, 180),
        ("three-element wing", 0, 24),
    ];
    for (name, outline, mesh_options) in cases() {
        let &(_, points, lines) = expected
            .iter()
            .find(|e| e.0 == name)
            .expect("an expectation for every outline");
        let inside = block_quads::inside(&outline, &mesh_options).expect("the inside");
        let field = field::of(&inside, &options()).unwrap_or_else(|why| panic!("{name}: {why}"));
        assert_eq!(field.singular.len(), points, "{name}: singular points");
        let traced = field.separatrices();
        assert_eq!(traced.len(), lines, "{name}: lines");
        assert!(
            traced.iter().all(|line| line.end != End::Open),
            "{name}: a line ends nowhere"
        );
        if name == "channel" {
            let mut index: Vec<i32> = field.singular.iter().map(|s| s.index).collect();
            index.sort_unstable();
            assert_eq!(index, vec![-1, 1], "{name}");
        }
    }
}

/// Keeps: a field whose singular points do not add up to what its walls
/// call for is refused with the reason, not handed on. The loop of the
/// backward step as the wall layers leave it, with the fan round the
/// corner of the step as a rounding of 1.4 mesh sizes in radius, calls
/// for one point of five blocks beside that rounding; the start of the
/// field does not find it, because it lies closer to the wall than the
/// mesh is fine.
/// Breaks when: the check of the sum is left out (a field with a point
/// too few comes back as if it were good).
/// No other test sees it: `field::of` no longer hands such a loop on,
/// and the refusal in the field's own tests is for a knife edge.
#[test]
fn without_its_corners_the_field_of_the_step_is_refused() {
    let (_, outline, mesh_options) = cases()
        .into_iter()
        .find(|case| case.0 == "backward step")
        .expect("the backward step");
    let inside = block_quads::inside(&outline, &mesh_options).expect("the inside");
    assert_eq!(inside.loops.len(), 1);
    let corners: Vec<usize> = (0..inside.sharp[0].len())
        .filter(|&i| inside.sharp[0][i])
        .collect();
    let why = match Field::with_holes(&inside.loops[0], &corners, &[], &[], &options()) {
        Ok(field) => panic!("a field with {} points", field.singular.len()),
        Err(why) => why,
    };
    assert!(
        why.contains("closer to a wall than its mesh resolves"),
        "{why}"
    );
}
