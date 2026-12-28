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

/// The wall points of a field that are corners put there for a point
/// where five blocks meet.
fn corners_on_walls(field: &Field) -> Vec<usize> {
    let o = field.outline();
    (0..o.points.len())
        .filter(|&i| o.rounded[i] == Some(-1))
        .collect()
}

/// Keeps: the inside of a part gets one field for all its loops, the
/// outline and every body in the flow, and that field calls for four
/// places where five blocks meet for each round body (4 (1 − bodies)
/// less the four corners of the outline). A cell has no room between
/// such a place and the ring of the body (the theory has it 0.13 radii
/// off the ring of a body in a wide section), so it is a corner on the
/// ring: the cylinder in the duct has no point in the flow and four
/// corners on its ring, one in every quarter of it, within 25° of the
/// diagonal. On the plate the places are shared out unevenly between
/// the holes, which lie close together, and are only counted.
/// Breaks when: `field::of` leaves the bodies out (no place is called
/// for), leaves the corners of the outline out (four more are called
/// for), takes another loop than the largest for the outline (the mesh
/// of the field cannot be made), leaves the points beside the ring in
/// the flow or puts their corners on the outline, or when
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
        let on_walls = corners_on_walls(&field);
        assert!(field.singular.iter().all(|s| s.index == -1), "{name}");
        assert_eq!(field.singular.len() + on_walls.len(), 4 * bodies, "{name}");
        if bodies > 1 {
            continue;
        }
        assert!(field.singular.is_empty(), "{name}: {:?}", field.singular);
        // the ring of the body, as the field has it
        let o = field.outline();
        let ring = o.lap(1);
        let n = ring.len() as f64;
        let centre = ring
            .iter()
            .fold([0.0, 0.0], |c, p| [c[0] + p[0] / n, c[1] + p[1] / n]);
        let mut quarters = Vec::new();
        for &i in &on_walls {
            assert_eq!(o.loop_of(i), 1, "{name}: a corner on the outline");
            let p = o.points[i];
            let angle = (p[1] - centre[1]).atan2(p[0] - centre[0]).to_degrees();
            let off = (angle.rem_euclid(90.0) - 45.0).abs();
            assert!(off < 25.0, "{name}: a corner {off:.0}° off the diagonal");
            quarters.push(angle.rem_euclid(360.0).div_euclid(90.0) as usize);
        }
        quarters.sort_unstable();
        assert_eq!(quarters, vec![0, 1, 2, 3], "{name}");
    }
}

/// Keeps: whether the places beside a round body are corners on its
/// ring is decided by the cells there. Round a body of radius 1 in a
/// square of 4 the field has its four points a tenth to a third of the
/// radius off the ring. Where the ring is cut in 16 edges (cells of
/// 0.39) no cell has room between, and the four are corners on the
/// ring, with two lines each; where it is cut in 96 (cells of 0.065)
/// they stay in the flow, with five lines each.
/// Breaks when: the points are taken onto the wall whatever the cells
/// are, or never; the length of a cell is taken from the outline (4
/// here) or from the mesh of the field.
/// No other test sees it: the test outlines are each meshed at one
/// size.
#[test]
fn the_cells_at_a_ring_decide_whether_its_points_are_corners_on_it() {
    let section = vec![[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0]];
    let fine = Options {
        wall_points: 480,
        ..Options::default()
    };
    for (pieces, in_the_flow) in [(16, 0), (96, 4)] {
        // clockwise, the section on its left
        let ring: Vec<P2> = (0..pieces)
            .map(|k| {
                let a = -std::f64::consts::TAU * k as f64 / pieces as f64;
                [a.cos(), a.sin()]
            })
            .collect();
        let inside = Inside {
            loops: vec![section.clone(), ring],
            sharp: vec![vec![true; 4], vec![false; pieces]],
            pinned: Vec::new(),
        };
        let field = field::of(&inside, &fine).expect("the field");
        assert_eq!(field.singular.len(), in_the_flow, "{pieces} edges");
        let on_ring = corners_on_walls(&field);
        assert!(on_ring.iter().all(|&i| field.outline().loop_of(i) == 1));
        assert_eq!(on_ring.len(), 4 - in_the_flow, "{pieces} edges");
        let lines = 5 * in_the_flow + 2 * on_ring.len();
        assert_eq!(field.separatrices().len(), lines, "{pieces} edges");
    }
}

/// Keeps: the field is laid again from the points that stay, and as
/// often as a point is left without room. On the plate with holes with
/// 350 wall points 35 of the 36 places where five blocks meet go onto
/// the rings at once; the last one comes within reach only in the field
/// laid again, and goes in a second round.
/// Breaks when: the field is laid again once only (one point stays in
/// the flow), or from a new start with the 35 corners on its walls (the
/// start no longer finds the point that stays, and the field is
/// refused).
/// No other test sees it: with 400 wall points all 36 go at once, and a
/// new start finds the same field.
#[test]
fn the_field_is_laid_again_from_its_points_until_none_is_left_without_room() {
    let (_, outline, mesh_options) = cases()
        .into_iter()
        .find(|case| case.0 == "plate with holes")
        .expect("the plate with holes");
    let inside = block_quads::inside(&outline, &mesh_options).expect("the inside");
    let coarser = Options {
        wall_points: 350,
        ..Options::default()
    };
    let field = field::of(&inside, &coarser).expect("the field");
    assert!(field.singular.is_empty(), "{:?}", field.singular);
    assert_eq!(corners_on_walls(&field).len(), 36);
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
        pinned: Vec::new(),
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
/// vane of the channel, with one point of three blocks left at its
/// bend. The places where five blocks meet beside the cylinder, the
/// holes of the plate and the bend of the channel have no room for a
/// cell and are corners on the walls, so only that one point is left in
/// the flow of all six. Every line ends on a wall or at a point.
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
        ("channel", 1, 45),
        ("cylinder in a duct", 0, 8),
        ("backward step", 0, 2),
        ("airfoil", 0, 8),
        ("plate with holes", 0, 72),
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
            assert_eq!(index, vec![1], "{name}");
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
