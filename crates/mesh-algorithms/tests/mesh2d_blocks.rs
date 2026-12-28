//! Blocks along the centre lines of a 2D region and their quad grid
//! (requirements section 4h, PL-19, PL-20), on made-up outlines.

use std::collections::HashMap;

use mesh_algorithms::mesh2d::P2;
use mesh_algorithms::mesh2d::blocks::{self, Grid, Kind, Layout};
use mesh_algorithms::mesh2d::centreline::{Axis, Options, Tip};
use mesh_algorithms::mesh2d::quality::{GOOD, scaled_jacobian};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::cases;

fn dist(a: P2, b: P2) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

/// The cells of a grid meet edge to edge: an edge between two free nodes
/// or between a free node and a wall node has a cell on either side, and
/// no edge has more than two cells.
fn fits_together(grid: &Grid) -> Result<(), String> {
    let mut cells_at: HashMap<(usize, usize), usize> = HashMap::new();
    for cell in &grid.cells {
        for k in 0..4 {
            let (a, b) = (cell[k], cell[(k + 1) % 4]);
            *cells_at.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    for (&(a, b), &count) in &cells_at {
        let inside = a >= grid.free_from || b >= grid.free_from;
        if count > 2 || (inside && count != 2) {
            return Err(format!(
                "the edge from {:?} to {:?} has {count} cells",
                grid.nodes[a], grid.nodes[b]
            ));
        }
    }
    Ok(())
}

fn polygon_area(points: &[P2]) -> f64 {
    let n = points.len();
    (0..n)
        .map(|i| {
            0.5 * (points[i][0] * points[(i + 1) % n][1] - points[(i + 1) % n][0] * points[i][1])
        })
        .sum()
}

/// The blocks and the smoothed grid of a region given by its corners,
/// with one cell size everywhere.
fn grid_of(corners: &[P2], size: f64) -> (Layout, Grid) {
    let axis = Axis::of(&[corners.to_vec()], &|_| size, &Options::default()).expect("centre lines");
    let layout = Layout::of(axis, &|_| size);
    let mut grid = layout.grid(&|_| size).expect("a grid of the blocks");
    grid.smooth(300);
    (layout, grid)
}

/// Keep: the centre lines of a rectangle are its middle line and a line
/// into each corner (PL-19). A change of the grouping of the triangles
/// (which circles count as one, which ends are taken into their
/// neighbours) breaks it: the lines split into pieces or lines appear on
/// the long sides. The block tests below would only show that as other
/// cell counts.
#[test]
fn the_centre_lines_of_a_rectangle_are_its_middle_and_four_diagonals() {
    let axis = Axis::of(
        &[vec![[0.0, 0.0], [4.0, 0.0], [4.0, 1.0], [0.0, 1.0]]],
        &|_| 0.1,
        &Options::default(),
    )
    .expect("centre lines");
    assert_eq!(axis.branches.len(), 5);
    assert_eq!(axis.vertices.len(), 2);
    let mut corners = 0;
    for branch in &axis.branches {
        let ends: Vec<bool> = branch
            .tips
            .iter()
            .map(|tip| matches!(tip, Tip::Corner(_)))
            .collect();
        if ends.contains(&true) {
            corners += 1;
            continue;
        }
        // the middle line: half the height from both long sides
        for station in &branch.stations {
            assert!(
                (station.centre[1] - 0.5).abs() < 1e-6,
                "{:?}",
                station.centre
            );
            assert!((station.radius - 0.5).abs() < 1e-3, "{}", station.radius);
        }
        let length = branch.stations[branch.stations.len() - 1].along;
        assert!((length - 3.0).abs() < 1e-6, "{length}");
    }
    assert_eq!(corners, 4);
}

/// Keep: two junctions of the centre lines that lie closer than one cell
/// are one junction (PL-19, PL-20). A rectangle of 1.05 x 1 has a middle
/// line of 0.05 between the ends of its diagonals; with cells of 0.1 that
/// line would be a block of its own, a band of cells half a cell wide
/// from wall to wall, and two blocks more than the four that the shape
/// needs. A rectangle of 1.3 x 1 keeps its middle line. Without the rule
/// every grid below still fits and has good cells: only the counts of the
/// blocks change, on the channel from 75 to 77 with two more irregular
/// nodes.
#[test]
fn two_junctions_closer_than_a_cell_are_one() {
    let lines = |width: f64| {
        Axis::of(
            &[vec![[0.0, 0.0], [width, 0.0], [width, 1.0], [0.0, 1.0]]],
            &|_| 0.1,
            &Options::default(),
        )
        .expect("centre lines")
    };
    let wide = lines(1.3);
    assert_eq!((wide.vertices.len(), wide.branches.len()), (2, 5));
    let near = lines(1.05);
    assert_eq!((near.vertices.len(), near.branches.len()), (1, 4));
    for branch in &near.branches {
        let corners = branch
            .tips
            .iter()
            .filter(|tip| matches!(tip, Tip::Corner(_)))
            .count();
        assert_eq!(corners, 1, "{:?}", branch.tips);
    }
    let (layout, grid) = grid_of(&[[0.0, 0.0], [1.05, 0.0], [1.05, 1.0], [0.0, 1.0]], 0.1);
    assert_eq!(layout.blocks(), 4);
    fits_together(&grid).unwrap();
    assert_eq!(grid.irregular(), [0, 0, 0]);
    // no band of thin cells: every cell has edges of about the size
    for cell in &grid.cells {
        for k in 0..4 {
            let edge = dist(grid.nodes[cell[k]], grid.nodes[cell[(k + 1) % 4]]);
            assert!(edge > 0.06, "an edge of {edge}");
        }
    }
}

/// Keep: the inside of every test outline (what its wall layers leave)
/// gets blocks whose grid fits together, has no folded and no poor cell
/// after smoothing, and has as few irregular nodes as its corners allow,
/// up to two pairs of a node with three and one with five cells (PL-17,
/// PL-19, PL-20). Each rule of the grid breaks it when taken out: feet of
/// radii that step from point to point collapse cells at the vane tails,
/// insides interpolated by node numbers fold at graded radii, a coarse
/// count of the cells on a radius folds behind the airfoil, and without
/// stems the wing has thin blocks between its elements.
#[test]
fn the_inside_of_every_test_outline_gets_good_blocks() {
    for (name, outline, options) in cases() {
        let (layout, grid) =
            blocks::inside(&outline, &options).unwrap_or_else(|e| panic!("{name}: {}", e.message));
        let mut grid = grid.unwrap_or_else(|e| panic!("{name}: {} at {:?}", e.message, e.at));
        fits_together(&grid).unwrap_or_else(|e| panic!("{name}: {e}"));
        let relaxed = grid.smooth(300);
        assert!(relaxed.kept, "{name}: the smoothed grid was not kept");
        let (least, _) = grid.least(GOOD);
        assert!(least >= GOOD, "{name}: least scaled Jacobian {least:.3}");
        // the grid covers the region; on a curved wall its edges are
        // chords, which cut a little off or add a little
        let covered = grid.area() / layout.area();
        assert!(
            (covered - 1.0).abs() < 0.01,
            "{name}: covers {covered:.4} of the region"
        );
        let [three, five, other] = grid.irregular();
        let fewest = layout.least_irregular();
        assert!(
            three + five + other <= fewest + 4,
            "{name}: {three} + {five} + {other} irregular nodes, fewest {fewest}"
        );
    }
}

/// Keep: between two bodies in open space the centre line ends in a stem
/// (no cells of its own), and the grid beside it is good. The stem is this
/// module's own addition to the paper's block patterns; without it the
/// block between the two bodies is a kite with the angle between the two
/// radii as its sharpest corner, a few degrees far out. The wing of the
/// test outlines shows the same, but only as a quality number.
#[test]
fn the_centre_line_between_two_bodies_ends_in_a_stem() {
    let (name, outline, options) = cases()
        .into_iter()
        .find(|c| c.0 == "three-element wing")
        .expect("the wing");
    let (layout, _) =
        blocks::inside(&outline, &options).unwrap_or_else(|e| panic!("{name}: {}", e.message));
    let stems: Vec<_> = layout
        .stretches
        .iter()
        .filter(|s| matches!(s.kind, Kind::Stem { .. }))
        .collect();
    // slat to main wing and main wing to flap, above and below
    assert_eq!(stems.len(), 4);
    for stem in stems {
        assert_eq!(stem.cells[0], stem.cells[1]);
        assert!(stem.cells[0] >= 1);
    }
}

/// Keep: a corner that points into the region (here 270° of an L with
/// arms of two widths) gets a node, and the cells round it are good
/// (PL-19). The radius of the centre
/// line stays on such a corner while its centre moves on; a second cut on
/// that way, or wall nodes spread without regard to the corner, leave a
/// cell with a side of no length or cut the corner off. No test outline
/// has such a corner in what its wall layers leave (they round it).
#[test]
fn a_corner_that_points_into_the_region_gets_a_node() {
    let corners = [
        [0.0, 0.0],
        [2.0, 0.0],
        [2.0, 1.0],
        [0.6, 1.0],
        [0.6, 2.0],
        [0.0, 2.0],
    ];
    let (layout, grid) = grid_of(&corners, 0.1);
    fits_together(&grid).expect("cells that meet edge to edge");
    assert!(
        grid.nodes[..grid.free_from]
            .iter()
            .any(|&p| dist(p, [0.6, 1.0]) < 1e-12)
    );
    let (least, _) = grid.least(GOOD);
    assert!(least >= GOOD, "least scaled Jacobian {least:.3}");
    let covered = grid.area() / polygon_area(&corners);
    assert!(
        (covered - 1.0).abs() < 1e-9,
        "covers {covered:.6} of the region"
    );
    assert!((layout.area() - 2.6).abs() < 1e-9);
}

/// Keep: a blunt corner of the boundary (here a wall that bends by 30°)
/// gets a node although no centre line runs into it (PL-19). Wall nodes
/// spread by length alone would cut the corner off; the area test of the
/// outlines allows that much.
#[test]
fn a_blunt_corner_of_a_wall_gets_a_node() {
    let bend = [2.0, 1.0 + 2.0 * 15f64.to_radians().tan()];
    let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 1.0], bend, [0.0, 1.0]];
    let (_, grid) = grid_of(&corners, 0.1);
    fits_together(&grid).expect("cells that meet edge to edge");
    assert!(
        grid.nodes[..grid.free_from]
            .iter()
            .any(|&p| dist(p, bend) < 1e-12)
    );
    let least = grid
        .cells
        .iter()
        .map(|cell| scaled_jacobian(&cell.map(|v| grid.nodes[v])))
        .fold(f64::INFINITY, f64::min);
    assert!(least >= GOOD, "least scaled Jacobian {least:.3}");
    let covered = grid.area() / polygon_area(&corners);
    assert!(
        (covered - 1.0).abs() < 1e-9,
        "covers {covered:.6} of the region"
    );
}
