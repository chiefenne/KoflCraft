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

/// Keep: a grid without one of its stretches is the rest as it was
/// (PL-17: a stretch that fails is taken out, the others stay): the cells
/// of the other stretches keep their corners, no node is left that no
/// cell uses, and the nodes on the boundary still come first. Built where
/// possible, a region whose stretches can all be built gets the grid of
/// `Layout::grid`, node for node. A count of boundary nodes that is not
/// taken anew moves free nodes among the held ones (the smoothing then
/// leaves them where the blocks put them), and nodes that are left over
/// reach the join as wall nodes without a cell; the mesh tests see either
/// only as a place that fails.
#[test]
fn a_grid_without_a_stretch_is_the_rest_as_it_was() {
    let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]];
    let size = 0.25;
    let axis = Axis::of(&[corners.to_vec()], &|_| size, &Options::default()).expect("centre lines");
    let layout = Layout::of(axis, &|_| size);
    let whole = layout.grid(&|_| size).expect("a grid of the blocks");
    let (same, left) = layout.grid_where_possible(&|_| size);
    assert!(left.is_empty(), "{left:?}");
    assert_eq!(
        (&same.nodes, &same.cells, same.free_from, &same.stretch),
        (&whole.nodes, &whole.cells, whole.free_from, &whole.stretch)
    );
    let on_boundary = |p: P2| {
        p[0].abs() < 1e-9
            || (p[0] - 4.0).abs() < 1e-9
            || p[1].abs() < 1e-9
            || (p[1] - 2.0).abs() < 1e-9
    };
    assert!(layout.stretches.len() >= 3);
    for taken in 0..layout.stretches.len() {
        let mut out = vec![false; layout.stretches.len()];
        out[taken] = true;
        let mut rest = whole.clone();
        rest.without(&out);
        let kept: Vec<usize> = (0..whole.cells.len())
            .filter(|&ci| whole.stretch[ci] != taken)
            .collect();
        assert!(kept.len() < whole.cells.len() && !kept.is_empty());
        assert_eq!(rest.cells.len(), kept.len());
        let mut used = vec![false; rest.nodes.len()];
        for (cell, &ci) in rest.cells.iter().zip(&kept) {
            assert_eq!(
                rest.stretch[rest.cells.iter().position(|c| c == cell).unwrap()],
                whole.stretch[ci]
            );
            assert_eq!(
                cell.map(|v| rest.nodes[v]),
                whole.cells[ci].map(|v| whole.nodes[v])
            );
            for &v in cell {
                used[v] = true;
            }
        }
        assert!(used.iter().all(|&u| u), "a node without a cell");
        for (v, &p) in rest.nodes.iter().enumerate() {
            assert_eq!(v < rest.free_from, on_boundary(p), "node {v} at {p:?}");
        }
    }
}

/// Keep: a place where no block can be built is left open and named, and
/// the stretches that can be built are built (PL-17). The centre line of
/// a slot with a rounded end stops in the middle of the end, which has no
/// block pattern: `Layout::grid` refuses the region, the grid built where
/// possible covers the straight part with good cells and names the end
/// with its place. A builder that stops at the first place without
/// blocks leaves nothing to keep; every test outline can be built whole.
#[test]
fn a_rounded_end_is_left_open_and_the_rest_is_built() {
    let mut points: Vec<P2> = vec![[0.0, 0.0], [3.0, 0.0]];
    for k in 1..24 {
        let a = -std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * k as f64 / 24.0;
        points.push([3.0 + 0.5 * a.cos(), 0.5 + 0.5 * a.sin()]);
    }
    points.extend([[3.0, 1.0], [0.0, 1.0]]);
    let size = 0.125;
    let axis = Axis::of(&[points.clone()], &|_| size, &Options::default()).expect("centre lines");
    let layout = Layout::of(axis, &|_| size);
    let refused = layout
        .grid(&|_| size)
        .expect_err("no blocks for the rounded end");
    assert!(
        refused.message.contains("rounded end"),
        "{}",
        refused.message
    );
    let (grid, left) = layout.grid_where_possible(&|_| size);
    assert_eq!(left.len(), 1, "{left:?}");
    assert_eq!(left[0].stretch, None);
    assert_eq!(left[0].why.message, refused.message);
    let at = left[0].why.at.expect("the place");
    assert!(dist(at, [3.0, 0.5]) < 0.05, "{at:?}");
    // the straight part: 3 of the 3.39 that the slot measures
    let covered = grid.area();
    assert!(covered > 2.6 && covered < 3.2, "covers {covered}");
    assert!(grid.cells.len() >= 100, "{} cells", grid.cells.len());
    for cell in &grid.cells {
        let p = cell.map(|v| grid.nodes[v]);
        assert!(scaled_jacobian(&p) >= GOOD, "a cell at {:?}", p[0]);
        assert!(
            p.iter().all(|q| q[0] < 3.3),
            "a cell in the rounded end: {p:?}"
        );
    }
}
