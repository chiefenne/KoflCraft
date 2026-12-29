//! The cells of the patches of the cross field of a 2D part: counts
//! that fit round every patch and a grid in each (requirements section
//! 4h, PL-19; research/mesher-2d.md, step 2 part 3f), the cells on the
//! loops as the wall layers left them, and the whole mesh from them
//! (part 3g).

use std::collections::{HashMap, HashSet};

use mesh_algorithms::block::cross_field::{Field, Options};
use mesh_algorithms::mesh2d::block_quads::Inside;
use mesh_algorithms::mesh2d::blocks::Grid;
use mesh_algorithms::mesh2d::blocks::Part;
use mesh_algorithms::mesh2d::patch_grid::{self, Laid, Walls};
use mesh_algorithms::mesh2d::patches::Kind;
use mesh_algorithms::mesh2d::quads::Pattern;
use mesh_algorithms::mesh2d::{Curve, Edge, Loop, Outline, P2, block_quads, field, quality};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::{cases, options, ring, wall};

fn loop_area(p: &[P2]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|i| p[i][0] * p[(i + 1) % n][1] - p[(i + 1) % n][0] * p[i][1])
        .sum::<f64>()
}

/// What is wrong with a grid as a mesh of the section of a field, or
/// nothing: an edge of more than two cells, an edge of one cell that
/// does not lie on a wall, a cell that is folded, cells that do not add
/// up to the area of the section within `within` (the cells cut a bent
/// wall short from node to node).
fn faults(grid: &Grid, field: &Field, within: f64) -> Vec<String> {
    let mut out = Vec::new();
    let mut edges: HashMap<(usize, usize), usize> = HashMap::new();
    let mut area = 0.0;
    for cell in &grid.cells {
        let q = cell.map(|v| grid.nodes[v]);
        let a = loop_area(&q);
        if a <= 0.0 {
            out.push(format!("a cell of area {a}"));
        }
        area += a;
        for k in 0..4 {
            let (a, b) = (cell[k], cell[(k + 1) % 4]);
            *edges.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    for (&(a, b), &cells) in &edges {
        match cells {
            2 => {}
            1 if a < grid.free_from && b < grid.free_from => {}
            1 => out.push(format!("an open edge inside, at {:?}", grid.nodes[a])),
            n => out.push(format!("an edge of {n} cells")),
        }
    }
    let o = field.outline();
    let section: f64 = (0..=field.holes()).map(|k| loop_area(o.lap(k))).sum();
    if (area / section - 1.0).abs() > within {
        out.push(format!("the cells cover {} of the section", area / section));
    }
    out.sort();
    out.dedup();
    out
}

/// The cells along the edge of the patches between two points.
fn cells_between(laid: &Laid, a: P2, b: P2) -> usize {
    let near = |p: P2, q: P2| (p[0] - q[0]).hypot(p[1] - q[1]) < 1e-6;
    let found: Vec<usize> = (0..laid.patches.edges.len())
        .filter(|&e| {
            let ends = laid.patches.edges[e]
                .nodes
                .map(|n| laid.patches.nodes[n].at);
            (near(ends[0], a) && near(ends[1], b)) || (near(ends[0], b) && near(ends[1], a))
        })
        .collect();
    assert_eq!(found.len(), 1, "one edge from {a:?} to {b:?}");
    laid.counts[found[0]]
}

/// A staircase of two steps, each 2 long and 1 high: the line that runs
/// west from the lower step stops at (2, 1) on the line that runs south
/// from the upper one, a node on a side of the square in the lower left
/// corner.
fn stairs() -> Field {
    let outline = [
        [0.0, 0.0],
        [6.0, 0.0],
        [6.0, 1.0],
        [4.0, 1.0],
        [4.0, 2.0],
        [2.0, 2.0],
        [2.0, 3.0],
        [0.0, 3.0],
    ];
    Field::new(&outline, &[0, 1, 2, 3, 4, 5, 6, 7], &Options::default()).expect("the field")
}

/// Keeps: the cells fit round a patch with a node on its side, because
/// they are counted on the strips of all lines traced to the wall and
/// not edge by edge. On the staircase with cells of 0.75 the square in
/// the lower left corner has two edges of length 1 on its right side
/// (one cell each, they ask for 1.3) and one edge of length 2 on its
/// left side: by itself that edge would get 3 cells (it asks for 2.7),
/// as a piece of two strips it gets 2. The grid is 18 cells, all of
/// them rectangles, with the node where the line stopped as a node of
/// the grid; every edge inside has two cells, every other edge lies on
/// a wall, and the cells add up to the section.
/// Breaks when: an edge is counted by itself (3 against 1 + 1, the cells
/// do not fit round the square), only one pair of sides of a face is
/// taken for a strip, an edge of the patches takes the cells of its
/// first piece only, the nodes on the walls are not the fixed ones, or
/// the nodes inside a patch are not laid between its four sides (the
/// cells are no rectangles).
/// No other test sees it: on the test outlines only the totals are
/// held; which count an edge gets is fixed by hand only here.
#[test]
fn the_cells_fit_round_a_patch_with_a_node_on_its_side() {
    let field = stairs();
    let laid =
        patch_grid::lay(&field, &|_| 0.75, &patch_grid::Options::default()).expect("the cells");
    assert_eq!(laid.patches.patches.len(), 5);
    let tees = laid
        .patches
        .nodes
        .iter()
        .filter(|n| n.kind == Kind::Tee)
        .count();
    assert_eq!(tees, 1);
    assert_eq!((laid.strips, laid.empty, laid.raised), (6, 0, 0));
    assert_eq!(cells_between(&laid, [2.0, 0.0], [2.0, 1.0]), 1);
    assert_eq!(cells_between(&laid, [2.0, 1.0], [2.0, 2.0]), 1);
    assert_eq!(cells_between(&laid, [0.0, 0.0], [0.0, 2.0]), 2);
    assert_eq!(cells_between(&laid, [0.0, 0.0], [2.0, 0.0]), 3);
    assert_eq!(laid.grid.cells.len(), 18);
    assert_eq!(faults(&laid.grid, &field, 1e-9), Vec::<String>::new());
    let (least, _) = laid.grid.least(0.4);
    assert!(least > 0.999, "a cell that is no rectangle: {least}");
    for cell in &laid.grid.cells {
        let a = loop_area(&cell.map(|v| laid.grid.nodes[v]));
        assert!((a - 2.0 / 3.0).abs() < 1e-9, "a cell of area {a}");
    }
    assert!(
        laid.grid
            .nodes
            .iter()
            .any(|p| (p[0] - 2.0).hypot(p[1] - 1.0) < 1e-9),
        "no node where the line stopped"
    );
}

/// Keeps: a strip gets the cells its places ask for, the mean of them
/// or with `finest` what the place that asks for the most asks, and the
/// nodes on an edge lie closer together where the cells asked for are
/// small. The staircase with cells of 0.25 left of x = 1 and of 0.75
/// elsewhere: the strip along the bottom is crossed at x = 0 (asks for
/// 4 cells) and three more times (1.3 each), so the left wall from the
/// floor to the upper step has 2 + 2 cells with the mean and 4 + 4 with
/// the finest place; the floor from x = 0 to 2 has 5 cells, the first
/// of them a third as long as the last.
/// Breaks when: the mean and the finest place are mixed up or one of
/// them is used for both, or the nodes are spread evenly along an edge
/// (the first cell on the floor as long as the last).
/// No other test sees it: the other made-up sections have cells of one
/// size, and on the test outlines only the totals are held.
#[test]
fn a_strip_gets_the_cells_its_places_ask_for() {
    let field = stairs();
    let size = |p: P2| if p[0] < 1.0 { 0.25 } else { 0.75 };
    let mean = patch_grid::lay(&field, &size, &patch_grid::Options::default()).expect("cells");
    let finest = patch_grid::Options {
        finest: true,
        ..patch_grid::Options::default()
    };
    let most = patch_grid::lay(&field, &size, &finest).expect("cells");
    assert_eq!(cells_between(&mean, [0.0, 0.0], [0.0, 2.0]), 4);
    assert_eq!(cells_between(&most, [0.0, 0.0], [0.0, 2.0]), 8);
    assert_eq!(cells_between(&mean, [0.0, 2.0], [0.0, 3.0]), 3);
    assert_eq!(cells_between(&most, [0.0, 2.0], [0.0, 3.0]), 4);
    assert_eq!(cells_between(&mean, [0.0, 0.0], [2.0, 0.0]), 5);
    for laid in [&mean, &most] {
        assert_eq!(faults(&laid.grid, &field, 1e-9), Vec::<String>::new());
    }
    // the nodes on the floor between x = 0 and 2
    let mut floor: Vec<f64> = mean
        .grid
        .nodes
        .iter()
        .filter(|p| p[1].abs() < 1e-12 && p[0] < 2.0 + 1e-9)
        .map(|p| p[0])
        .collect();
    floor.sort_by(f64::total_cmp);
    assert_eq!(floor.len(), 6, "{floor:?}");
    let (first, last) = (floor[1] - floor[0], floor[5] - floor[4]);
    // 4 / 15 and 0.8, but for the step of the size inside a piece of
    // the wall
    assert!(
        (first - 4.0 / 15.0).abs() < 0.01,
        "the first cell is {first} long"
    );
    assert!((last - 0.8).abs() < 0.03, "the last cell is {last} long");
}

/// Keeps: an edge of the patches has a node where a line of the field
/// crosses it, so the two sides of a patch have their nodes at the same
/// lines of the field and the lines of the grid do not lean. A
/// staircase with a lower step 0.7 high and cells of 0.5: the line that
/// runs west from the lower step stops at (2, 0.7), and traced on it
/// crosses the left wall at (0, 0.7). The strip below it gets one cell
/// (it asks for 1.4), the strip above it three (2.6). The left wall
/// from the floor to the upper step has four cells with its nodes at
/// 0.7 and at the two thirds of what is left above, as the edges on the
/// other side of the square have them: all cells are rectangles.
/// Breaks when: the nodes of an edge are spread along the whole edge by
/// the sizes asked alone (nodes at 0.5, 1 and 1.5 against 0.7, 1.13 and
/// 1.57 on the other side: the lines of the grid lean), the pieces of
/// an edge are taken in the wrong order, or a piece takes a share of
/// the edge that is not its length.
/// No other test sees it: on the staircase of the other tests every
/// piece asks for the same cells for its length, so the nodes fall on
/// the same places either way, and on the test outlines only the worst
/// cell is held.
#[test]
fn an_edge_has_a_node_where_a_line_of_the_field_crosses_it() {
    let outline = [
        [0.0, 0.0],
        [6.0, 0.0],
        [6.0, 0.7],
        [4.0, 0.7],
        [4.0, 2.0],
        [2.0, 2.0],
        [2.0, 3.0],
        [0.0, 3.0],
    ];
    let field =
        Field::new(&outline, &[0, 1, 2, 3, 4, 5, 6, 7], &Options::default()).expect("the field");
    let laid =
        patch_grid::lay(&field, &|_| 0.5, &patch_grid::Options::default()).expect("the cells");
    assert_eq!(laid.patches.patches.len(), 5);
    assert_eq!((laid.empty, laid.raised), (0, 0));
    assert_eq!(cells_between(&laid, [2.0, 0.0], [2.0, 0.7]), 1);
    assert_eq!(cells_between(&laid, [2.0, 0.7], [2.0, 2.0]), 3);
    assert_eq!(cells_between(&laid, [0.0, 0.0], [0.0, 2.0]), 4);
    for x in [0.0, 2.0] {
        for y in [0.7, 0.7 + 1.3 / 3.0, 0.7 + 2.6 / 3.0] {
            assert!(
                laid.grid
                    .nodes
                    .iter()
                    .any(|p| (p[0] - x).hypot(p[1] - y) < 1e-9),
                "no node at {x}, {y}"
            );
        }
    }
    assert_eq!(faults(&laid.grid, &field, 1e-9), Vec::<String>::new());
    let (least, _) = laid.grid.least(0.4);
    assert!(least > 0.999, "a cell that is no rectangle: {least}");
}

/// Keeps: an edge of the patches whose strips all ask for no cell gets
/// one, and with it every edge the strip crosses. Two inner corners 0.3
/// apart sideways and 0.6 along the lines keep both their lines with
/// cells of 1 (the bend would be too sharp for one line): the patch
/// between them is 0.3 wide and asks for 0.3 cells. It gets one row of
/// cells, and the grid is whole.
/// Breaks when: a strip that asks for less than half a cell stays
/// without one although an edge is made of it alone (the patch has no
/// cell and its two sides lie in one line of the grid), or the cell is
/// given to that edge alone and not to its strip (the cells do not fit
/// round the patch).
/// No other test sees it: no edge of the test outlines is left without
/// a cell, and the staircase has no thin patch.
#[test]
fn an_edge_whose_strips_ask_for_no_cell_gets_one() {
    let outline = [
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 1.0],
        [6.0, 1.0],
        [6.0, 2.6],
        [3.3, 2.6],
        [3.3, 1.6],
        [0.0, 1.6],
    ];
    let field =
        Field::new(&outline, &[0, 1, 2, 3, 4, 5, 6, 7], &Options::default()).expect("the field");
    let laid =
        patch_grid::lay(&field, &|_| 1.0, &patch_grid::Options::default()).expect("the cells");
    assert_eq!(laid.patches.patches.len(), 5);
    assert_eq!((laid.empty, laid.raised), (0, 1));
    assert!(laid.counts.iter().all(|&n| n >= 1), "{:?}", laid.counts);
    assert_eq!(cells_between(&laid, [3.0, 1.0], [3.3, 1.0]), 1);
    assert_eq!(cells_between(&laid, [3.0, 1.6], [3.3, 1.6]), 1);
    assert_eq!(laid.grid.cells.len(), 13);
    assert_eq!(faults(&laid.grid, &field, 1e-9), Vec::<String>::new());
}

/// What the patches of a test outline come to as cells, at 400 wall
/// points of the field: the strips, the cells, and a floor for the
/// least scaled Jacobian after smoothing.
const GRIDS: [(&str, usize, usize, f64); 5] = [
    ("channel", 33, 722, 0.7),
    ("cylinder in a duct", 8, 178, 0.8),
    ("backward step", 4, 341, 0.6),
    ("airfoil", 8, 614, 0.45),
    ("plate with holes", 48, 738, 0.5),
];

/// The outline whose lines are no layout (research/mesher-2d.md, part 3e).
const NOT_YET: [&str; 1] = ["three-element wing"];

/// Keeps: the patches of a part get cells that fit, at the sizes of its
/// mesh: on five test outlines the grid is whole (every edge inside has
/// two cells, every other edge lies on a wall, the cells add up to the
/// section), no cell is folded before any smoothing, no strip and no
/// edge is left without a cell, and the strips and cells are the ones
/// measured. After the smoothing the blocks get, the worst cell is as
/// good as measured. The wing, whose lines are no layout, is refused in
/// words.
/// Breaks when: the pieces of an edge that runs over the start of its
/// loop are not found (refused: an edge is not made of its pieces), the
/// size of the mesh is not handed on (other counts), a patch is laid
/// with its sides in the wrong order (folded cells), or a layout with a
/// face of no four corners is given cells.
/// No other test sees it: the made-up sections have straight walls, one
/// loop and no point in the flow; bodies, bent lines, a point where
/// three blocks meet and the sizes of a real mesh come together only
/// here.
#[test]
fn the_patches_of_a_part_get_cells_that_fit() {
    let o = Options {
        wall_points: 400,
        ..Options::default()
    };
    let mut seen = 0;
    for (name, outline, mesh_options) in cases() {
        let (inside, size) =
            block_quads::inside_with_size(&outline, &mesh_options).expect("the inside");
        let field = field::of(&inside, &o).expect("the field");
        let laid = patch_grid::lay(&field, &|p| size.at(p), &patch_grid::Options::default());
        if NOT_YET.contains(&name) {
            let refused = laid.expect_err("the wing is no layout");
            assert!(refused.contains("no layout"), "{name}: {refused}");
            continue;
        }
        let mut laid = laid.unwrap_or_else(|e| panic!("{name}: {e}"));
        let &(_, strips, cells, floor) = GRIDS
            .iter()
            .find(|g| g.0 == name)
            .unwrap_or_else(|| panic!("{name} is in neither list"));
        seen += 1;
        assert_eq!(
            (laid.strips, laid.empty, laid.raised),
            (strips, 0, 0),
            "{name}"
        );
        assert_eq!(laid.grid.cells.len(), cells, "{name}: cells");
        assert_eq!(
            faults(&laid.grid, &field, 0.02),
            Vec::<String>::new(),
            "{name}"
        );
        assert_eq!(
            laid.grid.stretch.len(),
            cells,
            "{name}: a patch for every cell"
        );
        laid.grid.smooth(300);
        assert_eq!(
            faults(&laid.grid, &field, 0.02),
            Vec::<String>::new(),
            "{name}, smoothed"
        );
        let (least, _) = laid.grid.least(0.4);
        assert!(least >= floor, "{name}: the worst cell is {least:.3}");
    }
    assert_eq!(seen, GRIDS.len());
}

/// The staircase as wall layers with a fan would leave it: the corner
/// at (2, 2) is a rounding of radius 0.4 in five points round the
/// corner of the wall at (2.4, 2.4), and the cells must have a node at
/// its two ends and at every corner. The field of [`stairs`] has the
/// corner itself.
fn stairs_with_a_rounding() -> Walls {
    let mut ring = vec![[0.0, 0.0], [6.0, 0.0], [6.0, 1.0], [4.0, 1.0], [4.0, 2.0]];
    let mut must = vec![true; 5];
    for k in 0..=4 {
        let a = (270.0 - 22.5 * k as f64).to_radians();
        ring.push(match k {
            0 => [2.4, 2.0],
            4 => [2.0, 2.4],
            _ => [2.4 + 0.4 * a.cos(), 2.4 + 0.4 * a.sin()],
        });
        must.push(k == 0 || k == 4);
    }
    ring.extend([[2.0, 3.0], [0.0, 3.0]]);
    must.extend([true, true]);
    Walls {
        loops: vec![ring],
        must: vec![must],
    }
}

/// How far a point is from a loop.
fn off(ring: &[P2], p: P2) -> f64 {
    (0..ring.len())
        .map(|i| {
            let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
            let ab = [b[0] - a[0], b[1] - a[1]];
            let t = (((p[0] - a[0]) * ab[0] + (p[1] - a[1]) * ab[1])
                / (ab[0] * ab[0] + ab[1] * ab[1]))
                .clamp(0.0, 1.0);
            (p[0] - a[0] - t * ab[0]).hypot(p[1] - a[1] - t * ab[1])
        })
        .fold(f64::INFINITY, f64::min)
}

fn has_node(grid: &Grid, p: P2) -> bool {
    grid.nodes[..grid.free_from]
        .iter()
        .any(|q| (q[0] - p[0]).hypot(q[1] - p[1]) < 1e-12)
}

/// Keeps: the wall nodes of the cells lie on the loops as the wall
/// layers left them, not on the walls the field was laid on, with a
/// node wherever the layers need one. On the staircase with a rounding
/// at the corner (2, 2) and cells of 0.5: the node of the three patches
/// at that corner is the middle of the rounding (0.33 cells from the
/// corner of the field), every wall node of the grid lies on the loop,
/// the two ends of the rounding are nodes, the edge from (4, 2) to the
/// middle of the rounding has its four cells as three on the straight
/// piece and one on the half rounding, and the line that runs west from
/// the corner starts at the middle of the rounding and is bent to it
/// over its whole length (its first node lies three quarters of the
/// move above the line).
/// With cells of 0.25 the edge from the middle of the rounding to
/// (2, 3) has four cells: the node nearest to the end of the rounding
/// is moved onto it, and the two after it keep their shares of the way
/// that is left, so one cell lies on the half rounding and three of 0.2
/// on the straight piece.
/// Breaks when: the nodes on a wall keep the place the field gave them,
/// an edge on a wall keeps the points of the field's wall (its nodes
/// lie on the straight piece to the corner), the points that must have
/// a node are left out of the spacing, the nodes beside one that was
/// moved onto such a point stay where they were (cells of 0.14 and
/// 0.23 beside each other), or a line keeps its old end.
/// No other test sees it: the test outlines are held as whole meshes,
/// where a node off its loop is one refusal among many; the places are
/// fixed by hand only here.
#[test]
fn the_wall_nodes_of_the_cells_lie_on_the_loops_of_the_inside() {
    let field = stairs();
    let walls = stairs_with_a_rounding();
    let laid = patch_grid::lay_on(&field, &walls, &|_| 0.5, &patch_grid::Options::default())
        .expect("the cells");
    let ring = &walls.loops[0];
    let middle = ring[7];
    assert!((middle[0] - (2.4 - 0.4 * 0.5f64.sqrt())).abs() < 1e-12);
    assert_eq!(laid.patches.patches.len(), 5);
    assert_eq!((laid.raised, laid.added), (0, 0));
    assert!(
        (laid.moved - 0.4 * (2.0f64.sqrt() - 1.0) / 0.5).abs() < 1e-9,
        "moved {}",
        laid.moved
    );
    let grid = &laid.grid;
    for &p in &grid.nodes[..grid.free_from] {
        assert!(off(ring, p) < 1e-12, "a wall node off the loop: {p:?}");
    }
    // of the points of the loop the ones that must have a node have
    // one, and the middle of the rounding, where the three patches meet
    for (i, &p) in ring.iter().enumerate() {
        assert_eq!(
            has_node(grid, p),
            walls.must[0][i] || i == 7,
            "a node at {p:?}"
        );
    }
    assert_eq!(cells_between(&laid, [4.0, 2.0], middle), 4);
    for k in 1..3 {
        let at = [4.0 - 1.6 * k as f64 / 3.0, 2.0];
        assert!(has_node(grid, at), "no node at {at:?}");
    }
    assert_eq!(cells_between(&laid, middle, [2.0, 3.0]), 2);
    // the line west from the corner: four cells, its nodes moved by the
    // share of the way that is left to its far end
    assert_eq!(cells_between(&laid, middle, [0.0, 2.0]), 4);
    let move_by = middle[0] - 2.0;
    for k in 1..4 {
        let left = 1.0 - k as f64 / 4.0;
        let at = [2.0 - 0.5 * k as f64 + left * move_by, 2.0 + left * move_by];
        assert!(
            grid.nodes[grid.free_from..]
                .iter()
                .any(|q| (q[0] - at[0]).hypot(q[1] - at[1]) < 1e-9),
            "no node of the line at {at:?}"
        );
    }
    // the cells close and cover the loop, with only the slivers more
    // that they cut off between the nodes on the rounding
    let mut sides: HashMap<(usize, usize), usize> = HashMap::new();
    let mut area = 0.0;
    for cell in &grid.cells {
        let a = loop_area(&cell.map(|v| grid.nodes[v]));
        assert!(a > 0.0, "a cell of area {a}");
        area += a;
        for k in 0..4 {
            let (a, b) = (cell[k], cell[(k + 1) % 4]);
            *sides.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    for (&(a, b), &cells) in &sides {
        assert!(
            cells == 2 || (cells == 1 && a < grid.free_from && b < grid.free_from),
            "an edge of {cells} cells"
        );
    }
    let section = loop_area(ring);
    assert!(
        area > section && area < section + 0.01,
        "{area} of {section}"
    );

    let finer = patch_grid::lay_on(&field, &walls, &|_| 0.25, &patch_grid::Options::default())
        .expect("the cells");
    assert_eq!(cells_between(&finer, middle, [2.0, 3.0]), 4);
    for at in [[2.0, 2.4], [2.0, 2.6], [2.0, 2.8]] {
        assert!(has_node(&finer.grid, at), "no node at {at:?}");
    }
}

/// Keeps: an edge on a wall with fewer cells than pieces between the
/// points that must have a node gets more, through its strips, so the
/// cells still fit. On the staircase with a rounding and cells of 2
/// each of the two edges that end in the middle of the rounding asks
/// for one cell and has an end of the rounding within it: both get a
/// second cell (two cells added), the ends of the rounding are nodes,
/// and the cells fit round every patch.
/// Breaks when: the count of an edge is not held against its points
/// that must have a node (the spacing is refused: fewer cells than
/// points), or the cell is added to the edge alone and not to its
/// strip (the cells do not fit round the patch beside it).
/// No other test sees it: with cells of 0.5 and on the test outlines
/// every edge has cells enough.
#[test]
fn an_edge_with_fewer_cells_than_points_that_need_a_node_gets_more() {
    let field = stairs();
    let walls = stairs_with_a_rounding();
    let laid = patch_grid::lay_on(&field, &walls, &|_| 2.0, &patch_grid::Options::default())
        .expect("the cells");
    let middle = walls.loops[0][7];
    assert_eq!(laid.added, 2);
    assert_eq!(cells_between(&laid, [4.0, 2.0], middle), 2);
    assert_eq!(cells_between(&laid, middle, [2.0, 3.0]), 2);
    // the strips carry the cell on: the edges that face them
    assert_eq!(cells_between(&laid, [0.0, 2.0], [0.0, 3.0]), 2);
    assert_eq!(cells_between(&laid, [2.0, 1.0], [4.0, 1.0]), 2);
    for p in [[2.4, 2.0], [2.0, 2.4]] {
        assert!(has_node(&laid.grid, p), "no node at {p:?}");
    }
    let without = patch_grid::lay(&field, &|_| 2.0, &patch_grid::Options::default())
        .expect("the cells on the walls of the field");
    assert_eq!(without.added, 0);
    // a column more between x = 2 and 4, a row more between y = 2 and 3
    assert_eq!((without.grid.cells.len(), laid.grid.cells.len()), (6, 9));
}

/// Keeps: loops that the walls of the field do not follow are refused
/// in words and give no cells: a loop too many, a loop too few, a loop
/// that runs the other way round (the nodes on the wall are not in its
/// order), and a loop with one point where the field has two corners
/// (two nodes on one point: an edge without length).
/// Breaks when: the loops are not counted against those of the field
/// (an index out of range, or a loop without a node), the order of
/// the nodes along a loop is not checked (edges on the wall that run
/// the long way round it, cells outside the part), or an edge between
/// two nodes on one point is taken for a whole lap.
/// No other test sees it: every other test gives the loops the field
/// was laid on.
#[test]
fn loops_the_field_does_not_follow_are_refused_in_words() {
    let field = stairs();
    let good = stairs_with_a_rounding();
    let lay = |walls: &Walls| {
        patch_grid::lay_on(&field, walls, &|_| 0.5, &patch_grid::Options::default())
            .map(|laid| laid.grid.cells.len())
    };
    assert!(lay(&good).is_ok());
    let mut more = good.clone();
    more.loops.push(vec![[1.0, 1.0], [1.0, 1.5], [1.5, 1.0]]);
    more.must.push(vec![false; 3]);
    let why = lay(&more).expect_err("a loop too many");
    assert!(why.contains("the field has not"), "{why}");
    let why = lay(&Walls::default()).expect_err("no loop");
    assert!(why.contains("the inside has not"), "{why}");
    let mut turned = good.clone();
    turned.loops[0].reverse();
    turned.must[0].reverse();
    let why = lay(&turned).expect_err("the other way round");
    assert!(why.contains("not in the order"), "{why}");
    // the end of the lower step cut to one point: the corners of the
    // field at (6, 0) and (6, 1) are both nearest to it
    let mut pointed = good.clone();
    pointed.loops[0].splice(1..3, [[5.5, 0.5]]);
    pointed.must[0].remove(1);
    let why = lay(&pointed).expect_err("two corners on one point");
    assert!(why.contains("on one point"), "{why}");
}

/// Keeps: the loops for the wall nodes come in the order of the loops
/// of the field (the loop round the inside first, though it is given
/// last), and a point must have a node when it is a corner or a point
/// the wall layers need a node at.
/// Breaks when: the loops are taken in the order they are given (the
/// nodes on the body are sought on the loop round the inside), or only
/// the corners or only the points of the layers are marked.
/// No other test sees it: the test outlines give the loop round the
/// inside first, and their meshes fail in many ways when a mark is
/// missing; here each mark is held by itself.
#[test]
fn the_loops_for_the_wall_nodes_come_in_the_order_of_the_field() {
    let body = vec![[-0.5, -0.5], [-0.5, 0.5], [0.5, 0.5], [0.5, -0.5]];
    let section = vec![[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0]];
    let inside = Inside {
        loops: vec![body.clone(), section.clone()],
        sharp: vec![vec![true, false, false, false], vec![false; 4]],
        pinned: vec![vec![false; 4], vec![false, false, true, false]],
    };
    assert_eq!(field::order(&inside), vec![1, 0]);
    let walls = Walls::of(&inside);
    assert_eq!(walls.loops, vec![section, body]);
    assert_eq!(
        walls.must,
        vec![
            vec![false, false, true, false],
            vec![true, false, false, false]
        ]
    );
    // marks left out are no marks
    let bare = Inside {
        sharp: Vec::new(),
        pinned: Vec::new(),
        ..inside
    };
    assert_eq!(Walls::of(&bare).must, vec![vec![false; 4]; 2]);
}

/// The whole meshes of the test outlines from the patches of their
/// cross fields: the patches, the quads, and a floor under the worst
/// cell. The three-element wing has no layout of patches yet.
const MESHES: [(&str, usize, usize, f64); 5] = [
    ("channel", 40, 6824, 0.6),
    ("cylinder in a duct", 8, 1544, 0.75),
    ("backward step", 3, 2690, 0.5),
    ("airfoil", 8, 3833, 0.28),
    ("plate with holes", 56, 12488, 0.5),
];

/// Keeps: the patches of the cross field are blocks like those along
/// the centre lines: joined to the wall layers node to node, split,
/// smoothed and checked cell by cell, and reported block by block. On
/// five test outlines the mesh is valid, of quads only, with every
/// patch kept as one block and no place given to free quads; the cells
/// and a floor under the worst cell are held. The wing, whose field
/// has no layout, is refused in words.
/// Breaks when: the wall nodes of the patches are not on the loops of
/// the inside or miss a point the layers need a node at (the join
/// refuses, the patches there are taken out and free quads take their
/// place), the grid does not name its blocks or the report does not
/// count the patches (no blocks in the report), the patches are
/// reported as blocks along a centre line, or the counts change.
/// No other test sees it: the other tests stop at the grid of the
/// patches; only here it goes through the join to the wall layers.
#[test]
fn the_patches_of_a_part_are_meshed_with_its_wall_layers() {
    let mut seen = 0;
    for (name, outline, options) in cases() {
        let made = block_quads::mesh_from_patches(&outline, &options);
        let Some(&(_, patches, quads, floor)) = MESHES.iter().find(|m| m.0 == name) else {
            let why = made.expect_err("a mesh without a layout");
            assert!(why.message.contains("no layout"), "{name}: {why}");
            continue;
        };
        seen += 1;
        let (mesh, report) = made.unwrap_or_else(|why| panic!("{name}: {why}"));
        if let Err(why) = quality::check(&mesh) {
            panic!("{name}: {why}");
        }
        let measured = quality::measure(&mesh);
        assert_eq!(
            (measured.triangles, measured.quads),
            (0, quads),
            "{name}: the cells"
        );
        assert!(
            measured.quad.least >= floor,
            "{name}: the worst cell is {:.3}",
            measured.quad.least
        );
        assert_eq!(report.backup, None, "{name}");
        assert_eq!(report.regions.len(), 0, "{name}: places with free quads");
        let blocks = report.blocks.as_ref().expect("the blocks");
        assert_eq!(
            (blocks.blocks, blocks.along, blocks.across, blocks.stems),
            (patches, 0, 0, 0),
            "{name}: the patches"
        );
        assert_eq!(blocks.laid.len(), patches, "{name}: the blocks as laid");
        let mut cells: HashSet<usize> = HashSet::new();
        for block in &blocks.laid {
            assert_eq!((block.pattern, block.part), (Pattern::Patch, Part::Patch));
            assert_eq!(block.quads.len(), block.cells[0] * block.cells[1], "{name}");
            for &quad in &block.quads {
                assert!(cells.insert(quad), "{name}: a cell in two patches");
            }
            // its four sides run round it, each from the end of the one
            // before, the patch on their left
            let mut round = Vec::new();
            for k in 0..4 {
                assert_eq!(
                    block.sides[k].last(),
                    block.sides[(k + 1) % 4].first(),
                    "{name}: the sides of a patch"
                );
                round.extend(block.sides[k][1..].iter().map(|&v| mesh.nodes[v]));
            }
            assert!(loop_area(&round) > 0.0, "{name}: a patch turned over");
        }
        assert!(
            !cells.is_empty() && cells.len() < quads,
            "{name}: {} cells in patches",
            cells.len()
        );
    }
    assert_eq!(seen, MESHES.len());
}

/// A closed curve about the origin: its points at `n` even angles.
fn closed(n: usize, at: impl Fn(f64) -> P2) -> Loop {
    let points: Vec<P2> = (0..n)
        .map(|k| at(std::f64::consts::TAU * k as f64 / n as f64))
        .collect();
    ring(&points, &[0])
}

/// The whole mesh of a section of one wall from the patches of its cross
/// field, after what every such mesh must hold: valid, quads only, every
/// patch kept as a block, no free quads, no cell below 0.7. The number of
/// blocks.
fn blocks_of(name: &str, loops: Vec<Loop>) -> usize {
    let made = block_quads::mesh_from_patches(
        &Outline { loops },
        &options(0.8, 0.05, vec![wall(0.05, 8)]),
    );
    let (mesh, report) = made.unwrap_or_else(|why| panic!("{name}: {why}"));
    if let Err(why) = quality::check(&mesh) {
        panic!("{name}: {why}");
    }
    let measured = quality::measure(&mesh);
    assert_eq!(measured.triangles, 0, "{name}");
    assert!(
        measured.quad.least > 0.7,
        "{name}: the worst cell is {:.3}",
        measured.quad.least
    );
    assert_eq!((report.backup, report.regions.len()), (None, 0), "{name}");
    report.blocks.expect("the blocks").laid.len()
}

/// Keeps: a section without a corner gets blocks from its field. Its
/// lines run from one singular point to the next and on round the
/// section, off each by a fraction of a cell; they end at the first they
/// pass. A disc and a slot with two round ends come out as the O-grid:
/// one block in the middle and four round it.
/// Breaks when: a line that has met no wall when its trace is given up
/// is refused before the rule that ends lines at places has run.
/// No other test sees it: the sections of all others have corners, whose
/// lines and whose neighbours' lines reach a wall.
#[test]
fn a_section_without_a_corner_gets_an_o_grid() {
    let disc = closed(96, |t| [10.0 * t.cos(), 10.0 * t.sin()]);
    assert_eq!(blocks_of("disc", vec![disc]), 5);
    let half = |x: f64, from: f64| Curve::arc([x, 0.0], [x, -from], [x, from], true);
    let slot = Loop {
        edges: [
            half(5.0, 10.0),
            Curve::line([5.0, 10.0], [-5.0, 10.0]),
            half(-5.0, -10.0),
            Curve::line([-5.0, -10.0], [5.0, -10.0]),
        ]
        .map(|curve| Edge { curve, boundary: 0 })
        .to_vec(),
    };
    assert_eq!(blocks_of("slot", vec![slot]), 5);
}

/// Keeps: a line that runs once round the section back to the point it
/// left ends there and stands for the line that left that point the
/// other way round. In an egg the point in the narrow end sends two such
/// lines, and no other point lies within reach of them.
/// Breaks when: a line never ends at the point it left (the two laps,
/// a hair apart, cross each other and the third line of the point: a
/// face without four corners, the egg has no layout).
/// No other test sees it: in a disc, a slot and an ellipse the points
/// lie in pairs or fours on one ring, and a lap ends at the next.
#[test]
fn a_line_that_comes_back_to_its_own_point_ends_there() {
    let egg = closed(200, |t| {
        [15.0 * t.cos(), 9.0 * t.sin() * (1.0 + 0.3 * t.cos())]
    });
    assert_eq!(blocks_of("egg", vec![egg]), 11);
}

/// Keeps: a line that really goes round without an end stops where it
/// meets a line that was there first, also in the partition the cells
/// are counted on, and the counts still fit round every patch. An uneven
/// section with a body in it has one such line.
/// Breaks when: that line is refused, runs on in the partition (faces
/// cut by a line that has no end), or the strips on the two sides of the
/// face it stopped at get counts that do not add up to each other.
/// No other test sees it: every other line ends at a wall or at a place,
/// so every face of the partition has four plain sides.
#[test]
fn a_line_without_an_end_stops_on_another_and_the_cells_still_fit() {
    let blob = closed(240, |t| {
        let r = 10.0 + 2.0 * (2.0 * t).cos() + (t + 0.7).sin() + 0.7 * (3.0 * t + 1.1).cos();
        [1.3 * r * t.cos(), r * t.sin()]
    });
    assert_eq!(
        blocks_of("blob", vec![blob, outlines::circle([1.0, 0.5], 2.5, 0)]),
        17
    );
}
