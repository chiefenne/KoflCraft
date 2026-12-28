//! The cells of the patches of the cross field of a 2D part: counts
//! that fit round every patch and a grid in each (requirements section
//! 4h, PL-19; research/mesher-2d.md, step 2 part 3f).

use std::collections::HashMap;

use mesh_algorithms::block::cross_field::{Field, Options};
use mesh_algorithms::mesh2d::blocks::Grid;
use mesh_algorithms::mesh2d::patch_grid::{self, Laid};
use mesh_algorithms::mesh2d::patches::Kind;
use mesh_algorithms::mesh2d::{P2, block_quads, field};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::cases;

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
    ("plate with holes", 48, 738, 0.25),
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
