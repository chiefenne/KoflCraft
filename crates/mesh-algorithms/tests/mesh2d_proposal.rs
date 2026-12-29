//! The blocks of a mesh of quads as a proposal to look at (requirements
//! section 4h, PL-22), on made-up outlines.

use std::collections::HashSet;

use mesh_algorithms::mesh2d::proposal::{self, Across, Proposal};
use mesh_algorithms::mesh2d::quads::{Block, Blocks, Part, Pattern, Region, Report};
use mesh_algorithms::mesh2d::{
    BoundaryEdge, CellKind, Curve, Edge, Loop, Mesh2, Outline, P2, Refusal, block_quads, quality,
};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::{cases, options, wall};

fn area_of_cells(m: &Mesh2, cells: &[usize]) -> f64 {
    cells
        .iter()
        .map(|&c| {
            let points: Vec<P2> = m.cells[c].iter().map(|&v| m.nodes[v]).collect();
            quality::centroid(&points).0
        })
        .sum()
}

/// A slot that ends in a half circle: the wall 0 from the inlet 1 along
/// the bottom, round the end and back along the top.
fn slot_with_a_rounded_end() -> Outline {
    let line = |a, b, boundary| Edge {
        curve: Curve::line(a, b),
        boundary,
    };
    Outline {
        loops: vec![Loop {
            edges: vec![
                line([0.0, 0.0], [3.0, 0.0], 0),
                Edge {
                    curve: Curve::arc([3.0, 0.5], [3.0, 0.0], [3.0, 1.0], true),
                    boundary: 0,
                },
                line([3.0, 1.0], [0.0, 1.0], 0),
                line([0.0, 1.0], [0.0, 0.0], 1),
            ],
        }],
    }
}

/// Keep: a block of the report is a patch of the finished mesh (PL-22).
/// Its sides run along edges of its own cells and close into a loop
/// counter-clockwise, the loop holds exactly the area of its cells, the
/// cells are `cells[0] × cells[1]` quads that no other block has, four
/// of them meet at every node inside it, and side 0 of a block beside a
/// wall lies on the top of the wall layers.
/// The blocks are found again in the mesh after the join, the split and
/// the smoothing: a block mapped to the cells of the grid without the
/// place where the blocks start among the cells (or to nodes at twice
/// the size without the middles of their edges) has a loop that holds
/// another area than its cells. No other test reads the blocks of the
/// report; the tests of the mesh see cells only.
#[test]
fn a_block_of_the_report_is_a_patch_of_the_mesh() {
    for (name, outline, options) in cases() {
        let (m, report) =
            block_quads::mesh(&outline, &options).unwrap_or_else(|e| panic!("{name}: {e}"));
        let blocks = report.blocks.as_ref().expect("blocks");
        assert_eq!(blocks.laid.len(), blocks.blocks, "{name}: count");
        let mut taken: HashSet<usize> = HashSet::new();
        let mut on_layers = 0;
        let mut cells_at = vec![0usize; m.nodes.len()];
        for &v in m.cells.iter().flatten() {
            cells_at[v] += 1;
        }
        for (b, block) in blocks.laid.iter().enumerate() {
            let at = format!("{name}, block {b}");
            assert_eq!(block.quads.len(), block.cells[0] * block.cells[1], "{at}");
            for &q in &block.quads {
                assert!(taken.insert(q), "{at}: cell {q} of two blocks");
            }
            // the sides: a closed loop, each with its count of cells
            let mut edges_of_cells: HashSet<(usize, usize)> = HashSet::new();
            for &q in &block.quads {
                let cell = &m.cells[q];
                for k in 0..4 {
                    edges_of_cells.insert((cell[k], cell[(k + 1) % 4]));
                }
            }
            let mut loop_area = 0.0;
            for (k, side) in block.sides.iter().enumerate() {
                assert_eq!(side.len(), block.cells[k % 2] + 1, "{at}: side {k}");
                assert_eq!(
                    side[side.len() - 1],
                    block.sides[(k + 1) % 4][0],
                    "{at}: side {k} does not end where the next starts"
                );
                for pair in side.windows(2) {
                    // counter-clockwise: the block lies left of its sides
                    assert!(
                        edges_of_cells.contains(&(pair[0], pair[1])),
                        "{at}: side {k} leaves the edges of its cells"
                    );
                    let (p, q) = (m.nodes[pair[0]], m.nodes[pair[1]]);
                    loop_area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
                }
            }
            // inside, a block is a grid: four cells at every node
            let on_sides: HashSet<usize> = block.sides.iter().flatten().copied().collect();
            for &q in &block.quads {
                for &v in &m.cells[q] {
                    assert!(
                        on_sides.contains(&v) || cells_at[v] == 4,
                        "{at}: {} cells at a node inside it",
                        cells_at[v]
                    );
                }
            }
            let cells_area = area_of_cells(&m, &block.quads);
            assert!(
                (loop_area - cells_area).abs() <= 1e-9 * cells_area,
                "{at}: its sides hold {loop_area}, its cells {cells_area}"
            );
            let least = block
                .quads
                .iter()
                .map(|&q| {
                    let points: Vec<P2> = m.cells[q].iter().map(|&v| m.nodes[v]).collect();
                    quality::scaled_jacobian(&points)
                })
                .fold(f64::INFINITY, f64::min);
            assert_eq!(block.least, least, "{at}");
            if block.part != Part::Kite {
                on_layers += 1;
                // nothing of the blocks lies across side 0
                for pair in block.sides[0].windows(2) {
                    assert!(
                        !blocks
                            .laid
                            .iter()
                            .any(|other| other.quads.iter().any(|&q| (0..4).any(|k| (
                                m.cells[q][k],
                                m.cells[q][(k + 1) % 4]
                            ) == (
                                pair[1], pair[0]
                            )))),
                        "{at}: a block across the side on the wall"
                    );
                }
            }
        }
        assert!(on_layers > 0, "{name}");
    }
}

/// Keep: the edges of a proposal fit together (PL-22). Every side of a
/// block is a chain of edges from its corner to the next with the cells
/// of the side between them; an edge has two blocks exactly when a block
/// lies across it, and then both list it; and the cells of the blocks,
/// of the free quads and of the wall layers are all cells of the mesh.
/// A side that is not cut where the block across it ends (the long side
/// of a block beside two shorter ones) becomes an edge with one block
/// that says a block lies across, and its neighbours get edges of their
/// own on the same nodes. The file `blocks.json` and its picture are
/// written from these edges; nothing else checks them.
#[test]
fn the_edges_of_a_proposal_fit_together() {
    let mut with_t = 0;
    for (name, outline, options) in cases() {
        let (m, report) =
            block_quads::mesh(&outline, &options).unwrap_or_else(|e| panic!("{name}: {e}"));
        let proposal = Proposal::of(&m, &report);
        let blocks = &report.blocks.as_ref().expect("blocks").laid;
        assert_eq!(proposal.block_edges.len(), blocks.len(), "{name}");
        let mut seen: HashSet<(usize, usize)> = HashSet::new();
        for edge in &proposal.edges {
            let (first, last) = (edge.nodes[0], edge.nodes[edge.nodes.len() - 1]);
            assert_eq!(proposal.corners[edge.corners[0]].node, first, "{name}");
            assert_eq!(proposal.corners[edge.corners[1]].node, last, "{name}");
            assert_eq!(
                edge.blocks.len() == 2,
                edge.across == Across::Block,
                "{name}: an edge with {} blocks and {:?} across",
                edge.blocks.len(),
                edge.across
            );
            assert!(matches!(edge.blocks.len(), 1 | 2), "{name}");
            for pair in edge.nodes.windows(2) {
                let key = (pair[0].min(pair[1]), pair[0].max(pair[1]));
                assert!(seen.insert(key), "{name}: two edges on one mesh edge");
            }
            if edge.across == Across::Boundary {
                assert!(
                    edge.nodes
                        .iter()
                        .all(|&v| m.boundary.iter().any(|e| e.nodes.contains(&v))),
                    "{name}"
                );
            }
        }
        for (b, block) in blocks.iter().enumerate() {
            for k in 0..4 {
                let side = &proposal.block_edges[b][k];
                assert!(!side.is_empty(), "{name}: block {b} side {k}");
                with_t += usize::from(side.len() > 1);
                let mut at = proposal.block_corners[b][k];
                let mut cells = 0;
                for &(index, forward) in side {
                    let edge = &proposal.edges[index];
                    assert!(edge.blocks.contains(&b), "{name}: block {b} side {k}");
                    let (from, to) = if forward {
                        (edge.corners[0], edge.corners[1])
                    } else {
                        (edge.corners[1], edge.corners[0])
                    };
                    assert_eq!(from, at, "{name}: block {b} side {k} has a gap");
                    at = to;
                    cells += edge.cells();
                }
                assert_eq!(at, proposal.block_corners[b][(k + 1) % 4], "{name}");
                assert_eq!(cells, block.cells[k % 2], "{name}: block {b} side {k}");
            }
        }
        let in_blocks: usize = blocks.iter().map(|b| b.quads.len()).sum();
        let free: usize = report.regions.iter().map(|r| r.cells.len()).sum();
        assert!(in_blocks + free < m.cells.len(), "{name}: no wall layers");
        // the corners where not four cells meet are nodes of the mesh
        // that the report counts too
        let [three, five, other] = proposal.irregular();
        assert!(three <= report.irregular.three, "{name}");
        assert!(five <= report.irregular.five, "{name}");
        assert!(other <= report.irregular.other, "{name}");
    }
    assert!(with_t > 0, "no side beside two blocks on any test outline");
}

/// A mesh of `nx × ny` unit squares; node (i, j) and cell (i, j) by their
/// numbers.
fn squares(nx: usize, ny: usize) -> Mesh2 {
    let node = |i: usize, j: usize| j * (nx + 1) + i;
    let mut m = Mesh2::default();
    for j in 0..=ny {
        for i in 0..=nx {
            m.nodes.push([i as f64, j as f64]);
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            m.cells.push(vec![
                node(i, j),
                node(i + 1, j),
                node(i + 1, j + 1),
                node(i, j + 1),
            ]);
            m.kinds.push(CellKind::Fill);
        }
    }
    let mut edge = |a: usize, b: usize| {
        m.boundary.push(BoundaryEdge {
            nodes: [a, b],
            boundary: 0,
        })
    };
    for i in 0..nx {
        edge(node(i, 0), node(i + 1, 0));
        edge(node(i + 1, ny), node(i, ny));
    }
    for j in 0..ny {
        edge(node(nx, j), node(nx, j + 1));
        edge(node(0, j + 1), node(0, j));
    }
    m
}

/// A block of a hand-made mesh.
fn block(cells: [usize; 2], sides: [Vec<usize>; 4], quads: Vec<usize>) -> Block {
    Block {
        stretch: 0,
        pattern: Pattern::Along,
        part: Part::WallA,
        cells,
        sides,
        quads,
        least: 1.0,
    }
}

/// Keep: a side of a block is cut into edges at every corner of any
/// block that lies on it and wherever what lies across it changes
/// (PL-22), each rule on a hand-made mesh of 4 × 2 squares where the
/// other one does not apply. The block in the bottom row has free quads
/// above its left half and wall layers above its right half: no corner
/// lies there, and without the cut the side is one edge "to free quads"
/// that runs along the layers. Then a block in the top row has a corner
/// of 180° in the middle of that side: the same block lies across on
/// both halves, and without the cut the lower block has one edge where
/// the upper one has two, on the same mesh edges. On the test outlines
/// every such place is a corner of a block and a change of the
/// neighbour at once, so either rule can go there unseen.
#[test]
fn a_side_is_cut_at_every_corner_and_where_the_neighbour_changes() {
    let m = squares(4, 2);
    let node = |i: usize, j: usize| j * 5 + i;
    let lower = block(
        [4, 1],
        [
            (0..=4).map(|i| node(i, 0)).collect(),
            vec![node(4, 0), node(4, 1)],
            (0..=4).rev().map(|i| node(i, 1)).collect(),
            vec![node(0, 1), node(0, 0)],
        ],
        (0..4).collect(),
    );
    let report_of = |laid: Vec<Block>, free: Vec<usize>| Report {
        blocks: Some(Blocks {
            blocks: laid.len(),
            laid,
            ..Blocks::default()
        }),
        regions: if free.is_empty() {
            Vec::new()
        } else {
            vec![Region {
                why: Refusal {
                    message: "made by hand".to_owned(),
                    at: None,
                },
                also: Vec::new(),
                stretches: 0,
                area: free.len() as f64,
                share: 0.25,
                least: 1.0,
                min: [0.0, 1.0],
                max: [2.0, 2.0],
                cells: free,
            }]
        },
        ..Report::default()
    };
    let cut_at = |proposal: &Proposal, at: usize| -> Vec<Across> {
        proposal
            .edges
            .iter()
            .filter(|e| e.nodes[0] == at || e.nodes[e.nodes.len() - 1] == at)
            .filter(|e| e.nodes.iter().all(|&v| m.nodes[v][1] == 1.0))
            .map(|e| e.across)
            .collect()
    };

    // free quads above the left half, wall layers above the right half
    let report = report_of(vec![lower.clone()], vec![4, 5]);
    let proposal = Proposal::of(&m, &report);
    assert_eq!(proposal.block_edges[0][2].len(), 2, "{:?}", proposal.edges);
    let mut across = cut_at(&proposal, node(2, 1));
    across.sort_by_key(|a| *a as usize);
    assert_eq!(across, [Across::Layers, Across::FreeQuads]);
    assert_eq!(proposal.edges.len(), 5);
    assert_eq!(proposal.corners.len(), 5);
    let middle = proposal
        .corners
        .iter()
        .find(|c| c.node == node(2, 1))
        .expect("a corner where the neighbour changes");
    assert!(!middle.on_boundary && middle.cells == 4);

    // a block above with a corner in the middle of the shared side
    let upper = block(
        [4, 1],
        [
            vec![node(0, 1), node(1, 1), node(2, 1)],
            vec![node(2, 1), node(3, 1), node(4, 1)],
            vec![
                node(4, 1),
                node(4, 2),
                node(3, 2),
                node(2, 2),
                node(1, 2),
                node(0, 2),
            ],
            vec![node(0, 2), node(0, 1)],
        ],
        (4..8).collect(),
    );
    let report = report_of(vec![lower, upper], Vec::new());
    let proposal = Proposal::of(&m, &report);
    assert_eq!(proposal.block_edges[0][2].len(), 2, "{:?}", proposal.edges);
    assert_eq!(cut_at(&proposal, node(2, 1)), [Across::Block; 2]);
    assert_eq!(proposal.edges.len(), 7);
    assert_eq!(proposal.corners.len(), 6);
    let mut seen: HashSet<(usize, usize)> = HashSet::new();
    for edge in &proposal.edges {
        assert_eq!(edge.blocks.len() == 2, edge.across == Across::Block);
        for pair in edge.nodes.windows(2) {
            let key = (pair[0].min(pair[1]), pair[0].max(pair[1]));
            assert!(seen.insert(key), "two edges on one mesh edge: {edge:?}");
        }
    }
}

/// Keep: the proposal shows the place where the blocks fail (PL-17,
/// PL-22). Round the rounded end of a slot the blocks end at edges with
/// free quads across, the other edges have a block, the wall layers or
/// the open end across, and the picture numbers the place and tints it,
/// draws every edge of the proposal, writes the cells into the blocks
/// and puts a dot on every inner node where three or five cells meet.
/// An edge judged by the cell on the wrong side of it (the block's own)
/// has a block across everywhere, and a picture that leaves the places,
/// the edges between two blocks or the dots out shows a blocking that
/// looks better than it is; the test outlines but the wing have no such
/// place, and no other test reads what the picture draws.
#[test]
fn the_proposal_shows_the_place_with_free_quads() {
    let outline = slot_with_a_rounded_end();
    let o = options(0.12, 0.01, vec![wall(0.004, 8), None]);
    let (m, report) = block_quads::mesh(&outline, &o).unwrap();
    assert_eq!(report.regions.len(), 1);
    let proposal = Proposal::of(&m, &report);
    let count = |across: Across| proposal.edges.iter().filter(|e| e.across == across).count();
    assert!(count(Across::FreeQuads) >= 2, "{:?}", proposal.edges);
    assert!(count(Across::Layers) >= 2);
    assert!(count(Across::Boundary) >= 2, "the open end");
    assert!(count(Across::Block) >= 1);
    // the edges with free quads across lie at the end of the slot
    for edge in proposal
        .edges
        .iter()
        .filter(|e| e.across == Across::FreeQuads)
    {
        assert!(edge.nodes.iter().all(|&v| m.nodes[v][0] > 2.5));
    }
    let names = vec!["walls".to_owned(), "inlet".to_owned()];
    let notes = vec!["Place 1: a rounded end".to_owned()];
    let picture = proposal::svg(&m, &report, &proposal, &names, &notes, 1200.0, Some("mm"));
    assert!(picture.starts_with("<svg"));
    assert!(picture.contains("free quads where a block failed"));
    assert!(picture.contains("Place 1: a rounded end"));
    assert!(picture.contains(">1</text>"), "the number of the place");
    for block in &report.blocks.as_ref().unwrap().laid {
        if block.cells[0] >= 8 && block.cells[1] >= 4 {
            let label = format!("{}×{}", block.cells[0], block.cells[1]);
            assert!(picture.contains(&label), "{label}");
        }
    }
    // every edge of the proposal is drawn, every cell of the place is
    // tinted, and every inner node with three or five cells has its dot
    let line = |mark: &str| {
        picture
            .lines()
            .find(|l| l.contains(mark))
            .unwrap_or_else(|| panic!("nothing drawn with {mark}"))
    };
    assert_eq!(
        line(r##"stroke="#0b2e6b" stroke-width="1.5""##)
            .matches('M')
            .count(),
        proposal.edges.len()
    );
    assert_eq!(
        line(r##"<path fill="#ffd8a8""##).matches('Z').count(),
        report.regions[0].cells.len()
    );
    let dots = |colour: &str| {
        picture
            .matches(&format!(r#"r="3.6" fill="{colour}" stroke="white""#))
            .count()
    };
    assert!(report.irregular.three > 0 && report.irregular.five > 0);
    assert_eq!(dots("#2f9e44"), report.irregular.three);
    assert_eq!(dots("#e03131"), report.irregular.five);
    // every corner has its number, and the ruler its unit
    for number in 1..=proposal.corners.len() {
        let label = format!(">{number}</text>");
        assert!(
            picture
                .lines()
                .any(|l| l.contains(r#"class="corner""#) && l.contains(&label)),
            "corner {number}"
        );
    }
    assert!(line(r#"class="ruler""#).contains(" mm long"));
    // a mesh without blocks has no proposal
    let (free, made) = mesh_algorithms::mesh2d::quads::mesh(&outline, &o).unwrap();
    assert_eq!(Proposal::of(&free, &made), Proposal::default());
}
