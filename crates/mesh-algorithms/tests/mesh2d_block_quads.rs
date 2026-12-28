//! Quads only from blocks along the centre lines, joined to the wall
//! layers (requirements section 4h, PL-17 to PL-21), on made-up outlines.

use mesh_algorithms::mesh2d::quality::{self, GOOD};
use mesh_algorithms::mesh2d::{CellKind, LayerSpec, Mesh2, Outline, P2, block_quads, quads};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::{cases, options, wall};

/// The test outlines the blocks cannot mesh yet: they get free quads.
const NOT_YET: [&str; 1] = ["three-element wing"];

fn dist(a: P2, b: P2) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

/// The area inside an outline: its outer loop less its holes.
fn area_of(outline: &Outline) -> f64 {
    let mut total = 0.0;
    for l in &outline.loops {
        let mut points: Vec<P2> = Vec::new();
        for e in &l.edges {
            let ts = e.curve.sample(1e-9 * e.curve.length(), 0.0);
            points.extend(ts[..ts.len() - 1].iter().map(|&t| e.curve.point(t)));
        }
        let n = points.len();
        let a: f64 = (0..n)
            .map(|i| {
                let (p, q) = (points[i], points[(i + 1) % n]);
                0.5 * (p[0] * q[1] - q[0] * p[1])
            })
            .sum();
        total += if total == 0.0 { a.abs() } else { -a.abs() };
    }
    total
}

/// Keep: asked for quads in blocks, every test outline gets a mesh of
/// quads only that is one valid covering of the part with every cell good
/// (PL-17, PL-21, PL-37), and the report says how it was made: in blocks
/// along the centre lines for all outlines but the ones named in
/// `NOT_YET`, with at most a quarter of the nodes where not four cells
/// meet that free quads leave (PL-20); with free quads and the reason for
/// the named ones. Each rule of the join breaks it when taken out: a wall
/// with fewer cells than its curve needs collapses cells at the vane
/// tails of the channel, centre-line nodes that ignore the wall nodes
/// leave a flat cell beside a vane, and a backup that is dropped turns
/// the wing into an error. The tests of the blocks stop at the grid of
/// the inside and never see the layers.
#[test]
fn the_test_outlines_are_meshed_in_blocks_or_say_why_not() {
    for (name, outline, options) in cases() {
        let (m, report) =
            block_quads::mesh(&outline, &options).unwrap_or_else(|e| panic!("{name}: {e}"));
        quality::check(&m).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(m.cells.iter().all(|c| c.len() == 4), "{name}: not a quad");
        let q = quality::measure(&m);
        assert_eq!((q.triangles, q.quads), (0, m.cells.len()), "{name}");
        assert_eq!(q.quad.folded + q.quad.poor + q.quad.flagged, 0, "{name}");
        assert!(q.quad.least >= GOOD, "{name}: {}", q.quad.least);
        let exact = area_of(&outline);
        assert!(
            (q.area - exact).abs() <= 2e-3 * exact,
            "{name}: area {} against {exact}",
            q.area
        );
        assert_eq!(report.irregular, quads::irregular(&m), "{name}");
        assert!(
            m.boundary
                .iter()
                .flat_map(|e| e.nodes)
                .all(|v| v < m.free_from)
        );
        match (&report.blocks, &report.backup) {
            (Some(blocks), None) => {
                assert!(
                    !NOT_YET.contains(&name),
                    "{name} is meshed in blocks now: take it off the list"
                );
                assert!(blocks.blocks >= 4, "{name}: {blocks:?}");
                assert!(blocks.flagged.is_empty(), "{name}: {blocks:?}");
                assert_eq!((report.pairs, report.singles), (0, 0), "{name}");
                let (_, free) = quads::mesh(&outline, &options).unwrap();
                assert!(
                    4 * report.irregular.total() <= free.irregular.total(),
                    "{name}: {:?} in blocks, {:?} with free quads",
                    report.irregular,
                    free.irregular
                );
            }
            (None, Some(why)) => {
                assert!(NOT_YET.contains(&name), "{name}: no blocks, {why}");
                assert!(!why.message.is_empty() && why.at.is_some(), "{why:?}");
                assert!(report.pairs > 0, "{name}: {report:?}");
            }
            other => panic!("{name}: blocks and backup at once or neither: {other:?}"),
        }
    }
}

/// Keep: where the blocks and the wall layers are joined, the nodes of a
/// boundary lie on its curves and every boundary keeps its length. The
/// join puts a column of layer nodes under every wall node of the blocks,
/// between two columns that were built, and one piece of wall may run
/// over a joint of two arcs: a foot left on the chord between the built
/// feet, or a piece measured on the wrong arc, breaks it. The quality
/// limits pass either way, and the test of the free quads never moves a
/// column.
#[test]
fn the_nodes_of_a_boundary_lie_on_its_curves_in_a_block_mesh() {
    for (name, outline, options) in cases() {
        if NOT_YET.contains(&name) {
            continue;
        }
        let (m, _) = block_quads::mesh_from_blocks(&outline, &options)
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let boundaries = options.layers.len();
        let mut meshed = vec![0.0; boundaries];
        let mut drawn = vec![0.0; boundaries];
        let mut span = 0.0f64;
        for l in &outline.loops {
            for e in &l.edges {
                drawn[e.boundary] += e.curve.length();
                span = span.max(e.curve.length());
            }
        }
        for e in &m.boundary {
            let (a, b) = (m.nodes[e.nodes[0]], m.nodes[e.nodes[1]]);
            meshed[e.boundary] += dist(a, b);
            for p in [a, b] {
                let off = outline
                    .loops
                    .iter()
                    .flat_map(|l| &l.edges)
                    .filter(|c| c.boundary == e.boundary)
                    .map(|c| c.curve.distance(p))
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    off <= 1e-9 * span,
                    "{name}: a node {off} off boundary {}",
                    e.boundary
                );
            }
        }
        for b in 0..boundaries {
            assert!(
                meshed[b] <= drawn[b] * (1.0 + 1e-9) && meshed[b] >= 0.995 * drawn[b],
                "{name}: boundary {b} is {} long in the mesh, {} drawn",
                meshed[b],
                drawn[b]
            );
        }
    }
}

/// Keep: a wall is as fine in a block mesh as its sizes ask (PL-13, the
/// cells on a circle and the smallest cell are rules for the wall): every
/// boundary with layers has at least 85 % of the cells that the free
/// quads give it, which are sized from the same field. A block has the
/// same count of cells on its two walls, so one of them gives way: where
/// the finer wall does not decide (the mean of the two, say), the airfoil
/// is left with 59 % of its cells and a vane of the channel with 76 %,
/// in a mesh that passes every quality limit with fewer cells.
#[test]
fn a_wall_is_as_fine_in_a_block_mesh_as_its_sizes_ask() {
    for (name, outline, options) in cases() {
        if NOT_YET.contains(&name) {
            continue;
        }
        let (m, _) = block_quads::mesh_from_blocks(&outline, &options)
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let (free, _) = quads::mesh(&outline, &options).unwrap();
        let on = |mesh: &Mesh2, boundary: usize| {
            mesh.boundary
                .iter()
                .filter(|e| e.boundary == boundary)
                .count()
        };
        for (boundary, layers) in options.layers.iter().enumerate() {
            if layers.is_none() {
                continue;
            }
            let (blocks, asked) = (on(&m, boundary), on(&free, boundary));
            assert!(
                100 * blocks >= 85 * asked,
                "{name}: boundary {boundary} has {blocks} cells in blocks, {asked} with free quads"
            );
        }
    }
}

/// The layer nodes round the cylinder of the duct, counted by the layer
/// height they stand at.
fn rings_round_the_cylinder(m: &Mesh2, built: LayerSpec) -> Vec<usize> {
    let centre = [1.5, 1.0];
    let mut on_ring = vec![0usize; built.count + 1];
    let mut seen = vec![false; m.nodes.len()];
    for (c, _) in m
        .cells
        .iter()
        .zip(&m.kinds)
        .filter(|(_, k)| **k == CellKind::Layer)
    {
        for &v in c {
            if std::mem::replace(&mut seen[v], true) {
                continue;
            }
            let h = dist(m.nodes[v], centre) - 0.3;
            let k = (0..=built.count)
                .find(|&k| {
                    let asked = if k == 0 { 0.0 } else { built.height(k) };
                    (h - asked).abs() <= 1e-4 * built.total()
                })
                .unwrap_or_else(|| panic!("a layer node {h} off the wall, at no layer height"));
            on_ring[k] += 1;
        }
    }
    on_ring
}

/// Keep: a wall keeps its own ring of layers in a block mesh (PL-18,
/// PL-09, PL-10): round the cylinder every wall edge has `count` layer
/// cells and every layer node stands at a layer height, also in the
/// columns that were put under the wall nodes of the blocks between two
/// built columns. A column placed on the chords between its neighbours
/// stands lower than its layer, by 1 - cos of half the angle between the
/// built columns (a quarter of a percent on this cylinder, 3 % where they
/// stand 30° apart), so the first cell height (the y+ of the wall) would
/// wave along the wall; no quality limit sees that.
#[test]
fn a_wall_keeps_every_layer_at_its_height_in_a_block_mesh() {
    let outline = outlines::cylinder_in_duct();
    let spec = LayerSpec {
        first: 0.004,
        growth: 1.2,
        count: 8,
    };
    let o = options(0.12, 0.005, vec![None, None, None, Some(spec)]);
    let (m, report) = block_quads::mesh_from_blocks(&outline, &o).unwrap();
    assert!(report.layers.is_empty(), "{:?}", report.layers);
    let on_wall = m.boundary.iter().filter(|e| e.boundary == 3).count();
    let layer_cells = m.kinds.iter().filter(|k| **k == CellKind::Layer).count();
    assert_eq!(layer_cells, on_wall * spec.count);
    let on_ring = rings_round_the_cylinder(&m, spec);
    assert!(on_ring.iter().all(|&n| n == on_wall), "{on_ring:?}");
    assert!(on_wall >= 32, "{on_wall} cells round the cylinder");
}

/// Keep: the fan at a sharp tip stays as it was divided when blocks are
/// joined to it (PL-12, PL-37): one cell at the tip for each sector, each
/// of them good. The blocks put their own nodes on the tops of the fan; a
/// column under such a node would cut a sector in two, and the two cells
/// at the tip then have half the angle and a scaled Jacobian of 0.28. The
/// test over all outlines would fail at the airfoil only by its limit,
/// without saying that the fan is the cause.
#[test]
fn the_fan_at_a_sharp_tip_keeps_its_sectors_in_a_block_mesh() {
    let o = options(0.5, 0.0005, vec![wall(0.0002, 20), None]);
    let (m, report) = block_quads::mesh_from_blocks(&outlines::airfoil_in_box(), &o).unwrap();
    assert!(report.blocks.is_some());
    assert_eq!(m.corners.len(), 1, "{:?}", m.corners);
    let tail = &m.corners[0];
    let tip = m
        .nodes
        .iter()
        .position(|&p| dist(p, tail.at) < 1e-12)
        .expect("the node of the tip");
    let at_tip: Vec<&Vec<usize>> = m.cells.iter().filter(|c| c.contains(&tip)).collect();
    // one kite for each sector, and the two wall cells beside the fan
    assert_eq!(at_tip.len(), tail.fan_sectors + 2);
    for cell in at_tip {
        let p: Vec<P2> = cell.iter().map(|&v| m.nodes[v]).collect();
        let value = quality::scaled_jacobian(&p);
        assert!(value >= GOOD, "a cell at the tip: {value}");
    }
}

/// A plate on a symmetry line: the lower edge is a symmetry line (1) up
/// to x = 1 and the plate (0) from there; inlet 2, top 3, outlet 4. The
/// layers of the plate end with their side open to the inside.
fn plate_on_symmetry() -> Outline {
    Outline {
        loops: vec![outlines::ring(
            &[[0.0, 0.0], [1.0, 0.0], [3.0, 0.0], [3.0, 1.0], [0.0, 1.0]],
            &[1, 0, 4, 3, 2],
        )],
    }
}

/// Keep: where the blocks cannot be made, the part still gets its quads
/// and the report says why and where (PL-17: free quads are the backup,
/// the report says where). The layers of a plate on a symmetry line end
/// with their side open to the inside, which the blocks cannot be joined
/// to yet: asked for blocks only, the mesher refuses with the place;
/// asked for quads, it gives the same mesh as the free quads and keeps
/// the refusal in the report. A backup that swallowed the reason, or one
/// that gave a mesh other than the free quads, breaks it; on the test
/// outlines the backup is only seen as long as the wing needs it.
#[test]
fn a_part_the_blocks_cannot_mesh_gets_free_quads_and_the_reason() {
    let spec = LayerSpec {
        first: 0.004,
        growth: 1.2,
        count: 8,
    };
    let outline = plate_on_symmetry();
    let o = options(0.1, 0.002, vec![Some(spec), None, None, None, None]);
    let refused = block_quads::mesh_from_blocks(&outline, &o).expect_err("no blocks here yet");
    assert!(refused.message.contains("open to the inside"), "{refused}");
    let at = refused.at.expect("the place");
    assert!(dist(at, [1.0, 0.0]) <= spec.total() + 1e-9, "{at:?}");
    let (m, report) = block_quads::mesh(&outline, &o).unwrap();
    assert!(report.blocks.is_none());
    let why = report.backup.as_ref().expect("the reason");
    assert_eq!(
        (why.message.as_str(), why.at),
        (refused.message.as_str(), refused.at)
    );
    let (free, _) = quads::mesh(&outline, &o).unwrap();
    assert_eq!(m.nodes, free.nodes);
    assert_eq!(m.cells, free.cells);
    quality::check(&m).unwrap();
}
