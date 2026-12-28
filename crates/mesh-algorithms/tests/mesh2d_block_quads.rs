//! Quads only from blocks along the centre lines, joined to the wall
//! layers (requirements section 4h, PL-17 to PL-21), on made-up outlines.

use std::collections::HashMap;

use mesh_algorithms::mesh2d::block_quads::Folded;
use mesh_algorithms::mesh2d::quality::{self, GOOD, KEPT};
use mesh_algorithms::mesh2d::{
    CellKind, Curve, Edge, LayerSpec, Loop, Mesh2, Outline, P2, block_quads, quads,
};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::{cases, options, wall};

/// The test outlines with a place the blocks cannot mesh: there they get
/// free quads, and keep their blocks everywhere else.
const WITH_FREE_QUADS: [&str; 1] = ["three-element wing"];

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
/// (PL-17, PL-21, PL-37), and it is made in blocks along the centre
/// lines: where all blocks hold, no triangle is joined and the mesh has at
/// most a quarter of the nodes where not four cells meet that free quads
/// leave (PL-20); on the outlines named in `WITH_FREE_QUADS` the blocks
/// stay but for a few places, which get free quads on at most 2 % of the
/// area, and the mesh has at most half the irregular nodes of free quads.
/// Each rule of the join breaks it when taken out: a wall with fewer
/// cells than its curve needs collapses cells at the vane tails of the
/// channel, centre-line nodes that ignore the wall nodes leave a flat
/// cell beside a vane, and blocks that are given up for the whole part
/// when one of them fails (as before part 2c) leave the wing without
/// blocks. The tests of the blocks stop at the grid of the inside and
/// never see the layers.
#[test]
fn the_test_outlines_are_meshed_in_blocks() {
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
        let Some(blocks) = &report.blocks else {
            panic!("{name}: no blocks: {:?}", report.backup);
        };
        assert!(report.backup.is_none(), "{name}: {:?}", report.backup);
        assert!(blocks.blocks >= 4, "{name}: {blocks:?}");
        assert!(blocks.flagged.is_empty(), "{name}: {blocks:?}");
        let (_, free) = quads::mesh(&outline, &options).unwrap();
        let share: f64 = report.regions.iter().map(|r| r.share).sum();
        if WITH_FREE_QUADS.contains(&name) {
            assert!(
                !report.regions.is_empty(),
                "{name} is meshed in blocks alone now: take it off the list"
            );
            assert!(share <= 0.02, "{name}: free quads on {share} of the area");
            assert!(report.pairs > 0, "{name}: {report:?}");
            assert!(
                2 * report.irregular.total() <= free.irregular.total(),
                "{name}: {:?} in blocks, {:?} with free quads",
                report.irregular,
                free.irregular
            );
        } else {
            assert!(report.regions.is_empty(), "{name}: {:?}", report.regions);
            assert_eq!((report.pairs, report.singles), (0, 0), "{name}");
            assert!(
                4 * report.irregular.total() <= free.irregular.total(),
                "{name}: {:?} in blocks, {:?} with free quads",
                report.irregular,
                free.irregular
            );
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
/// that gave a mesh other than the free quads, breaks it; no test outline
/// needs the backup for the whole part any more.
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

fn wing() -> (Outline, mesh_algorithms::mesh2d::Options) {
    let (_, outline, options) = cases()
        .into_iter()
        .find(|c| c.0 == "three-element wing")
        .expect("the wing");
    (outline, options)
}

/// Keep: the report names every place with free quads in a mesh of blocks
/// (PL-17: the report names the places and the share of the area). On the
/// wing these are two: the place under the main element that no block
/// covers, and the thin fan of blocks above the slat that was laid folded
/// and is not good after untangling. Each region has its reason with a
/// place inside its box, its cells (they hang together, and no cell of
/// another region touches them), and the area, share and least scaled
/// Jacobian that these cells measure; the largest comes first, and both
/// lie beside the wing. A reason kept for the first region only, a share
/// of something other than the whole mesh, or cells numbered before the
/// split breaks it; the test of the outlines only adds up the shares.
#[test]
fn the_report_names_the_places_with_free_quads_on_the_wing() {
    let (outline, options) = wing();
    let (m, report) = block_quads::mesh_from_blocks(&outline, &options).unwrap();
    assert!(report.backup.is_none());
    assert_eq!(report.regions.len(), 2, "{:?}", report.regions);
    let total = quality::measure(&m).area;
    let mut region_of: Vec<Option<usize>> = vec![None; m.cells.len()];
    for (r, region) in report.regions.iter().enumerate() {
        let (mut area, mut least) = (0.0, f64::INFINITY);
        for &ci in &region.cells {
            assert!(region_of[ci].replace(r).is_none(), "cell {ci} twice");
            assert_eq!(m.kinds[ci], CellKind::Fill);
            let points: Vec<P2> = m.cells[ci].iter().map(|&v| m.nodes[v]).collect();
            area += quality::centroid(&points).0;
            least = least.min(quality::scaled_jacobian(&points));
            for p in points {
                assert!((0..2).all(|k| region.min[k] <= p[k] && p[k] <= region.max[k]));
            }
        }
        assert!(!region.cells.is_empty());
        assert!((region.area - area).abs() <= 1e-9 * area, "{region:?}");
        assert!((region.share - area / total).abs() <= 1e-9, "{region:?}");
        assert_eq!(region.least, least);
        assert!(least >= GOOD, "free quads of {least}");
        // beside the wing, not out in the far field
        assert!(region.min[0] > -1.0 && region.max[0] < 1.5, "{region:?}");
        assert!(region.min[1] > -2.5 && region.max[1] < 1.5, "{region:?}");
        let at = region.why.at.expect("the place of the reason");
        assert!(
            (0..2).all(|k| region.min[k] <= at[k] && at[k] <= region.max[k]),
            "{region:?}"
        );
        assert!(region.also.is_empty(), "{region:?}");
    }
    assert!(report.regions[0].area >= report.regions[1].area);
    // the cells of a region hang together, and two regions do not touch
    let mut across: HashMap<(usize, usize), usize> = HashMap::new();
    for (ci, cell) in m.cells.iter().enumerate() {
        for k in 0..4 {
            across.insert((cell[k], cell[(k + 1) % 4]), ci);
        }
    }
    let neighbours = |ci: usize| {
        let cell = &m.cells[ci];
        (0..4)
            .filter_map(|k| across.get(&(cell[(k + 1) % 4], cell[k])).copied())
            .collect::<Vec<_>>()
    };
    for (r, region) in report.regions.iter().enumerate() {
        let mut reached = vec![region.cells[0]];
        let mut seen = vec![false; m.cells.len()];
        seen[region.cells[0]] = true;
        while let Some(ci) = reached.pop() {
            for other in neighbours(ci) {
                match region_of[other] {
                    Some(of) => assert_eq!(of, r, "two regions touch"),
                    None => continue,
                }
                if !std::mem::replace(&mut seen[other], true) {
                    reached.push(other);
                }
            }
        }
        assert!(
            region.cells.iter().all(|&ci| seen[ci]),
            "region {r} is in pieces"
        );
    }
    // why: no block there, and blocks that were laid folded
    let gap = report
        .regions
        .iter()
        .find(|r| r.stretches == 0)
        .expect("the place without blocks");
    assert_eq!(gap.why.message, "no block covers this place");
    assert!(gap.max[1] < 0.0, "under the main element: {gap:?}");
    let fan = report
        .regions
        .iter()
        .find(|r| r.stretches == 1)
        .expect("the place of the blocks taken out");
    assert!(
        fan.why.message.contains("laid folded") && fan.why.message.contains("after untangling"),
        "{}",
        fan.why
    );
    assert!(fan.min[1] > 0.0, "above the slat: {fan:?}");
    // away from these places the mesh is blocks: few nodes where not
    // four cells meet
    let mut cells_at = vec![0usize; m.nodes.len()];
    let mut in_region = vec![false; m.nodes.len()];
    for (ci, cell) in m.cells.iter().enumerate() {
        for &v in cell {
            cells_at[v] += 1;
            in_region[v] |= region_of[ci].is_some();
        }
    }
    let mut on_outline = vec![false; m.nodes.len()];
    for v in m.boundary.iter().flat_map(|e| e.nodes) {
        on_outline[v] = true;
    }
    let irregular = (0..m.nodes.len())
        .filter(|&v| !on_outline[v] && !in_region[v] && cells_at[v] != 4)
        .count();
    let (_, free) = quads::mesh(&outline, &options).unwrap();
    assert!(
        8 * irregular <= free.irregular.total(),
        "{irregular} irregular nodes away from the free quads, {} in a mesh of free quads",
        free.irregular.total()
    );
}

/// Keep: blocks that are laid with folded cells are untangled before
/// free quads take their place, and stay only when they come out good
/// (PL-21; the three ways are measured in research/mesher-2d.md, ALG-16).
/// On the wing every way gives a valid mesh of quads; untangled, more
/// blocks stay than without (and far less area gets free quads), but
/// kept as they come they have cells between the two limits, which the
/// way that is built does not leave. On the channel at twice its largest
/// cell size one stretch is laid folded: untangled it is good and the
/// whole inside stays in blocks, without untangling the place gets free
/// quads. An untangling that moved the nodes round a place without
/// blocks leaves an opening whose edges cross (the wing is refused), one
/// that is skipped gives the channel its free quads, and a limit of 0.2
/// for untangled blocks leaves the flagged cells. The test of the
/// outlines fails with each of the three as well, but only on the wing
/// and only by its worst cell or its share of free quads, which do not
/// say what went wrong; it does not mesh the channel at this size and
/// does not set the three ways side by side.
#[test]
fn blocks_laid_folded_are_untangled_and_stay_when_they_are_good() {
    let (outline, options) = wing();
    let made = |folded: Folded| {
        let (m, report) = block_quads::mesh_from_blocks_with(&outline, &options, folded)
            .unwrap_or_else(|e| panic!("{folded:?}: {e}"));
        quality::check(&m).unwrap_or_else(|e| panic!("{folded:?}: {e}"));
        assert!(m.cells.iter().all(|c| c.len() == 4), "{folded:?}");
        let q = quality::measure(&m);
        let share: f64 = report.regions.iter().map(|r| r.share).sum();
        let blocks = report.blocks.expect("blocks").blocks;
        (q.quad.least, blocks, share)
    };
    let (good, kept, without) = (
        made(Folded::UntangleToGood),
        made(Folded::Untangle),
        made(Folded::FreeQuads),
    );
    assert!(good.0 >= GOOD, "{good:?}");
    assert!(kept.0 >= KEPT && kept.0 < GOOD, "{kept:?}");
    assert!(without.0 >= KEPT, "{without:?}");
    assert!(
        kept.1 > good.1 && good.1 > without.1,
        "{kept:?} {good:?} {without:?}"
    );
    assert!(4.0 * good.2 < without.2, "{good:?} {without:?}");

    let (_, channel, mut coarse) = cases()
        .into_iter()
        .find(|c| c.0 == "channel")
        .expect("the channel");
    coarse.size.max *= 2.0;
    let (m, report) = block_quads::mesh_from_blocks(&channel, &coarse).unwrap();
    quality::check(&m).unwrap();
    assert!(report.regions.is_empty(), "{:?}", report.regions);
    assert!(quality::measure(&m).quad.least >= GOOD);
    let (m, at_once) =
        block_quads::mesh_from_blocks_with(&channel, &coarse, Folded::FreeQuads).unwrap();
    quality::check(&m).unwrap();
    assert_eq!(at_once.regions.len(), 1, "{:?}", at_once.regions);
    assert!(
        at_once.regions[0]
            .why
            .message
            .contains("folded as they are laid"),
        "{}",
        at_once.regions[0].why
    );
    assert!(at_once.blocks.unwrap().blocks < report.blocks.unwrap().blocks);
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

/// Keep: a place where no block can be built gets free quads, and the
/// rest of the part keeps its blocks (PL-17). The centre line of a slot
/// ends in the middle of its rounded end, which has no block pattern yet:
/// the straight part is meshed in blocks, the rounded end alone in free
/// quads, the wall keeps its layers all round, and the report names the
/// end as the reason. Blocks that are given up as a whole when one place
/// has none (as before part 2c) leave the slot to the backup of free
/// quads everywhere; on the test outlines every stretch can be built, so
/// they do not show it.
#[test]
fn a_rounded_end_gets_free_quads_and_the_rest_keeps_its_blocks() {
    let outline = slot_with_a_rounded_end();
    let o = options(0.12, 0.01, vec![wall(0.004, 8), None]);
    let (m, report) = block_quads::mesh(&outline, &o).unwrap();
    quality::check(&m).unwrap();
    assert!(m.cells.iter().all(|c| c.len() == 4));
    let q = quality::measure(&m);
    assert!(q.quad.least >= GOOD, "{}", q.quad.least);
    let exact = area_of(&outline);
    assert!(
        (q.area - exact).abs() <= 2e-3 * exact,
        "{} of {exact}",
        q.area
    );
    assert!(report.backup.is_none(), "{:?}", report.backup);
    let blocks = report.blocks.as_ref().expect("blocks in the straight part");
    assert!(blocks.blocks >= 3 && blocks.along >= 1, "{blocks:?}");
    assert_eq!(report.regions.len(), 1, "{:?}", report.regions);
    let end = &report.regions[0];
    assert!(end.why.message.contains("rounded end"), "{}", end.why);
    let at = end.why.at.expect("the place");
    assert!(dist(at, [3.0, 0.5]) < 0.05, "{at:?}");
    assert!(end.min[0] > 2.9, "free quads from x {} on", end.min[0]);
    assert!(end.share > 0.03 && end.share < 0.12, "{}", end.share);
    // the layers run round the end as along the straight wall
    let on_wall = m.boundary.iter().filter(|e| e.boundary == 0).count();
    let layer_cells = m.kinds.iter().filter(|k| **k == CellKind::Layer).count();
    assert_eq!(layer_cells, on_wall * 8);
}
