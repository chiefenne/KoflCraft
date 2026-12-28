//! The all-quad mesh of the 2D mesher on made-up outlines (requirements
//! section 4h, PL-17, PL-18): quad layers at the walls, free quads in the
//! rest.

use mesh_algorithms::mesh2d::quality::{self, GOOD};
use mesh_algorithms::mesh2d::{CellKind, LayerSpec, Outline, P2, quads};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

use outlines::{cases, options, wall};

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

/// Keep: asked for quads, every test outline gets a mesh of quads only
/// that is one valid covering of the part (PL-17): no triangle is left,
/// the cells run counter-clockwise and meet edge to edge, every cell is
/// good (PL-37), their areas add up to the area of the outline, and the
/// report counts what the mesh holds. A split that left the triangle at
/// the tip of a fan, a pairing that used a triangle twice, or a smoothing
/// that folded a cell breaks it; the tests of the mixed mesh never ask
/// for quads.
#[test]
fn every_test_outline_gets_quads_only_over_its_whole_area() {
    for (name, outline, options) in cases() {
        let (m, report) = quads::mesh(&outline, &options).unwrap_or_else(|e| panic!("{name}: {e}"));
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
        // a pair is four quads, a single triangle three
        let inside = m.kinds.iter().filter(|k| **k == CellKind::Fill).count();
        assert_eq!(inside, 4 * report.pairs + 3 * report.singles, "{name}");
        assert!(report.pairs > 10 * report.singles, "{name}: {report:?}");
        assert_eq!(report.irregular, quads::irregular(&m), "{name}");
        assert!(report.smoothing.kept, "{name}: {:?}", report.smoothing);
        // the nodes that stay come first
        assert!(
            m.boundary
                .iter()
                .flat_map(|e| e.nodes)
                .all(|v| v < m.free_from)
        );
    }
}

/// Keep: the nodes the split adds to a boundary lie on its curves, not on
/// the chords of the mesh at twice the size, and every boundary keeps its
/// length. A split that put the new node of a wall edge at the middle of
/// its chord leaves every second wall node inside the circle: a cylinder
/// would come out as a polygon of half the corners. The area test allows
/// for chords and would not see it.
#[test]
fn the_nodes_of_a_boundary_lie_on_its_curves() {
    for (name, outline, options) in cases() {
        let (m, _) = quads::mesh(&outline, &options).unwrap_or_else(|e| panic!("{name}: {e}"));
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

/// The layer nodes round the cylinder of the duct, counted by the layer
/// height they stand at.
fn rings_round_the_cylinder(m: &mesh_algorithms::mesh2d::Mesh2, built: LayerSpec) -> Vec<usize> {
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

/// Keep: a wall gets the layers that were asked for in a mesh of quads
/// too (PL-09, PL-10), although they are built two at a time and split.
/// Round the cylinder there are `count` quads on every wall edge and
/// every layer node stands at a layer height, the new ones between two
/// built layers and on the new columns as well. A split that halved every
/// built layer (heights h, h, g² h, g² h in place of h, g h, g² h, g³ h),
/// or that left the new columns on the chords between their neighbours,
/// breaks it; the quality limits pass either way.
#[test]
fn a_free_wall_has_every_layer_at_its_height() {
    let outline = outlines::cylinder_in_duct();
    let spec = LayerSpec {
        first: 0.004,
        growth: 1.2,
        count: 8,
    };
    let o = options(0.12, 0.005, vec![None, None, None, Some(spec)]);
    let (m, report) = quads::mesh(&outline, &o).unwrap();
    assert!(report.layers.is_empty(), "{:?}", report.layers);
    let on_wall = m.boundary.iter().filter(|e| e.boundary == 3).count();
    let layer_cells = m.kinds.iter().filter(|k| **k == CellKind::Layer).count();
    assert_eq!(layer_cells, on_wall * spec.count);
    let on_ring = rings_round_the_cylinder(&m, spec);
    // a closed ring: as many nodes at every height as on the wall
    assert!(on_ring.iter().all(|&n| n == on_wall), "{on_ring:?}");
    // and the wall is as fine as asked: 32 cells on a circle at least
    assert!(on_wall >= 32, "{on_wall} cells round the cylinder");
}

/// Keep: an odd count of layers cannot be built two at a time; it gets
/// one layer more at the same first height and the same thickness, and
/// the report says so. A mesher that silently built one layer less, or
/// kept the growth and so a thicker stack than asked, breaks it; the
/// engineer would get a y+ or a layer thickness that was not asked for
/// without a word.
#[test]
fn an_odd_count_of_layers_gets_one_more_and_says_so() {
    let outline = outlines::cylinder_in_duct();
    let spec = LayerSpec {
        first: 0.004,
        growth: 1.2,
        count: 7,
    };
    let o = options(0.12, 0.005, vec![None, None, None, Some(spec)]);
    let (m, report) = quads::mesh(&outline, &o).unwrap();
    assert_eq!(report.layers.len(), 1, "{:?}", report.layers);
    let change = report.layers[0];
    assert_eq!((change.boundary, change.asked), (3, spec));
    let built = change.built;
    assert_eq!((built.count, built.first), (8, spec.first));
    assert!(
        built.growth > 1.0 && built.growth < spec.growth,
        "{built:?}"
    );
    assert!((built.total() - spec.total()).abs() <= 1e-9 * spec.total());
    let on_wall = m.boundary.iter().filter(|e| e.boundary == 3).count();
    let on_ring = rings_round_the_cylinder(&m, built);
    assert!(on_ring.iter().all(|&n| n == on_wall), "{on_ring:?}");
}

/// Keep: where a layered wall meets an edge without layers (an inlet), the
/// layers end on that edge at their heights (PL-13) in a mesh of quads
/// too: the new node between two built layers is put on the inlet at the
/// height of the layer between them. A split that put it at the middle of
/// the built edge gives the inlet layers of equal height in pairs; the
/// test of the cylinder has no stack that ends on an open edge.
#[test]
fn layers_end_on_an_open_edge_at_their_heights() {
    let outline = outlines::cylinder_in_duct();
    let spec = LayerSpec {
        first: 0.004,
        growth: 1.2,
        count: 8,
    };
    let o = options(0.12, 0.005, vec![Some(spec), None, None, None]);
    let (m, _) = quads::mesh(&outline, &o).unwrap();
    let mut ys: Vec<f64> = m
        .boundary
        .iter()
        .filter(|e| e.boundary == 1)
        .flat_map(|e| e.nodes)
        .map(|v| {
            assert!(m.nodes[v][0].abs() < 1e-12);
            m.nodes[v][1]
        })
        .collect();
    ys.sort_by(f64::total_cmp);
    ys.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
    for k in 1..=spec.count {
        assert!(
            (ys[k] - spec.height(k)).abs() < 1e-9,
            "layer {k} at {}",
            ys[k]
        );
        let from_top = ys[ys.len() - 1 - k];
        assert!(
            (2.0 - from_top - spec.height(k)).abs() < 1e-9,
            "layer {k} below the upper wall"
        );
    }
}

/// A plate on a symmetry line: the lower edge is a symmetry line (1) up
/// to x = 1 and the plate (0) from there; inlet 2, top 3, outlet 4. The
/// wall runs straight on into an edge without layers.
fn plate_on_symmetry() -> Outline {
    Outline {
        loops: vec![outlines::ring(
            &[[0.0, 0.0], [1.0, 0.0], [3.0, 0.0], [3.0, 1.0], [0.0, 1.0]],
            &[1, 0, 4, 3, 2],
        )],
    }
}

/// Keep: a stack that ends square, with its side open to the inside (a
/// plate on a symmetry line), is split together with the quads beside it:
/// the new nodes on its side are shared, at the layer heights, and the
/// mesh stays one valid covering with good cells. A split that put the
/// new nodes of the side at the middles of its edges on one side only, or
/// at different places for the stack and for the inside, leaves hanging
/// nodes or overlapping cells there; the test outlines end their stacks
/// on open edges only.
#[test]
fn a_stack_that_ends_square_is_split_with_the_quads_beside_it() {
    let spec = LayerSpec {
        first: 0.004,
        growth: 1.2,
        count: 8,
    };
    let outline = plate_on_symmetry();
    let o = options(0.1, 0.002, vec![Some(spec), None, None, None, None]);
    let (m, _) = quads::mesh(&outline, &o).unwrap();
    quality::check(&m).unwrap();
    assert!(m.cells.iter().all(|c| c.len() == 4));
    let q = quality::measure(&m);
    assert!(q.quad.least >= GOOD, "{}", q.quad.least);
    let exact = area_of(&outline);
    assert!((q.area - exact).abs() <= 1e-9 * exact);
    // the side of the stack stands on the foot of the plate: its nodes at
    // every layer height
    let mut side: Vec<f64> = m
        .nodes
        .iter()
        .filter(|p| (p[0] - 1.0).abs() < 1e-12 && p[1] <= spec.total() + 1e-12)
        .map(|p| p[1])
        .collect();
    side.sort_by(f64::total_cmp);
    assert_eq!(side.len(), spec.count + 1, "{side:?}");
    for (k, y) in side.iter().enumerate() {
        let asked = if k == 0 { 0.0 } else { spec.height(k) };
        assert!((y - asked).abs() < 1e-9, "layer {k} at {y}");
    }
}

/// Keep: a sharp tip keeps its fan in a mesh of quads: the triangles at
/// the tip become kites, no sector is narrower than 30°, and so every
/// cell at the tip is good (PL-12, PL-37). A fan divided as for the mixed
/// mesh has sectors down to 10°, kites with a scaled Jacobian of 0.17;
/// the test over all outlines would then fail at the airfoil only by its
/// limit, without saying that the fan is the cause.
#[test]
fn the_fan_at_a_sharp_tip_is_made_of_good_kites() {
    let o = options(0.5, 0.0005, vec![wall(0.0002, 20), None]);
    let (m, _) = quads::mesh(&outlines::airfoil_in_box(), &o).unwrap();
    assert_eq!(m.corners.len(), 1, "{:?}", m.corners);
    let tail = &m.corners[0];
    let sector = tail.turn_degrees.abs() / tail.fan_sectors as f64;
    assert!((30.0..=45.0).contains(&sector), "{tail:?}");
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
        assert!(value >= 0.5 - 1e-9, "a cell at the tip: {value}");
    }
}

/// Keep: the pairing in use is no worse than the classical one (ALG-16,
/// research/mesher-2d.md). Joined within the rows of the frontal fill and
/// then along chains, the triangles leave at most two thirds of the nodes
/// where not four cells meet that joining best first leaves, on every
/// test outline, at a mean scaled Jacobian that is as good. A change of
/// the pairing that loses this is a step back to the classical method;
/// the other tests only ask for valid, good cells, which both give.
#[test]
fn joining_in_rows_and_chains_is_no_worse_than_best_first() {
    for (name, outline, options) in cases() {
        let measured = |pairing| {
            let (m, report) = quads::mesh_with(&outline, &options, pairing)
                .unwrap_or_else(|e| panic!("{name}: {e}"));
            (report.irregular.total(), quality::measure(&m).quad.mean)
        };
        let (classical, classical_mean) = measured(quads::Pairing::BestFirst);
        let (rows, rows_mean) = measured(quads::Pairing::Rows);
        assert!(
            3 * rows <= 2 * classical,
            "{name}: {rows} irregular nodes against {classical}"
        );
        assert!(
            rows_mean >= classical_mean - 0.002,
            "{name}: mean {rows_mean} against {classical_mean}"
        );
    }
}
