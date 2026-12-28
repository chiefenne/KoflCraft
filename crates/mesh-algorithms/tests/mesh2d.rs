//! The 2D mesher on made-up outlines (requirements section 4h): quad
//! layers at the walls, triangles in the rest.

use mesh_algorithms::mesh2d::quality::{self, GOOD, KEPT};
use mesh_algorithms::mesh2d::size::{Shape, Zone};
use mesh_algorithms::mesh2d::{CellKind, Curve, LayerSpec, Mesh2, Outline, P2, Placement, mesh};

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
        // the outer loop counts, the holes are taken away, whichever way
        // round they are given
        total += if total == 0.0 { a.abs() } else { -a.abs() };
    }
    total
}

fn wall_edges(m: &Mesh2, layered: &[Option<LayerSpec>]) -> usize {
    m.boundary
        .iter()
        .filter(|e| layered[e.boundary].is_some())
        .count()
}

/// Keep: every test outline gets a mesh that is one valid covering of the
/// part: the cells run counter-clockwise and meet edge to edge
/// (`quality::check`), none is folded or below the kept limit of the
/// requirements (PL-37, PL-39), and their areas add up to the area of the outline
/// (within what the chords of the boundary cells cut off). A layer builder
/// that lets two stacks cross, a fill that leaves a hole or covers a body,
/// or a smoother that folds a triangle breaks it. The other tests look at
/// single rules on single outlines; this is the only one over all of them.
#[test]
fn every_test_outline_gets_a_valid_mesh_of_its_whole_area() {
    for (name, outline, options) in cases() {
        let m = mesh(&outline, &options).unwrap_or_else(|e| panic!("{name}: {e}"));
        quality::check(&m).unwrap_or_else(|e| panic!("{name}: {e}"));
        let q = quality::measure(&m);
        assert_eq!(q.quad.folded + q.triangle.folded, 0, "{name}: folded cells");
        assert_eq!(
            q.quad.poor + q.triangle.poor,
            0,
            "{name}: cells below {KEPT}"
        );
        assert!(
            q.triangle.least >= GOOD,
            "{name}: triangle shape {}",
            q.triangle.least
        );
        let exact = area_of(&outline);
        assert!(
            (q.area - exact).abs() <= 2e-3 * exact,
            "{name}: area {} of {exact}",
            q.area
        );
        assert_eq!(q.triangles + q.quads, m.cells.len(), "{name}");
        // every node is a corner of a cell
        let mut used = vec![false; m.nodes.len()];
        for c in &m.cells {
            for &v in c {
                used[v] = true;
            }
        }
        assert!(used.iter().all(|&u| u), "{name}: a node without a cell");
    }
}

/// Keep: the mesh ends on the outline. Every boundary edge of the mesh has
/// both nodes on a curve of the boundary it is counted to, and the edges
/// of a boundary together are as long as its curves (a little shorter by
/// the chords of an arc). A mesher that numbered the boundaries of a
/// reversed hole wrongly, or put a wall node off its arc, breaks it; the
/// solver would get its inlet on a wall. The area test would not see
/// either.
#[test]
fn boundary_edges_lie_on_the_curves_of_their_boundary() {
    for (name, outline, options) in cases() {
        let m = mesh(&outline, &options).unwrap_or_else(|e| panic!("{name}: {e}"));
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

/// Keep: a wall gets the layers that were asked for (PL-09, PL-10). Round
/// the cylinder, where nothing is in the way, there are `count` quads on
/// every wall edge, the first nodes off the wall stand at the first height
/// and the last at the height of the whole stack. A builder that dropped
/// the last layer, or scaled the heights with the cell size, breaks it;
/// no other test compares a height with the number asked for.
#[test]
fn a_free_wall_has_every_layer_at_its_height() {
    let outline = outlines::cylinder_in_duct();
    let spec = LayerSpec {
        first: 0.004,
        growth: 1.2,
        count: 8,
    };
    let o = options(0.12, 0.005, vec![None, None, None, Some(spec)]);
    let m = mesh(&outline, &o).unwrap();
    let on_wall = wall_edges(&m, &o.layers);
    let quads = m.kinds.iter().filter(|k| **k == CellKind::Layer).count();
    assert_eq!(quads, on_wall * spec.count);
    // the nodes of the layers stand on rings round the cylinder, one for
    // each layer height
    let centre = [1.5, 1.0];
    let mut on_ring = vec![0usize; spec.count + 1];
    for (c, _) in m
        .cells
        .iter()
        .zip(&m.kinds)
        .filter(|(_, k)| **k == CellKind::Layer)
    {
        for &v in c {
            let h = dist(m.nodes[v], centre) - 0.3;
            let k = (0..=spec.count)
                .find(|&k| {
                    let asked = if k == 0 { 0.0 } else { spec.height(k) };
                    (h - asked).abs() <= 1e-4 * spec.total()
                })
                .unwrap_or_else(|| panic!("a layer node {h} off the wall, at no layer height"));
            on_ring[k] += 1;
        }
    }
    assert!(on_ring.iter().all(|&n| n > 0), "{on_ring:?}");
    assert!((spec.height(spec.count) - spec.total()).abs() < 1e-12);
}

/// Keep: where a layered wall meets an edge without layers (an inlet), the
/// layers end on that edge (PL-13): the nodes of the inlet next to the
/// wall stand at the layer heights, so the stack is cut square and not
/// tapered to nothing. A builder that closed the stack with a wedge of
/// triangles, or let it stop short of the inlet, breaks it; the area test
/// would pass either way.
#[test]
fn layers_end_on_an_open_edge_at_their_heights() {
    let outline = outlines::cylinder_in_duct();
    let spec = LayerSpec {
        first: 0.004,
        growth: 1.2,
        count: 8,
    };
    let o = options(0.12, 0.005, vec![Some(spec), None, None, None]);
    let m = mesh(&outline, &o).unwrap();
    // the inlet is the edge x = 0; its nodes from the lower wall up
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

/// The backward-facing step with a face that grows no layers (3): the
/// wall on the step ends at a corner that points into the flow.
fn step_with_a_bare_face() -> Outline {
    Outline {
        loops: vec![outlines::ring(
            &[
                [0.0, 1.0],
                [0.0, 2.0],
                [10.0, 2.0],
                [10.0, 0.0],
                [2.0, 0.0],
                [2.0, 1.0],
            ],
            &[1, 0, 2, 0, 3, 0],
        )],
    }
}

/// Keep: where a wall runs straight on into an edge without layers (a
/// plate on a symmetry line), or ends at a corner that points into the
/// flow, its stack ends square: the last column stands on the wall with
/// every layer at its height, its side is shared with the triangles, and
/// the cells on both sides of it are good (PL-13, PL-37, PL-39). A builder
/// that laid the last column along the next edge, as it does at an inlet,
/// gives cells of no height here; one that left the next edge and the top
/// of the stack at the size of the wall cells gives flat triangles in the
/// corner between long pieces and the short side. The outlines of the
/// other tests end their stacks at right angles only.
#[test]
fn a_stack_ends_square_where_its_wall_runs_on_without_layers() {
    let spec = LayerSpec {
        first: 0.004,
        growth: 1.2,
        count: 8,
    };
    let cases = [
        (
            "plate on a symmetry line",
            plate_on_symmetry(),
            options(0.1, 0.002, vec![Some(spec), None, None, None, None]),
            // the foot of the open side and the wall normal there
            ([1.0, 0.0], [0.0, 1.0]),
        ),
        (
            "step with a bare face",
            step_with_a_bare_face(),
            options(0.15, 0.005, vec![Some(spec), None, None, None]),
            ([2.0, 1.0], [0.0, 1.0]),
        ),
    ];
    for (name, outline, o, (foot, normal)) in cases {
        let m = mesh(&outline, &o).unwrap_or_else(|e| panic!("{name}: {e}"));
        quality::check(&m).unwrap_or_else(|e| panic!("{name}: {e}"));
        let q = quality::measure(&m);
        assert_eq!(q.quad.folded + q.triangle.folded, 0, "{name}");
        assert!(q.quad.least >= GOOD, "{name}: quad {}", q.quad.least);
        assert!(
            q.triangle.least >= GOOD,
            "{name}: triangle {}",
            q.triangle.least
        );
        let exact = area_of(&outline);
        assert!(
            (q.area - exact).abs() <= 1e-9 * exact,
            "{name}: area {}",
            q.area
        );
        // every layer at its height on the normal at the foot
        let side: Vec<usize> = (0..=spec.count)
            .map(|k| {
                let at = [
                    foot[0] + normal[0] * spec.height(k),
                    foot[1] + normal[1] * spec.height(k),
                ];
                (0..m.nodes.len())
                    .find(|&v| dist(m.nodes[v], at) < 1e-9)
                    .unwrap_or_else(|| panic!("{name}: no node of layer {k} at {at:?}"))
            })
            .collect();
        // each piece of the side belongs to a quad and to a triangle, and
        // is no part of the outline
        for pair in side.windows(2) {
            let has = |c: &Vec<usize>| pair.iter().all(|v| c.contains(v));
            let kinds: Vec<CellKind> = (0..m.cells.len())
                .filter(|&c| has(&m.cells[c]))
                .map(|c| m.kinds[c])
                .collect();
            assert_eq!(kinds.len(), 2, "{name}: {kinds:?}");
            assert!(
                kinds.contains(&CellKind::Layer) && kinds.contains(&CellKind::Fill),
                "{name}: {kinds:?}"
            );
            assert!(
                !m.boundary
                    .iter()
                    .any(|e| pair.iter().all(|v| e.nodes.contains(v))),
                "{name}: a piece of the side on the outline"
            );
        }
    }
}

/// Keep: where walls come close, every layer is kept and all are squeezed
/// by one factor, and the place is reported (PL-11, the maintainer's
/// card). On the plate with nine holes the stacks would cross at full
/// height; the mesh still has `count` quads on every wall edge, the
/// report names stretches with a share below one, and the first height
/// there is the share of the height asked for. A builder that dropped
/// layers in the gap, or squeezed without saying so, breaks it.
#[test]
fn a_narrow_gap_keeps_every_layer_and_reports_the_squeeze() {
    let outline = outlines::plate_with_holes();
    let spec = LayerSpec {
        first: 0.003,
        growth: 1.2,
        count: 8,
    };
    let o = options(0.1, 0.002, vec![Some(spec), Some(spec)]);
    let m = mesh(&outline, &o).unwrap();
    let quads = m.kinds.iter().filter(|k| **k == CellKind::Layer).count();
    assert_eq!(quads, wall_edges(&m, &o.layers) * spec.count);
    assert!(!m.squeezed.is_empty());
    for s in &m.squeezed {
        assert!(s.factor > 0.0 && s.factor < 1.0, "share {}", s.factor);
        assert!((s.first_height - s.factor * spec.first).abs() < 1e-12);
        assert!(s.length > 0.0);
    }
    // the widest gap of the plate is free: the far holes are not squeezed
    // against each other everywhere
    let free = quality::measure(&m);
    assert_eq!(free.quad.folded, 0);
}

/// Keep: a corner of a wall that points into the flow and turns sharply
/// gets a fan of columns, a corner that the flow fills gets one column on
/// its bisector, and both are reported (PL-12). The tail of the airfoil
/// (a turn of about 163°) and the edge of the backward step (90°) get
/// fans; the foot of the step, a corner the other way, gets none. A
/// builder that put one column on a sharp tail gives quads there that are
/// a sliver of the quality the fan has; the quality limits of the first
/// test would still pass on a coarse mesh.
#[test]
fn sharp_corners_into_the_flow_get_a_fan() {
    let o = options(0.5, 0.0005, vec![wall(0.0002, 20), None]);
    let m = mesh(&outlines::airfoil_in_box(), &o).unwrap();
    assert_eq!(m.corners.len(), 1, "{:?}", m.corners);
    let tail = &m.corners[0];
    assert!(
        tail.turn_degrees < -150.0 && tail.turn_degrees > -170.0,
        "{tail:?}"
    );
    assert!(tail.fan_sectors >= 4, "{tail:?}");
    assert!(
        dist(
            tail.at,
            [5f64.to_radians().cos(), -(5f64.to_radians().sin())]
        ) < 1e-6
    );
    let q = quality::measure(&m);
    assert!(q.quad.least >= GOOD, "quads at the fan: {}", q.quad.least);

    let o = options(0.15, 0.005, vec![wall(0.005, 8), None, None]);
    let m = mesh(&outlines::backward_step(), &o).unwrap();
    let at = |p: P2| m.corners.iter().find(|c| dist(c.at, p) < 1e-9);
    let edge = at([2.0, 1.0]).expect("the edge of the step");
    assert!(
        (edge.turn_degrees + 90.0).abs() < 1e-6 && edge.fan_sectors >= 2,
        "{edge:?}"
    );
    let foot = at([2.0, 0.0]).expect("the foot of the step");
    assert!(
        (foot.turn_degrees - 90.0).abs() < 1e-6 && foot.fan_sectors == 0,
        "{foot:?}"
    );
}

fn longest_edges(m: &Mesh2, pick: impl Fn(P2) -> bool) -> Vec<f64> {
    m.cells
        .iter()
        .zip(&m.kinds)
        .filter(|(_, k)| **k == CellKind::Fill)
        .filter_map(|(c, _)| {
            let p: Vec<P2> = c.iter().map(|&v| m.nodes[v]).collect();
            let centre = [
                (p[0][0] + p[1][0] + p[2][0]) / 3.0,
                (p[0][1] + p[1][1] + p[2][1]) / 3.0,
            ];
            pick(centre).then(|| {
                (0..3)
                    .map(|i| dist(p[i], p[(i + 1) % 3]))
                    .fold(0.0, f64::max)
            })
        })
        .collect()
}

/// Keep: the cell size is what was asked for (PL-14, PL-15): no triangle
/// edge is much longer than the largest size, inside a zone none is much
/// longer than the size of the zone, and a wall arc gets about the cells
/// per circle that were asked for. A size field that ignored its zones or
/// took the curvature the wrong way round breaks it; the other tests pass
/// with any sizes.
#[test]
fn cells_have_the_size_asked_for() {
    let outline = outlines::cylinder_in_duct();
    let mut o = options(0.2, 0.002, vec![None, None, None, None]);
    o.size.zones = vec![Zone {
        shape: Shape::Box {
            min: [3.0, 0.5],
            max: [3.6, 1.5],
        },
        size: 0.04,
    }];
    let m = mesh(&outline, &o).unwrap();
    let all = longest_edges(&m, |_| true);
    assert!(
        all.iter().all(|&l| l <= 1.5 * 0.2),
        "an edge of {}",
        all.iter().fold(0.0f64, |a, &b| a.max(b))
    );
    let zone = longest_edges(&m, |c| {
        c[0] > 3.05 && c[0] < 3.55 && c[1] > 0.55 && c[1] < 1.45
    });
    assert!(zone.len() > 100);
    assert!(zone.iter().all(|&l| l <= 1.5 * 0.04));
    // far from the zone and the cylinder the cells are the large ones
    let far = longest_edges(&m, |c| c[0] < 0.6);
    let mean = far.iter().sum::<f64>() / far.len() as f64;
    assert!(mean > 0.6 * 0.2, "mean edge {mean} far from every source");
    // the cylinder: 32 cells on the circle were asked for
    let on_circle = m.boundary.iter().filter(|e| e.boundary == 3).count();
    assert!(
        (32..=40).contains(&on_circle),
        "{on_circle} edges on the circle"
    );
}

/// Keep: an outline that cannot be meshed is refused with the place
/// (PL-06): a loop that does not close, a loop that crosses itself and a
/// hole outside the part each give an error, the first two with the point
/// where it happens. A mesher that went on with such an outline gives a
/// mesh of something else; no other test feeds a broken outline.
#[test]
fn a_broken_outline_is_refused_with_the_place() {
    let o = options(0.2, 0.01, vec![None]);
    let open = Outline {
        loops: vec![mesh_algorithms::mesh2d::Loop {
            edges: [
                ([0.0, 0.0], [1.0, 0.0]),
                ([1.0, 0.0], [1.0, 1.0]),
                ([1.0, 1.0], [0.0, 1.0]),
                ([0.0, 1.0], [0.0, 0.1]),
            ]
            .into_iter()
            .map(|(a, b)| mesh_algorithms::mesh2d::Edge {
                curve: Curve::line(a, b),
                boundary: 0,
            })
            .collect(),
        }],
    };
    let e = mesh(&open, &o).unwrap_err();
    let at = e.at.expect("the place of the gap");
    assert!(dist(at, [0.0, 0.05]) < 0.06, "{e}");

    // a spike through the lower side: it is crossed at x = 1/3 and 2/3
    let crossed = Outline {
        loops: vec![outlines::ring(
            &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.5, -0.5], [0.0, 1.0]],
            &[0],
        )],
    };
    let e = mesh(&crossed, &o).unwrap_err();
    let at = e.at.expect("the place of the crossing");
    assert!(
        at[1].abs() < 1e-9
            && ((at[0] - 1.0 / 3.0).abs() < 1e-9 || (at[0] - 2.0 / 3.0).abs() < 1e-9),
        "{e}"
    );

    let outside = Outline {
        loops: vec![
            outlines::ring(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], &[0]),
            outlines::circle([2.0, 0.5], 0.2, 0),
        ],
    };
    assert!(mesh(&outside, &o).is_err());
}

/// Keep: the frontal placement is the method in use because it is no
/// worse than the classical circumcentre placement where they were
/// measured (ALG-16, research/mesher-2d.md): on the cylinder in a duct its
/// triangles are closer to equilateral on average and its smallest angle
/// is no smaller. A change of the fill that loses this should change the
/// recorded outcome too; no other test runs the classical placement.
#[test]
fn the_frontal_fill_is_no_worse_than_the_classical_one() {
    let outline = outlines::cylinder_in_duct();
    let mut o = options(
        0.12,
        0.005,
        vec![wall(0.004, 8), None, None, wall(0.004, 8)],
    );
    let frontal = quality::measure(&mesh(&outline, &o).unwrap());
    o.placement = Placement::Circumcentre;
    let classical = quality::measure(&mesh(&outline, &o).unwrap());
    assert_eq!(classical.triangle.folded, 0);
    assert!(
        frontal.triangle.mean >= classical.triangle.mean,
        "{} < {}",
        frontal.triangle.mean,
        classical.triangle.mean
    );
    assert!(
        frontal.min_angle >= classical.min_angle - 1.0,
        "{} < {}",
        frontal.min_angle,
        classical.min_angle
    );
}

/// Keep: the flat cells at a wall stand square on it (the maintainer's
/// "top notch"; a flow solver counts the angle between a wall face's
/// normal and the line from its cell's centre as non-orthogonality). With
/// first layers fifty and more times flatter than long, as a y+ of 1 asks
/// for, that angle stays small on smooth walls although the stacks are
/// squeezed in the gaps of the plate and their tops are evened out, and
/// no face of the mesh is skewed. A squeeze that changes fast along the
/// wall gives such a cell two ends of different height and moves its
/// centre along the wall by more than the cell is high (66 degrees on the
/// flue gas channel before the change was limited); columns that lean
/// from the wall up do the same on a curved wall. The quality limits of
/// the other tests look at the corners of a cell and see neither.
#[test]
fn flat_wall_cells_stand_square_on_a_smooth_wall() {
    let thin = LayerSpec {
        first: 1.5e-4,
        growth: 1.2,
        count: 22,
    };
    for (name, outline, layers, max) in [
        (
            "plate with holes",
            outlines::plate_with_holes(),
            vec![None, Some(thin)],
            0.1,
        ),
        (
            "cylinder in a duct",
            outlines::cylinder_in_duct(),
            vec![None, None, None, Some(thin)],
            0.12,
        ),
    ] {
        let o = options(max, 1e-4, layers);
        let m = mesh(&outline, &o).unwrap_or_else(|e| panic!("{name}: {e}"));
        let q = quality::measure(&m);
        // the wall cells are flat indeed
        let flat = m
            .boundary
            .iter()
            .filter(|e| o.layers[e.boundary].is_some())
            .map(|e| dist(m.nodes[e.nodes[0]], m.nodes[e.nodes[1]]) / thin.first);
        // (a curved wall under thin layers gets edges of √(2 h R) at
        // most: some 80 heights on these holes)
        assert!(flat.fold(0.0, f64::max) > 50.0, "{name}");
        if name == "plate with holes" {
            assert!(!m.squeezed.is_empty(), "the stacks of the holes meet");
        }
        assert!(
            q.max_wall_non_orthogonality < 20.0,
            "{name}: {} degrees at the wall, at {:?}",
            q.max_wall_non_orthogonality,
            q.max_wall_non_orthogonality_at
        );
        assert!(
            q.max_skewness < 0.5,
            "{name}: skewness {} at {:?}",
            q.max_skewness,
            q.max_skewness_at
        );
        assert_eq!(q.quad.flagged + q.quad.poor + q.quad.folded, 0, "{name}");
    }
}
