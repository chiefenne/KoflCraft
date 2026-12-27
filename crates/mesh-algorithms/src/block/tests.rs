use std::collections::HashMap;

use mesh_core::block::{BlockSpec, EdgeEnd, EdgeSpec, PatchSpec, corner_slot};

use super::grid::HEX_FACES;
use super::templates::{AirfoilCgrid, Naca4, Section, airfoil_cgrid, channel, elbow, pipe_ogrid};
use super::*;

/// Every hex face is shared by two hexes in opposite winding or is one
/// boundary quad, wound outward.
fn assert_conforming(g: &BlockGrid) {
    let mut seen: HashMap<Vec<usize>, Vec<Vec<usize>>> = HashMap::new();
    for h in &g.hexes {
        for f in HEX_FACES {
            let ring: Vec<usize> = f.iter().map(|&s| h[s]).collect();
            let mut k = ring.clone();
            k.sort_unstable();
            seen.entry(k).or_default().push(ring);
        }
    }
    let mut boundary: HashMap<Vec<usize>, Vec<usize>> = HashMap::new();
    for (q, _, _) in &g.boundary {
        let mut k = q.to_vec();
        k.sort_unstable();
        assert!(
            boundary.insert(k, q.to_vec()).is_none(),
            "boundary quad twice"
        );
    }
    for (k, rings) in &seen {
        match rings.len() {
            1 => assert_eq!(
                boundary.get(k),
                Some(&rings[0]),
                "unpatched or misoriented boundary face"
            ),
            2 => {
                assert!(!boundary.contains_key(k));
                let (a, b) = (&rings[0], &rings[1]);
                let s = b.iter().position(|&v| v == a[0]).unwrap();
                assert!(
                    (0..4).all(|i| b[(s + 4 - i) % 4] == a[i]),
                    "same winding twice"
                );
            }
            n => panic!("a face is shared by {n} cells"),
        }
    }
    assert_eq!(
        boundary.len(),
        seen.values().filter(|r| r.len() == 1).count()
    );
}

fn total(g: &BlockGrid) -> f64 {
    g.volumes().iter().sum()
}

/// Invariant: a box channel is reproduced exactly (volume, unit scaled
/// Jacobians) and every face conforms. A wrong TFI weight or hex winding
/// breaks it.
#[test]
fn channel_is_exact() {
    let t = channel([2.0, 1.0, 0.5], [6, 4, 3], None).unwrap();
    let g = build(&t.topology).unwrap();
    assert_eq!(g.hexes.len(), 72);
    assert_eq!(g.points.len(), 7 * 5 * 4);
    assert_conforming(&g);
    assert!((total(&g) - 1.0).abs() < 1e-13);
    assert!((g.boundary_volume() - 1.0).abs() < 1e-13);
    for q in g.quality() {
        assert!((q.min_scaled_jacobian - 1.0).abs() < 1e-12);
    }
}

/// Invariant (BS-20): the 3D quality of a box channel is perfect: no
/// non-orthogonality, unit growth on a uniform grid, unit scaled
/// Jacobians, no folds. A wrong face pairing or centroid breaks it.
#[test]
fn channel_measures_orthogonal_in_3d() {
    let t = channel([2.0, 1.0, 0.5], [6, 4, 3], None).unwrap();
    let g = build(&t.topology).unwrap();
    let (q, per) = quality3d::measure(&g);
    assert!(q.max_deg < 1e-6, "{q:?}");
    assert!((q.max_growth - 1.0).abs() < 1e-12);
    assert!((q.min_scaled_jacobian - 1.0).abs() < 1e-12);
    assert_eq!((q.folded_corners, q.cells_over_70), (0, 0));
    assert_eq!(per.len(), 1);
}

/// Invariant (BS-20): the skewness of an inner face is measured as a
/// finite-volume solver measures it, between the centroids of the two
/// volumes and of the face's area: none in a box channel. In a stack of
/// thin cells that are thicker on one side (a channel 4 long whose top is
/// tilted, 0.1 high at one end and 0.3 at the other, one cell along it and
/// ten layers) the centroid of every cell lies a third of a unit towards
/// the thick end (at 2.33 of the length, the faces between the layers have
/// theirs at 2), and the centroids of two layers are 0.022 apart: a
/// skewness of 15, where corner averages see none (they stay at 2). A
/// measure from corner averages would pass a grid whose thin cells the
/// solver's reader marks as skewed; no other test has a stack of thin
/// cells of uneven thickness.
#[test]
fn skewness_is_measured_between_the_centroids_of_volumes_and_faces() {
    let t = channel([2.0, 1.0, 0.5], [6, 4, 3], None).unwrap();
    let (q, _) = quality3d::measure(&build(&t.topology).unwrap());
    assert!(q.max_skewness < 1e-12, "{q:?}");
    let mut t = channel([4.0, 0.1, 1.0], [1, 10, 1], None).unwrap();
    for v in &mut t.topology.vertices {
        if v.y > 0.05 && v.x > 2.0 {
            v.y = 0.3;
        }
    }
    let g = build(&t.topology).unwrap();
    let (q, _) = quality3d::measure(&g);
    assert!(q.max_deg < 10.0, "{q:?}");
    assert!((q.max_skewness - 15.4).abs() < 0.5, "{q:?}");
}

/// Invariant (BS-20): the non-orthogonality of an inner face is measured
/// between the centroids of its two cells' volumes, as a finite-volume
/// solver measures it. Two long cells on either side of a flat face that
/// taper opposite ways (4 long, one 0.3 thick at one end and 0.1 at the
/// other, the other 0.1 and 0.3) have their centroids at 1.67 and 2.33
/// along the face and 0.22 apart across it: 72.0°, where their corner
/// averages (both at 2 along the face) see none. Breaking change: the
/// angle taken between corner averages (the gate passes such cells at
/// 0°, where a solver's reader measures 72°). No other test has
/// neighbours that taper opposite ways.
#[test]
fn non_orthogonality_is_measured_between_the_centroids_of_volumes() {
    let t = channel([4.0, 0.4, 1.0], [1, 2, 1], None).unwrap();
    let mut g = build(&t.topology).unwrap();
    let (q, _) = quality3d::measure(&g);
    assert!(q.max_deg < 1e-9, "{q:?}");
    // the walls tilted by 0.05 per unit of length, the face between the
    // two cells left flat at y = 0.2
    for p in &mut g.points {
        if p.y < 0.1 {
            p.y = -0.1 + 0.05 * p.x;
        } else if p.y > 0.3 {
            p.y = 0.3 + 0.05 * p.x;
        }
    }
    let (q, _) = quality3d::measure(&g);
    assert!((q.max_deg - 72.0).abs() < 0.05, "{q:?}");
    assert_eq!(q.cells_over_70, 2, "{q:?}");
}

/// Invariant (BS-31): the non-orthogonality of a boundary face is measured
/// from the centroid of its cell's volume to the centroid of the face's
/// area, along its outward normal, as a finite-volume solver measures it;
/// a warped face's fan triangles weigh with their area along its normal.
/// One cell, 1 by 0.1 by 1, with its top cut back to half its length (a
/// trapezoid in x and z, the same through its thin y): its volume centroid
/// is at x = 7/18, z = 4/9, so the leaning face is 17.82° off (26.57°
/// lean, the line to its centre 8.75° up), the bottom and top 14.04°, the
/// upright end 8.13° and the two trapezoid sides 0°. A unit cube with one
/// top corner raised by 0.5 warps its top: 18.1349° there, the reading of
/// an independent script of the same definition, which gives FoehnCraft's
/// figure to 4 digits on a public half model (19.5409°). Breaking changes:
/// boundary faces left out (0°, as no inner face exists); the cell's
/// corner average (0.375, 0.05, 0.5) in place of its volume centroid, or
/// a trapezoid side's corner average (0.375, 0.5) in place of its area
/// centroid: the line to the side then runs 0.057 off it over 0.05,
/// 48.9°; the fan triangles weighed by their plain area (the warped top
/// 18.0676°). An inward normal reads 180°. No other test measures a
/// boundary face.
#[test]
fn boundary_faces_are_measured_from_the_volume_centroid_to_the_face_centroid() {
    let t = channel([1.0, 0.1, 1.0], [1, 1, 1], None).unwrap();
    let mut g = build(&t.topology).unwrap();
    let (q, _) = quality3d::measure(&g);
    assert!(q.max_boundary_deg < 1e-9, "{q:?}");
    for p in &mut g.points {
        if p.z > 0.5 && p.x > 0.5 {
            p.x = 0.5;
        }
    }
    let (q, _) = quality3d::measure(&g);
    let lean = 0.5f64.atan() - (2.0f64 / 13.0).atan();
    assert!(
        (q.max_boundary_deg - lean.to_degrees()).abs() < 1e-9,
        "{q:?} {}",
        lean.to_degrees()
    );
    assert_eq!(q.max_deg, 0.0, "{q:?}");
    let t = channel([1.0, 1.0, 1.0], [1, 1, 1], None).unwrap();
    let mut g = build(&t.topology).unwrap();
    for p in &mut g.points {
        if p.x > 0.5 && p.y > 0.5 && p.z > 0.5 {
            p.z = 1.5;
        }
    }
    let (q, _) = quality3d::measure(&g);
    assert!((q.max_boundary_deg - 18.134911).abs() < 1e-6, "{q:?}");
}

/// Invariant: two-sided clustering keeps a tensor grid (TFI of straight
/// edges with equal laws) and reaches the requested wall spacing (the
/// two-sided law makes its end cells as long as asked).
#[test]
fn channel_clusters_at_walls() {
    let t = channel([1.0, 0.2, 0.1], [4, 20, 10], Some(0.002)).unwrap();
    let g = build(&t.topology).unwrap();
    assert_conforming(&g);
    assert!((total(&g) - 0.02).abs() < 1e-15);
    for q in g.quality() {
        assert!((q.min_scaled_jacobian - 1.0).abs() < 1e-9);
    }
    for e in &g.edges {
        if e.cells == 20 {
            assert!((e.first_spacing / 0.002 - 1.0).abs() < 1e-9, "{e:?}");
        }
    }
}

/// Invariant (BS-06): a law with a spacing holds on every grid line
/// between the block edges that carry it, not on those edges alone. Here
/// the wall of one block bulges out between its corners, so the lines off
/// the wall in the middle are half as long again as the block's edges; the
/// first cell of every one of them, on the block's faces and inside it, is
/// the spacing asked for, and no cell folds. Blending the edges' fractions
/// alone (the grid before December 2026) gives the middle lines a first
/// cell 1.5 times as tall. The other grid tests have lines as long as
/// their edges (channel) or check the edges' own spacing (pipe), where the
/// blend and the law of each line agree.
#[test]
fn wall_spacing_holds_on_every_grid_line() {
    use mesh_core::block::{Curve, Distribution, EdgeEnd, EdgeSpec};
    let (h, n) = (0.01, [8, 12, 3]);
    let mut t = channel([2.0, 1.0, 0.5], n, None).unwrap().topology;
    // the wall y = 0 bulges to y = -0.5 half way along x
    for (a, b, z) in [(0, 1, 0.0), (4, 5, 0.5)] {
        t.edges.push(EdgeSpec {
            vertices: [a, b],
            curve: Curve::Arc {
                through: Vec3::new(1.0, -0.5, z),
            },
            distribution: Distribution::Uniform,
        });
    }
    for v in [[0, 3], [1, 2], [4, 7], [5, 6]] {
        t.edges.push(EdgeSpec {
            vertices: v,
            curve: Curve::Line,
            distribution: Distribution::Geometric {
                spacing: h,
                at: EdgeEnd::Start,
            },
        });
    }
    let g = build(&t).unwrap();
    assert_conforming(&g);
    let x = |i, j, k| g.points[g.block_corner(0, i, j, k)];
    let mut middle = 0.0;
    for k in 0..=n[2] {
        for i in 0..=n[0] {
            let first = (x(i, 1, k) - x(i, 0, k)).length();
            assert!((first / h - 1.0).abs() < 0.01, "line ({i}, {k}): {first}");
            if i == n[0] / 2 {
                middle = (x(i, n[1], k) - x(i, 0, k)).length();
            }
        }
    }
    assert!((middle - 1.5).abs() < 1e-9, "{middle}");
    for q in g.quality() {
        assert!(q.min_jacobian > 0.0, "{q:?}");
    }
}

/// Invariant: the pipe O-grid conforms, its wall nodes lie on the
/// cylinder, and its volume equals the inscribed polygon prism exactly and
/// πR²L within the chord error. A wrong face orientation map breaks the
/// conformity or the node count.
#[test]
fn pipe_ogrid_matches_its_cylinder() {
    let (r, l, core) = (0.5, 3.0, 6);
    let t = pipe_ogrid(r, l, 0.5, [core, 5, 8], Some(0.01)).unwrap();
    let g = build(&t.topology).unwrap();
    assert_eq!(g.hexes.len(), 8 * (core * core + 4 * 5 * core));
    assert_conforming(&g);
    let n = 4 * core;
    let polygon = 0.5 * r * r * n as f64 * (std::f64::consts::TAU / n as f64).sin();
    assert!((total(&g) / (polygon * l) - 1.0).abs() < 1e-12);
    assert!((g.boundary_volume() / total(&g) - 1.0).abs() < 1e-12);
    assert!((total(&g) / t.analytic_volume - 1.0).abs() < 0.02);
    let walls = 2;
    for (q, p, _) in &g.boundary {
        if *p == walls {
            for &v in q {
                let pt = g.points[v];
                assert!((pt.y.hypot(pt.z) - r).abs() < 1e-12);
            }
        }
    }
    for q in g.quality() {
        assert!(q.min_jacobian > 0.0 && q.min_scaled_jacobian > 0.3, "{q:?}");
    }
    for e in g.edges.iter().filter(|e| e.cells == 5) {
        assert!((e.last_spacing / 0.01 - 1.0).abs() < 1e-9, "{e:?}");
    }
}

/// A block with its local axes permuted cyclically (still right-handed).
fn permuted(b: &BlockSpec, perm: [usize; 3]) -> BlockSpec {
    let mut vertices = [0; 8];
    for (slot, v) in vertices.iter_mut().enumerate() {
        let a = slot_corner(slot);
        let mut c = [0; 3];
        for d in 0..3 {
            c[perm[d]] = a[d];
        }
        *v = b.vertices[corner_slot(c[0], c[1], c[2])];
    }
    BlockSpec {
        vertices,
        cells: std::array::from_fn(|d| b.cells[perm[d]]),
        domain: b.domain.clone(),
    }
}

/// Invariant: the grid does not depend on how each block's local frame is
/// chosen. Rotated and permuted frames give the same nodes and volume; this
/// exercises all face orientation maps of the shared-face reader.
#[test]
fn local_frames_do_not_change_the_grid() {
    let t = pipe_ogrid(1.0, 2.0, 0.55, [4, 3, 5], None).unwrap();
    let reference = build(&t.topology).unwrap();
    let mut topo = t.topology.clone();
    topo.blocks[1] = permuted(&topo.blocks[1], [1, 2, 0]);
    topo.blocks[2] = permuted(&topo.blocks[2], [2, 0, 1]);
    // rotate block 3 a quarter turn about k
    let b = topo.blocks[3].clone();
    let v = b.vertices;
    topo.blocks[3] = BlockSpec {
        vertices: [v[1], v[2], v[3], v[0], v[5], v[6], v[7], v[4]],
        cells: [b.cells[1], b.cells[0], b.cells[2]],
        domain: b.domain,
    };
    let g = build(&topo).unwrap();
    assert_conforming(&g);
    assert_eq!(g.points.len(), reference.points.len());
    assert!((total(&g) / total(&reference) - 1.0).abs() < 1e-13);
}

/// Invariant: an inconsistent chain is refused before any grid is built,
/// naming the edge and both blocks (BS-05).
#[test]
fn inconsistent_counts_are_named() {
    let mut t = pipe_ogrid(1.0, 2.0, 0.55, [4, 3, 5], None)
        .unwrap()
        .topology;
    t.blocks[1].cells[1] = 5;
    let issues = check(&t).unwrap_err();
    assert!(
        issues
            .iter()
            .any(|i| i.kind == "count_chain" && i.message.contains("block"))
    );
}

/// Invariant: a boundary face outside every patch and a left-handed block
/// are refused, never meshed.
#[test]
fn open_faces_and_left_handed_blocks_are_refused() {
    let mut t = channel([1.0, 1.0, 1.0], [2, 2, 2], None).unwrap().topology;
    t.patches[2].faces.pop();
    assert!(check(&t).unwrap_err().iter().any(|i| i.kind == "patch"));
    let mut t = channel([1.0, 1.0, 1.0], [2, 2, 2], None).unwrap().topology;
    t.blocks[0].vertices = [0, 3, 2, 1, 4, 7, 6, 5];
    assert!(check(&t).unwrap_err().iter().any(|i| i.kind == "block"));
}

mod elliptic {
    use super::super::smooth::{SmoothOptions, smooth};
    use super::*;

    fn walls(t: &mesh_core::block::BlockTopology) -> SmoothOptions {
        SmoothOptions {
            wall_patches: t
                .patches
                .iter()
                .enumerate()
                .filter(|(_, p)| p.name == "walls")
                .map(|(i, _)| i)
                .collect(),
            ..SmoothOptions::default()
        }
    }

    /// Invariant: a channel of straight, orthogonal, stretched lines
    /// already solves the system with its distribution controls, so
    /// smoothing leaves it in place. A sign error in a control or in the
    /// SOR update moves it.
    #[test]
    fn smoothing_keeps_a_stretched_channel() {
        let t = channel([1.0, 0.2, 0.1], [6, 12, 8], Some(0.002)).unwrap();
        let mut g = build(&t.topology).unwrap();
        let tfi = g.points.clone();
        let r = smooth(&mut g, &walls(&t.topology)).unwrap();
        assert!(r.converged && r.wall_faces == 4, "{r:?}");
        for (a, b) in g.points.iter().zip(&tfi) {
            assert!((*a - *b).length() < 1e-9, "{a:?} {b:?}");
        }
        assert!(r.wall_angle_max_after < 1e-6);
    }

    /// Invariant: on the pipe O-grid, nodes on shared faces and inner
    /// block edges move, boundary nodes do not (BS-08), the first grid
    /// line leaves the wall at a right angle with the first spacing kept,
    /// cells stay valid and conforming, and the volume is unchanged.
    #[test]
    fn pipe_walls_become_orthogonal() {
        let t = pipe_ogrid(0.05, 0.2, 0.55, [8, 10, 6], Some(0.0005)).unwrap();
        let mut g = build(&t.topology).unwrap();
        let tfi = g.points.clone();
        let volume = total(&g);
        let r = smooth(&mut g, &walls(&t.topology)).unwrap();
        assert!(r.converged, "{r:?}");
        assert!(r.face_nodes > 0 && r.edge_nodes == 4 * 5, "{r:?}");
        assert!(
            r.wall_angle_max_before > 2.0 && r.wall_angle_max_after < 0.5,
            "{r:?}"
        );
        assert!(r.first_spacing_change < 1e-4, "{r:?}");
        for &(q, _, _) in &g.boundary {
            for v in q {
                assert_eq!(g.points[v], tfi[v]);
            }
        }
        let moved = g.points.iter().zip(&tfi).filter(|(a, b)| a != b).count();
        assert!(moved > r.block_nodes, "shared-face nodes must move too");
        assert_conforming(&g);
        assert!((total(&g) / volume - 1.0).abs() < 1e-12);
        for q in g.quality() {
            assert!(
                q.min_jacobian > 0.0 && q.min_scaled_jacobian > 0.69,
                "{q:?}"
            );
        }
    }

    fn patch(t: &mesh_core::block::BlockTopology, name: &str) -> usize {
        t.patches.iter().position(|p| p.name == name).unwrap()
    }

    /// Invariant: on the elbow, the interior block vertices and the bend
    /// joins move (frozen TFI residual, so only the wall controls act),
    /// the wall nodes stay on the pipe, the wall angle drops and the worst
    /// scaled Jacobian stays within 1 % of the TFI grid's (measured: 0.704
    /// against 0.706; FoehnCraft max non-orthogonality 23.45° against
    /// 23.7° for TFI and 34.5° for the MB1b smoother).
    #[test]
    fn elbow_smoothing_is_not_worse_than_tfi() {
        let (r, big) = (0.5, 1.5);
        let t = elbow(r, big, 90.0, 1.0, 1.0, 0.5, [6, 6, 36], Some(0.01)).unwrap();
        let mut g = build(&t.topology).unwrap();
        let worst = |g: &BlockGrid| {
            g.quality()
                .iter()
                .map(|q| q.min_scaled_jacobian)
                .fold(f64::INFINITY, f64::min)
        };
        let before = worst(&g);
        let res = smooth(&mut g, &walls(&t.topology)).unwrap();
        assert!(res.converged, "{res:?}");
        assert!(res.vertex_nodes > 0 && res.face_nodes > 0, "{res:?}");
        assert!(
            res.wall_angle_max_after < 0.5 * res.wall_angle_max_before,
            "{res:?}"
        );
        assert!(elbow_wall_error(&g, r, big, 1.0) < 1e-12);
        assert_conforming(&g);
        assert!(worst(&g) >= 0.99 * before, "{} < {before}", worst(&g));
    }

    /// Invariant: on projection surfaces (pipe cylinder, elbow torus) the
    /// block-edge wall nodes slide and the face nodes follow; they stay on
    /// the surface, the smoother converges, and the grid is no worse than
    /// with fixed walls (already orthogonal to 0.4° to 0.6°).
    #[test]
    fn surface_walls_slide_and_stay() {
        let worst = |g: &BlockGrid| {
            g.quality()
                .iter()
                .map(|q| q.min_scaled_jacobian)
                .fold(f64::INFINITY, f64::min)
        };
        let (r, big) = (0.5, 1.5);
        let cases = [
            elbow(r, big, 90.0, 1.0, 1.0, 0.5, [6, 6, 36], Some(0.01)).unwrap(),
            pipe_ogrid(0.05, 0.2, 0.55, [8, 10, 6], Some(0.0005)).unwrap(),
        ];
        for (c, t) in cases.iter().enumerate() {
            let mut fixed = build(&t.topology).unwrap();
            let mut slid = fixed.clone();
            let a = smooth(&mut fixed, &walls(&t.topology)).unwrap();
            let o = SmoothOptions {
                slide_walls: true,
                ..walls(&t.topology)
            };
            let b = smooth(&mut slid, &o).unwrap();
            assert!(b.converged && b.contour_nodes > 0, "{b:?}");
            assert!(b.contour_slide_max > 0.0, "{b:?}");
            assert!(
                b.wall_angle_max_after <= a.wall_angle_max_after + 0.05,
                "{b:?} {a:?}"
            );
            assert!(worst(&slid) >= 0.99 * worst(&fixed));
            if c == 0 {
                assert!(elbow_wall_error(&slid, r, big, 1.0) < 1e-12);
            }
            assert_conforming(&slid);
        }
    }

    /// Invariant: nodes of a planar sliding patch move inside their plane
    /// and stay on it; a patch that is not planar (the pipe wall) keeps its
    /// nodes fixed even when it is named as sliding.
    #[test]
    fn sliding_nodes_stay_on_their_plane() {
        let t = pipe_ogrid(0.05, 0.2, 0.55, [8, 10, 6], Some(0.0005)).unwrap();
        let mut g = build(&t.topology).unwrap();
        let tfi = g.points.clone();
        let (inlet, outlet, wall) = (
            patch(&t.topology, "inlet"),
            patch(&t.topology, "outlet"),
            patch(&t.topology, "walls"),
        );
        let options = SmoothOptions {
            sliding_patches: vec![inlet, outlet, wall],
            ..walls(&t.topology)
        };
        let res = smooth(&mut g, &options).unwrap();
        assert!(res.converged && res.sliding_nodes > 0, "{res:?}");
        let mut moved = 0;
        for &(q, p, _) in &g.boundary {
            for v in q {
                let (a, b) = (g.points[v], tfi[v]);
                if p == wall {
                    // rim nodes of the discs lie on the wall too
                    assert!((a.y.hypot(a.z) - 0.05).abs() < 1e-12, "{a:?}");
                    continue;
                }
                // the discs are the planes x = 0 and x = length
                assert!((a.x - b.x).abs() < 1e-12, "{a:?} left its plane");
                if a != b {
                    moved += 1;
                }
            }
        }
        assert!(moved > 0, "no disc node slid");
        assert_conforming(&g);
        for q in g.quality() {
            assert!(q.min_jacobian > 0.0, "{q:?}");
        }
    }
}

/// Largest distance of a wall node of a 90° elbow (bend in the x-y plane
/// about (0, R, ·), legs along x and y) from the pipe surface.
fn elbow_wall_error(g: &BlockGrid, r: f64, big: f64, inlet: f64) -> f64 {
    let walls = 2;
    let mut worst: f64 = 0.0;
    for (q, p, _) in &g.boundary {
        if *p != walls {
            continue;
        }
        for &v in q {
            let x = g.points[v];
            // distance to the centreline
            let d = if x.x < 0.0 {
                debug_assert!(x.x >= -inlet - 1e-12);
                (x.y * x.y + x.z * x.z).sqrt()
            } else if x.y > big {
                ((x.x - big).powi(2) + x.z * x.z).sqrt()
            } else {
                let rho = (x.x * x.x + (x.y - big).powi(2)).sqrt();
                ((rho - big).powi(2) + x.z * x.z).sqrt()
            };
            worst = worst.max((d - r).abs());
        }
    }
    worst
}

/// Invariant: the elbow conforms, has positive Jacobians, its wall nodes
/// lie on the cylinders and the torus (projection, BS-07), and its volume
/// approaches the Pappus value from below at second order as the
/// cross-section is refined.
#[test]
fn elbow_matches_its_torus() {
    let (r, big) = (0.5, 1.5);
    let mut last = f64::NAN;
    for core in [4, 8, 16] {
        let t = elbow(
            r,
            big,
            90.0,
            1.0,
            1.0,
            0.5,
            [core, core, 6 * core],
            Some(0.01),
        )
        .unwrap();
        let g = build(&t.topology).unwrap();
        assert_eq!(g.blocks.len(), 25);
        assert_conforming(&g);
        assert!(g.quality().iter().all(|q| q.min_jacobian > 0.0));
        let v = total(&g);
        assert!((v - g.boundary_volume()).abs() < 1e-10 * v);
        assert!(elbow_wall_error(&g, r, big, 1.0) < 1e-12);
        let d = (v - t.analytic_volume) / t.analytic_volume;
        assert!(d < 0.0, "chords lie inside the circle: {d}");
        if last.is_finite() {
            let ratio = last / d;
            assert!(ratio > 3.5 && ratio < 4.5, "order of convergence: {ratio}");
        }
        last = d;
    }
}

/// Invariant: a face whose corners are off its surface, or a surface on a
/// face between two blocks, is refused before any grid is built.
#[test]
fn misplaced_surfaces_are_refused() {
    let mut t = pipe_ogrid(1.0, 2.0, 0.5, [4, 4, 4], None).unwrap().topology;
    let mut bad = t.clone();
    if let mesh_core::block::Surface::Cylinder { radius, .. } = &mut bad.surfaces[0].surface {
        *radius = 1.1;
    }
    let issues = check(&bad).unwrap_err();
    assert!(issues.iter().all(|i| i.kind == "surface"));
    assert!(issues[0].message.contains("off the surface"));
    // the core block's i = 0 face lies between the core and an outer block
    let core = t.blocks[0].vertices;
    t.surfaces[0].faces.push(face_vertices(&core, 0));
    let issues = check(&t).unwrap_err();
    assert!(issues[0].message.contains("no boundary block face"));
}

fn naca_case(digits: &str, side: usize) -> (BlockGrid, f64) {
    let t = airfoil_cgrid(
        &Naca4::parse(digits).unwrap().section(),
        &AirfoilCgrid {
            chord: 1.0,
            span: 0.1,
            farfield: 5.0,
            wake: 5.0,
            cells: [side, side / 2, side / 2, 1],
            wall_spacing: 1e-3,
            le_spacing: None,
            te_spacing: None,
        },
    )
    .unwrap();
    (build(&t.topology).unwrap(), t.analytic_volume)
}

/// Largest distance of a wall node from the section, measured against the
/// segments of a fine polygon of the analytic shape.
fn section_error(g: &BlockGrid, section: &Naca4) -> f64 {
    let n = 20_000;
    let mut ring = Vec::new();
    for side in [1.0, -1.0] {
        for i in 0..=n {
            let xc = 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / n as f64).cos());
            ring.push(section.point(xc, side));
        }
    }
    let mut worst: f64 = 0.0;
    for (q, p, _) in &g.boundary {
        if *p != 0 {
            continue;
        }
        for &v in q {
            let x = g.points[v];
            let d = ring
                .windows(2)
                .map(|w| {
                    let (a, b) = (w[0], w[1]);
                    let (ex, ey) = (b[0] - a[0], b[1] - a[1]);
                    let l2 = ex * ex + ey * ey;
                    let t = if l2 > 0.0 {
                        (((x.x - a[0]) * ex + (x.y - a[1]) * ey) / l2).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    (a[0] + t * ex - x.x).hypot(a[1] + t * ey - x.y)
                })
                .fold(f64::INFINITY, f64::min);
            worst = worst.max(d);
        }
    }
    worst
}

/// Invariant: the airfoil C-grid conforms, has positive Jacobians, keeps
/// the wall nodes on the section (spline through 160 points per side), and
/// its volume converges at second order to the analytic one (C, wake and
/// section areas) as the cells double.
#[test]
fn airfoil_cgrid_wraps_its_section() {
    for digits in ["0012", "2412"] {
        let section = Naca4::parse(digits).unwrap();
        let mut last = f64::NAN;
        for side in [24, 48, 96] {
            let (g, exact) = naca_case(digits, side);
            assert_eq!(g.blocks.len(), 6);
            assert_conforming(&g);
            let jmin = g
                .quality()
                .iter()
                .map(|q| q.min_scaled_jacobian)
                .fold(1.0, f64::min);
            assert!(jmin > 0.4, "{digits} {side}: {jmin}");
            let v = total(&g);
            assert!((v - g.boundary_volume()).abs() < 1e-10 * v);
            let d = (v - exact) / exact;
            assert!(d < 0.0, "chords lie inside the C: {d}");
            if last.is_finite() {
                let ratio = last / d;
                assert!(ratio > 3.0 && ratio < 4.5, "{digits}: order {ratio}");
            }
            last = d;
            if side == 48 {
                let e = section_error(&g, &section);
                assert!(e < 1e-6, "{digits}: wall nodes {e} off the section");
            }
        }
    }
    assert!(Naca4::parse("12").is_err() && Naca4::parse("2012").is_err());
}

/// Invariant: a Selig and a Lednicer file of the same section, moved,
/// turned, scaled and with a blunt trailing edge, read to the same unit
/// section with a closed trailing edge; the C-grid builds from it. (The
/// section is symmetric so that its data leading edge is the point
/// farthest from the trailing edge, as the Selig reader defines it.)
#[test]
fn coordinate_files_read_to_one_section() {
    let naca = Naca4::parse("0012").unwrap().section();
    // to chord 2, turned by 5°, moved, with a gap of 0.01 chords
    let (c, s) = (5f64.to_radians().cos(), 5f64.to_radians().sin());
    let place = |p: [f64; 2], sign: f64| {
        let (x, y) = (2.0 * p[0], 2.0 * (p[1] + sign * 0.005 * p[0]));
        [3.0 + c * x - s * y, -1.0 + s * x + c * y]
    };
    let mut selig = String::from("NACA 0012 blunt\n");
    for p in naca.upper.iter().rev() {
        let q = place(*p, 1.0);
        selig += &format!("{:.12} {:.12}\n", q[0], q[1]);
    }
    for p in &naca.lower[1..] {
        let q = place(*p, -1.0);
        selig += &format!("{:.12} {:.12}\n", q[0], q[1]);
    }
    let mut lednicer = format!(
        "NACA 0012 blunt\n{}. {}.\n\n",
        naca.upper.len(),
        naca.lower.len()
    );
    for side in [(&naca.upper, 1.0), (&naca.lower, -1.0)] {
        for p in side.0 {
            let q = place(*p, side.1);
            lednicer += &format!("{:.12} {:.12}\n", q[0], q[1]);
        }
        lednicer += "\n";
    }
    for text in [&selig, &lednicer] {
        let sec = Section::from_coordinates(text).unwrap();
        assert!(
            (sec.trailing_edge_gap - 0.01).abs() < 1e-6,
            "{}",
            sec.trailing_edge_gap
        );
        for (a, b) in sec
            .upper
            .iter()
            .zip(&naca.upper)
            .chain(sec.lower.iter().zip(&naca.lower))
        {
            assert!((a[0] - b[0]).abs() < 1e-6 && (a[1] - b[1]).abs() < 1e-6);
        }
        assert!((sec.area - naca.area).abs() < 1e-4 * naca.area);
        let t = airfoil_cgrid(
            &sec,
            &AirfoilCgrid {
                chord: 1.0,
                span: 0.1,
                farfield: 5.0,
                wake: 5.0,
                cells: [32, 16, 16, 1],
                wall_spacing: 1e-3,
                le_spacing: None,
                te_spacing: None,
            },
        )
        .unwrap();
        assert_conforming(&build(&t.topology).unwrap());
    }
    assert!(Section::from_coordinates("x\n1 0\n0 0\n").is_err());
}

/// Invariant: on the NACA 2412 C-grid the wall nodes slide along the
/// section (they stay on it), the smoother still converges, and the grid
/// is no worse than with fixed wall nodes: smaller largest wall angle, no
/// smaller scaled Jacobian.
#[test]
fn wall_nodes_slide_along_the_section() {
    use super::smooth::{SmoothOptions, smooth};
    let section = Naca4::parse("2412").unwrap();
    let mut runs = Vec::new();
    for slide in [false, true] {
        let (mut g, _) = naca_case("2412", 48);
        let cg = airfoil_cgrid(
            &section.section(),
            &AirfoilCgrid {
                chord: 1.0,
                span: 0.1,
                farfield: 5.0,
                wake: 5.0,
                cells: [48, 24, 24, 1],
                wall_spacing: 1e-3,
                le_spacing: None,
                te_spacing: None,
            },
        )
        .unwrap();
        let named = |f: &dyn Fn(&str) -> bool| -> Vec<usize> {
            cg.topology
                .patches
                .iter()
                .enumerate()
                .filter(|(_, p)| f(&p.name))
                .map(|(i, _)| i)
                .collect()
        };
        let o = SmoothOptions {
            wall_patches: named(&|n| n.contains("wall")),
            sliding_patches: named(&|n| n.starts_with("symmetry")),
            slide_walls: slide,
            ..SmoothOptions::default()
        };
        let res = smooth(&mut g, &o).unwrap();
        assert!(res.converged, "{res:?}");
        let jmin = g
            .quality()
            .iter()
            .map(|q| q.min_scaled_jacobian)
            .fold(1.0, f64::min);
        runs.push((res, jmin, section_error(&g, &section)));
    }
    let (fixed, slid) = (&runs[0], &runs[1]);
    assert_eq!(fixed.0.contour_nodes, 0);
    // two contours (upper, lower) on each of the two symmetry planes
    assert!(slid.0.contour_nodes > 100, "{:?}", slid.0);
    assert!(slid.0.contour_slide_max > 0.0);
    assert!(
        slid.0.wall_angle_max_after < fixed.0.wall_angle_max_after,
        "{:?} {:?}",
        slid.0,
        fixed.0
    );
    assert!(slid.1 >= fixed.1, "{} < {}", slid.1, fixed.1);
    assert!(slid.2 < 2e-5, "wall nodes {} off the section", slid.2);
}

fn multi_case(
    slat: Option<(f64, f64, f64)>,
    flap: Option<(f64, f64, f64)>,
) -> Result<templates::Template, String> {
    use super::multi_element::{MultiElement, Placement, multi_element_airfoil};
    let place = |digits: &str, chord: f64, (deflection, gap, overlap): (f64, f64, f64)| Placement {
        section: Naca4::parse(digits).unwrap().section(),
        chord,
        deflection,
        gap,
        overlap,
    };
    let slat = slat.map(|s| place("4410", 0.16, s));
    let flap = flap.map(|f| place("4412", 0.3, f));
    multi_element_airfoil(
        &Naca4::parse("4412").unwrap().section(),
        slat.as_ref(),
        flap.as_ref(),
        &MultiElement {
            chord: 1.0,
            span: 0.1,
            farfield: 5.0,
            wake: 5.0,
            surface_cells: 32,
            normal_cells: 16,
            wake_cells: 16,
            span_cells: 1,
            thickness_cells: 8,
            gap_cells: 8,
            upstream_cells: 16,
            wall_spacing: 1e-3,
            trailing_edge_thickness: 0.005,
        },
    )
}

/// Invariant: the multi-element template (slat, main, flap) conforms, has
/// positive Jacobians, gets the box area minus the three sections (the
/// spline walls are second-order close), places the flap at the asked
/// gap from the main trailing edge, and works with the slat or the flap
/// alone; its layout optimisation leaves no cell over 70° of
/// non-orthogonality and reports what the written topology grids to; a
/// slat whose trailing edge sits well above the main nose (the case that
/// folded before the wall rings and the layout optimisation) meshes; it
/// refuses overlapping elements and names the gap whose blocks still fold.
/// A change that dropped the rings or the optimisation (max 86-90°, up to
/// 433 cells over 70°) breaks it; no other test grids the template.
#[test]
fn multi_element_airfoil_places_and_conforms() {
    for (slat, flap, blocks) in [
        (Some((25.0, 0.05, -0.04)), Some((30.0, 0.03, -0.02)), 40),
        (None, Some((20.0, 0.025, -0.015)), 28),
        (Some((15.0, 0.03, -0.025)), None, 28),
        (Some((20.0, 0.04, -0.03)), None, 28),
    ] {
        let t = multi_case(slat, flap).unwrap();
        let g = grid::build(&t.topology).unwrap();
        assert_eq!(g.blocks.len(), blocks);
        let l = t.layout.as_ref().unwrap();
        assert_eq!(l.after.cells_over_70, 0, "{slat:?} {flap:?} {l:?}");
        assert_eq!(l.after.folded_corners, 0, "{l:?}");
        assert!(
            l.after.max_deg < 70.0 && l.after.max_deg < l.before.max_deg,
            "{l:?}"
        );
        let again = super::layout::orthogonality(&t.topology).unwrap();
        assert!(
            (again.max_deg - l.after.max_deg).abs() < 1e-9,
            "{again:?} {l:?}"
        );
        assert_conforming(&g);
        let jmin = g
            .quality()
            .iter()
            .map(|q| q.min_jacobian)
            .fold(f64::INFINITY, f64::min);
        assert!(jmin > 0.0, "{jmin}");
        let v = total(&g);
        assert!((v - g.boundary_volume()).abs() < 1e-9 * v);
        assert!(((v - t.analytic_volume) / t.analytic_volume).abs() < 1e-4);
        let names: Vec<&str> = t.topology.patches.iter().map(|p| p.name.as_str()).collect();
        assert_eq!(names.contains(&"slat_wall"), slat.is_some());
        assert_eq!(names.contains(&"flap_wall"), flap.is_some());
        assert!(names.contains(&"main_wall") && names.contains(&"inlet"));
    }
    // the flap gap: the main element's trailing edge (middle vertex of its
    // blunt edge) to the nearest flap wall vertex on the section
    let t = multi_case(None, Some((20.0, 0.025, -0.015))).unwrap();
    let g = grid::build(&t.topology).unwrap();
    let wall = |name: &str| {
        let p = t
            .topology
            .patches
            .iter()
            .position(|p| p.name == name)
            .unwrap();
        g.boundary
            .iter()
            .filter(move |(_, patch, _)| *patch == p)
            .flat_map(|(q, _, _)| *q)
    };
    let te = Vec3::new(1.0, 0.0, 0.0);
    let gap = wall("flap_wall")
        .map(|i| {
            let p = g.points[i];
            (Vec3::new(p.x, p.y, 0.0) - te).length()
        })
        .fold(f64::INFINITY, f64::min);
    assert!((gap - 0.025).abs() < 2e-3, "flap gap {gap}");
    let e = multi_case(None, Some((20.0, 0.025, 0.01))).err().unwrap();
    assert!(e.contains("negative overlap"), "{e}");
    let e = multi_case(Some((10.0, 0.02, -0.005)), None).err().unwrap();
    assert!(e.contains("between the slat and the main element"), "{e}");
}

mod junctions {
    use mesh_core::block::{BlockSpec, BlockTopology, JunctionSpec, PatchSpec, face_key};
    use mesh_core::geometry::Vec3;

    use super::super::*;
    use super::{assert_conforming, total};

    /// Boxes in the unit-free box [0, X]: vertices, blocks (vertex lists
    /// and counts), junctions; every block face on the outer box is a wall.
    fn boxes(
        vertices: Vec<[f64; 3]>,
        blocks: Vec<([usize; 8], [usize; 3])>,
        junctions: Vec<([usize; 2], Vec<usize>)>,
    ) -> BlockTopology {
        let vertices: Vec<Vec3> = vertices
            .into_iter()
            .map(|p| Vec3::new(p[0], p[1], p[2]))
            .collect();
        let lo = vertices.iter().fold(Vec3::new(1e9, 1e9, 1e9), |a, p| {
            Vec3::new(a.x.min(p.x), a.y.min(p.y), a.z.min(p.z))
        });
        let hi = vertices.iter().fold(Vec3::new(-1e9, -1e9, -1e9), |a, p| {
            Vec3::new(a.x.max(p.x), a.y.max(p.y), a.z.max(p.z))
        });
        let on_box = |f: [usize; 4]| {
            let ps = f.map(|v| vertices[v]);
            let same =
                |g: &dyn Fn(Vec3) -> f64, v: f64| ps.iter().all(|&p| (g(p) - v).abs() < 1e-12);
            same(&|p| p.x, lo.x)
                || same(&|p| p.x, hi.x)
                || same(&|p| p.y, lo.y)
                || same(&|p| p.y, hi.y)
                || same(&|p| p.z, lo.z)
                || same(&|p| p.z, hi.z)
        };
        let blocks: Vec<BlockSpec> = blocks
            .into_iter()
            .map(|(v, n)| BlockSpec {
                vertices: v,
                cells: n,
                domain: "fluid".into(),
            })
            .collect();
        let mut faces = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for b in &blocks {
            for f in 0..6 {
                let fv = face_vertices(&b.vertices, f);
                if on_box(fv) && seen.insert(face_key(fv)) {
                    faces.push(fv);
                }
            }
        }
        BlockTopology {
            vertices,
            edges: Vec::new(),
            blocks,
            patches: vec![PatchSpec {
                name: "walls".into(),
                faces,
            }],
            surfaces: Vec::new(),
            junctions: junctions
                .into_iter()
                .map(|(edge, through)| JunctionSpec { edge, through })
                .collect(),
            meshes: Vec::new(),
        }
    }

    /// One block [0,1]×[0,2]×[0,1] on the left; on the right two blocks
    /// [1,2]×[0,1] and [1,2]×[1,2] whose shared corner line sits on the
    /// left block's face x = 1 (T-junctions at (1,1,0) and (1,1,1)).
    fn t_box(left_j: usize, low_j: usize, high_j: usize) -> BlockTopology {
        let v = vec![
            [0.0, 0.0, 0.0], // 0
            [1.0, 0.0, 0.0], // 1
            [1.0, 2.0, 0.0], // 2
            [0.0, 2.0, 0.0], // 3
            [0.0, 0.0, 1.0], // 4
            [1.0, 0.0, 1.0], // 5
            [1.0, 2.0, 1.0], // 6
            [0.0, 2.0, 1.0], // 7
            [1.0, 1.0, 0.0], // 8  T
            [1.0, 1.0, 1.0], // 9  T
            [2.0, 0.0, 0.0], // 10
            [2.0, 1.0, 0.0], // 11
            [2.0, 2.0, 0.0], // 12
            [2.0, 0.0, 1.0], // 13
            [2.0, 1.0, 1.0], // 14
            [2.0, 2.0, 1.0], // 15
        ];
        boxes(
            v,
            vec![
                ([0, 1, 2, 3, 4, 5, 6, 7], [2, left_j, 2]),
                ([1, 10, 11, 8, 5, 13, 14, 9], [3, low_j, 2]),
                ([8, 11, 12, 2, 9, 14, 15, 6], [3, high_j, 2]),
            ],
            vec![([1, 2], vec![8]), ([5, 6], vec![9])],
        )
    }

    /// Invariant (BS-21): a block face covered by two smaller faces at a
    /// T-junction meets them node for node; the cells conform, the volume
    /// is exact and the counts add up. Breaks when the builder grids the
    /// sub-faces on their own or counts the shared nodes twice; no other
    /// test has a topology with T-junctions.
    #[test]
    fn t_junction_faces_conform() {
        let t = t_box(4, 1, 3);
        let c = check(&t).unwrap();
        assert_eq!(c.junctions.covers.len(), 1);
        assert_eq!(c.junctions.covers[0].subs.len(), 2);
        assert_eq!(c.cells, 2 * 4 * 2 + 3 * 2 + 3 * 3 * 2);
        let g = build(&t).unwrap();
        assert_eq!(g.hexes.len(), c.cells);
        assert_eq!(g.points.len(), c.points);
        assert_conforming(&g);
        assert!((total(&g) - 4.0).abs() < 1e-12);
        assert!((g.boundary_volume() - 4.0).abs() < 1e-12);
        // the right blocks stay boxes; the left one fans from its uniform
        // side x = 0 to the T-junction side (nodes 0, 1, 4/3, 5/3, 2)
        let q = g.quality();
        assert!(q[1].min_scaled_jacobian > 0.999 && q[2].min_scaled_jacobian > 0.999);
        assert!(q[0].min_scaled_jacobian > 0.85, "{:?}", q[0]);
        assert_eq!(g.junction_faces[0].iter().filter(|&&f| f).count(), 1);
    }

    /// Invariant (BS-21): the variational smoother keeps the nodes of the
    /// faces at a T-junction, so the fine side stays on the coarse face and
    /// the volume stays exact. Letting those nodes float opens a gap that
    /// the conformity check cannot see (the faces are not shared).
    #[test]
    fn variational_keeps_t_junction_faces() {
        use crate::block::variational::{VariationalOptions, smooth_variational};
        let t = t_box(4, 1, 3);
        let mut g = build(&t).unwrap();
        let tfi = g.points.clone();
        let r = smooth_variational(&mut g, &VariationalOptions::default()).unwrap();
        assert!(r.min_det_after > 0.0, "{r:?}");
        let cells = g.blocks[0].cells;
        for (f, &(axis, side, u, w)) in BLOCK_FACES.iter().enumerate() {
            if !g.junction_faces[0][f] {
                continue;
            }
            for a in 0..=cells[u] {
                for c in 0..=cells[w] {
                    let mut ijk = [0; 3];
                    ijk[axis] = side * cells[axis];
                    ijk[u] = a;
                    ijk[w] = c;
                    let v = g.block_corner(0, ijk[0], ijk[1], ijk[2]);
                    assert_eq!(g.points[v], tfi[v]);
                }
            }
        }
        assert!((total(&g) - 4.0).abs() < 1e-12);
    }

    /// Invariant: the count of an edge with T-junctions is the sum of its
    /// pieces; a mismatch is named, not gridded with a gap.
    #[test]
    fn t_junction_counts_must_add_up() {
        let e = check(&t_box(5, 1, 3)).unwrap_err();
        assert!(
            e.iter()
                .any(|i| i.kind == "count_chain" && i.message.contains("add up")),
            "{e:?}"
        );
    }

    /// Invariant: a junction on an edge no block has, or one the faces do
    /// not cover, is refused with its reason.
    #[test]
    fn bad_junctions_are_refused() {
        let mut t = t_box(4, 1, 3);
        t.junctions.push(JunctionSpec {
            edge: [0, 4],
            through: vec![8],
        });
        let e = check(&t).unwrap_err();
        assert!(
            e.iter()
                .any(|i| i.kind == "count_chain" || i.kind == "junction"),
            "{e:?}"
        );
        let mut t = t_box(4, 1, 3);
        t.junctions.clear();
        let e = check(&t).unwrap_err();
        assert!(e.iter().any(|i| i.kind == "patch"), "{e:?}");
    }

    /// Invariant: the count solve turns counts that do not add up into
    /// ones that do, near the targets, and the result grids. Breaks when a
    /// sum rule is dropped or a sheet is split; the check alone would only
    /// refuse the topology.
    #[test]
    fn count_solve_makes_the_t_junction_add_up() {
        let mut t = t_box(5, 1, 3);
        let mut issues = Vec::new();
        let jn = Junctions::read(&t, &mut issues);
        assert!(issues.is_empty());
        let targets: Vec<[f64; 3]> = t.blocks.iter().map(|b| b.cells.map(|c| c as f64)).collect();
        let fit = counts::fit(&t, &jn, &targets).unwrap();
        assert_eq!(fit.sums, 2);
        let [l, lo, hi] = [0, 1, 2].map(|b| fit.cells[b][1]);
        assert_eq!(l, lo + hi, "{:?}", fit.cells);
        assert!(fit.max_deviation <= 0.5, "{fit:?}");
        for (b, c) in fit.cells.iter().enumerate() {
            t.blocks[b].cells = *c;
        }
        let g = build(&t).unwrap();
        assert_conforming(&g);
        assert!((total(&g) - 4.0).abs() < 1e-12);
    }
}

mod variational {
    use super::super::quality3d::measure;
    use super::super::smooth::{SmoothOptions, smooth};
    use super::super::variational::{Twins, VariationalOptions, smooth_variational, wall_angles};
    use super::*;

    fn patches(t: &mesh_core::block::BlockTopology, name: &str) -> Vec<usize> {
        t.patches
            .iter()
            .enumerate()
            .filter(|(_, p)| p.name.contains(name))
            .map(|(i, _)| i)
            .collect()
    }

    fn options(t: &mesh_core::block::BlockTopology) -> VariationalOptions {
        VariationalOptions {
            wall_patches: patches(t, "wall"),
            sliding_patches: patches(t, "symmetry"),
            threads: 2,
            ..VariationalOptions::default()
        }
    }

    /// Invariant (BS-26): the two sides of a periodic pair move as one. A
    /// channel whose bottom and top are a pair (the top the bottom shifted
    /// up), its inner nodes shaken so that the cells beside the bottom and
    /// beside the top pull their faces' nodes different ways, is smoothed
    /// with the pair's nodes as twins: every top node stays its bottom
    /// node shifted up, to round-off, though the nodes slid in their
    /// planes. Smoothed without the twins the two sides move apart (the
    /// control below), as they did before the twins: a twin whose
    /// directions are its own and not its lead's, or a twin that keeps its
    /// own coordinates, breaks it. The engine's pair tests close the sides
    /// after the smoother and do not see how far it moved them apart.
    #[test]
    fn the_two_sides_of_a_pair_move_as_one() {
        let h = 0.3;
        let t = channel([1.0, 0.5, h], [4, 4, 3], None).unwrap();
        let mut g = build(&t.topology).unwrap();
        let on_boundary: std::collections::HashSet<usize> =
            g.boundary.iter().flat_map(|(q, _, _)| *q).collect();
        for (k, p) in g.points.iter_mut().enumerate() {
            if !on_boundary.contains(&k) {
                let f = k as f64;
                *p = *p + Vec3::new((0.7 * f).sin(), (1.3 * f).cos(), (2.1 * f).sin()) * 0.04;
            }
        }
        let shift = Vec3::new(0.0, 0.0, h);
        let x = g.points.clone();
        let nodes: Vec<(usize, usize)> = (0..x.len())
            .filter(|&a| x[a].z.abs() < 1e-12)
            .filter_map(|a| {
                (0..x.len())
                    .find(|&b| (x[b] - x[a] - shift).length() < 1e-12)
                    .map(|b| (a, b))
            })
            .collect();
        assert_eq!(nodes.len(), 25);
        let gap = |p: &[Vec3]| {
            nodes
                .iter()
                .map(|&(a, b)| (p[b] - p[a] - shift).length())
                .fold(0.0f64, f64::max)
        };
        let twins = vec![Twins {
            turn: [
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ],
            nodes: nodes.clone(),
        }];
        let mut apart = g.clone();
        smooth_variational(&mut apart, &options(&t.topology)).unwrap();
        let r = smooth_variational(
            &mut g,
            &VariationalOptions {
                twins,
                ..options(&t.topology)
            },
        )
        .unwrap();
        assert!(r.tied_twins == 21 && r.untied_twins == 0, "{r:?}");
        let slid = nodes
            .iter()
            .map(|&(a, _)| (g.points[a] - x[a]).length())
            .fold(0.0f64, f64::max);
        assert!(slid > 1e-3, "{slid}");
        assert!(gap(&g.points) < 1e-12, "{}", gap(&g.points));
        assert!(gap(&apart.points) > 1e-3, "{}", gap(&apart.points));
    }

    /// Invariant (BS-26): a twin moves as its lead turned. On the pipe
    /// O-grid, its inner nodes shaken, the wall nodes of one quarter are
    /// tied to their images a quarter turn on about the axis: smoothed,
    /// every image is still its lead turned (to the round-off of the
    /// projection onto the wall), though the nodes slid on the wall; left
    /// untied they move apart. A twin given its lead's directions unturned
    /// leaves its wall's tangent plane and breaks it; the channel test
    /// above has a shift, whose directions are the lead's.
    #[test]
    fn a_twin_moves_as_its_lead_turned() {
        let t = pipe_ogrid(0.5, 2.0, 0.55, [4, 4, 3], Some(0.05)).unwrap();
        let mut g = build(&t.topology).unwrap();
        let on_boundary: std::collections::HashSet<usize> =
            g.boundary.iter().flat_map(|(q, _, _)| *q).collect();
        for (k, p) in g.points.iter_mut().enumerate() {
            if !on_boundary.contains(&k) {
                let f = k as f64;
                *p = *p + Vec3::new((0.7 * f).sin(), (1.3 * f).cos(), (2.1 * f).sin()) * 0.03;
            }
        }
        // a quarter turn about the pipe's axis (x)
        let turn = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, -1.0, 0.0),
        ];
        let image = |p: Vec3| turn[0] * p.x + turn[1] * p.y + turn[2] * p.z;
        let x = g.points.clone();
        let nodes: Vec<(usize, usize)> = (0..x.len())
            .filter(|&a| x[a].y.hypot(x[a].z) > 0.499 && x[a].y > 1e-9 && x[a].z >= -1e-9)
            .filter_map(|a| {
                (0..x.len())
                    .find(|&b| (x[b] - image(x[a])).length() < 1e-9)
                    .map(|b| (a, b))
            })
            .collect();
        assert_eq!(nodes.len(), 16);
        let gap = |p: &[Vec3]| {
            nodes
                .iter()
                .map(|&(a, b)| (p[b] - image(p[a])).length())
                .fold(0.0f64, f64::max)
        };
        let mut apart = g.clone();
        smooth_variational(&mut apart, &options(&t.topology)).unwrap();
        let r = smooth_variational(
            &mut g,
            &VariationalOptions {
                twins: vec![Twins {
                    turn,
                    nodes: nodes.clone(),
                }],
                ..options(&t.topology)
            },
        )
        .unwrap();
        assert!(r.tied_twins == 16 && r.untied_twins == 0, "{r:?}");
        let slid = nodes
            .iter()
            .map(|&(a, _)| (g.points[a] - x[a]).length())
            .fold(0.0f64, f64::max);
        assert!(slid > 1e-3, "{slid}");
        assert!(gap(&g.points) < 1e-9, "{}", gap(&g.points));
        assert!(gap(&apart.points) > 1e-3, "{}", gap(&apart.points));
    }

    /// Invariant: a channel of straight, orthogonal, stretched lines is the
    /// minimiser of the energy (every corner is its own orthogonal target),
    /// so smoothing leaves it in place. A sign error in the corner gradient
    /// or a wrong target length moves it.
    #[test]
    fn variational_keeps_a_stretched_channel() {
        let t = channel([1.0, 0.2, 0.1], [6, 12, 8], Some(0.002)).unwrap();
        let mut g = build(&t.topology).unwrap();
        let tfi = g.points.clone();
        let r = smooth_variational(&mut g, &options(&t.topology)).unwrap();
        assert!(r.converged && r.min_det_after > 0.99, "{r:?}");
        for (a, b) in g.points.iter().zip(&tfi) {
            assert!((*a - *b).length() < 1e-7, "{a:?} {b:?}");
        }
    }

    /// Invariant: on the pipe O-grid the floating block edges and corners
    /// of the core move so the worst non-orthogonality drops well below
    /// TFI and the elliptic smoother (30.4° on the benchmark pipe for
    /// both), the wall nodes stay bit-identical, the inlet nodes stay in
    /// their plane x = 0, cells stay valid and conforming, and the
    /// volume is unchanged. A fixed block edge or a sliding node that
    /// leaves its plane breaks it; no elliptic test covers the new path.
    #[test]
    fn pipe_core_corners_float() {
        let t = pipe_ogrid(0.05, 0.2, 0.55, [8, 10, 6], Some(0.0005)).unwrap();
        let mut g = build(&t.topology).unwrap();
        let tfi = g.points.clone();
        let volume = g.boundary_volume();
        let (q_tfi, _) = measure(&g);
        let mut e = g.clone();
        let el = SmoothOptions {
            wall_patches: patches(&t.topology, "walls"),
            ..SmoothOptions::default()
        };
        smooth(&mut e, &el).unwrap();
        let (q_el, _) = measure(&e);
        // B1: curved walls stay (the B2 sliding is the next test)
        let o = VariationalOptions {
            slide_curved: false,
            ..options(&t.topology)
        };
        let r = smooth_variational(&mut g, &o).unwrap();
        let (q, _) = measure(&g);
        assert!(r.converged && r.plane_nodes > 0, "{r:?}");
        assert!(
            q.max_deg < 0.6 * q_tfi.max_deg && q.max_deg < 0.6 * q_el.max_deg,
            "{q:?} {q_tfi:?} {q_el:?}"
        );
        assert_eq!(q.folded_corners, 0);
        assert!(q.min_scaled_jacobian > q_tfi.min_scaled_jacobian);
        let walls = patches(&t.topology, "walls");
        let inlet = patches(&t.topology, "inlet")[0];
        for &(quad, p, _) in &g.boundary {
            for v in quad {
                if walls.contains(&p) {
                    assert_eq!(g.points[v], tfi[v]);
                }
                if p == inlet {
                    assert!((g.points[v].x - tfi[v].x).abs() < 1e-12);
                }
            }
        }
        assert_conforming(&g);
        assert!((g.boundary_volume() / volume - 1.0).abs() < 1e-12);
        assert!((total(&g) / volume - 1.0).abs() < 1e-10);
        let (max_wall, _) = wall_angles(&g, &walls, &[], &[]);
        let (max_wall_tfi, _) = wall_angles(&build(&t.topology).unwrap(), &walls, &[], &[]);
        assert!(
            max_wall < 0.5 && max_wall_tfi > 2.0,
            "{max_wall} {max_wall_tfi}"
        );
    }

    /// Invariant: a folded start is untangled (the ε continuation of
    /// Garanzha et al. 2021): one interior node pushed through its
    /// neighbours folds corners, and the smoother returns a grid without a
    /// folded corner with the node back near its place. Dropping the regularisation (ε = 0 from the
    /// start) or the fold branch of the ε update breaks it.
    #[test]
    fn folded_grid_is_untangled() {
        let t = channel([1.0, 1.0, 1.0], [6, 6, 6], None).unwrap();
        let mut g = build(&t.topology).unwrap();
        let v = g.block_corner(0, 3, 3, 3);
        g.points[v] = g.points[v] + Vec3::new(0.4, 0.35, 0.3);
        assert!(measure(&g).0.folded_corners > 0);
        let r = smooth_variational(&mut g, &options(&t.topology)).unwrap();
        assert!(r.min_det_before < 0.0 && r.min_det_after > 0.0, "{r:?}");
        // the targets come from the folded grid, so the node comes back
        // near, not onto, its place
        let home = build(&t.topology).unwrap().points[v];
        assert!((g.points[v] - home).length() < 0.05, "{:?}", g.points[v]);
        assert_eq!(measure(&g).0.folded_corners, 0);
    }

    /// Invariant: on an extruded C-grid with one span cell every node off
    /// the wall and far field slides in its symmetry plane, so the grid
    /// stays two-dimensional (z bit-identical), the wall stays, and the
    /// worst non-orthogonality drops below the TFI grid's. A plane fitted
    /// to both symmetry sides together (one patch) would fix every node.
    #[test]
    fn airfoil_stays_in_its_planes() {
        let section = Naca4::parse("2412").unwrap().section();
        let p = AirfoilCgrid {
            chord: 1.0,
            span: 0.1,
            farfield: 5.0,
            wake: 5.0,
            cells: [40, 20, 16, 1],
            wall_spacing: 2e-3,
            le_spacing: None,
            te_spacing: None,
        };
        let t = airfoil_cgrid(&section, &p).unwrap();
        let mut g = build(&t.topology).unwrap();
        let tfi = g.points.clone();
        let (q_tfi, _) = measure(&g);
        // B1: the curved wall stays (the B2 sliding is the next test)
        let o = VariationalOptions {
            slide_curved: false,
            ..options(&t.topology)
        };
        let r = smooth_variational(&mut g, &o).unwrap();
        let (q, _) = measure(&g);
        assert!(r.plane_nodes > 0 && r.free_nodes == 0, "{r:?}");
        assert!(q.max_deg < q_tfi.max_deg - 10.0, "{q:?} {q_tfi:?}");
        assert_eq!(q.folded_corners, 0);
        for (a, b) in g.points.iter().zip(&tfi) {
            assert_eq!(a.z, b.z);
        }
        let wall = patches(&t.topology, "airfoil_wall")[0];
        for &(quad, p, _) in &g.boundary {
            if p == wall {
                for v in quad {
                    assert_eq!(g.points[v], tfi[v]);
                }
            }
        }
    }

    /// Invariant (B2): on the pipe O-grid the wall nodes slide on the
    /// cylinder and the rim nodes along the circles where the wall meets
    /// inlet and outlet: every wall node ends on the cylinder to 1e-12 of
    /// the radius, inlet nodes stay in x = 0, no corner folds, faces still
    /// conform, and the worst non-orthogonality is no worse than with the
    /// walls fixed. A node that leaves its surface, a rim node that leaves
    /// its plane, or a tangent step that is not projected back breaks it;
    /// the B1 test above keeps the walls fixed.
    #[test]
    fn pipe_walls_slide_on_the_cylinder() {
        let t = pipe_ogrid(0.05, 0.2, 0.55, [8, 10, 6], Some(0.0005)).unwrap();
        let mut fixed = build(&t.topology).unwrap();
        let tfi = fixed.points.clone();
        let mut g = fixed.clone();
        let o = VariationalOptions {
            slide_curved: false,
            ..options(&t.topology)
        };
        smooth_variational(&mut fixed, &o).unwrap();
        let r = smooth_variational(&mut g, &options(&t.topology)).unwrap();
        assert!(r.converged && r.curved_nodes > 100, "{r:?}");
        let (q, _) = measure(&g);
        let (q_fixed, _) = measure(&fixed);
        assert_eq!(q.folded_corners, 0);
        assert!(q.max_deg <= q_fixed.max_deg + 0.1, "{q:?} {q_fixed:?}");
        let walls = patches(&t.topology, "walls");
        let inlet = patches(&t.topology, "inlet")[0];
        let mut moved = 0.0f64;
        for &(quad, p, _) in &g.boundary {
            for v in quad {
                let x = g.points[v];
                if walls.contains(&p) {
                    let r = (x.y * x.y + x.z * x.z).sqrt();
                    assert!((r - 0.05).abs() < 1e-12 * 0.05, "{x:?}");
                    moved = moved.max((x - tfi[v]).length());
                }
                if p == inlet {
                    assert!((x.x - tfi[v].x).abs() < 1e-12);
                }
            }
        }
        assert!(moved > 1e-6, "no wall node moved");
        assert_conforming(&g);
    }

    /// Invariant (B3): with the whole pipe O-grid held on the meridian
    /// planes of the pipe axis, every node keeps its TFI azimuth about the
    /// axis to rounding (nodes on the axis stay on it), every ring of
    /// nodes (one meridian position at all azimuths) keeps one radius and
    /// axial position (the ring's nodes move together), wall nodes stay on
    /// the cylinder, and the grid still smooths (in the planes) without a
    /// fold; without
    /// the hold the floating core corners and wall nodes move round the
    /// axis and the rings lose their shape. A hold that adds the plane but drops a node's wall, or a
    /// projection that leaves the plane, breaks it; no other test holds
    /// nodes on planes through an axis.
    #[test]
    fn meridian_holds_keep_every_azimuth() {
        use super::super::attach::Revolution;
        let t = pipe_ogrid(0.05, 0.2, 0.55, [8, 10, 6], Some(0.0005)).unwrap();
        let tfi = build(&t.topology).unwrap();
        let all: Vec<usize> = (0..tfi.points.len()).collect();
        let held = VariationalOptions {
            revolutions: vec![Revolution {
                point: Vec3::new(0.0, 0.0, 0.0),
                axis: Vec3::new(1.0, 0.0, 0.0),
                nodes: all,
            }],
            ..options(&t.topology)
        };
        let off_azimuth = |g: &BlockGrid| {
            g.points
                .iter()
                .zip(&tfi.points)
                .map(|(p, q)| {
                    let (r0, r1) = (Vec3::new(0.0, q.y, q.z), Vec3::new(0.0, p.y, p.z));
                    if r0.length() < 1e-12 {
                        r1.length()
                    } else {
                        r1.cross(r0 / r0.length()).length()
                    }
                })
                .fold(0.0f64, f64::max)
        };
        let mut g = tfi.clone();
        let r = smooth_variational(&mut g, &held).unwrap();
        assert!(r.converged && r.meridian_nodes > 1000, "{r:?}");
        assert!(r.tied_rings > 50 && r.untied_rings == 0, "{r:?}");
        // every ring (one TFI meridian position at all azimuths) keeps its
        // radius and axial position: its nodes move together, so the
        // spread of their radii and axial positions stays what it was in
        // the TFI grid. That is nothing for a lattice position at all
        // azimuths; it is a few 1e-6 where the even wall spacing puts the
        // first nodes off the wall of neighbouring lines at almost one
        // radius (the lines lean by different angles), so that the rings,
        // which join positions closer than 1e-5 of the reach, join them.
        let rings = super::super::attach::rings(&tfi.points, &held.revolutions[0]);
        let spreads = |g: &BlockGrid| -> Vec<f64> {
            rings
                .iter()
                .flat_map(|ring| {
                    let rho: Vec<f64> = ring
                        .iter()
                        .map(|&v| (g.points[v].y.powi(2) + g.points[v].z.powi(2)).sqrt())
                        .collect();
                    let x: Vec<f64> = ring.iter().map(|&v| g.points[v].x).collect();
                    [rho, x].map(|vals| {
                        let lo = vals.iter().copied().fold(f64::INFINITY, f64::min);
                        let hi = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                        hi - lo
                    })
                })
                .collect()
        };
        let at_tfi = spreads(&tfi);
        let spread = |g: &BlockGrid| {
            spreads(g)
                .iter()
                .zip(&at_tfi)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0f64, f64::max)
        };
        assert!(spread(&g) < 1e-12, "{}", spread(&g));
        let (q, _) = measure(&g);
        assert_eq!(q.folded_corners, 0);
        assert!(off_azimuth(&g) < 1e-13, "{}", off_azimuth(&g));
        let walls = patches(&t.topology, "walls");
        for &(quad, p, _) in &g.boundary {
            for v in quad {
                let x = g.points[v];
                if walls.contains(&p) {
                    let r = (x.y * x.y + x.z * x.z).sqrt();
                    assert!((r - 0.05).abs() < 1e-12 * 0.05, "{x:?}");
                }
            }
        }
        let moved = g
            .points
            .iter()
            .zip(&tfi.points)
            .map(|(p, q)| (*p - *q).length())
            .fold(0.0f64, f64::max);
        assert!(moved > 1e-5, "the held grid did not smooth ({moved})");
        let mut free = tfi.clone();
        smooth_variational(&mut free, &options(&t.topology)).unwrap();
        assert!(off_azimuth(&free) > 1e-5, "{}", off_azimuth(&free));
        // the pipe is nearly symmetric anyway; untied, its rings still part
        // far above rounding (9e-7 here, against the TFI)
        assert!(spread(&free) > 1e-9, "{}", spread(&free));
    }

    /// Invariant (B2): on an extruded C-grid the airfoil wall nodes slide
    /// along the section (the Phong-smoothed TFI wall), the grid stays 2D
    /// to the bit, the closed trailing edge (a crease inside the wall
    /// piece) stays, every wall node stays within 1e-5 chords of the
    /// section (a Phong-smoothed wall of four times the surface cells), and the worst
    /// non-orthogonality drops below the fixed-wall grid's. Losing the
    /// crease lets the trailing edge slide away (2e-4 chords, found while
    /// building B2); flat chords instead of Phong put nodes off the wall.
    #[test]
    fn airfoil_wall_slides_on_its_section() {
        let section = Naca4::parse("2412").unwrap().section();
        let p = AirfoilCgrid {
            chord: 1.0,
            span: 0.1,
            farfield: 5.0,
            wake: 5.0,
            cells: [40, 20, 16, 1],
            wall_spacing: 2e-3,
            le_spacing: None,
            te_spacing: None,
        };
        let t = airfoil_cgrid(&section, &p).unwrap();
        let mut g = build(&t.topology).unwrap();
        let tfi = g.points.clone();
        let mut fixed = g.clone();
        let o = VariationalOptions {
            slide_curved: false,
            ..options(&t.topology)
        };
        smooth_variational(&mut fixed, &o).unwrap();
        let o = VariationalOptions {
            fine_faces: super::super::variational::reference_faces(&t.topology, &g),
            ..options(&t.topology)
        };
        let r = smooth_variational(&mut g, &o).unwrap();
        assert!(r.curved_nodes > 0 && r.fine_pieces > 0, "{r:?}");
        let (q, _) = measure(&g);
        let (q_fixed, _) = measure(&fixed);
        assert_eq!(q.folded_corners, 0);
        assert!(q.max_deg < q_fixed.max_deg, "{q:?} {q_fixed:?}");
        for (a, b) in g.points.iter().zip(&tfi) {
            assert_eq!(a.z, b.z);
        }
        // a fine wall of the same section
        let fine = AirfoilCgrid {
            cells: [160, 20, 16, 1],
            ..p
        };
        let tf = airfoil_cgrid(&section, &fine).unwrap();
        let gf = build(&tf.topology).unwrap();
        let wall_f = patches(&tf.topology, "airfoil_wall")[0];
        // its wall pieces, Phong-smoothed (the closed trailing edge splits
        // nothing, so one piece)
        let att = super::super::attach::attach(
            &gf,
            &super::super::attach::AttachOptions {
                curved: true,
                ..Default::default()
            },
        );
        let mut ents: Vec<usize> = gf
            .boundary
            .iter()
            .zip(&att.quad_entity)
            .filter(|((_, p, _), _)| *p == wall_f)
            .filter_map(|(_, e)| *e)
            .collect();
        ents.sort_unstable();
        ents.dedup();
        assert!(!ents.is_empty());
        let distance = |x: Vec3| {
            ents.iter()
                .filter_map(|&e| att.gap(e, x))
                .fold(f64::INFINITY, f64::min)
        };
        let wall = patches(&t.topology, "airfoil_wall")[0];
        let (mut off, mut moved, mut tfi_off) = (0.0f64, 0.0f64, 0.0f64);
        for &(quad, p, _) in &g.boundary {
            if p != wall {
                continue;
            }
            for v in quad {
                off = off.max(distance(g.points[v]));
                tfi_off = tfi_off.max(distance(tfi[v]));
                moved = moved.max((g.points[v] - tfi[v]).length());
                // the trailing edge stays
                if (tfi[v].x - 1.0).abs() < 1e-12 && tfi[v].y.abs() < 1e-12 {
                    assert_eq!(g.points[v], tfi[v]);
                }
            }
        }
        assert!(moved > 1e-4, "no wall node moved");
        assert!(
            off < 1e-5,
            "wall nodes {off:e} off the section (TFI {tfi_off:e})"
        );
    }
}

/// A quarter of a pipe with one radial fin, extruded along z, in
/// millimetres: water from radius 4 to 8, metal from 8 to 10 and, between
/// 30° and 50°, on to the fin's tip at 20, air everywhere else out to 30.
/// The radial lines at uneven angles and the coarse-to-fine cells make a
/// smoother want to move the contacts.
fn finned_quarter() -> BlockTopology {
    let radii = [4.0, 8.0, 10.0, 20.0, 30.0];
    let angles = [0.0f64, 30.0, 50.0, 90.0].map(f64::to_radians);
    let radial = [6, 3, 6, 4];
    let round = [9, 3, 5];
    let at = |r: f64, a: f64, z: f64| Vec3::new(r * a.cos(), r * a.sin(), z);
    let id = |i: usize, j: usize, k: usize| i + 5 * (j + 4 * k);
    let mut vertices = Vec::new();
    for z in [0.0, 5.0] {
        for a in angles {
            vertices.extend(radii.map(|r| at(r, a, z)));
        }
    }
    let mut edges = Vec::new();
    for (k, z) in [0.0, 5.0].into_iter().enumerate() {
        for j in 0..3 {
            for (i, r) in radii.into_iter().enumerate() {
                edges.push(EdgeSpec {
                    vertices: [id(i, j, k), id(i, j + 1, k)],
                    curve: Curve::Arc {
                        through: at(r, 0.5 * (angles[j] + angles[j + 1]), z),
                    },
                    distribution: Distribution::Uniform,
                });
            }
        }
        // thin water cells at the pipe
        for j in 0..4 {
            edges.push(EdgeSpec {
                vertices: [id(0, j, k), id(1, j, k)],
                curve: Curve::Line,
                distribution: Distribution::Geometric {
                    spacing: 0.1,
                    at: EdgeEnd::End,
                },
            });
        }
    }
    let mut blocks = Vec::new();
    let mut patches: HashMap<&str, Vec<[usize; 4]>> = HashMap::new();
    for (j, round) in round.into_iter().enumerate() {
        for (i, radial) in radial.into_iter().enumerate() {
            let v = |a: usize, b: usize, c: usize| id(i + a, j + b, c);
            let mut vertices = [0; 8];
            for c in 0..2 {
                for b in 0..2 {
                    for a in 0..2 {
                        vertices[corner_slot(a, b, c)] = v(a, b, c);
                    }
                }
            }
            let domain = match (i, j) {
                (0, _) => "water",
                (1, _) | (2, 1) => "metal",
                _ => "air",
            };
            blocks.push(BlockSpec {
                vertices,
                cells: [radial, round, 3],
                domain: domain.into(),
            });
            for c in 0..2 {
                let face = [v(0, 0, c), v(1, 0, c), v(1, 1, c), v(0, 1, c)];
                patches.entry("ends").or_default().push(face);
            }
            for (side, on) in [(0, j == 0), (1, j == 2)] {
                if on {
                    let face = [v(0, side, 0), v(1, side, 0), v(1, side, 1), v(0, side, 1)];
                    patches.entry("sides").or_default().push(face);
                }
            }
            for (side, on) in [(0, i == 0), (1, i == 3)] {
                if on {
                    let face = [v(side, 0, 0), v(side, 1, 0), v(side, 1, 1), v(side, 0, 1)];
                    patches.entry("rims").or_default().push(face);
                }
            }
        }
    }
    BlockTopology {
        vertices,
        edges,
        blocks,
        patches: ["ends", "sides", "rims"]
            .map(|n| PatchSpec {
                name: n.into(),
                faces: patches[n].clone(),
            })
            .to_vec(),
        ..BlockTopology::default()
    }
}

/// How far the contacts of [`finned_quarter`] are from the part they stand
/// for: the pipe's two cylinders, the fin's two sides and its tip.
fn off_contact(g: &BlockGrid) -> f64 {
    let contacts = g.contacts();
    let mut off = 0.0f64;
    for c in &contacts.quads {
        let names = c.domains.map(|d| contacts.domains[d].as_str());
        for p in c.quad.map(|v| g.points[v]) {
            let r = p.x.hypot(p.y);
            let side = |deg: f64| {
                let (s, c) = deg.to_radians().sin_cos();
                (p.y * c - p.x * s).abs()
            };
            off = off.max(match names {
                ["water", "metal"] => (r - 8.0).abs(),
                ["metal", "air"] => (r - 10.0)
                    .abs()
                    .min((r - 20.0).abs())
                    .min(side(30.0))
                    .min(side(50.0)),
                other => panic!("no contact between {other:?} is expected"),
            });
        }
    }
    off
}

/// Invariant (MD-02, MD-14): the faces between two domains stay on the
/// part's surfaces to rounding under every grid algorithm, while the
/// variational smoother still slides nodes along them, up to the corners of
/// the fin, which stay. Before the smoothers knew the domains, the nodes of
/// a contact were nodes inside the grid and went where the energy took
/// them: a pipe wall 2 mm thick came out up to 0.1 mm off its radius
/// although every cell was valid, so no quality or volume check saw it.
#[test]
fn contacts_between_domains_keep_their_shape() {
    use super::smooth::{SmoothOptions, smooth};
    use super::variational::{VariationalOptions, reference_faces, smooth_variational};
    let t = finned_quarter();
    let tfi = build(&t).unwrap();
    assert_conforming(&tfi);
    let contacts = tfi.contacts();
    assert_eq!(contacts.domains, ["water", "metal", "air"]);
    // the pipe's inside, its outside beside the fin, the fin's sides and
    // its tip
    assert_eq!(contacts.quads.len(), 3 * (17 + 9 + 5 + 2 * 6 + 3));
    for c in &contacts.quads {
        assert!(c.domains[0] < c.domains[1] && c.cells[0] != c.cells[1]);
        for cell in c.cells {
            assert!(c.quad.iter().all(|v| tfi.hexes[cell].contains(v)));
        }
    }
    assert!(off_contact(&tfi) < 1e-12, "{}", off_contact(&tfi));

    let mut elliptic = build(&t).unwrap();
    let s = smooth(&mut elliptic, &SmoothOptions::default()).unwrap();
    assert!(s.converged && s.face_nodes > 0);
    assert!(off_contact(&elliptic) < 1e-12, "{}", off_contact(&elliptic));

    let mut g = build(&t).unwrap();
    let fine_faces = reference_faces(&t, &g);
    let s = smooth_variational(
        &mut g,
        &VariationalOptions {
            solid_domains: vec!["metal".into()],
            fine_faces,
            ..VariationalOptions::default()
        },
    )
    .unwrap();
    assert_eq!(s.contact_pieces, 6);
    assert!(s.wall_lines > 0 && s.min_det_after > 0.0, "{s:?}");
    assert!(off_contact(&g) < 1e-11, "{}", off_contact(&g));
    let slid = g
        .contacts()
        .quads
        .iter()
        .flat_map(|c| c.quad)
        .map(|v| (g.points[v] - tfi.points[v]).length())
        .fold(0.0f64, f64::max);
    assert!(slid > 0.01, "the nodes slide along the contacts: {slid}");
    // the fin's corners stay where the part has them
    for a in [30.0f64, 50.0] {
        for r in [10.0, 20.0] {
            let (s, c) = a.to_radians().sin_cos();
            let corner = Vec3::new(r * c, r * s, 0.0);
            let d = g
                .points
                .iter()
                .map(|p| (*p - corner).length())
                .fold(f64::INFINITY, f64::min);
            assert!(d < 1e-12, "corner at {r} mm, {a}°: {d}");
        }
    }
}

/// Invariant (BS-06, MD-13): a spacing the edges set at a contact between
/// two domains holds on every line that leaves the contact, as at a wall.
/// The water block's radial edges ask for a cell of 0.1 at the pipe; a
/// curved block edge between them makes the block thicker there, so without
/// the rule the lines between the edges get taller cells.
#[test]
fn a_spacing_holds_on_every_line_at_a_contact() {
    let mut t = finned_quarter();
    for e in &mut t.edges {
        // the water's inner arcs of the sectors bend 0.4 towards the axis
        if let Curve::Arc { through } = &mut e.curve
            && (through.x.hypot(through.y) - 4.0).abs() < 1e-9
        {
            *through = *through * (3.6 / 4.0);
        }
    }
    let g = build(&t).unwrap();
    let contacts = g.contacts();
    let mut tallest = 0.0f64;
    for c in contacts.quads.iter().filter(|c| c.domains == [0, 1]) {
        let hex = g.hexes[c.cells[0]];
        for (off, on) in [(0, 1), (3, 2), (4, 5), (7, 6)] {
            let h = (g.points[hex[on]] - g.points[hex[off]]).length();
            tallest = tallest.max(h);
        }
    }
    assert!((tallest / 0.1 - 1.0).abs() < 0.02, "{tallest}");
}
