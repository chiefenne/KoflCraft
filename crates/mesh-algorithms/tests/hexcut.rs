//! The cubes cut at the top of the wall layers, on a straight channel.

use mesh_algorithms::hexcut::{HexCut, Input, Layers, Options, build};
use mesh_algorithms::tangle;
use mesh_core::geometry::Vec3;
use mesh_cut::Geometry;

const SIZE: [f64; 3] = [1.3, 1.0, 1.0];

/// A box turned by `turn` about y, patch 0 to 5: -x, +x, -y, +y, -z, +z.
fn channel(turn: f64, bare: &[usize], first: f64) -> Result<HexCut, String> {
    let (s, c) = turn.to_radians().sin_cos();
    let vertices: Vec<[f64; 3]> = (0..8)
        .map(|i| {
            let [x, y, z] = std::array::from_fn(|k| SIZE[k] * f64::from((i >> k) & 1));
            [c * x + s * z, y, c * z - s * x]
        })
        .collect();
    let sides: [[usize; 4]; 6] = [
        [0, 4, 6, 2],
        [1, 3, 7, 5],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 2, 3, 1],
        [4, 5, 7, 6],
    ];
    let (mut triangles, mut patch) = (Vec::new(), Vec::new());
    for (p, [a, b, c, d]) in sides.into_iter().enumerate() {
        triangles.extend([[a, b, c], [a, c, d]]);
        patch.extend([p, p]);
    }
    let names: Vec<String> = (0..6).map(|i| format!("side {i}")).collect();
    let bare: Vec<bool> = (0..6).map(|i| bare.contains(&i)).collect();
    let input = Input {
        vertices: &vertices,
        triangles: &triangles,
        patch: &patch,
        names: &names,
        bare: &bare,
    };
    let options = Options {
        max_size: 0.13,
        min_size: 0.13,
        rate: 0.4,
        tolerance: 0.01,
        feature_angle: 0.5,
        gaps: None,
        field: None,
        most: 100_000,
        layers: Layers {
            first_height: first,
            growth: 1.2,
            count: 3,
            ..Layers::default()
        },
    };
    build(&input, &options)
}

fn tangled(cut: &HexCut) -> usize {
    let m = &cut.mesh;
    let g = Geometry::compute(m);
    let v = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
    let points: Vec<Vec3> = m.points.iter().map(|&p| v(p)).collect();
    let mut shell = tangle::Shell::default();
    (0..m.n_cells)
        .filter(|&c| {
            let rings: Vec<Vec<usize>> = (m.cell_face_iter(c))
                .map(|(f, turned)| {
                    let mut r: Vec<usize> = m.face(f).iter().map(|&i| i as usize).collect();
                    if turned {
                        r.reverse();
                    }
                    r
                })
                .collect();
            let rings = rings.iter().map(Vec::as_slice);
            tangle::tangled(&mut shell, &points, rings, v(g.cell_centroid[c]))
        })
        .count()
}

/// Keep rule. Invariant: layers much thinner than the cubes stay free of
/// tangled cells where a column goes round an inner edge of the walls. The
/// face between two layers was one bent face there, which cut through the
/// cell beside it. The crate's own tests do not look for tangled cells.
#[test]
fn thin_layers_go_round_an_inner_edge() {
    for first in [0.001, 0.003] {
        for turn in [0.0, 10.0] {
            let cut = channel(turn, &[0, 1], first).unwrap();
            assert_eq!(tangled(&cut), 0, "first layer {first}, turned {turn}");
        }
    }
}

/// Keep rule. Invariant: where an opening and two symmetry planes meet, the
/// part keeps its volume and every patch its area. The planes are cut one
/// after the other; a cut that stops at the border of its patch or that
/// drops a cell in the common corner breaks it. No other test cuts more
/// than one plane at a corner. (One layer cell of this box is tangled, where
/// a column goes round an inner edge: an open fault of the layers,
/// research/hex-core-cut.md.)
#[test]
fn three_planes_without_layers_meet_in_a_corner() {
    let cut = channel(10.0, &[0, 2, 4], 0.01).unwrap();
    cut.mesh.validate().unwrap();
    let g = Geometry::compute(&cut.mesh);
    let volume: f64 = g.cell_volume.iter().sum();
    assert!((volume / 1.3 - 1.0).abs() < 1e-9, "{volume}");
    assert_eq!(cut.mesh.boundaries.len(), 6);
    for b in &cut.mesh.boundaries {
        let area: f64 = (b.range())
            .map(|f| g.face_area[f].iter().map(|v| v * v).sum::<f64>().sqrt())
            .sum();
        let want = if ["side 0", "side 1"].contains(&b.name.as_str()) {
            1.0
        } else {
            1.3
        };
        assert!((area / want - 1.0).abs() < 1e-9, "{}: {area}", b.name);
    }
}

/// Keep rule. Invariant: a part without a wall that takes layers is refused
/// with a message, and not meshed as plain cubes.
#[test]
fn a_part_without_layers_is_refused() {
    let all = [0, 1, 2, 3, 4, 5];
    assert!(channel(0.0, &all, 0.01).err().unwrap().contains("layer"));
}
