//! The layers of `mesh-cut` under the tangle test of the exported mesh
//! (CORE-09).

use mesh_algorithms::tangle::{Shell, tangled};
use mesh_core::geometry::Vec3;
use mesh_cut::builder::cubes;
use mesh_cut::cut::ImplicitBody;
use mesh_cut::layers::{Foot, LayerOptions, LayeredMesh, WallBody, cut_layered};
use mesh_cut::{Geometry, Mesh};

type P = [f64; 3];

/// A cylinder along z with round ends, turned about x and then z by
/// `turn` degrees; of half length `half` between the ends' centres.
struct Tube {
    radius: f64,
    half: f64,
    turn: f64,
}

impl Tube {
    /// From the nearest point of the axis to `x`.
    fn out(&self, x: P) -> P {
        let (s, c) = self.turn.to_radians().sin_cos();
        let a = [s * s, -s * c, c];
        let x = [x[0] - 0.03, x[1] + 0.02, x[2] - 0.01];
        let t = (x[0] * a[0] + x[1] * a[1] + x[2] * a[2]).clamp(-self.half, self.half);
        [0, 1, 2].map(|i| x[i] - t * a[i])
    }
}

fn length(x: P) -> f64 {
    (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
}

impl ImplicitBody for Tube {
    fn value(&self, x: P) -> f64 {
        length(self.out(x)) - self.radius
    }
}

impl WallBody for Tube {
    fn closest(&self, x: P) -> Option<Foot> {
        let o = self.out(x);
        let l = length(o).max(1e-300);
        let normal = o.map(|v| v / l);
        Some(Foot {
            point: [0, 1, 2].map(|i| x[i] - (l - self.radius) * normal[i]),
            normal,
        })
    }
}

/// The cells whose faces cross each other or the cell's own centre lines.
fn tangled_cells(m: &Mesh) -> Vec<usize> {
    let v = |x: P| Vec3::new(x[0], x[1], x[2]);
    let points: Vec<Vec3> = m.points.iter().map(|&x| v(x)).collect();
    let g = Geometry::compute(m);
    let mut shell = Shell::default();
    (0..m.n_cells)
        .filter(|&c| {
            let rings: Vec<Vec<usize>> = m
                .cell_face_iter(c)
                .map(|(f, neighbour)| {
                    let mut r: Vec<usize> = m.face(f).iter().map(|&i| i as usize).collect();
                    if neighbour {
                        r.reverse();
                    }
                    r
                })
                .collect();
            tangled(
                &mut shell,
                &points,
                rings.iter().map(Vec::as_slice),
                v(g.cell_centroid[c]),
            )
        })
        .collect()
}

/// Five layers on the tube in a box of cubes, `n` along each edge.
fn layers(n: usize, body: &Tube) -> Result<LayeredMesh, String> {
    let h = 2.0 / n as f64;
    let opt = LayerOptions {
        first_height: 0.1 * h,
        growth: 1.3,
        count: 5,
        ..Default::default()
    };
    let m = cubes([n; 3], [-1.0; 3], h);
    cut_layered(&m, body, &["tube".to_string()], &opt)
}

/// Invariant: no layer cell on a round wall is tangled. Breaks if the side
/// faces between two columns are joined into one where the wall bends but
/// the top edge does not (16 tangled cells on the sphere, 20 and more on the
/// tubes), or if small columns join into an L shape there (4 and 8 cells).
#[test]
fn layers_on_round_walls_are_not_tangled() {
    for (n, half, radius, turn) in [
        (8, 0.0, 0.5, 0.0),
        (8, 0.3, 0.25, 30.0),
        (12, 0.3, 0.25, 0.0),
        (16, 0.5, 0.15, 30.0),
        (20, 0.3, 0.4, 17.0),
    ] {
        let tube = Tube { radius, half, turn };
        let l = layers(n, &tube).unwrap();
        l.mesh.validate().unwrap();
        let bad = tangled_cells(&l.mesh);
        assert!(bad.is_empty(), "{n} {half} {radius} {turn}: {bad:?}");
        assert!(l.report.bad_faces == 0 && l.report.covered > 0.99);
    }
}
