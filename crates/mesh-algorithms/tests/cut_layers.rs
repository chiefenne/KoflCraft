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

/// The fluid in a box turned about z by `turn` degrees: inner edges all
/// round.
struct Room {
    turn: f64,
}

const HALF: P = [0.61, 0.53, 0.57];

impl Room {
    fn turned(&self, x: P, sign: f64) -> P {
        let (s, c) = self.turn.to_radians().sin_cos();
        let s = s * sign;
        [c * x[0] + s * x[1], c * x[1] - s * x[0], x[2]]
    }
}

impl ImplicitBody for Room {
    fn value(&self, x: P) -> f64 {
        let y = self.turned(x, 1.0);
        let over = [0, 1, 2].map(|i| y[i].abs() - HALF[i]);
        let out = length(over.map(|v| v.max(0.0)));
        -(out + over[0].max(over[1]).max(over[2]).min(0.0))
    }
}

impl WallBody for Room {
    fn closest(&self, x: P) -> Option<Foot> {
        let y = self.turned(x, 1.0);
        let over = [0, 1, 2].map(|i| y[i].abs() - HALF[i]);
        let d = (0..3).max_by(|&a, &b| over[a].total_cmp(&over[b]))?;
        let mut p = [0, 1, 2].map(|i| y[i].clamp(-HALF[i], HALF[i]));
        p[d] = HALF[d].copysign(y[d]);
        let mut n = [0.0; 3];
        n[d] = -1f64.copysign(y[d]);
        Some(Foot {
            point: self.turned(p, -1.0),
            normal: self.turned(n, -1.0),
        })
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

/// A rod along z with flat ends, turned as the tube, of `sides` flat sides:
/// a sharp edge round each end.
struct Rod {
    radius: f64,
    half: f64,
    sides: usize,
    turn: f64,
}

impl Rod {
    /// The coordinates along the axes of the rod, and the axes.
    fn own(&self, x: P) -> (P, [P; 3]) {
        let (s, c) = self.turn.to_radians().sin_cos();
        let axes = [[c, s, 0.0], [-s * c, c * c, s], [s * s, -s * c, c]];
        let x = [x[0] - 0.03, x[1] + 0.02, x[2] - 0.01];
        let along = |a: P| x[0] * a[0] + x[1] * a[1] + x[2] * a[2];
        (axes.map(along), axes)
    }

    /// The nearest point of the outline in the cross section, the normal of
    /// its side and the distance, negative inside.
    fn outline(&self, x: [f64; 2]) -> ([f64; 2], [f64; 2], f64) {
        let step = std::f64::consts::TAU / self.sides as f64;
        let long = self.radius * (0.5 * step).tan();
        let mut best = ([0.0; 2], [0.0; 2], f64::INFINITY);
        let mut inside = f64::NEG_INFINITY;
        for k in 0..self.sides {
            let (s, c) = (k as f64 * step).sin_cos();
            let along = (c * x[1] - s * x[0]).clamp(-long, long);
            let p = [self.radius * c - along * s, self.radius * s + along * c];
            let d = (x[0] - p[0]).hypot(x[1] - p[1]);
            inside = inside.max(c * x[0] + s * x[1] - self.radius);
            if d < best.2 {
                best = (p, [c, s], d);
            }
        }
        (best.0, best.1, if inside < 0.0 { -best.2 } else { best.2 })
    }

    /// Distance, negative inside, nearest point and normal, along the axes
    /// of the rod.
    fn nearest(&self, x: P) -> (f64, P, P) {
        let (p, n, d) = self.outline([x[0], x[1]]);
        let over = x[2].abs() - self.half;
        let end = self.half.copysign(x[2]);
        let cap = [0.0, 0.0, 1f64.copysign(x[2])];
        match (d > 0.0, over > 0.0) {
            (true, true) => (d.hypot(over), [p[0], p[1], end], cap),
            (true, false) => (d, [p[0], p[1], x[2]], [n[0], n[1], 0.0]),
            (false, true) => (over, [x[0], x[1], end], cap),
            _ if d > over => (d, [p[0], p[1], x[2]], [n[0], n[1], 0.0]),
            _ => (over, [x[0], x[1], end], cap),
        }
    }
}

impl ImplicitBody for Rod {
    fn value(&self, x: P) -> f64 {
        self.nearest(self.own(x).0).0
    }
}

impl WallBody for Rod {
    fn closest(&self, x: P) -> Option<Foot> {
        let (y, axes) = self.own(x);
        let (_, p, n) = self.nearest(y);
        Some(turned(x, y, p, n, axes))
    }
}

/// A thick plate with a hole of flat sides in the shape of the rod: the
/// sharp edge round the mouth of the hole stands into the fluid.
struct Plate(Rod);

impl Plate {
    fn nearest(&self, x: P) -> (f64, P, P) {
        let (p, n, d) = self.0.outline([x[0], x[1]]);
        let (top, side) = ([0.0, 0.0, 1.0], [-n[0], -n[1], 0.0]);
        match (d < 0.0, x[2] > 0.0) {
            (true, true) => (d.hypot(x[2]), [p[0], p[1], 0.0], top),
            (true, false) => (-d, [p[0], p[1], x[2]], side),
            (false, false) if d < -x[2] => (-d, [p[0], p[1], x[2]], side),
            _ => (x[2], [x[0], x[1], 0.0], top),
        }
    }
}

impl ImplicitBody for Plate {
    fn value(&self, x: P) -> f64 {
        self.nearest(self.0.own(x).0).0
    }
}

impl WallBody for Plate {
    fn closest(&self, x: P) -> Option<Foot> {
        let (y, axes) = self.0.own(x);
        let (_, p, n) = self.nearest(y);
        Some(turned(x, y, p, n, axes))
    }
}

/// The foot of `x` at the point `p` with the normal `n`, given along `axes`
/// as `y` is for `x`.
fn turned(x: P, y: P, p: P, n: P, axes: [P; 3]) -> Foot {
    let out = |v: P| [0, 1, 2].map(|i| (0..3).map(|k| v[k] * axes[k][i]).sum());
    let to: P = out([0, 1, 2].map(|k| p[k] - y[k]));
    Foot {
        point: [0, 1, 2].map(|i| x[i] + to[i]),
        normal: out(n),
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
fn layers(n: usize, body: &dyn WallBody) -> Result<LayeredMesh, String> {
    stacked(n, body, 0.1)
}

/// The same with the first layer `first` of a cube high.
fn stacked(n: usize, body: &dyn WallBody, first: f64) -> Result<LayeredMesh, String> {
    let h = 2.0 / n as f64;
    let opt = LayerOptions {
        first_height: first * h,
        growth: 1.3,
        count: 5,
        untangle: true,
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

/// Invariant: layers thinner than the cubes are not tangled round the inner
/// edges of a room. Breaks if the face between two layers is one bent face
/// where the column goes round the edge (8 and 12 tangled cells here).
#[test]
fn thin_layers_round_inner_edges_are_not_tangled() {
    for (n, turn) in [(14, 10.0), (18, 10.0), (18, 25.0)] {
        let l = stacked(n, &Room { turn }, 0.03).unwrap();
        l.mesh.validate().unwrap();
        let bad = tangled_cells(&l.mesh);
        assert!(bad.is_empty(), "{n} {turn}: {bad:?}");
        assert_eq!((l.report.bad_faces, l.report.bad_cells), (0, 0));
    }
}

/// Invariant: a bent face that is not convex does not stay whole where its
/// fan cuts through a thin cell. Breaks without `untangle` (16 to 32 tangled
/// cells in each room, 47 and 40 on the rods).
#[test]
fn bent_faces_of_thin_cells_are_taken_apart() {
    let rod = |half, radius, turn| Rod {
        radius,
        half,
        sides: 8,
        turn,
    };
    let cases: [(usize, Box<dyn WallBody>, f64); 5] = [
        (10, Box::new(Room { turn: 10.0 }), 0.01),
        (14, Box::new(Room { turn: 25.0 }), 0.01),
        (14, Box::new(Room { turn: 25.0 }), 0.1),
        (10, Box::new(rod(0.4, 0.3, 10.0)), 0.1),
        (10, Box::new(rod(0.5, 0.2, 35.0)), 0.1),
    ];
    for (i, (n, body, first)) in cases.iter().enumerate() {
        clean(&format!("case {i}"), *n, &**body, *first);
    }
}

/// Invariant: the feet round a slanted sharp edge do not leave a wall face
/// that runs along the edge there and back. Breaks without the spikes
/// closed by `zip` (4 and 3 tangled cells, whatever else is tried).
#[test]
fn a_wall_face_does_not_run_back_along_a_sharp_edge() {
    for (half, radius) in [(0.3, 0.45), (0.5, 0.2)] {
        let rod = Rod {
            radius,
            half,
            sides: 24,
            turn: 35.0,
        };
        clean(&format!("{half} {radius}"), 10, &rod, 0.1);
    }
}

/// Invariant: a foot on the sharp edge round a hole stays there. Breaks if
/// it moves to where the plane of the next side of the hole meets the plate,
/// beside the edge (309 faces the solver refuses, a third of the layers
/// left).
#[test]
fn feet_stay_on_the_edge_round_a_hole() {
    let hole = Rod {
        radius: 0.35,
        half: 1.0,
        sides: 12,
        turn: 0.0,
    };
    let l = stacked(10, &Plate(hole), 0.03).unwrap();
    assert_eq!((l.report.bad_faces, l.report.bad_cells), (0, 0));
    assert!(l.report.covered > 0.99, "{}", l.report.covered);
}

/// Invariant: a tangled cell that stays is no reason to lose layers or the
/// mesh. Breaks if the stacks are thinned at tangled cells without a way
/// back to the mesh before (hundreds of refused faces on such rods).
#[test]
fn a_tangled_cell_costs_no_layers() {
    let rod = Rod {
        radius: 0.3,
        half: 0.4,
        sides: 48,
        turn: 35.0,
    };
    let l = stacked(10, &rod, 0.03).unwrap();
    assert_eq!((l.report.bad_faces, l.report.bad_cells), (0, 0));
    assert!(l.report.covered > 0.99, "{}", l.report.covered);
}

/// The layers on the body have no fault and no tangled cell.
fn clean(what: &str, n: usize, body: &dyn WallBody, first: f64) {
    let l = stacked(n, body, first).unwrap();
    l.mesh.validate().unwrap();
    let bad = tangled_cells(&l.mesh);
    assert!(bad.is_empty(), "{what}: {bad:?}");
    assert_eq!((l.report.bad_faces, l.report.bad_cells), (0, 0), "{what}");
    assert!(l.report.covered > 0.99, "{what}");
}
