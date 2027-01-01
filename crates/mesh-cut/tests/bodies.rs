//! The cut and its layers on bodies given by a formula: volume, area and
//! layer heights against the exact values, on a box of cubes.

use mesh_cut::cut::{CutOptions, ImplicitBody, Sphere, chord_point, cut, cut_both, feature_point};
use mesh_cut::layers::{
    Foot, LayerOptions, LayeredMesh, Rim, WallBody, cut_layered, cut_layered_both,
};
use mesh_cut::{Geometry, Mesh};
use std::f64::consts::PI;

type P = [f64; 3];

/// The box from −1 to 1 in x and y with `n` cells along each edge; in z the
/// same, or one cell from 0 (`flat`).
fn cubes(n: usize, flat: bool) -> Mesh {
    let h = 2.0 / n as f64;
    let (nz, z0) = if flat { (1, 0.0) } else { (n, -1.0) };
    let m = mesh_cut::builder::cubes([n, n, nz], [-1.0, -1.0, z0], h);
    m.validate().unwrap();
    m
}

fn body() -> Vec<String> {
    vec!["body".to_string()]
}

fn relative(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

fn sphere() -> Sphere {
    Sphere {
        centre: [0.03, -0.02, 0.01],
        radius: 0.55,
        exact: true,
    }
}

/// A cylinder about z.
struct Cylinder;

impl ImplicitBody for Cylinder {
    fn value(&self, x: P) -> f64 {
        (x[0] - 0.03).hypot(x[1] + 0.02) - 0.55
    }
}

impl WallBody for Cylinder {
    fn closest(&self, x: P) -> Option<Foot> {
        let (dx, dy) = (x[0] - 0.03, x[1] + 0.02);
        let l = dx.hypot(dy).max(1e-300);
        let n = [dx / l, dy / l, 0.0];
        Some(Foot {
            point: [0.03 + 0.55 * n[0], -0.02 + 0.55 * n[1], x[2]],
            normal: n,
        })
    }
}

/// The solid on both sides of the gap |y| < half.
struct Gap(f64);

impl ImplicitBody for Gap {
    fn value(&self, x: P) -> f64 {
        self.0 - x[1].abs()
    }
}

impl WallBody for Gap {
    fn closest(&self, x: P) -> Option<Foot> {
        let s = if x[1] < 0.0 { -1.0 } else { 1.0 };
        Some(Foot {
            point: [x[0], s * self.0, x[2]],
            normal: [0.0, -s, 0.0],
        })
    }
}

fn stack(first: f64, count: usize) -> LayerOptions {
    LayerOptions {
        first_height: first,
        count,
        ..Default::default()
    }
}

/// Builds the layers and checks what every usable mesh has.
fn layered(m: &Mesh, b: &dyn WallBody, opt: &LayerOptions) -> LayeredMesh {
    let l = cut_layered(m, b, &body(), opt).unwrap();
    l.mesh.validate().unwrap();
    let r = &l.report;
    assert_eq!((r.bad_faces, r.bad_cells), (0, 0), "{r:#?}");
    assert!(r.max_closure < 1e-12, "{r:#?}");
    assert_eq!(l.mesh.n_cells, l.n_background + r.cells);
    assert_eq!(r.cells, r.columns * opt.count);
    l
}

/// Invariant: every cut cell is closed, and volume and area converge at
/// second order. A cut that loses or doubles a piece of a cell breaks it.
#[test]
fn a_cut_sphere_converges_at_second_order() {
    let r: f64 = 0.55;
    let (volume, area) = (4.0 / 3.0 * PI * r.powi(3), 4.0 * PI * r * r);
    let mut last: Option<(f64, f64)> = None;
    for n in [8, 16, 32] {
        let c = cut(&cubes(n, false), &sphere(), &body(), &CutOptions::default()).unwrap();
        c.mesh.validate().unwrap();
        let rep = &c.report;
        assert!(rep.max_closure < 1e-12 && rep.bad_faces == 0, "{rep:?}");
        let g = Geometry::compute(&c.mesh);
        assert!(g.cell_volume.iter().all(|&v| v > 0.0));
        let now = (
            relative(8.0 - rep.fluid_volume, volume),
            relative(rep.wall_area[0], area),
        );
        if let Some(l) = last {
            assert!((l.0 / now.0).log2() > 1.6, "volume {l:?} {now:?}");
            assert!((l.1 / now.1).log2() > 1.6, "area {l:?} {now:?}");
        }
        last = Some(now);
    }
}

/// Invariant: a flat wall is met exactly, and with the solid kept the two
/// sides fill the box and share their wall faces.
#[test]
fn a_gap_cut_both_ways_is_exact() {
    let opt = CutOptions {
        min_fraction: 0.3,
        ..Default::default()
    };
    let c = cut_both(&cubes(16, false), &Gap(0.33), &body(), &[true], &opt).unwrap();
    c.mesh.validate().unwrap();
    let r = &c.report;
    assert!((r.fluid_volume - 0.66 * 4.0).abs() < 1e-12, "{r:?}");
    assert!((r.solid_volume[0] - 1.34 * 4.0).abs() < 1e-12, "{r:?}");
    assert!((r.wall_area[0] - 8.0).abs() < 1e-12, "{r:?}");
    assert!(c.mesh.boundary("body").is_none());
}

/// Invariant: every part of a round wall carries the full stack, the first
/// cells have the height asked for, and the wall is where the body is.
#[test]
fn layers_on_a_cylinder_and_a_sphere_are_complete() {
    for n in [16, 64] {
        let h = 2.0 / n as f64;
        let l = layered(&cubes(n, true), &Cylinder, &stack(0.1 * h, 6));
        let r = &l.report;
        assert_eq!((r.covered, r.full, r.rounds), (1.0, 1.0, 1), "{r:#?}");
        let v = relative(4.0 * h - r.fluid_volume, PI * 0.55 * 0.55 * h);
        let a = relative(r.wall_area[0], 2.0 * PI * 0.55 * h);
        assert!(v < 0.01 && a < 0.005, "volume {v} area {a}");
        assert!(relative(r.first_height.1, 0.1 * h) < 0.01, "{r:#?}");
        assert!(relative(r.first_height.0, 0.1 * h) < 0.05, "{r:#?}");
    }
    let h = 2.0 / 14.0;
    let l = layered(&cubes(14, false), &sphere(), &stack(0.1 * h, 6));
    let r = &l.report;
    assert!(r.covered > 0.99, "{r:#?}");
    let volume = 4.0 / 3.0 * PI * 0.55f64.powi(3);
    assert!(relative(8.0 - r.fluid_volume, volume) < 0.02, "{r:#?}");
    assert!(relative(r.wall_area[0], 4.0 * PI * 0.55 * 0.55) < 0.01);
}

/// Invariant: in a gap the stacks give way by the rule of `mesh-layers`,
/// the wall stays covered, and `keep_first` holds the first cell.
#[test]
fn stacks_in_a_gap_follow_the_shared_rule() {
    let m = cubes(20, true);
    let even = stack(0.01, 8);
    let kept = LayerOptions {
        keep_first: 1,
        ..even
    };
    let (a, b) = (
        layered(&m, &Gap(0.15), &even),
        layered(&m, &Gap(0.15), &kept),
    );
    let (a, b) = (a.report, b.report);
    assert!(a.limited > 0 && a.covered > 0.99, "{a:#?}");
    assert!(a.first_height.0 < 0.8 * 0.01, "{a:#?}");
    assert!(b.first_height.0 > 0.97 * 0.01, "{b:#?}");
    assert!(relative(a.fluid_volume, 0.3 * 2.0 * 0.1) < 1e-12, "{a:#?}");
    assert!(relative(b.fluid_volume, 0.3 * 2.0 * 0.1) < 1e-12, "{b:#?}");
}

/// Invariant: the mesh is the same to the last bit on any number of threads.
#[test]
fn threads_do_not_change_the_mesh() {
    let m = cubes(12, false);
    let opt = LayerOptions {
        solid_count: 3,
        solid_first_height: 0.02,
        ..stack(0.02, 5)
    };
    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
        let l = pool
            .build()
            .unwrap()
            .install(|| cut_layered_both(&m, &sphere(), &body(), &[true], &opt).unwrap());
        (l.mesh, l.layer, l.parent)
    };
    assert!(run(1) == run(4));
}

/// A floor with an opening in it: the solid below z = −0.37 with the patch 1
/// inside `rim`.
struct Floor {
    rim: Vec<[f64; 2]>,
}

const FLOOR: f64 = -0.37;

impl ImplicitBody for Floor {
    fn value(&self, x: P) -> f64 {
        x[2] - FLOOR
    }
    fn patch(&self, x: P) -> usize {
        let k = self.rim.len();
        let odd = (0..k).filter(|&i| {
            let (a, b) = (self.rim[i], self.rim[(i + 1) % k]);
            (a[1] > x[1]) != (b[1] > x[1])
                && x[0] < a[0] + (x[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
        });
        odd.count() % 2
    }
}

impl WallBody for Floor {
    fn closest(&self, x: P) -> Option<Foot> {
        Some(Foot {
            point: [x[0], x[1], FLOOR],
            normal: [0.0, 0.0, 1.0],
        })
    }
    fn rims(&self) -> Vec<Rim> {
        vec![Rim {
            points: self.rim.iter().map(|p| [p[0], p[1], FLOOR]).collect(),
            normal: [0.0, 0.0, 1.0],
        }]
    }
}

/// Invariant: an opening in a flat wall has its area to 1e-5 (slivers of the
/// rim thinner than 1e-4 of a face are left out), whatever the cubes, and
/// the wall has the rest. Breaks if a column over the rim gives
/// its whole wall to one of the two patches.
#[test]
fn an_opening_in_a_flat_wall_keeps_its_area() {
    let round = |k: usize, r: f64, a: f64| -> Vec<[f64; 2]> {
        (0..k)
            .map(|i| {
                let t = a + 2.0 * PI * i as f64 / k as f64;
                [0.07 + r * t.cos(), -0.04 + r * t.sin()]
            })
            .collect()
    };
    for (what, rim) in [
        ("circle", round(48, 0.52, 0.01)),
        ("small circle", round(32, 0.21, 0.0)),
        ("square", round(4, 0.6, PI / 4.0)),
        ("turned square", round(4, 0.6, 0.3)),
    ] {
        let k = rim.len();
        let area: f64 = (0..k)
            .map(|i| rim[i][0] * rim[(i + 1) % k][1] - rim[i][1] * rim[(i + 1) % k][0])
            .sum::<f64>()
            / 2.0;
        for n in [9, 14, 20] {
            let h = 2.0 / n as f64;
            let names = ["wall".to_string(), "opening".to_string()];
            let b = Floor { rim: rim.clone() };
            let l = cut_layered(&cubes(n, false), &b, &names, &stack(0.1 * h, 4)).unwrap();
            l.mesh.validate().unwrap();
            let r = &l.report;
            assert_eq!((r.bad_faces, r.bad_cells), (0, 0), "{what} {n}: {r:#?}");
            assert!(r.covered > 0.999, "{what} {n}: {r:#?}");
            assert!(
                relative(r.wall_area[1], area) < 1e-5
                    && relative(r.wall_area[0], 4.0 - area) < 1e-5,
                "{what} {n}: {:?}, not {area}",
                r.wall_area
            );
        }
    }
}

/// A box turned about z, every side a patch of its own.
struct Sides;

const HALF: P = [0.52, 0.43, 0.47];

impl Sides {
    fn turned(x: P, s: f64) -> P {
        let (s, c) = (s * 0.4f64.sin(), 0.4f64.cos());
        [c * x[0] + s * x[1], -s * x[0] + c * x[1], x[2]]
    }
    /// The nearest point, its normal and its side.
    fn near(x: P) -> (P, P, usize) {
        let y = Self::turned(x, 1.0);
        let over: P = [0, 1, 2].map(|i| y[i].abs() - HALF[i]);
        let d = (0..3).max_by(|&a, &b| over[a].total_cmp(&over[b])).unwrap();
        let side = 2 * d + usize::from(y[d] > 0.0);
        let (mut p, mut n) = ([0, 1, 2].map(|i| y[i].clamp(-HALF[i], HALF[i])), [0.0; 3]);
        if over[d] <= 0.0 {
            p[d] = HALF[d].copysign(y[d]);
        }
        n[d] = 1f64.copysign(y[d]);
        (Self::turned(p, -1.0), Self::turned(n, -1.0), side)
    }
}

impl ImplicitBody for Sides {
    fn value(&self, x: P) -> f64 {
        let y = Self::turned(x, 1.0);
        let over: P = [0, 1, 2].map(|i| y[i].abs() - HALF[i]);
        let out = over.map(|v| v.max(0.0));
        (out[0] * out[0] + out[1] * out[1] + out[2] * out[2]).sqrt()
            + over[0].max(over[1]).max(over[2]).min(0.0)
    }
    fn patch(&self, x: P) -> usize {
        Self::near(x).2
    }
    fn project(&self, x: P) -> Option<P> {
        Some(Self::near(x).0)
    }
    fn wall_point(&self, ring: &[P], centre: P) -> Option<P> {
        let n: Vec<P> = ring.iter().map(|&p| Self::near(p).1).collect();
        feature_point(ring, &n, centre)
            .filter(|&x| self.value(x).abs() < 1e-9)
            .or_else(|| self.project(centre))
    }
    fn face_point(&self, p: P, q: P, n: P) -> Option<P> {
        chord_point(|x| self.value(x), |x| Some(Self::near(x).1), p, q, n)
    }
}

impl WallBody for Sides {
    fn closest(&self, x: P) -> Option<Foot> {
        let (point, normal, _) = Self::near(x);
        Some(Foot { point, normal })
    }
}

/// Invariant: where two patches meet at an edge of the body, each has its
/// own area. Breaks if a column takes the patch nearest to its top instead of
/// the one its wall face lies on (3 % of a side here).
#[test]
fn patches_end_at_the_edge_between_them() {
    let names: Vec<String> = (0..6).map(|i| format!("side{i}")).collect();
    let n = 14;
    let opt = stack(0.1 * 2.0 / n as f64, 4);
    let l = cut_layered(&cubes(n, false), &Sides, &names, &opt).unwrap();
    l.mesh.validate().unwrap();
    let r = &l.report;
    assert_eq!((r.bad_faces, r.bad_cells), (0, 0), "{r:#?}");
    let exact = |i: usize| 4.0 * HALF[(i / 2 + 1) % 3] * HALF[(i / 2 + 2) % 3];
    let off: Vec<f64> = (0..6)
        .map(|i| (r.wall_area[i] / exact(i) - 1.0).abs())
        .collect();
    assert!(off.iter().all(|&o| o < 1e-9), "{off:?}");
}

/// Keep rule (SW-18). Invariant: a cell that passes through itself costs no
/// further round and no stack unless [`LayerOptions::untangle`] asks for it.
/// Failure: every such cell was built another way, so a program that takes
/// these cells waited 3 to 15 times as long and lost full stacks. Other
/// guard: the fin on a plate in FoehnCraft's tests.
#[test]
fn a_tangled_cell_costs_a_round_only_where_asked() {
    let n = 14;
    let even = stack(0.1 * 2.0 / n as f64, 4);
    let asked = LayerOptions {
        untangle: true,
        ..even
    };
    let names: Vec<String> = (0..6).map(|i| format!("side{i}")).collect();
    let build = |opt| cut_layered(&cubes(n, false), &Sides, &names, opt).unwrap();
    let (a, b) = (build(&even).report, build(&asked).report);
    assert_eq!((a.rounds, a.bad_faces, a.bad_cells), (1, 0, 0), "{a:#?}");
    assert!(a.full > 0.95, "{a:#?}");
    assert!(b.rounds > 1, "the shape has such cells: {b:#?}");
}

/// The inside of a straight channel with a square section, along x.
struct Channel {
    half: f64,
}

impl ImplicitBody for Channel {
    fn value(&self, x: [f64; 3]) -> f64 {
        self.half - x[1].abs().max(x[2].abs())
    }
}

/// Keep rule. Invariant: the small cut cells along an inner edge of the
/// walls each join the cells beside them. They joined each other instead,
/// into one cell as long as the edge, because such a union has only flat
/// faces; the faces around it then stand at more than 80 degrees. No other
/// test has walls that leave a thin row of cut cells on both sides of an
/// edge.
#[test]
fn small_cells_along_an_inner_edge_stay_apart() {
    let h = 0.1;
    let lower = [0.0, -0.6, -0.6];
    let m = mesh_cut::builder::cubes([12, 12, 12], lower, h);
    let body = Channel { half: 0.52 };
    let options = CutOptions {
        min_fraction: 0.3,
        ..Default::default()
    };
    let c = cut(&m, &body, &["wall".into()], &options).unwrap();
    for cell in 0..c.mesh.n_cells {
        let x = |f: usize| c.mesh.face(f).iter().map(|&n| c.mesh.points[n as usize][0]);
        let all = || c.mesh.cell_face_iter(cell).flat_map(|(f, _)| x(f));
        let long = all().fold(f64::MIN, f64::max) - all().fold(f64::MAX, f64::min);
        assert!(long < 2.5 * h, "cell {cell} is {long} long");
    }
}
