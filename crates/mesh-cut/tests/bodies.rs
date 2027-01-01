//! The cut and its layers on bodies given by a formula: volume, area and
//! layer heights against the exact values, on a box of cubes.

use mesh_cut::cut::{CutOptions, ImplicitBody, Sphere, cut, cut_both};
use mesh_cut::layers::{Foot, LayerOptions, LayeredMesh, WallBody, cut_layered, cut_layered_both};
use mesh_cut::{Geometry, Mesh, MeshBuilder};
use std::f64::consts::PI;

type P = [f64; 3];

/// The box from −1 to 1 in x and y with `n` cells along each edge; in z the
/// same, or one cell from 0 (`flat`).
fn cubes(n: usize, flat: bool) -> Mesh {
    let h = 2.0 / n as f64;
    let (nz, z0) = if flat { (1, 0.0) } else { (n, -1.0) };
    let at = |i: usize| -1.0 + 2.0 * i as f64 / n as f64;
    let mut points = Vec::new();
    for k in 0..=nz {
        for j in 0..=n {
            for i in 0..=n {
                let z = if flat {
                    k as f64 * h
                } else {
                    z0 + k as f64 * h
                };
                points.push([at(i), at(j), z]);
            }
        }
    }
    let p = |i: usize, j: usize, k: usize| (i + (n + 1) * (j + (n + 1) * k)) as u32;
    let c = |i: usize, j: usize, k: usize| (i + n * (j + n * k)) as u32;
    let mut b = MeshBuilder::new(points, n * n * nz);
    // the face at the lower end of cell (i, j, k) in a direction, its normal
    // towards that cell
    let size = [n, n, nz];
    for k in 0..=nz {
        for j in 0..=n {
            for i in 0..=n {
                let x = [i, j, k];
                for d in 0..3 {
                    let (u, v) = ((d + 1) % 3, (d + 2) % 3);
                    if x[u] == size[u] || x[v] == size[v] {
                        continue;
                    }
                    let q = |a: usize, e: usize| {
                        let mut y = x;
                        y[u] += a;
                        y[v] += e;
                        p(y[0], y[1], y[2])
                    };
                    let mut ring = [q(0, 0), q(1, 0), q(1, 1), q(0, 1)];
                    let below = || {
                        let mut y = x;
                        y[d] -= 1;
                        c(y[0], y[1], y[2])
                    };
                    let name = ["x", "y", "z"][d];
                    if x[d] == 0 {
                        ring.reverse();
                        b.add_boundary(&ring, c(i, j, k), &format!("{name}min"));
                    } else if x[d] == size[d] {
                        b.add_boundary(&ring, below(), &format!("{name}max"));
                    } else {
                        b.add_interior(&ring, below(), c(i, j, k));
                    }
                }
            }
        }
    }
    let m = b.finish().unwrap();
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
