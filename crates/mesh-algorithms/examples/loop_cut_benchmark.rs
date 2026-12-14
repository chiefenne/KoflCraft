//! Benchmark of the three sections a closed tube is cut open at (ALG-16;
//! research/automatic-rough-blocking.md): a level set of the potential
//! that runs once round the loop (a harmonic 1-form), a piece of the
//! front half-way from a seed node to the farthest node, and a nodal
//! section of the Fiedler vector.
//!
//! Five structured rings of square section: a torus, a coil of five lobes
//! that also rises and falls, a ring whose section is twice as wide over a
//! quarter of the loop, a ring that is squeezed to half its width at one
//! place, and a long coil with as many tetrahedra as the scaffold of a
//! real coil, for the time. Measured for each section: the tetrahedra it
//! crosses, how flat it is (largest distance from its best plane over the
//! section's side), its tilt against the centreline, the side of the tube
//! where it lies against the smallest side of the ring, and the time of
//! the cut. A cut tube whose potential does not solve is named.
//!
//! Run: `cargo run --release -p mesh-algorithms --example loop_cut_benchmark`

use std::f64::consts::TAU;
use std::time::Instant;

use mesh_algorithms::fields::loop_cut::{Section, best_plane, cut_loop, ring};
use mesh_algorithms::fields::{Fem, Role, TetMesh, potential};
use mesh_core::geometry::Vec3;

struct Case {
    name: &'static str,
    /// Cells round the loop and across the section.
    cells: (usize, usize),
    radius: fn(f64) -> f64,
    side: fn(f64) -> f64,
    lift: fn(f64) -> f64,
}

fn smooth_step(x: f64) -> f64 {
    let x = x.clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

fn cases() -> Vec<Case> {
    vec![
        Case {
            name: "torus",
            cells: (96, 4),
            radius: |_| 3.0,
            side: |_| 1.0,
            lift: |_| 0.0,
        },
        Case {
            name: "coil of five lobes",
            cells: (96, 4),
            radius: |a| 4.0 * (1.0 + 0.15 * (5.0 * a).cos()),
            side: |_| 1.0,
            lift: |a| 0.6 * (5.0 * a).sin(),
        },
        Case {
            name: "wide over a quarter",
            cells: (96, 4),
            radius: |_| 4.0,
            // twice as wide between 45 and 135 degrees, ramps of 20 degrees
            side: |a| {
                let d = a.to_degrees();
                1.0 + smooth_step((d - 35.0) / 20.0) - smooth_step((d - 125.0) / 20.0)
            },
            lift: |_| 0.0,
        },
        Case {
            name: "squeezed at one place",
            cells: (96, 4),
            radius: |_| 4.0,
            // half as wide at 200 degrees, over 30 degrees each way
            side: |a| {
                let d = (a.to_degrees() - 200.0).abs();
                1.0 - 0.5 * (1.0 - smooth_step(d / 30.0))
            },
            lift: |_| 0.0,
        },
        Case {
            name: "long coil of five lobes",
            cells: (640, 8),
            radius: |a| 12.0 * (1.0 + 0.15 * (5.0 * a).cos()),
            side: |_| 1.0,
            lift: |a| 1.8 * (5.0 * a).sin(),
        },
    ]
}

fn cap(mesh: &TetMesh, role: Role) -> Vec<Vec3> {
    let mut nodes: Vec<usize> = mesh
        .faces
        .iter()
        .filter(|(_, r)| *r == role)
        .flat_map(|(f, _)| *f)
        .collect();
    nodes.sort_unstable();
    nodes.dedup();
    nodes.iter().map(|&v| mesh.points[v]).collect()
}

fn main() {
    println!(
        "| Ring | Tetrahedra | Section | Crossed | Flatness | Tilt | Side there / smallest | Time |"
    );
    println!("|---|---|---|---|---|---|---|---|");
    for case in cases() {
        let mesh = ring(
            case.cells.0,
            case.cells.1,
            case.radius,
            case.side,
            case.lift,
        );
        let fem = match Fem::new(&mesh) {
            Ok(f) => f,
            Err(e) => {
                println!("| {} | {} | | {e} |", case.name, mesh.tets.len());
                continue;
            }
        };
        let smallest = (0..360)
            .map(|d| (case.side)((d as f64).to_radians()))
            .fold(f64::INFINITY, f64::min);
        for section in [Section::Harmonic, Section::Front, Section::Spectral] {
            let t0 = Instant::now();
            let cut = match cut_loop(&mesh, &fem, section) {
                Ok(c) => c,
                Err(e) => {
                    println!(
                        "| {} | {} | {section:?} | {e} |",
                        case.name,
                        mesh.tets.len()
                    );
                    continue;
                }
            };
            let seconds = t0.elapsed().as_secs_f64();
            let points = cap(&cut.mesh, Role::Inlet);
            let centre = points.iter().fold(Vec3::ZERO, |s, &p| s + p) / points.len() as f64;
            let angle = centre.y.atan2(centre.x).rem_euclid(TAU);
            let side = (case.side)(angle);
            let (normal, off) = best_plane(&points);
            // the centreline's tangent there
            let at = |a: f64| {
                let r = (case.radius)(a);
                Vec3::new(r * a.cos(), r * a.sin(), (case.lift)(a))
            };
            let tangent = at(angle + 1e-4) - at(angle - 1e-4);
            let tangent = tangent / tangent.length();
            let tilt = normal
                .dot(tangent)
                .abs()
                .clamp(0.0, 1.0)
                .acos()
                .to_degrees();
            // the potential of the cut tube solves; say so if it does not
            let solved = Fem::new(&cut.mesh)
                .and_then(|f| potential(&cut.mesh, &f))
                .map(|(_, s)| s.converged)
                .unwrap_or(false);
            println!(
                "| {} | {} | {section:?} | {} | {:.3} | {:.1}° | {:.2} / {:.2} (at {:.0}°) | {:.2} s{} |",
                case.name,
                mesh.tets.len(),
                cut.split,
                off / side,
                tilt,
                side,
                smallest,
                angle.to_degrees(),
                seconds,
                if solved {
                    ""
                } else {
                    ", potential of the cut tube failed"
                }
            );
        }
    }
}
