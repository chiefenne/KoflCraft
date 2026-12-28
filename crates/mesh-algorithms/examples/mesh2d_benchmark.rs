//! Benchmark of the triangle fill of the 2D mesher (PL-09, ALG-16;
//! research/mesher-2d.md) on the six test outlines: the frontal placement
//! of new points (Rebay 1993) against the classical circumcentre placement
//! of Delaunay refinement (Chew 1989, Ruppert 1995), each without and with
//! the smoothing passes.
//!
//! Both fills start from the same wall layers and the same constrained
//! Delaunay triangulation, and refine to the same size field; only the
//! place of each new point differs. Measured: the triangles, the smallest
//! and the mean shape (1 for an equilateral triangle, the measure of the
//! quality gate of PL-39), the smallest corner angle, the share of
//! triangles with a shape of 0.9 or more, and the time of the whole mesh.
//!
//! Run: `cargo run --release -p mesh-algorithms --example mesh2d_benchmark [-- DIR]`
//! The table goes to stdout; with DIR, a picture of every mesh there
//! (`OUTLINE-METHOD.svg`).

use std::time::Instant;

use mesh_algorithms::mesh2d::fill::triangle_shape;
use mesh_algorithms::mesh2d::{CellKind, Placement, mesh, quality, svg};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

fn main() {
    let dir = std::env::args().nth(1);
    println!(
        "| Outline | Placement | Smoothing | Triangles | Least shape | Mean shape | Least angle | Shape ≥ 0.9 | Time |"
    );
    println!("|---|---|---|---|---|---|---|---|---|");
    for (name, outline, base) in outlines::cases() {
        for (method, placement) in [
            ("frontal", Placement::Frontal),
            ("circumcentre", Placement::Circumcentre),
        ] {
            for smoothing in [0, 3] {
                let mut options = base.clone();
                options.placement = placement;
                options.smoothing = smoothing;
                let start = Instant::now();
                let m = match mesh(&outline, &options) {
                    Ok(m) => m,
                    Err(e) => {
                        println!("| {name} | {method} | {smoothing} | refused: {e} | | | | | |");
                        continue;
                    }
                };
                let seconds = start.elapsed().as_secs_f64();
                let q = quality::measure(&m);
                let shapes: Vec<f64> = m
                    .cells
                    .iter()
                    .zip(&m.kinds)
                    .filter(|(c, k)| **k == CellKind::Fill && c.len() == 3)
                    .map(|(c, _)| triangle_shape(m.nodes[c[0]], m.nodes[c[1]], m.nodes[c[2]]))
                    .collect();
                let fine = shapes.iter().filter(|&&s| s >= 0.9).count() as f64
                    / shapes.len().max(1) as f64;
                println!(
                    "| {name} | {method} | {smoothing} | {} | {:.3} | {:.4} | {:.1}° | {:.1} % | {:.0} ms |",
                    shapes.len(),
                    q.triangle.least,
                    q.triangle.mean,
                    q.min_angle,
                    100.0 * fine,
                    1000.0 * seconds
                );
                if let Some(dir) = &dir {
                    let file = format!("{dir}/{}-{method}-{smoothing}.svg", name.replace(' ', "-"));
                    let names: Vec<String> = (0..options.layers.len())
                        .map(|b| format!("boundary {b}"))
                        .collect();
                    if let Err(e) = std::fs::write(&file, svg::svg(&m, &names, 1400.0, None)) {
                        eprintln!("{file}: {e}");
                    }
                }
            }
        }
    }
}
