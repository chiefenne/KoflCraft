//! Quads only on the six test outlines, with the inside in blocks along
//! its centre lines against the inside in free quads (PL-17 to PL-21,
//! ALG-16; research/mesher-2d.md). The wall layers are the same in both.
//!
//! Measured: the cells, the least scaled Jacobian of all cells and of the
//! cells of the inside, the mean, the cells flagged (0.2 to 0.4) and poor
//! (below 0.2), the inner nodes where not four cells meet against the
//! fewest any quad mesh of the outline has, the blocks, and the time of
//! the whole mesh.
//!
//! Run: `cargo run --release -p mesh-algorithms --example mesh2d_block_quads [-- DIR]`
//! The table goes to stdout; with DIR, a picture of every mesh there
//! (`OUTLINE-blocks.svg`, `OUTLINE-free.svg`).

use std::time::Instant;

use mesh_algorithms::mesh2d::quads::Pairing;
use mesh_algorithms::mesh2d::{CellKind, block_quads, quads, quality, svg};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

fn main() {
    let dir = std::env::args().nth(1);
    println!(
        "| Outline | Inside | Quads | Least | Least inside | Mean | Flagged | Poor | Irregular nodes (3 / 5 / other) | Fewest possible | Blocks | Check | Time |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    for (name, outline, options) in outlines::cases() {
        if let (Some(dir), Ok((layout, grid))) = (&dir, block_quads::layout(&outline, &options)) {
            let file = format!("{dir}/{}-layout.svg", name.replace(' ', "-"));
            if let Err(e) = std::fs::write(&file, layout.svg(1600.0)) {
                eprintln!("{file}: {e}");
            }
            if let Ok(grid) = grid {
                let file = format!("{dir}/{}-layout-grid.svg", name.replace(' ', "-"));
                if let Err(e) = std::fs::write(&file, grid.svg(1600.0)) {
                    eprintln!("{file}: {e}");
                }
            }
        }
        for method in ["blocks", "free"] {
            let start = Instant::now();
            let made = if method == "blocks" {
                block_quads::mesh_from_blocks(&outline, &options)
            } else {
                quads::mesh_with(&outline, &options, Pairing::Rows)
            };
            let (m, report) = match made {
                Ok(m) => m,
                Err(e) => {
                    println!("| {name} | {method} | refused: {e} | | | | | | | | | | |");
                    continue;
                }
            };
            let seconds = start.elapsed().as_secs_f64();
            let q = quality::measure(&m);
            let check = match quality::check(&m) {
                Ok(()) => "valid".to_string(),
                Err(e) => format!("{e}"),
            };
            let inside = m
                .cells
                .iter()
                .zip(&m.kinds)
                .filter(|(_, kind)| **kind == CellKind::Fill)
                .map(|(cell, _)| {
                    let points: Vec<[f64; 2]> = cell.iter().map(|&v| m.nodes[v]).collect();
                    quality::scaled_jacobian(&points)
                })
                .fold(f64::INFINITY, f64::min);
            let blocks = report
                .blocks
                .as_ref()
                .map_or(String::new(), |b| format!("{}", b.blocks));
            println!(
                "| {name} | {method} | {} | {:.3} | {inside:.3} | {:.3} | {} | {} | {} ({} / {} / {}) | {} | {blocks} | {check} | {:.0} ms |",
                q.quads,
                q.quad.least,
                q.quad.mean,
                q.quad.flagged,
                q.quad.poor + q.quad.folded,
                report.irregular.total(),
                report.irregular.three,
                report.irregular.five,
                report.irregular.other,
                report.least_irregular,
                1000.0 * seconds
            );
            if q.triangles > 0 {
                println!(
                    "| {name} | {method} | {} triangles left | | | | | | | | | | |",
                    q.triangles
                );
            }
            if let Some(dir) = &dir {
                let file = format!("{dir}/{}-{method}.svg", name.replace(' ', "-"));
                let names: Vec<String> = (0..options.layers.len())
                    .map(|i| format!("boundary {i}"))
                    .collect();
                if let Err(e) = std::fs::write(&file, svg::svg(&m, &names, 1600.0, None)) {
                    eprintln!("{file}: {e}");
                }
            }
        }
    }
}
