//! The all-quad meshes of the 2D mesher on the six test outlines (PL-18,
//! ALG-16; research/mesher-2d.md): the free quads, which are the backup of
//! the blocks and the classical method the blocks are measured against.
//!
//! Measured: the cells, the least and the mean scaled Jacobian, the cells
//! flagged (0.2 to 0.4) and poor (below 0.2), the inner nodes where not
//! four cells meet against the fewest any quad mesh of the outline has,
//! the triangles joined in pairs and left single before the split, and
//! the time of the whole mesh.
//!
//! Run: `cargo run --release -p mesh-algorithms --example mesh2d_quads_benchmark [-- DIR]`
//! The table goes to stdout; with DIR, a picture of every mesh there
//! (`OUTLINE-free-quads.svg`).

use std::time::Instant;

use mesh_algorithms::mesh2d::{quads, quality, svg};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

fn main() {
    let dir = std::env::args().nth(1);
    println!(
        "| Outline | Method | Quads | Least | Mean | Flagged | Poor | Irregular nodes (3 / 5 / other) | Fewest possible | Pairs | Single | Check | Time |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    for (name, outline, options) in outlines::cases() {
        let start = Instant::now();
        let (m, report) = match quads::mesh(&outline, &options) {
            Ok(m) => m,
            Err(e) => {
                println!("| {name} | free quads | refused: {e} | | | | | | | | | | |");
                continue;
            }
        };
        let seconds = start.elapsed().as_secs_f64();
        let q = quality::measure(&m);
        let check = match quality::check(&m) {
            Ok(()) => "valid".to_string(),
            Err(e) => format!("{e}"),
        };
        println!(
            "| {name} | free quads | {} | {:.3} | {:.3} | {} | {} | {} ({} / {} / {}) | {} | {} | {} | {check} | {:.0} ms |",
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
            report.pairs,
            report.singles,
            1000.0 * seconds
        );
        if q.triangles > 0 {
            println!(
                "| {name} | | {} triangles left | | | | | | | | | | |",
                q.triangles
            );
        }
        for change in &report.layers {
            eprintln!(
                "{name}: boundary {} asked {} layers at growth {}, built {} at growth {:.4}",
                change.boundary,
                change.asked.count,
                change.asked.growth,
                change.built.count,
                change.built.growth
            );
        }
        eprintln!(
            "{name}: smoothing {} steps, least {:.3} -> {:.3}, kept {}",
            report.smoothing.iterations,
            report.smoothing.least_before,
            report.smoothing.least_after,
            report.smoothing.kept
        );
        if let Some(dir) = &dir {
            let file = format!("{dir}/{}-free-quads.svg", name.replace(' ', "-"));
            let names: Vec<String> = (0..options.layers.len())
                .map(|b| format!("boundary {b}"))
                .collect();
            if let Err(e) = std::fs::write(&file, svg::svg(&m, &names, 1400.0, None)) {
                eprintln!("{file}: {e}");
            }
        }
    }
}
