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
//! The blocks are measured three ways (`block_quads::Folded`): as built
//! (blocks that are laid folded are untangled and stay when they come out
//! good), untangled and kept above the lower limit, and without
//! untangling. Where a block fails, its place gets free quads: their
//! regions and their share of the area are in the table and, with DIR,
//! tinted in the pictures.
//!
//! A fifth row has the inside in the patches of its cross field in
//! place of the blocks along its centre lines
//! (`block_quads::mesh_from_patches`, PL-19; step 2 part 3g).
//!
//! Run: `cargo run --release -p mesh-algorithms --example mesh2d_block_quads [-- DIR]`
//! The table goes to stdout; with DIR, a picture of every mesh there
//! (`OUTLINE-blocks.svg`, `OUTLINE-patches-of-the-cross-field.svg`,
//! `OUTLINE-free.svg`).
//!
//! `... --example mesh2d_block_quads -- sizes` measures the three ways on
//! every outline at five largest cell sizes (0.5 to 2 times the one of
//! the tests) and prints the cases where they differ.

use std::time::Instant;

use mesh_algorithms::mesh2d::block_quads::Folded;
use mesh_algorithms::mesh2d::quads::Pairing;
use mesh_algorithms::mesh2d::{CellKind, block_quads, quads, quality, svg};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

/// The three ways with blocks that are laid folded, over cell sizes.
fn over_sizes() {
    println!(
        "| Outline | Largest cell | Folded blocks | Quads | Least | Flagged | Irregular nodes | Blocks | Free quads: regions, share of the area | Check | Time |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|");
    let (mut cases, mut alike) = (0, 0);
    for (name, outline, options) in outlines::cases() {
        for factor in [0.5, 0.71, 1.0, 1.41, 2.0] {
            let mut sized = options.clone();
            sized.size.max *= factor;
            // the way, what it measures, its time
            let mut rows: Vec<(&str, String, f64)> = Vec::new();
            for (way, folded) in [
                ("untangled, kept when good", Folded::UntangleToGood),
                ("untangled and kept", Folded::Untangle),
                ("free quads at once", Folded::FreeQuads),
            ] {
                let start = Instant::now();
                let measured = match block_quads::mesh_from_blocks_with(&outline, &sized, folded) {
                    Ok((m, report)) => {
                        let q = quality::measure(&m);
                        let check = match quality::check(&m) {
                            Ok(()) => "valid".to_string(),
                            Err(e) => format!("{e}"),
                        };
                        format!(
                            "{} | {:.3} | {} | {} | {} | {}, {:.1} % | {check}",
                            q.quads,
                            q.quad.least,
                            q.quad.flagged,
                            report.irregular.total(),
                            report.blocks.as_ref().map_or(0, |b| b.blocks),
                            report.regions.len(),
                            100.0 * report.regions.iter().map(|r| r.share).sum::<f64>() + 0.0
                        )
                    }
                    Err(e) => format!("refused: {e} | | | | | |"),
                };
                rows.push((way, measured, start.elapsed().as_secs_f64()));
            }
            cases += 1;
            if rows.iter().all(|r| r.1 == rows[0].1) && rows[0].1.contains("| 0, 0.0 % |") {
                alike += 1;
                continue;
            }
            for (way, measured, seconds) in rows {
                println!(
                    "| {name} | x {factor} | {way} | {measured} | {:.0} ms |",
                    1000.0 * seconds
                );
            }
        }
    }
    println!();
    println!(
        "{alike} of {cases} cases: no stretch of blocks fails, the three ways give the same mesh."
    );
}

fn main() {
    let dir = std::env::args().nth(1);
    if dir.as_deref() == Some("sizes") {
        over_sizes();
        return;
    }
    println!(
        "| Outline | Inside | Quads | Least | Least inside | Mean | Flagged | Poor | Irregular nodes (3 / 5 / other) | Fewest possible | Blocks | Free quads: regions, share of the area | Check | Time |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|");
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
        for method in [
            "blocks",
            "blocks, untangled and kept",
            "blocks, no untangling",
            "patches of the cross field",
            "free",
        ] {
            let start = Instant::now();
            let made = match method {
                "blocks" => block_quads::mesh_from_blocks(&outline, &options),
                "blocks, untangled and kept" => {
                    block_quads::mesh_from_blocks_with(&outline, &options, Folded::Untangle)
                }
                "blocks, no untangling" => {
                    block_quads::mesh_from_blocks_with(&outline, &options, Folded::FreeQuads)
                }
                "patches of the cross field" => block_quads::mesh_from_patches(&outline, &options),
                _ => quads::mesh_with(&outline, &options, Pairing::Rows),
            };
            let (m, report) = match made {
                Ok(m) => m,
                Err(e) => {
                    println!("| {name} | {method} | refused: {e} | | | | | | | | | | | |");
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
            let free = if report.blocks.is_none() {
                String::new()
            } else {
                format!(
                    "{}, {:.1} %",
                    report.regions.len(),
                    100.0 * report.regions.iter().map(|r| r.share).sum::<f64>() + 0.0
                )
            };
            println!(
                "| {name} | {method} | {} | {:.3} | {inside:.3} | {:.3} | {} | {} | {} ({} / {} / {}) | {} | {blocks} | {free} | {check} | {:.0} ms |",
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
                    "| {name} | {method} | {} triangles left | | | | | | | | | | | |",
                    q.triangles
                );
            }
            for region in &report.regions {
                eprintln!(
                    "{name}, {method}: free quads in x {:.3} to {:.3}, y {:.3} to {:.3}: {} cells, {:.2} % of the area, least {:.3}, {} stretches taken out: {}",
                    region.min[0],
                    region.max[0],
                    region.min[1],
                    region.max[1],
                    region.cells.len(),
                    100.0 * region.share,
                    region.least,
                    region.stretches,
                    region.why
                );
            }
            eprintln!(
                "{name}, {method}: smoothing {} steps, converged {}, least {:.3} to {:.3}, kept {}",
                report.smoothing.iterations,
                report.smoothing.converged,
                report.smoothing.least_before,
                report.smoothing.least_after,
                report.smoothing.kept
            );
            for flagged in report.blocks.iter().flat_map(|b| &b.flagged) {
                eprintln!(
                    "{name}, {method}: {} cells of a stretch of blocks between the limits, least {:.3} at x {:.3}, y {:.3}",
                    flagged.cells, flagged.least, flagged.at[0], flagged.at[1]
                );
            }
            if let Some(dir) = &dir {
                let file = format!(
                    "{dir}/{}-{}.svg",
                    name.replace(' ', "-"),
                    method.replace(", ", "-").replace(' ', "-")
                );
                let names: Vec<String> = (0..options.layers.len())
                    .map(|i| format!("boundary {i}"))
                    .collect();
                let free: Vec<usize> = report
                    .regions
                    .iter()
                    .flat_map(|r| r.cells.iter().copied())
                    .collect();
                let picture = svg::svg_with(
                    &m,
                    &names,
                    1600.0,
                    None,
                    &free,
                    "free quads where the blocks fail",
                );
                if let Err(e) = std::fs::write(&file, picture) {
                    eprintln!("{file}: {e}");
                }
            }
        }
    }
}
