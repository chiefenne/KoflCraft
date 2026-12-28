//! The centre lines of the six test outlines and the blocks along them
//! (PL-19, PL-20; research/mesher-2d.md): the medial axis of what the wall
//! layers leave, the blocks laid along it, their quad grid, and for
//! comparison the free quads of the whole outline (ALG-16).
//!
//! Run: `cargo run --release -p mesh-algorithms --example mesh2d_centre_lines [-- DIR]`
//! Two tables go to stdout; with DIR, four pictures per outline there
//! (`OUTLINE-centre-lines.svg`, `-blocks.svg`, `-grid-raw.svg`, `-grid.svg`).

use std::time::Instant;

use mesh_algorithms::mesh2d::centreline::{self, Tip};
use mesh_algorithms::mesh2d::quality::{GOOD, scaled_jacobian};
use mesh_algorithms::mesh2d::{blocks, quads};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

fn main() {
    let dir = std::env::args().nth(1);
    println!(
        "| Outline | Boundary points | Branches | Junctions | Round ends | Corners | Closed | Stations | Time |"
    );
    println!("|---|---|---|---|---|---|---|---|---|");
    let mut rows: Vec<String> = Vec::new();
    for (name, outline, options) in outlines::cases() {
        let start = Instant::now();
        let axis = match centreline::inside(&outline, &options) {
            Ok(axis) => axis,
            Err(e) => {
                println!("| {name} | refused: {} | | | | | | | |", e.message);
                continue;
            }
        };
        let seconds = start.elapsed().as_secs_f64();
        let junctions = axis
            .vertices
            .iter()
            .filter(|v| v.branches.len() != 1)
            .count();
        let round = axis.vertices.len() - junctions;
        let tips = || axis.branches.iter().flat_map(|b| b.tips);
        let corners = tips().filter(|t| matches!(t, Tip::Corner(_))).count();
        let closed = axis
            .branches
            .iter()
            .filter(|b| b.tips[0] == Tip::Ring)
            .count();
        let stations: usize = axis.branches.iter().map(|b| b.stations.len()).sum();
        println!(
            "| {name} | {} | {} | {junctions} | {round} | {corners} | {closed} | {stations} | {:.0} ms |",
            axis.points.len(),
            axis.branches.len(),
            seconds * 1e3
        );
        if let Some(dir) = &dir {
            let file = format!("{dir}/{}-centre-lines.svg", name.replace(' ', "-"));
            if let Err(e) = std::fs::write(&file, axis.svg(1600.0)) {
                eprintln!("{file}: {e}");
            }
        }
        match blocks::inside(&outline, &options) {
            Ok((layout, grid)) => {
                rows.push(row(name, &outline, &options, &layout, grid, dir.as_deref()))
            }
            Err(e) => rows.push(format!(
                "| {name} | refused: {} | | | | | | | | | |",
                e.message
            )),
        }
    }
    println!();
    println!(
        "| Outline | Stretches along / across / stems | Blocks | Cells | Least scaled Jacobian, before and after smoothing | Mean | Irregular nodes (3 / 5 / other) | Fewest | Time | Free quads: cells | Least | Irregular |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|");
    for row in rows {
        println!("{row}");
    }
}

/// The row of an outline in the table of the blocks.
fn row(
    name: &str,
    outline: &mesh_algorithms::mesh2d::Outline,
    options: &mesh_algorithms::mesh2d::Options,
    layout: &blocks::Layout,
    grid: Result<blocks::Grid, mesh_algorithms::mesh2d::Refusal>,
    dir: Option<&str>,
) -> String {
    let count = |wanted: fn(&blocks::Kind) -> bool| {
        layout.stretches.iter().filter(|s| wanted(&s.kind)).count()
    };
    let along = count(|k| *k == blocks::Kind::Along);
    let across = count(|k| matches!(k, blocks::Kind::Across { .. }));
    let stems = count(|k| matches!(k, blocks::Kind::Stem { .. }));
    let write = |what: &str, svg: String| {
        if let Some(dir) = dir {
            let file = format!("{dir}/{}-{what}.svg", name.replace(' ', "-"));
            if let Err(e) = std::fs::write(&file, svg) {
                eprintln!("{file}: {e}");
            }
        }
    };
    write("blocks", layout.svg(1600.0));
    let mut grid = match grid {
        Ok(grid) => grid,
        Err(e) => {
            return format!(
                "| {name} | {along} / {across} / {stems} | {} | refused: {} | | | | | | | | |",
                layout.blocks(),
                e.message
            );
        }
    };
    let (before, _) = grid.least(GOOD);
    write("grid-raw", grid.svg(1600.0));
    let start = Instant::now();
    let relaxed = grid.smooth(300);
    let seconds = start.elapsed().as_secs_f64();
    let (after, _) = grid.least(GOOD);
    let mean = grid
        .cells
        .iter()
        .map(|cell| scaled_jacobian(&cell.map(|v| grid.nodes[v])))
        .sum::<f64>()
        / grid.cells.len().max(1) as f64;
    let [three, five, other] = grid.irregular();
    write("grid", grid.svg(1600.0));
    // the free quads of the whole outline, wall layers included
    let free = match quads::mesh(outline, options) {
        Ok((mesh, report)) => {
            let least = mesh
                .cells
                .iter()
                .map(|cell| {
                    let q: Vec<_> = cell.iter().map(|&v| mesh.nodes[v]).collect();
                    scaled_jacobian(&q)
                })
                .fold(f64::INFINITY, f64::min);
            format!(
                "{} | {least:.3} | {}",
                mesh.cells.len(),
                report.irregular.total()
            )
        }
        Err(e) => format!("refused: {} | |", e.message),
    };
    format!(
        "| {name} | {along} / {across} / {stems} | {} | {} | {before:.3}, {after:.3} ({} steps) | {mean:.3} | {} ({three} / {five} / {other}) | {} | {:.0} ms | {free} |",
        layout.blocks(),
        grid.cells.len(),
        relaxed.iterations,
        three + five + other,
        layout.least_irregular(),
        1e3 * seconds
    )
}
