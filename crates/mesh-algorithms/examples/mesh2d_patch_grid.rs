//! The cells of the patches of the cross field against the cells of the
//! blocks along the centre lines, on the inside of the six test
//! outlines (PL-19, ALG-16; research/mesher-2d.md, step 2 part 3f).
//!
//! Both get the same region, what the wall layers leave, and the same
//! size field at twice the size asked. The blocks along the centre
//! lines lie on the loops as the layers left them; the patches on the
//! walls of the field, where a rounding the field does not resolve is a
//! corner. Measured: the cells, the least scaled Jacobian before and
//! after the same smoothing, the cells below 0.4, the mean, and the
//! inner nodes where three, five or another number of cells meet; of
//! the patches also the strips, those without a cell and the edges that
//! got a cell although their strips asked for none. The patches are
//! counted twice: with the mean of what a strip's places ask, and with
//! the place that asks for the most.
//!
//! A second table has the patches on the loops as the wall layers left
//! them (step 2 part 3g): the points of the loops that must have a
//! node, the cells added for them, how far the farthest node of the
//! patches on a wall was moved, and the same measures of the cells.
//!
//! Run: `cargo run --release -p mesh-algorithms --example mesh2d_patch_grid [-- DIR]`
//! The tables go to stdout; with DIR, four pictures of every outline
//! there (`OUTLINE-patch-grid-raw.svg`, `OUTLINE-patch-grid.svg`, and
//! the same on the loops: `OUTLINE-patch-grid-on-the-loops-raw.svg`,
//! `OUTLINE-patch-grid-on-the-loops.svg`).

use std::time::Instant;

use mesh_algorithms::block::cross_field::Options;
use mesh_algorithms::mesh2d::quality::{GOOD, scaled_jacobian};
use mesh_algorithms::mesh2d::{P2, block_quads, blocks, field, patch_grid};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

/// Cells, least before and after smoothing, below 0.4, mean, irregular,
/// and the side of a cell (the root of its area) over the size asked
/// where it lies: the least, the mean and the most.
fn measure(
    grid: &mut blocks::Grid,
    size: &dyn Fn(P2) -> f64,
    write: &dyn Fn(&str, String),
) -> String {
    let (before, _) = grid.least(GOOD);
    write("raw", grid.svg(1600.0));
    grid.smooth(300);
    let (after, below) = grid.least(GOOD);
    write("", grid.svg(1600.0));
    let mean = grid
        .cells
        .iter()
        .map(|cell| scaled_jacobian(&cell.map(|v| grid.nodes[v])))
        .sum::<f64>()
        / grid.cells.len().max(1) as f64;
    let [three, five, other] = grid.irregular();
    let (mut least, mut most, mut sum) = (f64::INFINITY, 0.0_f64, 0.0);
    for cell in &grid.cells {
        let q = cell.map(|v| grid.nodes[v]);
        let area = 0.5
            * ((q[2][0] - q[0][0]) * (q[3][1] - q[1][1])
                - (q[2][1] - q[0][1]) * (q[3][0] - q[1][0]));
        let middle = [
            0.25 * (q[0][0] + q[1][0] + q[2][0] + q[3][0]),
            0.25 * (q[0][1] + q[1][1] + q[2][1] + q[3][1]),
        ];
        let ratio = area.abs().sqrt() / size(middle);
        least = least.min(ratio);
        most = most.max(ratio);
        sum += ratio;
    }
    format!(
        "{} | {before:.3}, {after:.3} | {below} | {mean:.3} | {} ({three} / {five} / {other}) | {least:.2}, {:.2}, {most:.2}",
        grid.cells.len(),
        three + five + other,
        sum / grid.cells.len().max(1) as f64
    )
}

fn main() {
    let dir = std::env::args().nth(1);
    let o = Options {
        wall_points: 400,
        ..Options::default()
    };
    println!(
        "| Outline | Centre lines: cells | least, raw and smoothed | below 0.4 | mean | irregular nodes (3 / 5 / other) | cell over the size asked: least, mean, most | Patches: strips | without a cell | edges raised | cells | least, raw and smoothed | below 0.4 | mean | irregular nodes | cell over the size asked | time | The finest place decides: cells | least, raw and smoothed | below 0.4 | mean | irregular nodes | cell over the size asked |"
    );
    println!(
        "|---|---:|---|---:|---:|---|---|---:|---:|---:|---:|---|---:|---:|---|---|---:|---:|---|---:|---:|---|---|"
    );
    for (name, outline, options) in outlines::cases() {
        let none = |_: &str, _: String| {};
        let (inside, size) = match block_quads::inside_with_size(&outline, &options) {
            Ok(made) => made,
            Err(e) => {
                println!("| {name} | refused: {} |", e.message);
                continue;
            }
        };
        let centre = match block_quads::layout(&outline, &options) {
            Ok((_, Ok(mut grid))) => measure(&mut grid, &|p| size.at(p), &none),
            Ok((_, Err(e))) => format!("refused: {} | | | | |", e.message),
            Err(e) => format!("refused: {} | | | | |", e.message),
        };
        let mut row = format!("| {name} | {centre} |");
        let f = match field::of(&inside, &o) {
            Ok(f) => f,
            Err(e) => {
                println!("{row} refused: {e} |");
                continue;
            }
        };
        for finest in [false, true] {
            let start = Instant::now();
            let options = patch_grid::Options {
                finest,
                ..patch_grid::Options::default()
            };
            match patch_grid::lay(&f, &|p| size.at(p), &options) {
                Ok(mut laid) => {
                    let write = |what: &str, svg: String| {
                        if let (Some(dir), false) = (&dir, finest) {
                            let file = format!(
                                "{dir}/{}-patch-grid{}{what}.svg",
                                name.replace(' ', "-"),
                                if what.is_empty() { "" } else { "-" }
                            );
                            if let Err(e) = std::fs::write(&file, svg) {
                                eprintln!("{file}: {e}");
                            }
                        }
                    };
                    let seconds = start.elapsed().as_secs_f64();
                    let measured = measure(&mut laid.grid, &|p| size.at(p), &write);
                    if finest {
                        row += &format!(" {measured} |");
                    } else {
                        row += &format!(
                            " {} | {} | {} | {measured} | {:.0} ms |",
                            laid.strips,
                            laid.empty,
                            laid.raised,
                            1e3 * seconds
                        );
                    }
                }
                Err(e) => row += &format!(" refused: {e} |"),
            }
        }
        println!("{row}");
    }

    // the patches on the loops of the inside as the wall layers left them
    println!();
    println!(
        "| Outline | points that must have a node | cells | cells added for them | farthest node moved, in cells | least, raw and smoothed | below 0.4 | mean | irregular nodes (3 / 5 / other) | cell over the size asked: least, mean, most | time |"
    );
    println!("|---|---:|---:|---:|---:|---|---:|---:|---|---|---:|");
    for (name, outline, options) in outlines::cases() {
        let Ok((inside, size)) = block_quads::inside_with_size(&outline, &options) else {
            continue;
        };
        let walls = patch_grid::Walls::of(&inside);
        let must = walls.must.iter().flatten().filter(|&&m| m).count();
        let f = match field::of(&inside, &o) {
            Ok(f) => f,
            Err(e) => {
                println!("| {name} | {must} | refused: {e} |");
                continue;
            }
        };
        let start = Instant::now();
        match patch_grid::lay_on(&f, &walls, &|p| size.at(p), &patch_grid::Options::default()) {
            Ok(mut laid) => {
                let seconds = start.elapsed().as_secs_f64();
                let write = |what: &str, svg: String| {
                    if let Some(dir) = &dir {
                        let file = format!(
                            "{dir}/{}-patch-grid-on-the-loops{}{what}.svg",
                            name.replace(' ', "-"),
                            if what.is_empty() { "" } else { "-" }
                        );
                        if let Err(e) = std::fs::write(&file, svg) {
                            eprintln!("{file}: {e}");
                        }
                    }
                };
                let measured = measure(&mut laid.grid, &|p| size.at(p), &write);
                let (cells, rest) = measured.split_once(" | ").unwrap_or((&measured, ""));
                println!(
                    "| {name} | {must} | {cells} | {} | {:.2} | {rest} | {:.0} ms |",
                    laid.added,
                    laid.moved,
                    1e3 * seconds
                );
            }
            Err(e) => println!("| {name} | {must} | refused: {e} |"),
        }
    }
}
