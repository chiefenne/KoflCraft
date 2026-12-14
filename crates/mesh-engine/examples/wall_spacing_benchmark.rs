//! Wall spacing of proposed block grids (research/automatic-rough-blocking.md,
//! "Step 1a, part 5"): the height of every wall cell of the trial grid of
//! seven scripted ducts, for each layout, after the transfinite
//! interpolation and after the variational smoother, with the smallest
//! scaled Jacobian. The wall spacing asked for is 0.005 (a pipe of
//! diameter 1).
//!
//! Run: `cargo run --release -p mesh-engine --example wall_spacing_benchmark [-- DUCT ...]`
//! (about two minutes for all seven).

#[path = "../../../test-fixtures/ducts.rs"]
mod ducts;

use std::collections::BTreeMap;

use mesh_algorithms::block::quality3d;
use mesh_core::geometry::Vec3;
use mesh_engine::block::{self, TopologyFile, VolumeAlgorithm};
use mesh_engine::block_propose::{ProposeOptions, propose};
use mesh_engine::settings::default_block_algorithm;
use mesh_io::handoff::PatchRole;
use serde_json::Value;

/// The wall spacing asked for.
const FIRST: f64 = 0.005;

/// Heights of the grid's wall cells (from the wall quad's centre to the
/// centre of the face across), sorted, and the smallest scaled Jacobian.
fn heights(file: &TopologyFile, algorithm: &VolumeAlgorithm) -> Result<(Vec<f64>, f64), String> {
    let (grid, _) = block::grid(file, algorithm).map_err(|e| e.message)?;
    let centre = |ids: &[usize]| {
        ids.iter().fold(Vec3::ZERO, |s, &i| s + grid.points[i]) / ids.len().max(1) as f64
    };
    let mut h: Vec<f64> = grid
        .boundary
        .iter()
        .filter(|(_, patch, _)| file.patches[*patch].role == Some(PatchRole::Wall))
        .map(|(quad, _, cell)| {
            let across: Vec<usize> = grid.hexes[*cell]
                .iter()
                .copied()
                .filter(|v| !quad.contains(v))
                .collect();
            (centre(&across) - centre(quad)).length()
        })
        .collect();
    h.sort_by(f64::total_cmp);
    let (q, _) = quality3d::measure(&grid);
    Ok((h, q.min_scaled_jacobian))
}

fn main() {
    let only: Vec<String> = std::env::args().skip(1).collect();
    let opts = ProposeOptions {
        first_height: Some(FIRST),
        ..ProposeOptions::default()
    };
    let pipe = ducts::revolved(
        &[(0.0, 0.5), (1.0, 0.5), (2.0, 0.5), (3.0, 0.5), (4.0, 0.5)],
        64,
    );
    println!("wall spacing asked: {FIRST}");
    println!(
        "| duct | layout | grid | wall cells | smallest | median | 90 % | largest | min scaled J |"
    );
    println!("|---|---|---|---:|---:|---:|---:|---:|---:|");
    for (name, d) in [
        ("pipe", pipe),
        ("bent_pipe", ducts::bent_pipe()),
        ("reducer", ducts::reducer()),
        ("half_round", ducts::half_round()),
        ("quarter_round", ducts::quarter_round()),
        ("l_duct", ducts::l_duct()),
        ("slot", ducts::slot()),
    ] {
        if !only.is_empty() && !only.iter().any(|o| o == name) {
            continue;
        }
        let (stl, map) = ducts::files(&d);
        let map: Value = match serde_json::from_str(&map) {
            Ok(m) => m,
            Err(e) => {
                println!("| {name} | – | – | map not read: {e} | | | | | |");
                continue;
            }
        };
        for layout in ["ogrid", "cross_field"] {
            let choice: BTreeMap<usize, String> = [(0, layout.to_string())].into();
            let topology = propose(&stl, &map, &opts, &choice)
                .ok()
                .filter(|p| p.report["regions"][0]["layout"] == layout)
                .and_then(|p| p.topology);
            let Some(t) = topology else {
                // a section without this layout (the O-grid needs a round
                // or four-cornered section)
                continue;
            };
            for (label, algorithm) in [
                ("tfi", VolumeAlgorithm::Tfi),
                ("variational", default_block_algorithm()),
            ] {
                match heights(&t, &algorithm) {
                    Ok((h, q)) if !h.is_empty() => println!(
                        "| {name} | {layout} | {label} | {} | {:.5} | {:.5} | {:.5} | {:.5} | {q:.3} |",
                        h.len(),
                        h[0],
                        h[h.len() / 2],
                        h[h.len() * 9 / 10],
                        h[h.len() - 1],
                    ),
                    Ok(_) => println!("| {name} | {layout} | {label} | 0 | | | | | |"),
                    Err(e) => println!("| {name} | {layout} | {label} | failed: {e} | | | | | |"),
                }
            }
        }
    }
}
