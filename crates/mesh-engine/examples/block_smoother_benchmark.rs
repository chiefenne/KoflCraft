//! B0/B1 benchmark of the block smoothers (research/block-smoother-benchmark.md).
//!
//! Ten block topologies, each gridded by TFI, by the elliptic smoother
//! (Thompson–Thames–Mastin with wall control, `block_elliptic_v1`) and by
//! the variational smoother (`block_variational_v1`). Every grid is
//! measured the same way: the finite-volume non-orthogonality and growth
//! across inner faces (the measure FoehnCraft reports), the scaled
//! Jacobian of every hexahedron corner, folded corners, the deviation of
//! the first grid line off a wall from the wall normal, and wall time.
//!
//! Run: `cargo run --release -p mesh-engine --example block_smoother_benchmark [-- CASE ...]`
//! The table goes to stdout, the numbers to target/block-bench/results.json.

use std::collections::BTreeMap;
use std::time::Instant;

use mesh_algorithms::block::quality3d::measure;
use mesh_algorithms::block::variational::wall_angles;
use mesh_engine::block::{TemplateConfig, TopologyFile, VolumeAlgorithm, grid, has_wall, template};
use mesh_io::handoff::PatchRole;
use serde_json::{Value, json};

struct Case {
    name: &'static str,
    what: &'static str,
    file: TopologyFile,
}

fn from_template(config: &str) -> TopologyFile {
    let c: TemplateConfig = serde_json::from_str(config).expect("template config");
    template(&c).expect("template")
}

fn from_file(path: &str) -> TopologyFile {
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../");
    let text = std::fs::read_to_string(format!("{root}{path}")).expect("topology file");
    serde_json::from_str(&text).expect("topology json")
}

fn cases() -> Vec<Case> {
    vec![
        Case {
            name: "naca2412",
            what: "NACA 2412 C-grid (2D)",
            file: from_template(
                r#"{"template": "airfoil_cgrid", "naca": "2412", "span": 0.1, "farfield": 5,
                    "wake_length": 5, "surface_cells": 80, "normal_cells": 40, "wake_cells": 30,
                    "wall_spacing": 0.001}"#,
            ),
        },
        Case {
            name: "three_element",
            what: "slat + main + flap (2D)",
            file: from_template(
                r#"{"template": "multi_element_airfoil", "main": {"naca": "0012"},
                    "slat": {"naca": "4410", "chord": 0.16, "deflection": 25, "gap": 0.05, "overlap": -0.04},
                    "flap": {"naca": "4412", "chord": 0.3, "deflection": 30, "gap": 0.03, "overlap": -0.02},
                    "span": 0.1, "farfield": 5, "wake_length": 5, "surface_cells": 24,
                    "normal_cells": 12, "wake_cells": 12, "wall_spacing": 0.002}"#,
            ),
        },
        Case {
            name: "wedge",
            what: "wedge, two blocks, one near-flat corner (2D)",
            file: from_file("examples/gallery/block/triangle-split/wedge.json"),
        },
        Case {
            name: "prism_split",
            what: "slender triangle as 3 quads (prism into 3 hexes)",
            file: from_template(
                r#"{"template": "triangle", "corners": [[0, 0], [1, 0], [0.15, 0.4]],
                    "cells": [6, 6, 6], "span": 0.1}"#,
            ),
        },
        Case {
            name: "tet_split",
            what: "skewed tetrahedron as 4 hexes",
            file: from_template(
                r#"{"template": "tetrahedron", "corners": [[0, 0, 0], [1, 0, 0], [0.3, 0.9, 0], [0.4, 0.3, 0.6]],
                    "cells": [6, 6, 6, 6]}"#,
            ),
        },
        Case {
            name: "pipe",
            what: "pipe O-grid (3D)",
            file: from_template(
                r#"{"template": "pipe_ogrid", "radius": 0.05, "length": 0.3, "core_cells": 12,
                    "radial_cells": 22, "axial_cells": 30, "wall_spacing": 0.00015}"#,
            ),
        },
        Case {
            name: "elbow",
            what: "90° elbow O-grid (3D)",
            file: from_template(
                r#"{"template": "elbow", "radius": 0.05, "bend_radius": 0.15, "angle": 90,
                    "inlet_length": 0.15, "outlet_length": 0.15, "core_cells": 10,
                    "radial_cells": 18, "axial_cells": 48, "wall_spacing": 0.0002}"#,
            ),
        },
        Case {
            name: "tee",
            what: "round T-junction, branch r/R = 0.7 (3D)",
            file: from_file("test-fixtures/block-bench/tee.json"),
        },
        Case {
            name: "square_to_round",
            what: "square-to-round transition (3D)",
            file: from_file("test-fixtures/block-bench/square_to_round.json"),
        },
        Case {
            name: "cylinder_duct",
            what: "cylinder in a duct, O-ring + H (2D)",
            file: from_file("test-fixtures/block-bench/cylinder_duct.json"),
        },
    ]
}

/// The patches with a role (given, or from the name).
fn role(file: &TopologyFile, role: PatchRole) -> Vec<usize> {
    file.patches
        .iter()
        .enumerate()
        .filter(|(_, p)| p.role.unwrap_or_else(|| PatchRole::from_name(&p.name)) == role)
        .map(|(i, _)| i)
        .collect()
}

/// A tuning value from the environment (for parameter studies).
fn env(name: &str) -> Option<f64> {
    std::env::var(name).ok().and_then(|v| v.parse().ok())
}

fn methods(file: &TopologyFile) -> Vec<(&'static str, VolumeAlgorithm)> {
    let walls = has_wall(file);
    let all = vec![
        ("tfi", VolumeAlgorithm::Tfi),
        (
            "variational",
            VolumeAlgorithm::Variational {
                wall_orthogonality: None,
                volume_weight: env("BENCH_VOLUME_WEIGHT"),
                wall_weight: env("BENCH_WALL_WEIGHT"),
                max_iterations: None,
            },
        ),
        (
            "elliptic",
            VolumeAlgorithm::Elliptic {
                wall_orthogonality: walls,
                wall_sliding: false,
                max_iterations: None,
            },
        ),
        (
            "elliptic_sliding",
            VolumeAlgorithm::Elliptic {
                wall_orthogonality: walls,
                wall_sliding: walls,
                max_iterations: None,
            },
        ),
    ];
    match std::env::var("BENCH_METHODS") {
        Ok(m) => all
            .into_iter()
            .filter(|(l, _)| m.split(',').any(|x| x == *l))
            .collect(),
        Err(_) => all,
    }
}

fn main() {
    let only: Vec<String> = std::env::args().skip(1).collect();
    let mut results: BTreeMap<String, Value> = BTreeMap::new();
    println!(
        "| case | method | cells | max non-ortho ° | mean ° | cells > 70° | min scaled J | max growth | folds | wall angle max ° | time s |"
    );
    println!("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
    for case in cases() {
        if !only.is_empty() && !only.iter().any(|o| o == case.name) {
            continue;
        }
        let mut per = BTreeMap::new();
        for (label, algorithm) in methods(&case.file) {
            let start = Instant::now();
            let out = grid(&case.file, &algorithm);
            let seconds = start.elapsed().as_secs_f64();
            match out {
                Ok((g, report)) => {
                    let (q, _) = measure(&g);
                    let (wall, _) = wall_angles(
                        &g,
                        &role(&case.file, PatchRole::Wall),
                        &role(&case.file, PatchRole::Symmetry),
                    );
                    println!(
                        "| {} | {} | {} | {:.1} | {:.2} | {} | {:.3} | {:.2} | {} | {:.1} | {:.2} |",
                        case.name,
                        label,
                        g.hexes.len(),
                        q.max_deg,
                        q.mean_deg,
                        q.cells_over_70,
                        q.min_scaled_jacobian,
                        q.max_growth,
                        q.folded_corners,
                        wall,
                        seconds
                    );
                    per.insert(
                        label.to_string(),
                        json!({"cells": g.hexes.len(), "max_deg": q.max_deg, "mean_deg": q.mean_deg,
                               "cells_over_70": q.cells_over_70, "min_scaled_jacobian": q.min_scaled_jacobian,
                               "max_growth": q.max_growth, "folded_corners": q.folded_corners,
                               "wall_angle_max_deg": wall, "seconds": seconds, "report": report}),
                    );
                }
                Err(e) => {
                    println!(
                        "| {} | {} | failed: {} |||||||||",
                        case.name, label, e.message
                    );
                    per.insert(label.to_string(), json!({"error": e.message}));
                }
            }
        }
        results.insert(
            case.name.to_string(),
            json!({"what": case.what, "methods": per}),
        );
    }
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../target/block-bench");
    if std::fs::create_dir_all(dir).is_ok() {
        let text = serde_json::to_string_pretty(&results).unwrap_or_default();
        let _ = std::fs::write(format!("{dir}/results.json"), text);
    }
}
