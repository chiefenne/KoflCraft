//! B0/B1 benchmark of the block smoothers (research/block-smoother-benchmark.md).
//!
//! Ten block topologies, each gridded by TFI, by the elliptic smoother
//! (Thompson–Thames–Mastin with wall control, `block_elliptic_v1`) and by
//! the variational smoother (`block_variational_v1`). Every grid is
//! measured the same way: the finite-volume non-orthogonality and growth
//! across inner faces (the measure FoehnCraft reports), the scaled
//! Jacobian of every hexahedron corner, folded corners, the deviation of
//! the first grid line off a wall from the wall normal, the distance of the
//! wall nodes from the wall (B2: the TFI wall of the topology with four
//! times the cells in every direction, as flat triangles), and wall time.
//!
//! Run: `cargo run --release -p mesh-engine --example block_smoother_benchmark [-- CASE ...]`
//! The table goes to stdout, the numbers to target/block-bench/results.json.

use std::collections::BTreeMap;
use std::time::Instant;

use mesh_algorithms::block::attach::{AttachOptions, attach};
use mesh_algorithms::block::grid::{BlockGrid, boundary_faces, fine_faces};
use mesh_algorithms::block::quality3d::measure;
use mesh_algorithms::block::variational::wall_angles;
use mesh_engine::block::{
    SurfaceFile, SurfaceShape, TemplateConfig, TopologyFile, VolumeAlgorithm, grid, has_wall,
    load_meshes, template,
};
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
    let full = format!("{root}{path}");
    let text = std::fs::read_to_string(&full).expect("topology file");
    let mut file: TopologyFile = serde_json::from_str(&text).expect("topology json");
    // STL and STEP surfaces, relative to the topology's folder
    let dir = std::path::Path::new(&full).parent().expect("folder");
    let mut stls: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    for s in &file.surfaces {
        for name in s.shape.files() {
            stls.insert(
                name.clone(),
                std::fs::read(dir.join(name)).expect("surface file"),
            );
        }
    }
    if !stls.is_empty() {
        load_meshes(&mut file, &stls).expect("stl and step surfaces");
    }
    file
}

/// A topology with all its surfaces replaced by one STEP surface: the
/// faces `faces` of the STEP file `path` (B2, exact CAD faces).
fn on_step(mut file: TopologyFile, path: &str, faces: &[usize]) -> TopologyFile {
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../");
    let all: Vec<[usize; 4]> = file
        .surfaces
        .iter()
        .flat_map(|s| s.faces.iter().copied())
        .collect();
    file.surfaces = vec![SurfaceFile {
        name: "wall".into(),
        shape: SurfaceShape::Step {
            file: "model.step".into(),
            bodies: Vec::new(),
            faces: faces.to_vec(),
        },
        faces: all,
        edges: Default::default(),
    }];
    let bytes = std::fs::read(format!("{root}{path}")).expect("step file");
    let files: BTreeMap<String, Vec<u8>> = [("model.step".to_string(), bytes)].into();
    load_meshes(&mut file, &files).expect("step surface");
    file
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
            name: "elbow_step",
            what: "the elbow on its exact STEP faces (3D)",
            file: on_step(
                from_template(
                    r#"{"template": "elbow", "radius": 0.05, "bend_radius": 0.15, "angle": 90,
                    "inlet_length": 0.15, "outlet_length": 0.15, "core_cells": 10,
                    "radial_cells": 18, "axial_cells": 48, "wall_spacing": 0.0002}"#,
                ),
                "test-fixtures/block-bench/elbow.step",
                &[0, 1, 2],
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
        Case {
            name: "pent_roof",
            what: "chamber under an STL pent roof, bowed ridge crease (3D)",
            file: from_file("test-fixtures/block-bench/pent_roof.json"),
        },
        Case {
            name: "barrel_chamber",
            what: "chamber under a STEP barrel roof, curved sharp CAD edges (3D)",
            file: from_file("test-fixtures/block-bench/barrel_chamber.json"),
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

/// Largest distance of a wall node of `g` from the wall of the topology:
/// its cylinders and tori exact, its other wall faces gridded sixteen times
/// finer than the topology from its edge curves and made smooth by Phong
/// tessellation (four times finer than the faces the smoother slides on);
/// absolute and relative to the smallest first spacing off the wall in `g`.
fn wall_deviation(file: &TopologyFile, g: &BlockGrid, walls: &[usize]) -> Option<(f64, f64)> {
    let (tfi, _) = grid(file, &VolumeAlgorithm::Tfi).ok()?;
    let t = file.topology().ok()?;
    let mut faces: Vec<(usize, usize)> = boundary_faces(&tfi)
        .into_iter()
        .zip(&tfi.boundary)
        .filter(|(_, (_, p, _))| walls.contains(p))
        .filter_map(|(f, _)| f)
        .collect();
    faces.sort_unstable();
    faces.dedup();
    let fine = fine_faces(&t, &faces, 16).unwrap_or_default();
    let att = attach(
        &tfi,
        &AttachOptions {
            all_planar: true,
            curved: true,
            fine,
            ..AttachOptions::default()
        },
    );
    let mut entities: Vec<usize> = tfi
        .boundary
        .iter()
        .zip(&att.quad_entity)
        .filter(|((_, p, _), _)| walls.contains(p))
        .filter_map(|(_, e)| *e)
        .collect();
    entities.sort_unstable();
    entities.dedup();
    if entities.is_empty() {
        return None;
    }
    let mut max = 0.0f64;
    let mut on_wall = vec![false; g.points.len()];
    for &(q, p, _) in &g.boundary {
        if walls.contains(&p) {
            for v in q {
                if !on_wall[v] {
                    on_wall[v] = true;
                    let d = entities
                        .iter()
                        .filter_map(|&e| att.gap(e, g.points[v]))
                        .fold(f64::INFINITY, f64::min);
                    max = max.max(d);
                }
            }
        }
    }
    // the smallest first spacing: the shortest hexahedron edge from a
    // wall node to a node off the wall
    let mut spacing = f64::INFINITY;
    for h in &g.hexes {
        for (a, b) in [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ] {
            let (u, v) = (h[a], h[b]);
            if on_wall[u] != on_wall[v] {
                spacing = spacing.min((g.points[u] - g.points[v]).length());
            }
        }
    }
    Some((max, max / spacing))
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
                wall_sliding: None,
                volume_weight: env("BENCH_VOLUME_WEIGHT"),
                wall_weight: env("BENCH_WALL_WEIGHT"),
                max_iterations: None,
            },
        ),
        (
            "variational_fixed",
            VolumeAlgorithm::Variational {
                wall_orthogonality: None,
                wall_sliding: Some(false),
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
        "| case | method | cells | max non-ortho ° | mean ° | cells > 70° | min scaled J | max growth | folds | wall angle max ° | wall off / first spacing | time s |"
    );
    println!("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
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
                        &[],
                        &role(&case.file, PatchRole::Symmetry),
                    );
                    let walls = role(&case.file, PatchRole::Wall);
                    let deviation = wall_deviation(&case.file, &g, &walls);
                    println!(
                        "| {} | {} | {} | {:.1} | {:.2} | {} | {:.3} | {:.2} | {} | {:.1} | {} | {:.2} |",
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
                        deviation.map_or("–".into(), |d| format!("{:.3}", d.1)),
                        seconds
                    );
                    per.insert(
                        label.to_string(),
                        json!({"cells": g.hexes.len(), "max_deg": q.max_deg, "mean_deg": q.mean_deg,
                               "cells_over_70": q.cells_over_70, "min_scaled_jacobian": q.min_scaled_jacobian,
                               "max_growth": q.max_growth, "folded_corners": q.folded_corners,
                               "wall_angle_max_deg": wall, "wall_deviation": deviation.map(|d| d.0),
                               "wall_deviation_per_first_spacing": deviation.map(|d| d.1), "seconds": seconds, "report": report}),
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
