//! MOT-18 / ALG-16 benchmark of the node weights that carry the motion of
//! a body into a mesh (research/motion-node-weights.md).
//!
//! Five methods give the weights of the same polyhedral meshes: the
//! harmonic, the graded and the biharmonic weights (one sparse solve
//! each), radial basis functions and inverse distance weighting (the
//! explicit methods of mesh motion in flow solvers). Each mesh is then
//! moved by the rule of the motion bundle, without flow, in small steps
//! until a limit of the certificate breaks. Printed per case and method:
//!
//! * the time of the weights and the range they had before they were
//!   limited to 0..1,
//! * how far the body travels in each direction before a limit breaks
//!   (the life of the mesh: it sets the number of events of a cycle) and
//!   which limit it is,
//! * at a fixed travel: the largest non-orthogonality, the smallest cell
//!   volume against the stored mesh, and the range of that ratio over the
//!   cells at the walls that are held (1 means the wall layers kept
//!   their shape).
//!
//! The meshes are those of the chamber fixture
//! (test-fixtures/engine-chamber: a closed cylinder with a piston and an
//! offset valve, and the cylinder alone), built by `kofl mesh`:
//!
//! ```sh
//! kofl mesh test-fixtures/engine-chamber/chamber.stl target/weights/chamber --settings test-fixtures/engine-chamber/settings.json
//! kofl mesh test-fixtures/engine-chamber/cylinder.stl target/weights/cylinder --settings test-fixtures/engine-chamber/settings.json
//! cargo run --release -p mesh-engine --example weights_benchmark -- target/weights/chamber/foehncraft.vtkhdf target/weights/cylinder/foehncraft.vtkhdf
//! ```

use std::time::Instant;

use mesh_engine::motion::{Body, LawCheck, Limits, MotionLaw, MovedMesh, WeightMethod};
use mesh_io::handoff::HandoffMesh;
use mesh_io::motion::read_mesh;

fn body(name: &str, patches: &[&str], sliding: &[&str], axis: [f64; 3]) -> Body {
    Body {
        name: name.into(),
        patches: patches.iter().map(|p| p.to_string()).collect(),
        sliding_patches: sliding.iter().map(|p| p.to_string()).collect(),
        axis,
        // the law is not used here: the benchmark moves the body itself
        motion: MotionLaw::Harmonic {
            amplitude: 1e-3,
            phase: 0.0,
        },
        check: LawCheck {
            theta: Vec::new(),
            s: Vec::new(),
        },
    }
}

struct Case {
    name: &'static str,
    mesh: usize,
    bodies: Vec<Body>,
    sliding: Vec<String>,
    fixed: Vec<String>,
    /// The body that is moved.
    moved: usize,
    /// How far it may go against and along its axis (metres, both positive).
    room: [f64; 2],
    /// The travel at which the quality is printed.
    probe: f64,
    /// A small travel at which the faces are written (`WEIGHTS_FACES`).
    probe_small: f64,
    /// The step of the travel (metres).
    step: f64,
}

fn names(list: &[&str]) -> Vec<String> {
    list.iter().map(|p| p.to_string()).collect()
}

fn cases() -> Vec<Case> {
    let piston = || body("piston", &["piston"], &[], [-1.0, 0.0, 0.0]);
    let valve = || body("valve", &["valve_head"], &["valve_stem"], [1.0, 0.0, 0.0]);
    vec![
        // lift 8 mm in the stored mesh: 7.5 mm towards the seat, 26 mm towards the piston
        Case {
            name: "valve",
            mesh: 0,
            bodies: vec![valve()],
            sliding: names(&["liner"]),
            fixed: names(&["head", "valve_seat", "port_wall", "port_roof", "piston"]),
            moved: 0,
            room: [7.5e-3, 26e-3],
            probe: -4e-3,
            probe_small: -1e-3,
            step: 0.25e-3,
        },
        // piston 40 mm below the head: 26 mm up to the valve, 60 mm down
        Case {
            name: "piston",
            mesh: 0,
            bodies: vec![piston()],
            sliding: names(&["liner", "valve_stem"]),
            fixed: names(&["head", "valve_seat", "port_wall", "port_roof", "valve_head"]),
            moved: 0,
            room: [60e-3, 26e-3],
            probe: 14e-3,
            probe_small: 6e-3,
            step: 1e-3,
        },
        Case {
            name: "cylinder",
            mesh: 1,
            bodies: vec![piston()],
            sliding: names(&["liner"]),
            fixed: names(&["head"]),
            moved: 0,
            room: [60e-3, 38e-3],
            probe: 20e-3,
            probe_small: 6e-3,
            step: 1e-3,
        },
    ]
}

fn methods() -> Vec<(&'static str, WeightMethod)> {
    vec![
        ("harmonic", WeightMethod::Harmonic),
        ("graded 1", WeightMethod::Graded { exponent: 1.0 }),
        ("graded 2", WeightMethod::Graded { exponent: 2.0 }),
        ("biharmonic", WeightMethod::Biharmonic),
        (
            "rbf",
            WeightMethod::Rbf {
                centres: 2000,
                support: 1.0,
            },
        ),
        ("idw", WeightMethod::Idw { near: 0.25 }),
    ]
}

/// The cells that own a face of a held wall: the body's own patches and the fixed ones.
fn wall_cells(mesh: &HandoffMesh, case: &Case) -> Vec<usize> {
    let mut cells = Vec::new();
    for (p, patch) in mesh.patches.iter().enumerate() {
        let held = case.fixed.contains(&patch.name)
            || case.bodies.iter().any(|b| b.patches.contains(&patch.name));
        if held {
            cells.extend(mesh.patch_faces(p).map(|f| mesh.owner[f]));
        }
    }
    cells.sort_unstable();
    cells.dedup();
    cells
}

fn short(problem: &str) -> &'static str {
    if std::env::var_os("WEIGHTS_WHY").is_some() {
        eprintln!("  {problem}");
    }
    if problem.contains("not positive") {
        "inverted cell"
    } else if problem.contains("volume ratio") {
        "volume ratio"
    } else if problem.contains("non-orthogonality") {
        "non-orthogonality"
    } else if problem.contains("aspect") {
        "aspect ratio"
    } else if problem.contains("touches") {
        "clearance"
    } else {
        "boundary"
    }
}

fn main() -> Result<(), String> {
    let mut paths: Vec<String> = std::env::args().skip(1).collect();
    // `--weights DIR` writes the weights of each case and method as raw
    // little-endian doubles (for pictures) and skips the travel
    let mut export = None;
    if let Some(at) = paths.iter().position(|a| a == "--weights") {
        if at + 1 >= paths.len() {
            return Err("--weights needs a folder".into());
        }
        export = Some(paths.remove(at + 1));
        paths.remove(at);
    }
    // `--only a,b` keeps the methods whose label starts with one of the words
    let mut only: Vec<String> = Vec::new();
    if let Some(at) = paths.iter().position(|a| a == "--only") {
        if at + 1 >= paths.len() {
            return Err("--only needs a list of methods".into());
        }
        only = paths
            .remove(at + 1)
            .split(',')
            .map(str::to_string)
            .collect();
        paths.remove(at);
    }
    // `--case NAME` runs one case
    let mut case_name = None;
    if let Some(at) = paths.iter().position(|a| a == "--case") {
        if at + 1 >= paths.len() {
            return Err("--case needs a name".into());
        }
        case_name = Some(paths.remove(at + 1));
        paths.remove(at);
    }
    if paths.len() != 2 {
        return Err(
            "usage: weights_benchmark CHAMBER.vtkhdf CYLINDER.vtkhdf [--case NAME] [--only METHODS] [--weights DIR]"
                .into(),
        );
    }
    let mut meshes = Vec::new();
    for path in &paths {
        let data = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
        meshes.push(read_mesh(&data).map_err(|e| format!("{path}: {e}"))?.mesh);
    }
    let limits = Limits::default();
    println!(
        "limits: volume ratio >= {}, non-orthogonality <= {} deg, aspect ratio <= {} (each raised to the stored mesh where that is beyond it)",
        limits.min_volume_ratio, limits.max_non_orthogonality_deg, limits.max_aspect_ratio
    );
    for mut case in cases() {
        // a patch list may name patches a mesh has not (the seat of the chamber)
        let present: Vec<String> = meshes[case.mesh]
            .patches
            .iter()
            .map(|p| p.name.clone())
            .collect();
        case.fixed.retain(|p| present.contains(p));
        case.sliding.retain(|p| present.contains(p));
        if case_name.as_ref().is_some_and(|n| n != case.name) {
            continue;
        }
        let mesh = &meshes[case.mesh];
        let walls = wall_cells(mesh, &case);
        println!(
            "\ncase {}: {} cells, {} points, {} wall cells, step {} mm, probe at {:+.1} mm",
            case.name,
            mesh.cell_count(),
            mesh.points.len(),
            walls.len(),
            case.step * 1e3,
            case.probe * 1e3
        );
        println!(
            "{:<11} {:>7} {:>6} {:>16}   {:>9} {:<17} {:>9} {:<17}   {:>7} {:>6} {:>7} {:>13}",
            "method",
            "seconds",
            "iter",
            "raw range",
            "back mm",
            "limit",
            "ahead mm",
            "limit",
            "non-ort",
            ">limit",
            "vol",
            "wall vol"
        );
        for (label, method) in methods() {
            if !only.is_empty() && !only.iter().any(|o| label.replace(' ', "").starts_with(o)) {
                continue;
            }
            let start = Instant::now();
            let mut moved = match MovedMesh::new(
                mesh.clone(),
                &case.bodies,
                &case.sliding,
                &case.fixed,
                &method,
            ) {
                Ok(moved) => moved,
                Err(e) => {
                    println!("{label:<11} failed: {}", e.message);
                    continue;
                }
            };
            let seconds = start.elapsed().as_secs_f64();
            let report = moved.reports()[case.moved].clone();
            let raw = (
                report["raw_range"][0].as_f64().unwrap_or(f64::NAN),
                report["raw_range"][1].as_f64().unwrap_or(f64::NAN),
            );
            let iterations = report["iterations"].as_u64().unwrap_or(0);
            if let Some(folder) = &export {
                let bytes: Vec<u8> = moved.weights()[case.moved]
                    .iter()
                    .flat_map(|w| w.to_le_bytes())
                    .collect();
                let file = format!("{folder}/{}-{}.f64", case.name, label.replace(' ', ""));
                std::fs::write(&file, bytes).map_err(|e| format!("{file}: {e}"))?;
                println!("{label:<11} {seconds:>7.2} {iterations:>6}   written to {file}");
                continue;
            }
            let mut travel = vec![0.0; case.bodies.len()];
            let rest = moved.quality(&travel, &limits);
            if let Some(problem) = &rest.problem {
                println!("{label:<11} the stored mesh breaks a limit: {problem}");
                continue;
            }
            if let Some(folder) = std::env::var_os("WEIGHTS_FACES") {
                // every interior face: position, area, non-orthogonality
                // stored and at the probe
                let stored_angles = moved.face_angles();
                travel[case.moved] = case.probe_small;
                moved.quality(&travel, &limits);
                let probe_angles = moved.face_angles();
                travel[case.moved] = 0.0;
                moved.quality(&travel, &limits);
                let mesh = moved.mesh();
                let mut bytes = Vec::new();
                for f in 0..mesh.neighbour.len() {
                    let ring = mesh.face(f);
                    let mut centre = [0.0; 3];
                    for &v in ring {
                        let p = mesh.points[v];
                        centre[0] += p.x / ring.len() as f64;
                        centre[1] += p.y / ring.len() as f64;
                        centre[2] += p.z / ring.len() as f64;
                    }
                    let c = mesh_core::geometry::Vec3::new(centre[0], centre[1], centre[2]);
                    let mut area = mesh_core::geometry::Vec3::ZERO;
                    for (k, &a) in ring.iter().enumerate() {
                        let b = ring[(k + 1) % ring.len()];
                        area = area + (mesh.points[a] - c).cross(mesh.points[b] - c);
                    }
                    for value in [
                        centre[0],
                        centre[1],
                        centre[2],
                        0.5 * area.length(),
                        stored_angles[f],
                        probe_angles[f],
                    ] {
                        bytes.extend_from_slice(&value.to_le_bytes());
                    }
                }
                let file = format!(
                    "{}/{}-{}-faces.f64",
                    folder.to_string_lossy(),
                    case.name,
                    label.replace(' ', "")
                );
                std::fs::write(&file, bytes).map_err(|e| format!("{file}: {e}"))?;
            }
            if std::env::var_os("WEIGHTS_TRACE").is_some() {
                let stored_angles = moved.face_angles();
                let stored_volumes = moved.cell_volumes();
                println!(
                    "  travel mm   max deg   >75   >80   >85   >89   new>75  worst rise of a face >75   min vol ratio  cells<0.5"
                );
                for (side, sign) in [(0, -1.0), (1, 1.0)] {
                    let steps = (case.room[side] / case.step).round() as usize;
                    for k in (1..=steps).filter(|k| *k <= 4 || k % 4 == 0) {
                        travel[case.moved] = sign * k as f64 * case.step;
                        moved.quality(&travel, &limits);
                        let angles = moved.face_angles();
                        let volumes = moved.cell_volumes();
                        let count = |bar: f64| angles.iter().filter(|a| **a > bar).count();
                        let fresh = angles
                            .iter()
                            .zip(&stored_angles)
                            .filter(|(a, s)| **a > 75.0 && **s <= 75.0)
                            .count();
                        let rise = angles
                            .iter()
                            .zip(&stored_angles)
                            .filter(|(a, _)| **a > 75.0)
                            .map(|(a, s)| a - s)
                            .fold(0.0, f64::max);
                        let ratio = volumes
                            .iter()
                            .zip(&stored_volumes)
                            .map(|(v, s)| v / s)
                            .fold(f64::INFINITY, f64::min);
                        let small = volumes
                            .iter()
                            .zip(&stored_volumes)
                            .filter(|(v, s)| **v < 0.5 * **s)
                            .count();
                        println!(
                            "  {:>9.1} {:>9.2} {:>5} {:>5} {:>5} {:>5} {:>8} {:>26.2} {:>15.3} {:>10}",
                            travel[case.moved] * 1e3,
                            angles.iter().copied().fold(0.0, f64::max),
                            count(75.0),
                            count(80.0),
                            count(85.0),
                            count(89.0),
                            fresh,
                            rise,
                            ratio,
                            small
                        );
                    }
                }
                travel[case.moved] = 0.0;
            }
            // the life of the mesh in both directions
            let mut life = [(0.0, "room"); 2];
            for (side, sign) in [(0, -1.0), (1, 1.0)] {
                let steps = (case.room[side] / case.step).round() as usize;
                for k in 1..=steps {
                    travel[case.moved] = sign * k as f64 * case.step;
                    match moved.quality(&travel, &limits).problem {
                        None => life[side].0 = k as f64 * case.step,
                        Some(problem) => {
                            life[side].1 = short(&problem);
                            break;
                        }
                    }
                }
            }
            // the quality at the probe
            travel[case.moved] = case.probe;
            let probe = moved.quality(&travel, &limits);
            let volumes = moved.cell_volumes();
            travel[case.moved] = 0.0;
            moved.quality(&travel, &limits);
            let stored = moved.cell_volumes();
            let (mut low, mut high) = (f64::INFINITY, 0.0f64);
            for &c in &walls {
                let ratio = volumes[c] / stored[c];
                low = low.min(ratio);
                high = high.max(ratio);
            }
            println!(
                "{:<11} {:>7.2} {:>6} {:>7.3} {:>8.3}   {:>9.2} {:<17} {:>9.2} {:<17}   {:>7.2} {:>6} {:>7.3} {:>6.3} {:>6.3}",
                label,
                seconds,
                iterations,
                raw.0,
                raw.1,
                life[0].0 * 1e3,
                life[0].1,
                life[1].0 * 1e3,
                life[1].1,
                probe.max_non_orthogonality_deg,
                probe.faces_above_limit,
                probe.min_volume_ratio,
                low,
                high
            );
            use std::io::Write;
            std::io::stdout().flush().ok();
        }
        let mut moved = MovedMesh::new(
            mesh.clone(),
            &case.bodies,
            &case.sliding,
            &case.fixed,
            &WeightMethod::Harmonic,
        )
        .map_err(|e| e.message)?;
        let rest = moved.quality(&vec![0.0; case.bodies.len()], &limits);
        println!(
            "stored mesh: non-orthogonality {:.2} deg ({} faces above the limit), aspect ratio {:.1}, clearance {:?}",
            rest.max_non_orthogonality_deg,
            rest.faces_above_limit,
            rest.max_aspect_ratio,
            rest.min_clearance
        );
    }
    Ok(())
}
