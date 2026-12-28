//! The junction of the quick start, meshed with settings that used to stop.
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::{Value, json};

/// A folder of its own with the junction in it.
fn work(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("kofl-junction-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let from =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/quickstart-junction");
    for file in ["t_junction.stl", "patches_ready.json"] {
        fs::copy(from.join(file), dir.join(file)).unwrap();
    }
    dir
}

/// `kofl mesh` on the junction into `out`; the report.
fn mesh(dir: &Path, out: &str, settings: Option<&Value>) -> Value {
    let mut command = Command::new(env!("CARGO_BIN_EXE_kofl"));
    command.current_dir(dir).args([
        "mesh",
        "t_junction.stl",
        out,
        "--patches",
        "patches_ready.json",
    ]);
    if let Some(s) = settings {
        fs::write(dir.join("settings.json"), s.to_string()).unwrap();
        command.args(["--settings", "settings.json"]);
    }
    let done = command.output().unwrap();
    assert!(
        done.status.success(),
        "{}{}",
        String::from_utf8_lossy(&done.stdout),
        String::from_utf8_lossy(&done.stderr)
    );
    serde_json::from_slice(&fs::read(dir.join(out).join("report.json")).unwrap()).unwrap()
}

/// The settings of the quick start's coarse mesh with cells of `size` in
/// the boxes.
fn refined(size: f64, boxes: &[([i32; 3], [i32; 3])]) -> Value {
    let sources: Vec<Value> = (boxes.iter().enumerate())
        .map(|(i, (min, max))| {
            json!({"kind": "region", "name": format!("box_{i}"), "size": size,
                   "shape": {"type": "box", "min": min, "max": max}})
        })
        .collect();
    json!({
        "format": "koflcraft.mesh-settings",
        "format_version": 1,
        "size": {"min": size, "max": 5.0, "sources": sources},
        "layers": {"count": 2, "first_height": 1.2, "growth": 1.2},
        "advanced": {"tolerance": 0.1, "max_wall_deviation": 0.15,
                     "max_relative_geometry_error": 0.006}
    })
}

/// Keep rule (SW-18). Invariant: the junction of the quick start meshes
/// without a settings file, and its volume keeps the limit of 0.2 %. With
/// layers at the openings the wall is remeshed twice; each time it kept the
/// limit, together they missed the STL by 0.202 %, and the finished mesh was
/// refused with MESH001. Breaks when the second remesh is held to the first
/// one instead of the STL. The T-junction of `workflow.rs` has 1,300 facets
/// and stays far inside the limit.
#[test]
fn the_junction_meshes_at_the_default_level() {
    let dir = work("default");
    let report = mesh(&dir, "out", None);
    let of = |k: &str| report[k].as_f64().unwrap();
    let miss = of("volume") / of("source_volume") - 1.0;
    assert!(miss.abs() < 0.002, "{miss}");
    assert_eq!(report["opening_slabs"]["skipped"], json!([]));
    fs::remove_dir_all(&dir).unwrap();
}

/// Keep rule (SW-18). Invariant: where the layers do not fit beside a
/// symmetry plane, they get thinner on the plane too, and the plane keeps
/// its area. At the rounded edge of the branch the rim of the plane kept the
/// full height: with the first boxes a facet of the plane turned over, with
/// the second the layers ran through each other, and both stopped with
/// MESH006. Breaks when only the free wall gives way. The other fixtures
/// with a symmetry plane have room for their layers.
#[test]
fn layers_give_way_along_the_symmetry_plane() {
    let runs = [
        (
            1.8,
            [
                ([-25, -50, 30], [-20, -25, 45]),
                ([-5, -30, -20], [0, -15, 0]),
            ],
        ),
        (
            1.6,
            [
                ([-10, 15, -25], [-5, 55, -5]),
                ([-15, 40, 0], [-10, 80, 15]),
            ],
        ),
    ];
    std::thread::scope(|threads| {
        for (i, (size, boxes)) in runs.iter().enumerate() {
            threads.spawn(move || {
                let dir = work(&format!("plane-{i}"));
                let report = mesh(&dir, "out", Some(&refined(*size, boxes)));
                // thinner in places, never without layers
                let first = &report["normal_thickness_ranges"][0];
                assert!(first[0].as_f64().unwrap() > 0.1 * 1.2, "{first}");
                let plane = (report["patches"].as_array().unwrap().iter())
                    .find(|p| p["name"] == "symmetry")
                    .unwrap();
                let miss =
                    plane["area"].as_f64().unwrap() / plane["stl_area"].as_f64().unwrap() - 1.0;
                assert!(miss.abs() < 1e-4, "{plane}");
                fs::remove_dir_all(&dir).unwrap();
            });
        }
    });
}

/// Keep rule (SW-18). Invariant: a line of the opening layers that arrives
/// at its opening ends there. Here one crept on along the opening into the
/// line beside it, and a cell between them was tangled (MESH006); with other
/// sizes such a line took up to 200,000 steps and the run did not end in
/// minutes. Breaks when such a line goes on. The line needs an opening that
/// the wall meets at the edge of a facet, as here.
///
/// The same input also gives the same file, byte for byte: the openings'
/// walls were worked off in an order that changed from run to run, which
/// moved some points by a tenth of a micrometre.
#[test]
fn opening_layers_end_at_the_opening_and_repeat() {
    let dir = work("opening");
    let settings = refined(
        1.8,
        &[
            ([-25, 15, 20], [-10, 50, 30]),
            ([-25, -5, -15], [-15, 20, -5]),
            ([-25, 60, 5], [-20, 75, 25]),
            ([-25, -40, 35], [-20, -25, 40]),
            ([-5, -30, 5], [0, -15, 25]),
            ([-20, 45, -15], [-15, 60, -5]),
            ([-20, -40, 50], [-5, -10, 55]),
            ([-25, 30, 30], [-20, 35, 35]),
            ([-5, 15, 35], [0, 45, 55]),
            ([-15, -30, 45], [0, 10, 50]),
        ],
    );
    let report = mesh(&dir, "out", Some(&settings));
    let slabs = &report["opening_slabs"];
    assert_eq!(slabs["skipped"], json!([]), "{slabs}");
    for slab in slabs["slabs"].as_array().unwrap() {
        let of = |a: &str, k: &str| slab[a][k].as_f64().unwrap();
        // no line longer than the layers are thick
        assert!(
            of("traced_thickness", "maximum") < 1.2 * of("thickness", "maximum"),
            "{slab}"
        );
    }
    mesh(&dir, "again", Some(&settings));
    let file = |out: &str| fs::read(dir.join(out).join("foehncraft.vtkhdf")).unwrap();
    assert!(file("out") == file("again"), "two runs, two meshes");
    fs::remove_dir_all(&dir).unwrap();
}
