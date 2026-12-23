//! A STEP file with several bodies meshed by `kofl mesh` (MD-06, MD-10,
//! MD-13, MD-14, MD-21): every solid and every closed space between the
//! solids is a cell zone, and the bodies share the faces of their
//! contacts. The models are the small assemblies of
//! `test-fixtures/step-assemblies` (boxes and flat caps, written by
//! `mesh_step::solids::step_file`).

use std::process::Command;

use serde_json::{Value, json};

fn mesh(name: &str, settings: Option<Value>) -> (bool, Value, std::path::PathBuf) {
    // tests run side by side and may mesh the same model
    static RUN: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let run = RUN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir =
        std::env::temp_dir().join(format!("kofl-assembly-{name}-{}-{run}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let model = format!(
        "{}/../../test-fixtures/step-assemblies/{name}.step",
        env!("CARGO_MANIFEST_DIR")
    );
    let mut args = vec!["mesh".to_string(), model, "out".to_string()];
    if let Some(s) = settings {
        std::fs::write(dir.join("settings.json"), s.to_string()).unwrap();
        args.extend(["--settings".to_string(), "settings.json".to_string()]);
    }
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(&dir)
        .env_remove("KOFL_JOURNAL")
        .args(&args)
        .output()
        .unwrap();
    let stdout = String::from_utf8(out.stdout).unwrap();
    let stderr = String::from_utf8(out.stderr).unwrap();
    let value = serde_json::from_str(&stdout)
        .or_else(|_| serde_json::from_str(&stderr))
        .unwrap_or_else(|_| json!({"stdout": stdout, "stderr": stderr}));
    (out.status.success(), value, dir)
}

fn read(path: std::path::PathBuf) -> Value {
    serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
}

/// The summary of the hand-off mesh of a finished build, after the checks
/// every assembly must pass: no inverted face, no tangled cell.
fn summary(name: &str) -> (Value, Value) {
    let (ok, result, dir) = mesh(name, None);
    assert!(ok, "{name}: {result:#}");
    let report = read(dir.join("out/report.json"));
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let s = evidence["summary"].clone();
    assert_eq!(s["inverted_faces"], 0, "{name}: {s}");
    assert_eq!(s["tangled_cells"], 0, "{name}: {s}");
    (s, report)
}

/// (name, kind, volume) of every zone.
fn zones(s: &Value) -> Vec<(String, String, f64)> {
    s["zones"]
        .as_array()
        .unwrap()
        .iter()
        .map(|z| {
            (
                z["name"].as_str().unwrap().to_string(),
                z["kind"].as_str().unwrap().to_string(),
                z["volume"].as_f64().unwrap(),
            )
        })
        .collect()
}

fn check_zones(s: &Value, wanted: &[(&str, &str, f64)]) {
    let found = zones(s);
    assert_eq!(found.len(), wanted.len(), "{found:?}");
    for ((name, kind, volume), (n, k, v)) in found.iter().zip(wanted) {
        assert_eq!((name.as_str(), kind.as_str()), (*n, *k), "{found:?}");
        assert!((volume - v).abs() < 1e-9, "{name}: {volume}, not {v}");
    }
}

fn patch<'a>(s: &'a Value, name: &str) -> &'a Value {
    s["patches"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == name)
        .unwrap_or_else(|| panic!("no patch {name} in {s}"))
}

/// The area of the faces between two zones.
fn contact(s: &Value, a: &str, b: &str) -> Option<f64> {
    s["contacts"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["zones"] == json!([a, b]) || c["zones"] == json!([b, a]))
        .and_then(|c| c["area"].as_f64())
}

/// Invariant (MD-06, MD-10, MD-14): two solids of a STEP file that touch
/// are two zones of one mesh, named after the bodies, each with its exact
/// volume, joined by interior faces with the area of the contact; the
/// outside of each body is a wall patch of its own, and no interface
/// patch is left. Also for a body that stands on a larger face of another,
/// where the rim of the contact lies inside that face. Breaks when the
/// regions on the two sides of a contact are swapped, when the contact is
/// not welded, or when the bodies of a file are meshed as one region. The
/// tests of the surface mesh see the triangles; only these see cells.
#[test]
fn two_solids_that_touch_are_two_zones_with_a_shared_contact() {
    let (s, report) = summary("two_blocks");
    check_zones(&s, &[("left", "solid", 1.0), ("right", "solid", 1.0)]);
    assert_eq!(s["contacts"].as_array().unwrap().len(), 1, "{s}");
    let area = contact(&s, "left", "right").unwrap();
    assert!((area - 1.0).abs() < 1e-9, "{area}");
    for name in ["left_wall", "right_wall"] {
        let p = patch(&s, name);
        assert_eq!(p["role"], "wall");
        assert!((p["area"].as_f64().unwrap() - 5.0).abs() < 1e-9, "{p}");
    }
    assert_eq!(s["patches"].as_array().unwrap().len(), 2, "{s}");
    assert_eq!(report["domains"]["interface"], "internal");

    let (s, _) = summary("block_on_block");
    check_zones(&s, &[("base", "solid", 4.0), ("post", "solid", 1.0)]);
    let area = contact(&s, "base", "post").unwrap();
    assert!((area - 1.0).abs() < 1e-9, "{area}");
    assert!((patch(&s, "base_wall")["area"].as_f64().unwrap() - 15.0).abs() < 1e-9);
    assert!((patch(&s, "post_wall")["area"].as_f64().unwrap() - 5.0).abs() < 1e-9);
}

/// Invariant (MD-06, MD-13, MD-19): the room that six plates close
/// between them is a fluid zone of its own with the room's volume, and
/// its side of every wall grows the wall layers; the plates are solids
/// without layers. Along the twelve edges of the room three regions meet
/// (two plates and the fluid): the points there are welded into one for
/// all three. Breaks when a closed space gets no region, when layers grow
/// into a solid, or when the weld joins only two of the three copies of a
/// point (the hand-off then refuses a face without a neighbour: this test
/// failed that way before the weld took every copy). No other test has a
/// line where three regions meet.
#[test]
fn the_room_between_six_plates_is_a_fluid_with_wall_layers() {
    let (s, report) = summary("room");
    check_zones(
        &s,
        &[
            ("floor", "solid", 0.392),
            ("roof", "solid", 0.392),
            ("west", "solid", 0.28),
            ("east", "solid", 0.28),
            ("south", "solid", 0.2),
            ("north", "solid", 0.2),
            ("space_1", "fluid", 1.0),
        ],
    );
    // 6 walls of the room and 12 contacts of two plates
    assert_eq!(s["contacts"].as_array().unwrap().len(), 18, "{s}");
    for plate in ["floor", "roof", "west", "east", "south", "north"] {
        let area = contact(&s, plate, "space_1").unwrap();
        assert!((area - 1.0).abs() < 1e-9, "{plate}: {area}");
    }
    let layered: Vec<(&str, bool)> = report["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| (p["name"].as_str().unwrap(), p["layered"] == true))
        .collect();
    for (name, grows) in &layered {
        assert_eq!(
            *grows,
            name.starts_with("space_1_to_"),
            "{name}: layers only on the fluid's side of a wall ({layered:?})"
        );
    }
    assert_eq!(layered.iter().filter(|l| l.1).count(), 6, "{layered:?}");
}

/// Invariant (MD-06, MD-18, MD-19): surface bodies over the openings of a
/// duct close its inside into a space, which is named by the word the
/// caps share (`water`) and is a fluid zone; each cap is a boundary patch
/// with its own name and the role its name says, turned outward whichever
/// way its face looks in the file. Breaks when a cap that faces into the
/// space is not turned (the outer boundary is then no closed shell), when
/// caps become walls, or when the space is not named after them. The room
/// has no caps and no openings.
#[test]
fn a_duct_with_caps_is_a_named_fluid_with_inlet_and_outlet() {
    let (s, _) = summary("duct");
    check_zones(
        &s,
        &[
            ("floor", "solid", 0.56),
            ("roof", "solid", 0.56),
            ("south", "solid", 0.4),
            ("north", "solid", 0.4),
            ("water", "fluid", 2.0),
        ],
    );
    for (name, role) in [("water_inlet", "inlet"), ("water_outlet", "outlet")] {
        let p = patch(&s, name);
        assert_eq!(p["role"], role, "{p}");
        assert!((p["area"].as_f64().unwrap() - 1.0).abs() < 1e-9, "{p}");
    }
    assert_eq!(s["patches"].as_array().unwrap().len(), 6, "{s}");
    assert_eq!(s["contacts"].as_array().unwrap().len(), 8, "{s}");
}

/// Invariant (UX-01): settings that do not go with the bodies of a STEP
/// file are refused with what to do, before anything is meshed: `domains`
/// (the bodies are the regions already) and the sweep fill. Breaks when a
/// build quietly ignores `domains` or meshes all bodies as one region
/// with `auto`; no other test gives such settings with an assembly.
#[test]
fn settings_that_do_not_fit_an_assembly_are_refused() {
    let domains = json!({"domains": {
        "regions": [
            {"name": "a", "kind": "solid", "point": [0.5, 0.5, 0.5]},
            {"name": "b", "kind": "solid", "point": [1.5, 0.5, 0.5]},
        ],
        "contacts": [{"shape": "plane", "polygon": [[1, -1, -1], [1, 2, -1], [1, 2, 2], [1, -1, 2]]}],
    }});
    let (ok, e, dir) = mesh("two_blocks", Some(domains));
    let _ = std::fs::remove_dir_all(&dir);
    assert!(!ok, "{e:#}");
    let message = e["error"]["message"].as_str().unwrap_or_default();
    assert!(
        message.contains("the bodies of the STEP file are the regions"),
        "{e:#}"
    );
    let (ok, e, dir) = mesh("two_blocks", Some(json!({"mesher": {"default": "auto"}})));
    let _ = std::fs::remove_dir_all(&dir);
    assert!(!ok, "{e:#}");
    let message = e["error"]["message"].as_str().unwrap_or_default();
    assert!(
        message.contains("mesher.default auto with a STEP file of several bodies"),
        "{e:#}"
    );
}
