//! `domain.bodies` end to end (MD-15): the bodies of a STEP assembly, their
//! contacts and the closed spaces between them, through the `kofl` binary.

use std::process::Command;

use serde_json::{Value, json};

fn call(input: &Value) -> (bool, Value) {
    let dir = std::env::temp_dir().join(format!(
        "kofl-bodies-{}-{:?}",
        std::process::id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("input.json");
    std::fs::write(&file, input.to_string()).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/../.."))
        .env_remove("KOFL_JOURNAL")
        .args(["call", "domain.bodies", "--input", file.to_str().unwrap()])
        .output()
        .unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    (
        out.status.success(),
        serde_json::from_slice(&out.stdout).unwrap_or(Value::Null),
    )
}

/// Invariant (MD-15, MD-18, MD-19): the tool lists what an engineer needs
/// to set up the heat exchanger with its caps: 13 solids, 4 caps, 40
/// contacts and two spaces named `water` and `air` after their caps, the
/// water round ten solids (not the baffles), each tube touching five
/// plates, and no problems. The engine's own tests see the joined faces;
/// only this one sees the names, the per-body lists and the result an
/// agent reads. For the table of regions (MD-26) every solid has its mean
/// thickness and the area each fluid wets: a tube of 3 mm reads as 3 mm,
/// and its bore as the water's wall. A thickness taken from the box of
/// the body, or wetted areas that count the contact with a plate, break
/// this.
#[test]
fn the_heat_exchanger_lists_its_solids_contacts_and_fluids() {
    let (ok, e) = call(&json!({
        "file": "test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step"
    }));
    assert!(ok, "{e}");
    let r = &e["result"];
    assert_eq!(r["format"], "koflcraft.domain-result");
    let s = &r["summary"];
    assert_eq!(s["solids"], 13, "{s}");
    assert_eq!(s["caps"], 4, "{s}");
    assert_eq!(s["contacts"], 40, "{s}");
    assert_eq!(s["spaces"], 2, "{s}");
    assert_eq!(s["joined"], true, "{s}");
    assert_eq!(r["problems"], json!([]));
    assert_eq!(r["notes"], json!([]));
    let space = |name: &str| {
        r["spaces"]
            .as_array()
            .unwrap()
            .iter()
            .find(|s| s["name"] == name)
            .unwrap_or_else(|| panic!("no space {name}"))
    };
    assert_eq!(
        space("water")["caps"],
        json!(["water_inlet", "water_outlet"])
    );
    assert_eq!(space("water")["bodies"].as_array().unwrap().len(), 10);
    assert_eq!(space("air")["bodies"].as_array().unwrap().len(), 13);
    assert!(space("water")["volume"].as_f64().unwrap() > 1e-3);
    let tube = r["solids"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["name"] == "tube_center")
        .unwrap();
    assert_eq!(tube["touches"].as_array().unwrap().len(), 5);
    assert_eq!(tube["spaces"], json!(["water", "air"]));
    assert_eq!(tube["outside"], false);
    // twice the volume over the surface: the 3 mm of the tube's wall
    // (radii 7.5 and 10.5 mm), which says the tube is a thin solid
    let thickness = tube["thickness"].as_f64().unwrap();
    assert!((thickness / 0.003 - 1.0).abs() < 0.03, "{thickness}");
    let annulus = std::f64::consts::PI * (0.0105f64.powi(2) - 0.0075f64.powi(2));
    let around = 2.0 * std::f64::consts::PI * (0.0105 + 0.0075) * 0.3 + 2.0 * annulus;
    let area = tube["area"].as_f64().unwrap();
    assert!((area / around - 1.0).abs() < 0.01, "{area} vs {around}");
    // the water wets the whole bore of the tube (radius 7.5 mm, 300 mm
    // long, and the two ends inside the headers), the air less than its
    // outside, which also passes through five plates
    let wetted = |space: &str| {
        tube["wetted"]
            .as_array()
            .unwrap()
            .iter()
            .find(|w| w["space"] == space)
            .and_then(|w| w["area"].as_f64())
            .unwrap_or_else(|| panic!("no {space} at the tube"))
    };
    let bore = 2.0 * std::f64::consts::PI * 0.0075 * 0.3;
    assert!((wetted("water") / (bore + 2.0 * annulus) - 1.0).abs() < 0.01);
    let outside = 2.0 * std::f64::consts::PI * 0.0105 * 0.3;
    assert!(wetted("air") < outside && wetted("air") > 0.8 * outside);
    let walls = space("water")["walls"].as_array().unwrap();
    assert_eq!(walls.len(), 10, "{walls:?}");
    let first = &r["contacts"][0];
    let (a, b) = (
        first["bodies"][0].as_str().unwrap(),
        first["bodies"][1].as_str().unwrap(),
    );
    assert_eq!(
        first["patches"],
        json!([format!("{a}_to_{b}"), format!("{b}_to_{a}")])
    );
    let cap = &r["caps"][0];
    assert_eq!(cap["closes"], json!(["water"]));
    // a disc of radius 20 mm
    let disc = std::f64::consts::PI * 0.02 * 0.02;
    assert!((cap["area"].as_f64().unwrap() / disc - 1.0).abs() < 0.01);
}

/// Invariant (MD-19, AG-08): without caps the fluids are open to the
/// outside and are not spaces; the tool says so in words and still lists
/// the same contacts. A result with no space and no word about it reads as
/// "this model has no fluid".
#[test]
fn open_nozzles_leave_no_space_and_the_tool_says_so() {
    let (ok, e) = call(&json!({
        "file": "test-fixtures/heat-exchanger/SHELL_TUBE_HX.step",
        "resolution": {"preset": "coarse"}
    }));
    assert!(ok, "{e}");
    let r = &e["result"];
    assert_eq!(r["summary"]["spaces"], 0);
    assert_eq!(r["summary"]["contacts"], 40);
    assert_eq!(r["summary"]["caps"], 0);
    assert_eq!(r["problems"], json!([]));
    let note = r["notes"][0].as_str().unwrap();
    assert!(note.contains("cap"), "{note}");
}

/// Invariant: a file that is not a STEP file is refused with a
/// diagnostic, not read as an empty model.
#[test]
fn a_file_that_is_not_step_is_refused() {
    let (ok, e) = call(&json!({"file": "test-fixtures/unit-box.stl"}));
    assert!(!ok);
    assert_eq!(e["status"], "error", "{e}");
}
