//! `domain.bodies` end to end (MD-15): the bodies of a STEP assembly, their
//! contacts and the closed spaces between them, through the `kofl` binary.

use std::process::Command;

use serde_json::{Value, json};

fn call(input: &Value) -> (bool, Value) {
    call_tool("domain.bodies", input)
}

fn call_tool(tool: &str, input: &Value) -> (bool, Value) {
    static RUN: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let run = RUN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("kofl-bodies-{}-{run}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("input.json");
    std::fs::write(&file, input.to_string()).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/../.."))
        .env_remove("KOFL_JOURNAL")
        .args(["call", tool, "--input", file.to_str().unwrap()])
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
/// agent reads. For the table of regions (MD-26) every solid has its
/// thickness, measured on its own surface, and the area each fluid wets:
/// a tube of 3 mm reads as 3 mm, a tube sheet of 6 mm with its seven
/// holes as 6 mm (twice its volume over its surface says 3.8 mm), and the
/// bore of a tube as the water's wall. A thickness taken from the box of
/// the body or from volume and surface alone, or wetted areas that count
/// the contact with a plate, break this.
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
    // measured on the tube's own surface: the 3 mm of its wall (radii
    // 7.5 and 10.5 mm), which says the tube is a thin solid
    let thickness = tube["thickness"].as_f64().unwrap();
    assert!((thickness / 0.003 - 1.0).abs() < 0.03, "{thickness}");
    let sheet = r["solids"]
        .as_array()
        .unwrap()
        .iter()
        .find(|s| s["name"] == "tube_sheet_inlet")
        .unwrap();
    let thickness = sheet["thickness"].as_f64().unwrap();
    assert!((thickness / 0.006 - 1.0).abs() < 0.02, "{thickness}");
    let mean = sheet["mean_thickness"].as_f64().unwrap();
    assert!(mean < 0.004, "{mean}");
    assert_eq!(sheet["region"], "tube_sheet_inlet");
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

fn fixture(name: &str) -> String {
    format!("test-fixtures/step-assemblies/{name}.step")
}

/// Invariant (MD-15, MD-19): a fluid is named by the word its caps share,
/// also where a cap counts its kind after the role and where the word is
/// taken: the T-piece with the caps `water_inlet`, `water_outlet_a` and
/// `water_outlet_b` holds `water`, and the closed valve, whose plug parts
/// the water, holds `water` at the inlet and `water_2` at the outlet.
/// Before, the role had to end the name and a second space with a word
/// in use fell back to its number: the engineer read `space_1` and
/// `space_2` for water. The unit test of the word does not see the
/// second space, and no other assembly has three openings on one fluid.
#[test]
fn a_fluid_is_named_after_its_caps_with_several_outlets_and_in_two_spaces() {
    let spaces = |name: &str| -> Vec<(String, Vec<String>)> {
        let (ok, e) = call(&json!({"file": fixture(name)}));
        assert!(ok, "{e}");
        assert_eq!(e["result"]["problems"], json!([]), "{name}");
        (e["result"]["spaces"].as_array().unwrap().iter())
            .map(|s| {
                let caps = s["caps"].as_array().unwrap().iter();
                (
                    s["name"].as_str().unwrap().to_string(),
                    caps.map(|c| c.as_str().unwrap().to_string()).collect(),
                )
            })
            .collect()
    };
    let caps = |names: &[&str]| -> Vec<String> { names.iter().map(|n| n.to_string()).collect() };
    let tee = ["water_inlet", "water_outlet_a", "water_outlet_b"];
    assert_eq!(spaces("tee"), [("water".to_string(), caps(&tee))]);
    assert_eq!(
        spaces("valve_closed"),
        [
            ("water".to_string(), caps(&["water_inlet"])),
            ("water_2".to_string(), caps(&["water_outlet"])),
        ]
    );
}

/// Invariant (MD-10, MD-15): a ball half in its socket is listed as
/// touching the block over half its sphere (2π · 8² mm²), with both
/// bodies closed and no problem. Before, the sphere, which the ball's
/// face covers all round, was refused by name ("a contact on a whole
/// sphere is not joined yet"), and before that the ball was listed as
/// touching over its whole surface (803 mm²) with the block "not
/// closed". The join's own tests see the areas; only this one sees what
/// the engineer reads from the tool. Replaces the test of the refusal.
#[test]
fn a_ball_in_its_socket_touches_the_block_over_half_its_sphere() {
    let (ok, e) = call(&json!({"file": fixture("ball_in_socket")}));
    assert!(ok, "{e}");
    let r = &e["result"];
    assert_eq!(r["summary"]["joined"], true, "{r}");
    assert_eq!(r["problems"], json!([]));
    let contacts = r["contacts"].as_array().unwrap();
    assert_eq!(contacts.len(), 1, "{contacts:?}");
    assert_eq!(contacts[0]["bodies"], json!(["block", "ball"]));
    let area = 1e6 * contacts[0]["area"].as_f64().unwrap();
    let half = 2.0 * std::f64::consts::PI * 64.0;
    assert!((area / half - 1.0).abs() < 5e-3, "{area}");
}

fn row<'a>(table: &'a Value, name: &str) -> &'a Value {
    table["regions"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["name"] == name)
        .unwrap_or_else(|| panic!("no row {name}: {table}"))
}

/// Invariant (MD-23, MD-24, MD-26): the table of regions has one row per
/// cell zone of the mesh, solids first, each with the default of the
/// mesher menu and the reason: the two fluids of the heat exchanger get
/// polyhedra with layers and the material their caps name, every solid
/// of it is thin at the sizes of `kofl mesh` (tubes of 3 mm, plates of
/// 6 mm); the plates (face to face) and the tube walls (outside to bore)
/// get swept prisms and the list for the settings says so, and the
/// housing with its nozzles cannot be swept and says
/// which CAD face is in the way; every interface is listed with its
/// area. A mesher the engineer picks for a row goes before the table's
/// own, and one that does not fit the row is refused. The note on the
/// one material of the file goes when the engineer sets materials, and
/// the answer carries the `domains.regions` list for every region.
/// Breaks when a fluid is left out, when a row's name is not the zone's,
/// when thin is judged without the cell size, when a pattern in `regions`
/// is not applied, when the list for the settings leaves a region out or
/// loses the mesher of a row (the mesh would then be built with
/// polyhedral cells where the table says swept prisms), or when the pick
/// of a row is ignored.
/// `domain.bodies` has none of this, and the mesh tests take the list
/// written by hand.
#[test]
fn the_table_of_regions_proposes_a_mesher_for_every_region() {
    let file = "test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step";
    let (ok, e) = call_tool("domain.propose", &json!({"file": file}));
    assert!(ok, "{e}");
    let r = &e["result"];
    assert_eq!(r["format"], "koflcraft.domain-proposal");
    assert_eq!(
        r["summary"],
        json!({"regions": 15, "fluids": 2, "solids": 13, "thin": 12, "swept": 12})
    );
    let names: Vec<&str> = r["regions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x["name"].as_str().unwrap())
        .collect();
    assert_eq!(names[..2], ["tube_bottom_left", "tube_top_right"]);
    assert_eq!(names[13..], ["water", "air"]);
    // the sizes of kofl mesh at the coarse level, from the air openings
    let max = r["size"]["max"].as_f64().unwrap();
    assert!((max / 0.00717 - 1.0).abs() < 0.01, "{max}");
    for (name, openings) in [
        ("water", ["water_inlet", "water_outlet"]),
        ("air", ["air_inlet", "air_outlet"]),
    ] {
        let x = row(r, name);
        assert_eq!(x["kind"], "fluid");
        assert_eq!(x["material"], name);
        assert_eq!(x["mesher"], "polyhedral_layers");
        assert_eq!(x["meshed_as"], "polyhedral_layers");
        assert_eq!(x["layers"], 3);
        let mut found: Vec<&str> = x["openings"]
            .as_array()
            .unwrap()
            .iter()
            .map(|o| o.as_str().unwrap())
            .collect();
        found.sort_unstable();
        assert_eq!(found, openings, "{x}");
    }
    assert_eq!(row(r, "water")["interfaces"].as_array().unwrap().len(), 10);
    let tube = row(r, "tube_center");
    assert_eq!(tube["kind"], "solid");
    assert_eq!(tube["material"], "Kunststoff");
    assert_eq!(tube["mesher"], "thin_prisms");
    assert_eq!(tube["meshed_as"], "thin_prisms");
    assert_eq!(tube["sweep"]["shape"], "tube");
    assert_eq!(
        tube["sweep"]["faces"],
        json!({"from": 1, "to": 1, "sides": 2})
    );
    assert_eq!(row(r, "baffle_1")["sweep"]["shape"], "plate");
    assert_eq!(row(r, "baffle_1")["mesher"], "thin_prisms");
    assert_eq!(row(r, "baffle_1")["meshed_as"], "thin_prisms");
    let housing = row(r, "housing");
    assert_eq!(housing["mesher"], "polyhedral");
    let why = housing["sweep"]["refused"].as_str().unwrap();
    assert!(why.contains("it cannot be swept: CAD face"), "{why}");
    assert!(
        housing["reason"]
            .as_str()
            .unwrap()
            .starts_with("A thin solid that cannot be swept")
            && housing["reason"].as_str().unwrap().ends_with(why),
        "{housing}"
    );
    assert_eq!(tube["layers"], 0);
    assert_eq!(tube["changed"], false);
    let across = tube["cells_across"]["at_largest_size"].as_f64().unwrap();
    assert!((across - 0.003 / max).abs() < 0.02, "{across}");
    assert!(
        tube["reason"].as_str().unwrap().starts_with("A thin solid"),
        "{tube}"
    );
    let with: Vec<&str> = tube["interfaces"]
        .as_array()
        .unwrap()
        .iter()
        .inspect(|i| assert_eq!(i["connection"], "conformal"))
        .map(|i| i["with"].as_str().unwrap())
        .collect();
    assert_eq!(with.len(), 7, "{with:?}");
    assert!(with.contains(&"water") && with.contains(&"air") && with.contains(&"baffle_2"));
    let notes = r["notes"].to_string();
    assert!(
        notes.contains("5 thin plates and 7 thin tube walls get swept prisms: 3 cells across")
            && notes.contains("Kunststoff"),
        "{notes}"
    );
    // the list for the settings names the mesher where it is swept prisms
    let list = r["settings"]["domains"]["regions"].as_array().unwrap();
    assert_eq!(list.len(), 15);
    let meshers: Vec<&str> = list
        .iter()
        .filter(|x| x["mesher"] == "thin_prisms")
        .map(|x| x["name"].as_str().unwrap())
        .collect();
    assert_eq!(meshers.len(), 12, "{meshers:?}");
    assert!(
        list.iter()
            .filter(|x| x["mesher"] != "thin_prisms")
            .all(|x| x.get("mesher").is_none()),
        "{list:?}"
    );

    // the engineer picks the mesher of a row; what does not fit is refused
    let (ok, e) = call_tool(
        "domain.propose",
        &json!({"file": file, "regions": [{"name": "baffle_2", "mesher": "polyhedral"}]}),
    );
    assert!(ok, "{e}");
    let r2 = &e["result"];
    let baffle = row(r2, "baffle_2");
    assert_eq!(
        (&baffle["mesher"], &baffle["meshed_as"], &baffle["changed"]),
        (&json!("polyhedral"), &json!("polyhedral"), &json!(true))
    );
    let why = baffle["reason"].as_str().unwrap();
    assert!(
        why.starts_with("Set in the regions list. The table's own pick: A thin solid"),
        "{why}"
    );
    assert_eq!(r2["summary"]["thin"], 11);
    assert_eq!(r2["summary"]["swept"], 11);
    let kept = r2["settings"]["domains"]["regions"]
        .as_array()
        .unwrap()
        .iter()
        .find(|x| x["name"] == "baffle_2")
        .unwrap();
    assert_eq!(kept["mesher"], "polyhedral", "{kept}");
    for (entry, words) in [
        (
            json!({"name": "housing", "mesher": "thin_prisms"}),
            "regions, housing: thin_prisms needs a body that can be swept",
        ),
        (
            json!({"name": "water", "mesher": "polyhedral"}),
            "regions, water: the mesher does not fit the kind",
        ),
    ] {
        let (ok, e) = call_tool("domain.propose", &json!({"file": file, "regions": [entry]}));
        assert!(!ok, "{e}");
        let message = e["diagnostics"][0]["message"].as_str().unwrap();
        assert!(message.contains(words), "{message}");
    }

    // the engineer sets the materials: a pattern, and one row by its name
    let (ok, e) = call_tool(
        "domain.propose",
        &json!({"file": file, "size": {"min": 0.0015, "max": 0.0055}, "regions": [
            {"name": "tube_*", "material": "copper"},
            {"name": "tube_sheet_*", "material": "steel"},
            {"name": "air", "material": "nitrogen"},
        ]}),
    );
    assert!(ok, "{e}");
    let r = &e["result"];
    assert_eq!(r["size"]["thin_below"], 0.022);
    assert_eq!(row(r, "tube_center")["material"], "copper");
    assert_eq!(row(r, "tube_center")["changed"], true);
    assert_eq!(row(r, "tube_sheet_inlet")["material"], "steel");
    assert_eq!(row(r, "housing")["material"], "Kunststoff");
    assert_eq!(row(r, "housing")["changed"], false);
    assert_eq!(row(r, "air")["material"], "nitrogen");
    assert!(!r["notes"].to_string().contains("Kunststoff"), "{r}");
    let list = r["settings"]["domains"]["regions"].as_array().unwrap();
    assert_eq!(list.len(), 15);
    assert!(list.contains(&json!(
        {"name": "tube_center", "kind": "solid", "material": "copper", "mesher": "thin_prisms"}
    )));
    assert!(list.contains(&json!({"name": "air", "kind": "fluid", "material": "nitrogen"})));

    let (ok, e) = call_tool(
        "domain.propose",
        &json!({"file": file, "regions": [{"name": "pipe_*", "material": "copper"}]}),
    );
    assert!(!ok, "{e}");
    let message = e["diagnostics"][0]["message"].as_str().unwrap();
    assert!(
        message.contains("pipe_*") && message.contains("tube_center"),
        "{message}"
    );
}

/// Invariant (MD-23, MD-24): a solid that is thin between its walls but
/// can only be swept along a long way is proposed with what it will
/// get: rows of prisms along that way, not three cells across. The block
/// of the two tubes is 10.8 mm thick between its bores and its outside
/// (under 4 cells) and is swept along its bores, 40 mm: its reason names
/// that way and the rows, the notes count it apart from the two thin
/// tube walls, and the summary has two thin solids and three swept.
/// Breaks when the reason of a thin plate is given to it ("Swept prisms
/// with 3 cells across ... A plate: swept from one flat face to the
/// other"), which is not what the mesher builds. The other proposals
/// have no solid whose sweep is long.
#[test]
fn a_block_swept_along_its_length_is_proposed_with_rows_not_three_cells() {
    let (ok, e) = call_tool(
        "domain.propose",
        &json!({"file": fixture("two_tubes_in_block")}),
    );
    assert!(ok, "{e}");
    let r = &e["result"];
    let block = row(r, "block");
    assert_eq!(block["mesher"], "thin_prisms");
    let way = block["sweep"]["thickness"].as_f64().unwrap();
    assert!((way - 0.04).abs() < 1e-9, "{block}");
    let reason = block["reason"].as_str().unwrap();
    assert!(
        reason.starts_with("A solid that is swept along 40.0 mm, 13.9 cells of the largest size")
            && reason.contains("as many as the edges of its two ends ask for, not 3")
            && reason.contains("about 10.8 mm thick"),
        "{reason}"
    );
    let tube = row(r, "tube_hot")["reason"].as_str().unwrap();
    assert!(
        tube.starts_with("A thin solid: about 2.00 mm thick"),
        "{tube}"
    );
    let notes = r["notes"].to_string();
    assert!(
        notes.contains("2 thin tube walls get swept prisms: 3 cells across")
            && notes.contains("1 solid that is swept along its length gets swept prisms in rows"),
        "{notes}"
    );
    assert_eq!(r["summary"]["thin"], 2, "{r}");
    assert_eq!(r["summary"]["swept"], 3, "{r}");
}

/// Invariant (MD-24): thin is the thickness of the solid against the
/// largest cell and against its own length. A cube that the coarse
/// sizes give three cells is compact, not thin, and keeps polyhedra; a
/// plate of a fifth of its length is thin until the cells are small
/// enough for four across; a body made a fluid in `regions` gets layers.
/// Breaks when the thickness is twice the volume over the surface (a
/// cube then reads as a third of its side and is called thin), when the
/// length of the solid is not looked at, or when the kind of the row is
/// taken from the file after a change. The heat exchanger has thin
/// solids only.
#[test]
fn a_cube_is_compact_and_a_plate_is_thin_until_the_cells_are_small() {
    let (ok, e) = call_tool("domain.propose", &json!({"file": fixture("two_blocks")}));
    assert!(ok, "{e}");
    let r = &e["result"];
    assert_eq!(r["summary"]["thin"], 0, "{r}");
    assert!(
        r["size"]["from"].as_str().unwrap().contains("3 V / A"),
        "{r}"
    );
    let left = row(r, "left");
    assert!(
        (left["thickness"].as_f64().unwrap() - 1.0).abs() < 1e-6,
        "{left}"
    );
    assert_eq!(left["mesher"], "polyhedral");
    assert!(left["cells_across"]["at_largest_size"].as_f64().unwrap() < 4.0);
    assert!(
        left["reason"]
            .as_str()
            .unwrap()
            .starts_with("A compact solid"),
        "{left}"
    );
    assert!(
        r["notes"]
            .to_string()
            .contains("No material for: left, right"),
        "{r}"
    );

    let (ok, e) = call_tool("domain.propose", &json!({"file": fixture("duct")}));
    assert!(ok, "{e}");
    let r = &e["result"];
    assert_eq!(r["summary"]["thin"], 4, "{r}");
    let floor = row(r, "floor");
    assert!(
        (floor["thickness"].as_f64().unwrap() - 0.2).abs() < 1e-6,
        "{floor}"
    );
    assert_eq!(floor["mesher"], "thin_prisms");
    assert_eq!(floor["outside"], true);

    let (ok, e) = call_tool(
        "domain.propose",
        &json!({"file": fixture("duct"), "size": {"max": 0.04}, "regions": [
            {"name": "roof", "kind": "fluid", "material": "oil"},
        ]}),
    );
    assert!(ok, "{e}");
    let r = &e["result"];
    assert_eq!(
        r["summary"],
        json!({"regions": 5, "fluids": 2, "solids": 3, "thin": 0, "swept": 0})
    );
    let floor = row(r, "floor");
    assert_eq!(floor["mesher"], "polyhedral");
    assert!(
        floor["reason"]
            .as_str()
            .unwrap()
            .starts_with("A bulky solid"),
        "{floor}"
    );
    let roof = row(r, "roof");
    assert_eq!(
        (&roof["kind"], &roof["mesher"]),
        (&json!("fluid"), &json!("polyhedral_layers"))
    );
    assert_eq!(roof["layers"], 3);

    let (ok, e) = call_tool(
        "domain.propose",
        &json!({"file": fixture("duct"), "size": {"min": 0.5, "max": 0.04}}),
    );
    assert!(!ok, "{e}");
    assert!(
        e["diagnostics"][0]["message"]
            .as_str()
            .unwrap()
            .contains("size.min"),
        "{e}"
    );
}
