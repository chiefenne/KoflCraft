//! The 2D mesher from the command line (requirements section 4h): `kofl
//! mesh` on a thin part, the section file and its names.

use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::process::Command;

fn kofl(dir: &Path, args: &[&str]) -> (bool, Value) {
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(dir)
        .env_remove("KOFL_JOURNAL")
        .args(args)
        .output()
        .unwrap();
    let text = String::from_utf8_lossy(&out.stdout).to_string();
    let value = serde_json::from_str(&text)
        .unwrap_or_else(|_| json!({"text": text + &String::from_utf8_lossy(&out.stderr)}));
    (out.status.success(), value)
}

fn fresh(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("kofl-section-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for f in ["Flue_Gas_Channel.step", "Flue_Gas_Channel.stl"] {
        let from = format!(
            "{}/../../test-fixtures/flue-gas-channel/{f}",
            env!("CARGO_MANIFEST_DIR")
        );
        std::fs::copy(from, dir.join(f)).unwrap();
    }
    dir
}

fn read(path: PathBuf) -> Value {
    serde_json::from_slice(
        &std::fs::read(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display())),
    )
    .unwrap()
}

fn names(v: &Value) -> Vec<String> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|n| n["name"].as_str().unwrap().to_owned())
        .collect()
}

/// A box of w x h x t as an STL: one solid, or each side a solid with a
/// name.
fn box_stl(w: f64, h: f64, t: f64, named: bool) -> String {
    let p = |i: usize| {
        [
            w * (i & 1) as f64,
            h * ((i >> 1) & 1) as f64,
            t * ((i >> 2) & 1) as f64,
        ]
    };
    let mut s = String::new();
    if !named {
        s += "solid part\n";
    }
    for (name, [a, b, c, d]) in [
        ("inlet", [0, 4, 6, 2]),
        ("outlet", [1, 3, 7, 5]),
        ("wall_front", [0, 1, 5, 4]),
        ("wall_back", [2, 6, 7, 3]),
        ("wall_floor", [0, 2, 3, 1]),
        ("wall_roof", [4, 5, 7, 6]),
    ] {
        if named {
            s += &format!("solid {name}\n");
        }
        for tri in [[a, b, c], [a, c, d]] {
            s += "facet normal 0 0 0\nouter loop\n";
            for i in tri {
                let v = p(i);
                s += &format!("vertex {} {} {}\n", v[0], v[1], v[2]);
            }
            s += "endloop\nendfacet\n";
        }
        if named {
            s += &format!("endsolid {name}\n");
        }
    }
    if !named {
        s += "endsolid part\n";
    }
    s
}

/// Keep: `kofl mesh PART OUT` on a thin part needs nothing else (PL-01,
/// PL-36, PL-40, UX first): it says that it found one section and how to get the
/// 3D mesher instead, proposes the names, and writes the mesh for the
/// solver in metres with its report, picture, section and settings; the
/// check beforehand names the same cell count; and meshing again with the
/// written settings gives the same mesh. The STL of the part gives the
/// same boundaries. A change that sent the part down the 3D route, lost a
/// file of the bundle, or wrote settings the command cannot read back
/// breaks it; the engine tests do not run the command.
#[test]
fn a_thin_part_is_meshed_in_2d_by_the_one_command() {
    let dir = fresh("mesh");
    let (ok, check) = kofl(&dir, &["--check", "mesh", "Flue_Gas_Channel.step", "out"]);
    assert!(ok, "{check}");
    let (ok, r) = kofl(&dir, &["mesh", "Flue_Gas_Channel.step", "out"]);
    assert!(ok, "{r}");
    assert_eq!(r["mesher"]["default"], "2d");
    let why = r["mesher"]["why"].as_str().unwrap();
    assert!(
        why.contains("one section") && why.contains("--dimension 3d"),
        "{why}"
    );
    assert_eq!(
        names(&r["names"]),
        [
            "inlet", "outlet", "walls", "vane_1", "vane_2", "vane_3", "vane_4", "vane_5"
        ]
    );
    assert!(r["next"].as_str().unwrap().contains("kofl section set"));
    for f in [
        "foehncraft.vtkhdf",
        "report.json",
        "section.json",
        "settings.json",
        "mesh.svg",
        "mesh-evidence.json",
    ] {
        assert!(dir.join("out").join(f).is_file(), "{f} is missing");
    }
    let report = read(dir.join("out/report.json"));
    assert_eq!(report["mesher"], "2d");
    assert_eq!(report["quality"]["gate"], "passed");
    let cells = report["mesh"]["cells"].as_u64().unwrap();
    assert!(cells > 1000);
    assert!(
        check.to_string().contains(&cells.to_string()),
        "the check does not name the {cells} cells: {check}"
    );
    // the part is 0.8 m wide: the mesh is in metres
    let evidence = read(dir.join("out/mesh-evidence.json")).to_string();
    assert!(
        evidence.contains("front") && evidence.contains("vane_5"),
        "{evidence}"
    );

    let settings = read(dir.join("out/settings.json"));
    assert_eq!(settings["dimension"], "2d");
    let (ok, again) = kofl(
        &dir,
        &[
            "mesh",
            "Flue_Gas_Channel.step",
            "again",
            "--settings",
            "out/settings.json",
        ],
    );
    assert!(ok, "{again}");
    assert_eq!(read(dir.join("again/report.json"))["mesh"], report["mesh"]);

    let (ok, r) = kofl(&dir, &["mesh", "Flue_Gas_Channel.stl", "from-stl"]);
    assert!(ok, "{r}");
    assert_eq!(r["mesher"]["default"], "2d");
    assert_eq!(names(&r["names"]).len(), 8);
    assert_eq!(r["units"]["units"], "mm", "{}", r["units"]);
}

/// Keep: the names are the engineer's to change (PL-07, PL-08, PL-25):
/// `kofl section propose` writes the section with a picture, `kofl
/// section set` splits, renames and marks moving bodies into a new file
/// without touching the first, and `kofl mesh` on that file gives a mesh
/// with those boundaries and keeps the marks. A set that changed the file
/// in place, or a mesh that fell back to the proposed names, breaks it;
/// the optimiser of step 3 finds its vanes by these marks.
#[test]
fn names_are_changed_in_the_section_file_and_the_mesh_follows() {
    let dir = fresh("names");
    let (ok, r) = kofl(
        &dir,
        &[
            "section",
            "propose",
            "Flue_Gas_Channel.step",
            "channel.section.json",
        ],
    );
    assert!(ok, "{r}");
    assert!(
        dir.join("channel.section.json").is_file() && dir.join("channel.section.svg").is_file(),
        "{r}"
    );
    let proposed = read(dir.join("channel.section.json"));
    assert_eq!(proposed["format"], "koflcraft.section");
    assert_eq!(proposed["confirmed"], false);

    let (ok, r) = kofl(
        &dir,
        &[
            "section",
            "set",
            "channel.section.json",
            "named.section.json",
            "--split",
            "walls",
            "--rename",
            "walls_1=outer_wall",
            "--moving",
            "vane_2",
            "--moving",
            "vane_3",
            "--role",
            "outlet=outlet",
        ],
    );
    assert!(ok, "{r}");
    assert_eq!(
        read(dir.join("channel.section.json")),
        proposed,
        "the first file is not changed"
    );
    let named = read(dir.join("named.section.json"));
    assert_eq!(named["confirmed"], true);
    assert_eq!(
        names(&named["boundaries"]),
        [
            "inlet",
            "outlet",
            "outer_wall",
            "walls_2",
            "vane_1",
            "vane_2",
            "vane_3",
            "vane_4",
            "vane_5"
        ]
    );
    // a file is never written over, and a name must exist
    let (ok, e) = kofl(
        &dir,
        &[
            "section",
            "set",
            "channel.section.json",
            "named.section.json",
            "--moving",
            "vane_1",
        ],
    );
    assert!(!ok && e.to_string().contains("named.section.json"), "{e}");
    let (ok, e) = kofl(
        &dir,
        &[
            "section",
            "set",
            "channel.section.json",
            "x.section.json",
            "--moving",
            "blade",
        ],
    );
    assert!(
        !ok && e.to_string().contains("blade") && !dir.join("x.section.json").exists(),
        "{e}"
    );

    let (ok, r) = kofl(&dir, &["mesh", "named.section.json", "out"]);
    assert!(ok, "{r}");
    assert_eq!(r["mesher"]["default"], "2d");
    let written = read(dir.join("out/section.json"));
    let moving: Vec<&str> = written["boundaries"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|b| b["moving"] == true)
        .map(|b| b["name"].as_str().unwrap())
        .collect();
    assert_eq!(moving, ["vane_2", "vane_3"]);
    let evidence = read(dir.join("out/mesh-evidence.json")).to_string();
    assert!(
        evidence.contains("outer_wall") && evidence.contains("walls_2"),
        "{evidence}"
    );
}

/// Keep: `kofl mesh` goes to the 2D mesher by itself only for a part that
/// is meant so, and the switch overrides it either way (PL-01, the
/// maintainer's card): a thin plate is meshed in 2D; the same plate with
/// its sides named for a 3D mesh, and a bar as thick as wide, are not;
/// `--dimension 2d` meshes both in 2D, `--dimension 3d` keeps the plate
/// from the 2D mesher, and a part that is no section is refused in 2D
/// with the reason. A rule that took every straight duct for a 2D part
/// would turn the 3D cases of existing users into 2D meshes.
#[test]
fn the_2d_mesher_is_taken_for_thin_parts_only_unless_asked() {
    let dir = fresh("auto");
    std::fs::write(dir.join("plate.stl"), box_stl(400.0, 100.0, 20.0, false)).unwrap();
    std::fs::write(dir.join("named.stl"), box_stl(400.0, 100.0, 20.0, true)).unwrap();
    std::fs::write(dir.join("bar.stl"), box_stl(400.0, 100.0, 100.0, false)).unwrap();
    let mesher = |args: &[&str]| {
        let (ok, r) = kofl(&dir, args);
        (
            ok,
            r["mesher"]["default"].as_str().unwrap_or("").to_owned(),
            r,
        )
    };
    let (ok, m, r) = mesher(&["mesh", "plate.stl", "plate"]);
    assert!(ok && m == "2d", "{r}");
    // the two short ends of the plate are open ends
    assert_eq!(names(&r["names"]), ["inlet", "outlet", "walls"]);
    let (_, m, r) = mesher(&["mesh", "plate.stl", "plate-3d", "--dimension", "3d"]);
    assert!(
        m != "2d" && !dir.join("plate-3d/section.json").exists(),
        "{r}"
    );
    let (ok, m, r) = mesher(&["mesh", "named.stl", "named"]);
    assert!(ok && m != "2d", "{r}");
    let (ok, m, r) = mesher(&["mesh", "named.stl", "named-2d", "--dimension", "2d"]);
    assert!(ok && m == "2d", "{r}");
    let (_, m, r) = mesher(&["mesh", "bar.stl", "bar"]);
    assert!(m != "2d" && !dir.join("bar/section.json").exists(), "{r}");
    let (ok, m, r) = mesher(&["mesh", "bar.stl", "bar-2d", "--dimension", "2d"]);
    assert!(ok && m == "2d", "{r}");
    assert!(
        r["mesher"]["why"]
            .as_str()
            .unwrap()
            .contains("was asked for"),
        "{r}"
    );

    let torus = format!(
        "{}/../../test-fixtures/step-shapes/torus.step",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::copy(torus, dir.join("torus.step")).unwrap();
    let (ok, e) = kofl(&dir, &["mesh", "torus.step", "torus", "--dimension", "2d"]);
    let text = e.to_string();
    assert!(
        !ok && text.contains("2D") && text.contains("no flat face"),
        "{text}"
    );
}

/// Keep: a flat part without thickness is meshed by the one command too
/// (PL-02, UX first): the triangles of a plate drawn in a plane give a 2D
/// mesh one largest cell thick, and the answer says that the part has no
/// thickness and which setting gives it one. A route that asked for a
/// closed solid first sends such a drawing to the 3D meshers, which answer
/// with a message about holes in the surface; the engine test does not run
/// the command.
#[test]
fn a_flat_part_without_thickness_is_meshed_one_cell_thick() {
    let dir = fresh("flat");
    // a plate of 200 x 100 with a square hole of 40 x 40, as eight flat
    // triangles in z = 0
    let plate = format!(
        "{}/../../test-fixtures/flat-face/plate.stl",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::copy(plate, dir.join("plate.stl")).unwrap();

    let (ok, r) = kofl(&dir, &["mesh", "plate.stl", "out"]);
    assert!(ok, "{r}");
    assert_eq!(r["mesher"]["default"], "2d");
    let why = r["mesher"]["why"].as_str().unwrap();
    assert!(why.contains("without thickness"), "{why}");
    let report = &r["report"];
    assert!(report["section"]["thickness"].is_null());
    // the plate less its hole
    let area = report["mesh"]["area"].as_f64().unwrap();
    let exact = 200.0 * 100.0 - 40.0 * 40.0;
    assert!((area - exact).abs() < 1e-9 * exact, "{area}");
    // one layer of cells, one largest cell thick, and the note names the
    // setting that changes it
    let thickness = report["extrude"]["thickness"].as_f64().unwrap();
    let largest = report["sizes"]["largest_cell"].as_f64().unwrap();
    assert!((thickness - largest).abs() < 1e-12 * largest);
    assert_eq!(report["mesh"]["cells"], report["mesh"]["cells_in_section"]);
    let notes = report["notes"].as_array().unwrap();
    assert!(
        notes.iter().any(|n| n
            .as_str()
            .is_some_and(|n| n.contains("mesh2d.extrude.thickness"))),
        "{notes:?}"
    );
    assert_eq!(report["quality"]["gate"], "passed");
    assert!(dir.join("out/foehncraft.vtkhdf").is_file());
    // the thickness set: the same section, the mesh as thick as asked
    std::fs::write(
        dir.join("thick.json"),
        r#"{"mesh2d": {"extrude": {"thickness": 5.0}}}"#,
    )
    .unwrap();
    let (ok, r) = kofl(
        &dir,
        &["mesh", "plate.stl", "thick", "--settings", "thick.json"],
    );
    assert!(ok, "{r}");
    assert_eq!(r["report"]["extrude"]["thickness"].as_f64(), Some(5.0));
    assert_eq!(r["report"]["mesh"]["cells"], report["mesh"]["cells"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep: `--cells quads` is the one switch for quads only (PL-17): the
/// command meshes the channel with quad layers and blocks, says so in its
/// answer with the count of the blocks and of the nodes where not four
/// cells meet, writes hexahedra only, names the method that made the mesh
/// in the evidence file, and writes the choice into settings.json (with
/// the key that asks for free quads instead) so that the same settings
/// give the same mesh again; with that key set to free the same command
/// gives free quads and says so. On a part that is meshed in 3D the
/// switch is refused by name instead of being dropped. A front end that
/// forgot to pass the flag on meshes triangles without a word, and one
/// that took the name of the method from the settings would sign a mesh
/// of free quads as a block mesh; the engine tests set the keys in the
/// settings and never run the command.
#[test]
fn quads_only_are_asked_for_with_one_switch() {
    let dir = fresh("quads");
    let (ok, r) = kofl(
        &dir,
        &["mesh", "Flue_Gas_Channel.step", "out", "--cells", "quads"],
    );
    assert!(ok, "{r}");
    assert_eq!(r["mesher"]["default"], "2d");
    let made = r["mesher"]["made"].as_str().unwrap();
    assert!(
        made.contains("quads only") && made.contains("hexahedra"),
        "{made}"
    );
    let next = r["next"].as_str().unwrap();
    assert!(
        next.contains("blocks") && next.contains("not four cells") && next.contains("mesh2d.quads"),
        "{next}"
    );
    let report = read(dir.join("out/report.json"));
    assert_eq!(report["cells"], "quads");
    assert_eq!(report["mesh"]["triangles"], 0);
    assert_eq!(report["quads"]["method"], "blocks");
    assert_eq!(report["quality"]["gate"], "passed");
    let evidence = read(dir.join("out/mesh-evidence.json")).to_string();
    assert!(
        evidence.contains("mesh2d_layers_centre_line_blocks_v1"),
        "{evidence}"
    );
    let settings = read(dir.join("out/settings.json"));
    assert_eq!(settings["mesh2d"]["cells"], "quads");
    assert_eq!(settings["mesh2d"]["quads"], "blocks");
    // the key set to free: free quads, named as such in answer and evidence
    std::fs::write(
        dir.join("free.json"),
        r#"{"mesh2d": {"cells": "quads", "quads": "free"}}"#,
    )
    .unwrap();
    let (ok, free) = kofl(
        &dir,
        &[
            "mesh",
            "Flue_Gas_Channel.step",
            "free",
            "--settings",
            "free.json",
        ],
    );
    assert!(ok, "{free}");
    let next = free["next"].as_str().unwrap();
    assert!(
        next.contains("free quads") && !next.contains("tried"),
        "{next}"
    );
    assert_eq!(
        read(dir.join("free/report.json"))["quads"]["method"],
        "free quads"
    );
    let evidence = read(dir.join("free/mesh-evidence.json")).to_string();
    assert!(
        evidence.contains("mesh2d_layers_free_quads_v1")
            && !evidence.contains("mesh2d_layers_centre_line_blocks_v1"),
        "{evidence}"
    );
    let (ok, again) = kofl(
        &dir,
        &[
            "mesh",
            "Flue_Gas_Channel.step",
            "again",
            "--settings",
            "out/settings.json",
        ],
    );
    assert!(ok, "{again}");
    assert_eq!(read(dir.join("again/report.json"))["mesh"], report["mesh"]);
    // the answer of the mixed mesh names the switch
    let (ok, r) = kofl(&dir, &["mesh", "Flue_Gas_Channel.step", "mixed"]);
    assert!(ok, "{r}");
    assert!(r["next"].as_str().unwrap().contains("--cells quads"));
    assert!(
        read(dir.join("mixed/report.json"))["mesh"]["triangles"]
            .as_u64()
            .unwrap()
            > 0
    );

    // a part that is meshed in 3D
    let (ok, e) = kofl(
        &dir,
        &[
            "mesh",
            "Flue_Gas_Channel.step",
            "in-3d",
            "--dimension",
            "3d",
            "--cells",
            "quads",
        ],
    );
    let text = e.to_string();
    assert!(
        !ok && text.contains("--cells") && text.contains("3D"),
        "{text}"
    );
    assert!(!dir.join("in-3d").exists());
    let (ok, e) = kofl(
        &dir,
        &["mesh", "Flue_Gas_Channel.step", "bad", "--cells", "squares"],
    );
    assert!(!ok && !dir.join("bad").exists(), "{e}");
}

/// Keep: on a part where a block fails, the command says what it really
/// made (PL-17): blocks, and free quads in the places where they fail,
/// with the count of the places, their share of the area, the reason and
/// the picture that shows them; the report lists the place and the
/// evidence names the method of such a mesh. An answer that knows only
/// "blocks" and "free quads" tells the engineer that the inside is filled
/// with free quads when nine tenths of it are blocks, and the tools that
/// write the answer could drop the places without any report being wrong:
/// the engine test reads the report and the files and never the answer of
/// the command, and the channel of the test above has no such place.
#[test]
fn the_answer_names_the_places_with_free_quads() {
    let dir = fresh("places");
    // a dead-end slot of 300 x 100 with a half circle at its end: the
    // rounded end has no block pattern
    let slot = format!(
        "{}/../../test-fixtures/slot-rounded-end/slot.stl",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::copy(slot, dir.join("slot.stl")).unwrap();

    let (ok, r) = kofl(&dir, &["mesh", "slot.stl", "out", "--cells", "quads"]);
    assert!(ok, "{r}");
    assert_eq!(r["mesher"]["default"], "2d");
    let made = r["mesher"]["made"].as_str().unwrap();
    assert!(
        made.contains("blocks") && made.contains("free quads where the blocks fail"),
        "{made}"
    );
    let next = r["next"].as_str().unwrap();
    assert!(
        next.contains("1 place has free quads")
            && next.contains("% of the area")
            && next.contains("out/mesh.svg")
            && next.contains("a rounded end of the region has no blocks yet")
            && !next.contains("filled with free quads")
            && !next.contains("tried first"),
        "{next}"
    );
    let report = read(dir.join("out/report.json"));
    assert_eq!(report["mesh"]["triangles"], 0);
    assert_eq!(report["quality"]["gate"], "passed");
    let quads = &report["quads"];
    assert_eq!(quads["method"], "blocks and free quads");
    assert!(quads["backup"].is_null(), "{quads}");
    assert!(quads["blocks"]["count"].as_u64().unwrap() > 0);
    let regions = quads["free_quads"]["regions"].as_array().unwrap();
    assert_eq!(regions.len(), 1, "{regions:?}");
    // the place is the rounded end and nothing else: its box starts
    // where the straight part ends, and it is a small part of the area
    let from = regions[0]["from"][0].as_f64().unwrap();
    let to = regions[0]["to"][0].as_f64().unwrap();
    assert!(from > 280.0 && to > 340.0 && to <= 350.0, "{from} {to}");
    let share = quads["free_quads"]["share_of_area"].as_f64().unwrap();
    assert!(share > 0.02 && share < 0.15, "{share}");
    assert_eq!(regions[0]["share_of_area"].as_f64(), Some(share));
    // the answer gives the share of the report
    assert!(
        next.contains(&format!("{:.1} % of the area", 100.0 * share)),
        "{next}"
    );
    let evidence = read(dir.join("out/mesh-evidence.json")).to_string();
    assert!(
        evidence.contains("mesh2d_layers_centre_line_blocks_free_quads_v1"),
        "{evidence}"
    );
    let picture = std::fs::read_to_string(dir.join("out/mesh.svg")).unwrap();
    assert!(
        picture.contains("free quads where the blocks fail"),
        "the picture has no legend for the free quads"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep: the blocks of a 2D part can be looked at before a mesh is made
/// (PL-22). `--plan` with `--cells quads` writes the picture of the
/// blocks, the file that lists them, the section and the settings, and
/// nothing of a mesh; its answer says that no mesh was written, gives the
/// count of the blocks and the cells the mesh would have, and names the
/// command that meshes these blocks. That command, with the settings of
/// the plan, writes a mesh whose `blocks.json` and `blocks.svg` are those
/// of the plan but for the other layout, and its answer points to them.
/// The plan gives the numbers of both layouts, names the better one and
/// the key that picks the other, and one word changed in its settings
/// meshes that one (PL-19, PL-22). The call is
/// estimated at no cells, a place where a block fails shows in the
/// proposal with its reason, and `--plan` without blocks to show (a mesh
/// of triangles, or free quads asked for in the settings) is refused
/// with what to do. Through the tool, the limits of a 2D answer say
/// nothing of the 3D meshers, and the answers of the plan and of the
/// mesh hold only the keys of the tool's output schema (with `blocks`,
/// `would_mesh` and `files` left out of the schema, the client of an
/// agent that checks answers refuses them, and nothing else compares an
/// answer with its schema). A front end that dropped the flag would
/// mesh at once, and one that sent a thin part with `--plan` to the 3D
/// meshers (as before) answers with the regions of mesher auto; the
/// engine test calls the proposal directly and never the command.
#[test]
fn the_blocks_are_shown_before_a_mesh_is_made() {
    let dir = fresh("plan");
    let (ok, r) = kofl(
        &dir,
        &[
            "mesh",
            "Flue_Gas_Channel.step",
            "plan",
            "--cells",
            "quads",
            "--plan",
        ],
    );
    assert!(ok, "{r}");
    assert_eq!(r["mesher"]["default"], "2d");
    let made = r["mesher"]["made"].as_str().unwrap();
    assert!(made.starts_with("plan only, no mesh"), "{made}");
    assert_eq!(r["picture"], "plan/blocks.svg");
    assert_eq!(r["blocks"]["file"], "plan/blocks.json");
    assert!(r["report"].is_null(), "a report without a mesh");
    let summary = &r["blocks"]["summary"];
    let count = summary["blocks"].as_u64().unwrap();
    assert!(count > 50, "{summary}");
    let next = r["next"].as_str().unwrap();
    assert!(
        next.contains("plan/blocks.svg")
            && next.contains(&format!("{count} blocks"))
            && next.contains("No mesh was written")
            && next.contains(
                "kofl mesh Flue_Gas_Channel.step NEW_OUTPUT_DIR --settings plan/settings.json"
            )
            && !next.contains("free quads in place of blocks"),
        "{next}"
    );
    let mut files: Vec<String> = std::fs::read_dir(dir.join("plan"))
        .unwrap()
        .map(|f| f.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    files.sort();
    assert_eq!(
        files,
        ["blocks.json", "blocks.svg", "section.json", "settings.json"]
    );
    let blocks = read(dir.join("plan/blocks.json"));
    assert_eq!(blocks["format"], "koflcraft.section-blocks");
    assert_eq!(&blocks["summary"], summary);
    assert_eq!(blocks["blocks"].as_array().unwrap().len() as u64, count);
    let settings = read(dir.join("plan/settings.json"));
    assert_eq!(settings["mesh2d"]["cells"], "quads");
    assert_eq!(settings["mesh2d"]["quads"], "blocks");
    assert!(settings.get("plan").is_none(), "the plan is no setting");
    assert_eq!(settings["mesh2d"]["layout"], "centre_lines");

    // the other layout: its numbers, the better one, and how to pick it
    let other = &r["blocks"]["alternatives"][0];
    assert_eq!(other["layout"], "cross_field");
    let blocks_of_other = other["summary"]["blocks"].as_u64().unwrap();
    assert!(blocks_of_other > 20 && blocks_of_other < count, "{other}");
    assert_eq!(r["blocks"]["better"]["layout"], "cross_field");
    assert_eq!(blocks["better"], r["blocks"]["better"]);
    assert_eq!(blocks["alternatives"], r["blocks"]["alternatives"]);
    assert!(
        next.contains(&format!("from the centre lines: {count} blocks"))
            && next.contains(&format!("from the cross field: {blocks_of_other} blocks"))
            && next.contains("The better one is the cross field: its worst cell")
            && next.contains(
                "set mesh2d.layout to \"cross_field\" in plan/settings.json and run the same command"
            ),
        "{next}"
    );
    let mut picked = settings.clone();
    picked["mesh2d"]["layout"] = "cross_field".into();
    std::fs::write(dir.join("picked.json"), picked.to_string()).unwrap();
    let (ok, field) = kofl(
        &dir,
        &[
            "mesh",
            "Flue_Gas_Channel.step",
            "field",
            "--settings",
            "picked.json",
        ],
    );
    assert!(ok, "{field}");
    assert_eq!(field["blocks"]["summary"], other["summary"]);
    assert!(
        field["mesher"]["made"]
            .as_str()
            .unwrap()
            .contains("lines of the cross field"),
        "{}",
        field["mesher"]
    );
    assert_eq!(
        read(dir.join("field/settings.json"))["mesh2d"]["layout"],
        "cross_field"
    );

    // the mesh of the plan's settings has the blocks of the plan
    let (ok, mesh) = kofl(
        &dir,
        &[
            "mesh",
            "Flue_Gas_Channel.step",
            "mesh",
            "--settings",
            "plan/settings.json",
        ],
    );
    assert!(ok, "{mesh}");
    let of_mesh = read(dir.join("mesh/blocks.json"));
    for key in blocks.as_object().unwrap().keys() {
        if key != "better" && key != "alternatives" {
            assert_eq!(blocks[key], of_mesh[key], "{key} of the mesh");
        }
    }
    assert_eq!(mesh["blocks"]["picture"], "mesh/blocks.svg");
    assert_eq!(&mesh["blocks"]["summary"], summary);
    assert!(
        mesh["next"]
            .as_str()
            .unwrap()
            .contains("mesh/blocks.svg; --plan shows them before a mesh is made"),
        "{}",
        mesh["next"]
    );
    let report = read(dir.join("mesh/report.json"));
    assert_eq!(report["quads"]["blocks"]["count"], count);
    assert_eq!(r["would_mesh"]["cells"], report["mesh"]["cells"]);
    assert_eq!(
        r["would_mesh"]["quality"]["gate"],
        report["quality"]["gate"]
    );

    // the answer lists the files of the plan folder, and both answers
    // hold only keys that the schema of the tool names: the client of an
    // agent checks an answer against it and takes no other key
    let mut listed: Vec<String> = r["files"]
        .as_array()
        .unwrap()
        .iter()
        .map(|f| f.as_str().unwrap().to_owned())
        .collect();
    listed.sort();
    assert_eq!(listed, files);
    let (ok, tools) = kofl(&dir, &["commands"]);
    assert!(ok, "{tools}");
    let schema = tools["tools"]
        .as_array()
        .unwrap()
        .iter()
        .find(|t| t["id"] == "mesh.build")
        .expect("mesh.build")["output_schema"]
        .clone();
    assert_eq!(schema["additionalProperties"], false);
    for (what, answer) in [("the plan", &r), ("the mesh", &mesh)] {
        for key in answer.as_object().unwrap().keys() {
            assert!(
                !schema["properties"][key].is_null(),
                "{what}: the key {key} is not in the output schema of mesh.build"
            );
        }
        for key in schema["required"].as_array().unwrap() {
            assert!(
                answer.get(key.as_str().unwrap()).is_some(),
                "{what}: the answer has no {key}"
            );
        }
    }

    // estimated before it runs: no mesh, no cells
    let (ok, estimate) = kofl(
        &dir,
        &[
            "--check",
            "mesh",
            "Flue_Gas_Channel.step",
            "checked",
            "--cells",
            "quads",
            "--plan",
        ],
    );
    assert!(ok, "{estimate}");
    assert_eq!(estimate["cells"], 0);
    assert!(
        estimate["cells_basis"]
            .as_str()
            .unwrap()
            .contains("no mesh"),
        "{estimate}"
    );
    assert!(!dir.join("checked").exists());

    // a place where a block fails is part of the proposal
    let slot = format!(
        "{}/../../test-fixtures/slot-rounded-end/slot.stl",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::copy(slot, dir.join("slot.stl")).unwrap();
    let (ok, r) = kofl(
        &dir,
        &[
            "mesh",
            "slot.stl",
            "slot-plan",
            "--cells",
            "quads",
            "--plan",
        ],
    );
    assert!(ok, "{r}");
    let next = r["next"].as_str().unwrap();
    assert!(
        next.contains("1 place gets free quads in place of blocks")
            && next.contains("% of the area"),
        "{next}"
    );
    let blocks = read(dir.join("slot-plan/blocks.json"));
    let free = blocks["free_quads"].as_array().unwrap();
    assert_eq!(free.len(), 1);
    assert!(free[0]["why"].as_str().unwrap().contains("rounded end"));
    assert_eq!(blocks["units"], "mm");
    assert!(!dir.join("slot-plan/report.json").exists());

    // nothing to show
    let (ok, e) = kofl(&dir, &["mesh", "Flue_Gas_Channel.step", "tri", "--plan"]);
    let text = e.to_string();
    assert!(
        !ok && text.contains("--plan shows the blocks") && text.contains("--cells quads"),
        "{text}"
    );
    assert!(!dir.join("tri").exists());
    std::fs::write(
        dir.join("free.json"),
        r#"{"mesh2d": {"cells": "quads", "quads": "free"}}"#,
    )
    .unwrap();
    let (ok, e) = kofl(
        &dir,
        &[
            "mesh",
            "Flue_Gas_Channel.step",
            "free",
            "--settings",
            "free.json",
            "--plan",
        ],
    );
    let text = e.to_string();
    assert!(
        !ok && text.contains("mesh2d.quads") && text.contains("free"),
        "{text}"
    );
    assert!(!dir.join("free").exists());

    // through the tool: the limits of the answer are those of a 2D part
    std::fs::write(
        dir.join("plan-call.json"),
        r#"{"geometry": "Flue_Gas_Channel.step", "output": "called", "cells": "quads", "plan": true}"#,
    )
    .unwrap();
    std::fs::write(
        dir.join("mesh-call.json"),
        r#"{"geometry": "Flue_Gas_Channel.step", "output": "called-mesh", "cells": "quads"}"#,
    )
    .unwrap();
    for (input, plan) in [("plan-call.json", true), ("mesh-call.json", false)] {
        let (ok, envelope) = kofl(&dir, &["call", "mesh.build", "--input", input]);
        assert!(ok, "{envelope}");
        let limits = envelope["limitations"].to_string();
        assert!(
            !limits.contains("polyhedral") && !limits.contains("elbow"),
            "{limits}"
        );
        assert_eq!(limits.contains("no mesh was written"), plan, "{limits}");
        assert_eq!(limits.contains("flow accuracy"), !plan, "{limits}");
        assert_eq!(limits.contains("not confirmed"), !plan, "{limits}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep: `kofl mesh` on a disc needs no layout (the maintainer's choice,
/// 2026-12-29): the plan shows the O-grid of the cross field and says that
/// the centre lines give none, `settings.json` holds the layout that was
/// laid, and with it the mesh has the blocks of the plan; the mesh without
/// a plan says why its layout is not the usual one. The engine tests do not
/// write `settings.json`: with the default in it the mesh of a plan would
/// be free quads. The section, with the numbers of the last digit, is the
/// same in every run: read in the order of a hash map it was not, and the
/// mesh of a plan differed from the plan in the tenth digit.
#[test]
fn a_disc_is_meshed_in_blocks_without_a_setting() {
    let dir = fresh("disc");
    let n = 48;
    let at = |k: usize, z: f64| {
        let a = std::f64::consts::TAU * (k % n) as f64 / n as f64;
        [10.0 * a.cos(), 10.0 * a.sin(), z]
    };
    let mut stl = "solid part\n".to_owned();
    let mut facet = |t: [[f64; 3]; 3]| {
        stl += "facet normal 0 0 0\nouter loop\n";
        for v in t {
            stl += &format!("vertex {} {} {}\n", v[0], v[1], v[2]);
        }
        stl += "endloop\nendfacet\n";
    };
    for k in 0..n {
        let (a, b, c, d) = (at(k, 0.0), at(k + 1, 0.0), at(k + 1, 1.0), at(k, 1.0));
        facet([a, b, c]);
        facet([a, c, d]);
        facet([[0.0, 0.0, 0.0], b, a]);
        facet([[0.0, 0.0, 1.0], d, c]);
    }
    stl += "endsolid part\n";
    std::fs::write(dir.join("disc.stl"), stl).unwrap();

    let coarse = ["--cells", "quads", "--level", "coarse"];
    let run = |args: &[&str]| {
        let (ok, answer) = kofl(&dir, args);
        assert!(ok, "{answer}");
        answer
    };
    let plan = run(&[&["mesh", "disc.stl", "plan"], &coarse[..], &["--plan"]].concat());
    let next = plan["next"].as_str().unwrap();
    assert!(
        next.contains("laid from the cross field; the centre lines give no layout for this part"),
        "{next}"
    );
    assert_eq!(plan["blocks"]["summary"]["blocks"], 5);
    let layout = |of: &str| read(dir.join(of))["mesh2d"]["layout"].clone();
    assert_eq!(layout("plan/settings.json"), "cross_field");

    let of_plan = run(&[
        "mesh",
        "disc.stl",
        "of-plan",
        "--settings",
        "plan/settings.json",
    ]);
    let at_once = run(&[&["mesh", "disc.stl", "at-once"], &coarse[..]].concat());
    assert_eq!(layout("at-once/settings.json"), "cross_field");
    let section = |of: &str| std::fs::read(dir.join(of).join("section.json")).unwrap();
    for of in ["of-plan", "at-once"] {
        assert!(section(of) == section("plan"), "{of}: another section");
    }
    assert_eq!(of_plan["blocks"]["summary"], plan["blocks"]["summary"]);
    assert_eq!(at_once["blocks"]["summary"], plan["blocks"]["summary"]);
    let says = "The centre lines, taken unless mesh2d.layout says otherwise, give no block";
    assert!(at_once["next"].as_str().unwrap().contains(says));
    assert!(!of_plan["next"].as_str().unwrap().contains(says));
}

/// Keep: single blocks are changed by hand and the mesh follows (PL-23).
/// `kofl section set-blocks` reads the blocks file of a plan, sets the
/// cells of one block and writes a new plan with the change in the answer,
/// the blocks that changed along named; the plan it was made from stays as
/// it is. `kofl mesh` with the new file as the geometry meshes these
/// counts, takes the sizes from the settings beside it and says in the
/// evidence that the blocks were given. A second change keeps the first.
/// The number of every block is in the picture.
/// A block that is not there, an odd way to write the cells, a file
/// without its settings, and a change that would cost a block its quality
/// are refused in words, and nothing is written.
/// Breaks when: the file is written and not read, the cells set by hand
/// are not written into the new file, or a change that gives a block up
/// for free quads is written as if it had been made.
#[test]
fn the_cells_of_a_block_are_set_by_hand() {
    let dir = fresh("set-blocks");
    let part = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../test-fixtures/flue-gas-channel/Flue_Gas_Channel.step");
    std::fs::copy(part, dir.join("channel.step")).unwrap();
    let run = |args: &[&str]| -> Value {
        let (ok, r) = kofl(&dir, args);
        assert!(ok, "{args:?}: {r}");
        r
    };
    run(&[
        "mesh",
        "channel.step",
        "plan",
        "--cells",
        "quads",
        "--level",
        "coarse",
        "--plan",
    ]);
    let before = std::fs::read(dir.join("plan/blocks.json")).unwrap();
    let plan = read(dir.join("plan/blocks.json"));
    assert_eq!(plan["state"], "proposal");
    let cells = |file: &Value, block: usize| -> [u64; 2] {
        let c = &file["blocks"][block - 1]["cells"];
        [c[0].as_u64().unwrap(), c[1].as_u64().unwrap()]
    };
    // the long block of the inlet leg and the one below it
    let [along, across] = cells(&plan, 4);
    let more = along + 8;
    let r = run(&[
        "section",
        "set-blocks",
        "plan/blocks.json",
        "one",
        "--cells",
        &format!("4={}x{across}", more - 1),
    ]);
    let changed: Vec<u64> = r["changed"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c["block"].as_u64().unwrap())
        .collect();
    assert_eq!(changed, [4, 5], "{r}");
    let next = r["next"].as_str().unwrap();
    assert!(next.contains("Block 5 changed along"), "{next}");
    assert!(
        next.contains(&format!("Block 4 gets {more} cells")),
        "{next}"
    );
    assert!(next.contains("kofl mesh one/blocks.json"), "{next}");
    assert_eq!(before, std::fs::read(dir.join("plan/blocks.json")).unwrap());
    let one = read(dir.join("one/blocks.json"));
    assert_eq!(one["state"], "changed");
    assert_eq!(cells(&one, 4), [more, across]);
    assert_eq!(one["blocks"][3]["by_hand"], serde_json::json!([more, null]));
    let picture = std::fs::read_to_string(dir.join("one/blocks.svg")).unwrap();
    assert!(picture.contains(&format!(">4: {more}×{across}</text>")));
    for block in 1..=one["blocks"].as_array().unwrap().len() {
        assert!(
            picture.contains(&format!(">{block}: "))
                || picture.contains(&format!(">{block}</text>")),
            "block {block} has no number"
        );
    }

    let mesh = run(&["mesh", "one/blocks.json", "mesh"]);
    let made = read(dir.join("mesh/blocks.json"));
    for block in 1..=one["blocks"].as_array().unwrap().len() {
        assert_eq!(cells(&made, block), cells(&one, block), "block {block}");
    }
    assert_eq!(mesh["blocks"]["summary"]["cells"], r["would_mesh"]["cells"]);
    let evidence = std::fs::read_to_string(dir.join("mesh/mesh-evidence.json")).unwrap();
    assert!(evidence.contains("mesh2d_layers_given_blocks_v1"));

    let [first, second] = cells(&one, 1);
    run(&[
        "section",
        "set-blocks",
        "one/blocks.json",
        "two",
        "--cells",
        &format!("1={}x{second}", first + 4),
    ]);
    let two = read(dir.join("two/blocks.json"));
    assert_eq!(cells(&two, 1), [first + 4, second]);
    assert_eq!(cells(&two, 4), [more, across]);

    let refused = |from: &str, change: &str, says: &str| {
        let (ok, e) = kofl(
            &dir,
            &["section", "set-blocks", from, "refused", "--cells", change],
        );
        assert!(!ok && e.to_string().contains(says), "{change}: {e}");
        assert!(!dir.join("refused").exists(), "{change}");
    };
    refused("plan/blocks.json", "99=4x4", "1 to 75");
    refused("plan/blocks.json", "4=40", "NUMBER=ALONGxACROSS");
    refused("plan/section.json", "4=40x4", "not a file of 2D blocks");
    refused("plan/blocks.json", "4=2x4", "get free quads");
    std::fs::create_dir(dir.join("alone")).unwrap();
    std::fs::write(dir.join("alone/blocks.json"), &before).unwrap();
    refused("alone/blocks.json", "4=40x4", "--settings");
}

/// Keep: `--move` moves a corner by a distance from where the picture
/// shows it (PL-23): one inside lies there in the plan and in the mesh of
/// it, also after another change; one on a wall slides, and the answer
/// says where it went; what cannot be done is refused with the reason and
/// nothing is written.
/// Breaks when: the distance is taken from where the blocks are laid and
/// not from where the picture shows the corner, or the file does not say
/// that the corner is held.
#[test]
fn a_corner_of_a_block_is_moved_by_hand() {
    let dir = fresh("move-corner");
    let part = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../test-fixtures/flue-gas-channel/Flue_Gas_Channel.step");
    std::fs::copy(part, dir.join("channel.step")).unwrap();
    let run = |args: &[&str]| -> Value {
        let (ok, r) = kofl(&dir, args);
        assert!(ok, "{args:?}: {r}");
        r
    };
    run(&[
        "mesh",
        "channel.step",
        "plan",
        "--cells",
        "quads",
        "--level",
        "coarse",
        "--plan",
    ]);
    let place = |file: &str, corner: usize| -> [f64; 2] {
        let file = read(dir.join(file).join("blocks.json"));
        let c = &file["corners"][corner - 1];
        assert_eq!(c["number"], corner);
        [c["at"][0].as_f64().unwrap(), c["at"][1].as_f64().unwrap()]
    };
    let near = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).hypot(a[1] - b[1]) < 1e-9;
    // 28 where five blocks meet below the first vane, 11 on the outer
    // wall of the bend
    let (inner, wall) = (place("plan", 28), place("plan", 11));
    let r = run(&[
        "section",
        "set-blocks",
        "plan/blocks.json",
        "one",
        "--move",
        "28=-0.01,0.005",
        "--move",
        "11=0.02,0",
    ]);
    let to = [inner[0] - 0.01, inner[1] + 0.005];
    assert!(near(place("one", 28), to));
    let slid = place("one", 11);
    assert!(
        slid[0] > wall[0] + 0.01 && slid[1] < wall[1] - 1e-3,
        "{slid:?}"
    );
    assert_eq!(r["changed"], serde_json::json!([]));
    assert_eq!(r["moved"][0]["corner"], 28);
    assert_eq!(r["moved"][1]["to"], serde_json::json!(slid));
    let next = r["next"].as_str().unwrap();
    assert!(next.contains("Corner 11 lies on a wall"), "{next}");
    let one = read(dir.join("one/blocks.json"));
    assert_eq!(one["corners"][27]["held"], true);
    assert_eq!(one["corners"][10]["held"], false);

    run(&[
        "section",
        "set-blocks",
        "one/blocks.json",
        "two",
        "--cells",
        "4=40x4",
    ]);
    run(&["mesh", "two/blocks.json", "mesh"]);
    assert!(near(place("mesh", 28), to));

    let refused = |change: &str, says: &str| {
        let (ok, e) = kofl(
            &dir,
            &[
                "section",
                "set-blocks",
                "plan/blocks.json",
                "refused",
                "--move",
                change,
            ],
        );
        assert!(!ok && e.to_string().contains(says), "{change}: {e}");
        assert!(!dir.join("refused").exists(), "{change}");
    };
    refused("28=0.05", "NUMBER=X,Y");
    refused("999=0,0.01", "1 to 124");
    refused("28=0.05,0", "get free quads");
    refused("5=0.7,0", "would pass corner 11");
}

/// Keep: `--split` cuts a block in two and `--delete` takes one out
/// (PL-23), all numbers those of the picture the command starts from; the
/// answer names the parts, the mesh of the file has the same blocks and
/// free quads, and what cannot be done is refused with nothing written.
/// Breaks when: a block is deleted before another is split (the numbers
/// have moved then), or the line runs along the text for `across`.
#[test]
fn a_block_is_split_and_one_deleted_by_hand() {
    let dir = fresh("split-delete");
    let part = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../test-fixtures/flue-gas-channel/Flue_Gas_Channel.step");
    std::fs::copy(part, dir.join("channel.step")).unwrap();
    let run = |args: &[&str]| -> Value {
        let (ok, r) = kofl(&dir, args);
        assert!(ok, "{args:?}: {r}");
        r
    };
    run(&[
        "mesh",
        "channel.step",
        "plan",
        "--cells",
        "quads",
        "--level",
        "coarse",
        "--plan",
    ]);
    let set = |from: &str, to: &str, flags: &[&str]| -> (bool, Value) {
        let mut args = vec!["section", "set-blocks", from, to];
        args.extend(flags);
        kofl(&dir, &args)
    };
    let plan = read(dir.join("plan/blocks.json"));
    let cells = |file: &Value, block: usize| file["blocks"][block - 1]["cells"].clone();
    let (ok, r) = set(
        "plan/blocks.json",
        "one",
        &[
            "--delete",
            "14",
            "--split",
            "4=across:0.25",
            "--split",
            "15=along",
        ],
    );
    assert!(ok, "{r}");
    let one = read(dir.join("one/blocks.json"));
    // 4 keeps its number, 15 moves up for 14, the two new ones are last
    let was = cells(&plan, 4);
    let (first, second) = (cells(&one, 4), cells(&one, 75));
    let number = |v: &Value| v.as_u64().unwrap();
    assert_eq!(number(&first[0]) + number(&second[0]), number(&was[0]));
    assert!(number(&first[0]) < number(&second[0]));
    assert_eq!([&first[1], &second[1]], [&was[1]; 2]);
    let was = cells(&plan, 15);
    assert_eq!([&cells(&one, 14)[0], &cells(&one, 76)[0]], [&was[0]; 2]);
    assert_eq!(
        number(&cells(&one, 14)[1]) + number(&cells(&one, 76)[1]),
        number(&was[1])
    );
    assert_eq!(cells(&one, 15), cells(&plan, 16));
    assert_eq!(r["split"][1]["block"], 15);
    assert_eq!(r["split"][1]["into"][0]["block"], 14);
    assert_eq!(r["split"][1]["into"][1]["block"], 76);
    assert_eq!(r["deleted"], serde_json::json!([14]));
    assert_eq!(r["changed"], serde_json::json!([]));
    assert_eq!(r["blocks"]["summary"]["free_quads"]["places"], 1);
    let next = r["next"].as_str().unwrap();
    assert!(next.contains("Block 4 is now blocks 4 and 75"), "{next}");
    assert!(next.contains("have new numbers"), "{next}");

    let mesh = run(&["mesh", "one/blocks.json", "mesh"]);
    assert_eq!(mesh["blocks"]["summary"]["cells"], r["would_mesh"]["cells"]);
    assert_eq!(mesh["blocks"]["summary"]["blocks"], 76);

    // a part held at the cells it has, the other one finer
    let part = |b: &Value, more: u64| format!("{}x{}", number(&b[0]) + more, b[1]);
    let (held, finer) = (
        format!("4={}", part(&first, 0)),
        format!("75={}", part(&second, 8)),
    );
    let (ok, r) = set(
        "one/blocks.json",
        "two",
        &["--cells", &held, "--cells", &finer],
    );
    assert!(ok, "{r}");
    let two = read(dir.join("two/blocks.json"));
    assert_eq!(cells(&two, 4), first);
    assert_eq!(number(&cells(&two, 75)[0]), number(&second[0]) + 8);

    // through the row: block 5 below 4 is cut too, and nothing else
    let (ok, r) = set("plan/blocks.json", "row", &["--split-row", "4=across"]);
    assert!(ok, "{r}");
    let cut: Vec<&Value> = r["split"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| &s["block"])
        .collect();
    assert_eq!(cut, [4, 5]);
    assert_eq!(r["blocks"]["summary"]["blocks"], 77);

    for (flags, says) in [
        (["--split", "21=across"], "set 4 or more"),
        (["--split", "4=diagonal"], "NUMBER=across"),
        (["--split", "4=across:1.5"], "between 0 and 1"),
        (["--split", "99=across"], "1 to 75"),
        (["--delete", "four"], "number of a block"),
        (["--delete", "99"], "1 to 75"),
    ] {
        let (ok, e) = set("plan/blocks.json", "refused", &flags);
        assert!(!ok && e.to_string().contains(says), "{flags:?}: {e}");
        assert!(!dir.join("refused").exists(), "{flags:?}");
    }
    let (ok, e) = set(
        "plan/blocks.json",
        "refused",
        &["--split", "4=across", "--delete", "4"],
    );
    assert!(!ok && e.to_string().contains("twice"), "{e}");
}
