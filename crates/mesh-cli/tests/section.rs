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
