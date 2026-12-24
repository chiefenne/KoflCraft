//! The flow space of CAD parts end to end (FS-09 to FS-16, FS-18): the four
//! commands a person types, through the `kofl` binary, on two of the parts
//! of `test-fixtures/flow-parts` and an assembly of
//! `test-fixtures/flow-assemblies`.

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

struct Work(PathBuf);

impl Work {
    fn with(part: &str) -> Self {
        Self::of("flow-parts", part)
    }

    fn of(folder: &str, part: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("kofl-flow-{part}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fixture = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../test-fixtures")
            .join(folder)
            .join(format!("{part}.step"));
        std::fs::copy(fixture, dir.join("part.step")).unwrap();
        Self(dir)
    }

    fn kofl(&self, args: &[&str]) -> (bool, Value) {
        let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
            .current_dir(&self.0)
            .env_remove("KOFL_JOURNAL")
            .args(args)
            .output()
            .unwrap();
        let text = if out.stdout.is_empty() {
            out.stderr
        } else {
            out.stdout
        };
        (
            out.status.success(),
            serde_json::from_slice(&text).unwrap_or(Value::Null),
        )
    }

    fn run(&self, args: &[&str]) -> Value {
        let (ok, v) = self.kofl(args);
        assert!(ok, "{args:?}: {v}");
        v
    }

    fn refused(&self, args: &[&str]) -> String {
        let (ok, v) = self.kofl(args);
        assert!(!ok, "{args:?}: {v}");
        v["error"]["message"].as_str().unwrap().to_string()
    }

    fn edit(&self, from: &str, to: &str) {
        let file = self.0.join("part.flow.toml");
        let text = std::fs::read_to_string(&file).unwrap();
        assert!(text.contains(from), "{text}");
        std::fs::write(&file, text.replacen(from, to, 1)).unwrap();
    }
}

impl Drop for Work {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Keep rule (FS-09 to FS-14, FS-18). Invariant: find, propose, check and mesh
/// carry one part drawn as metal to a mesh of its flow with three openings:
/// four bolt holes and a screw hole are told apart, the names written in
/// the file are the mesh's patches, the wall lies on the exact CAD faces
/// within the chord tolerance, and volume and port areas are the exact ones
/// within the mesh's own limit; the FoehnCraft starter case names the same
/// patches. Breaks when the mesher takes the start
/// mesh's polygons for the truth (its caps are 1.1 % too small), loses a
/// CAD edge at an opening (needles, then a failed recovery), or the file is
/// read at another resolution than the one it asks for. The crates' tests
/// never mesh a flow space.
#[test]
fn a_valve_body_drawn_as_metal_is_meshed_for_its_flow() {
    let work = Work::with("valve_body");
    let found = work.run(&["flow", "find", "part.step"]);
    let ranks: Vec<&str> = found["openings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|o| o["rank"].as_str().unwrap())
        .collect();
    let count = |r: &str| ranks.iter().filter(|x| **x == r).count();
    // the four bolt holes go through, the screw hole does not
    assert_eq!((count("likely"), count("unlikely")), (3, 9), "{ranks:?}");
    work.run(&["flow", "propose", "part.step", "part.flow.toml"]);
    work.edit("name = \"outlet\"", "name = \"branch\"");
    let check = work.run(&["flow", "check", "part.flow.toml"]);
    let volume = check["volume"].as_f64().unwrap();
    assert!((volume / 13664.830728e-9 - 1.0).abs() < 1e-4, "{volume}");
    let out = work.run(&["mesh", "part.flow.toml", "mesh", "--level", "coarse"]);
    let report = &out["report"];
    let mesh = report["volume"].as_f64().unwrap();
    assert!((mesh / volume - 1.0).abs() < 2e-3, "{mesh} vs {volume}");
    let deviation = &report["scaffold"]["wall_deviation"];
    assert_eq!(deviation["measured_against"], "the exact STEP faces");
    let tolerance = report["scaffold"]["build"]["settings"]["tolerance"]
        .as_f64()
        .unwrap();
    let to_faces = deviation["max_scaffold_to_stl"].as_f64().unwrap();
    assert!(to_faces <= 1.01 * tolerance, "{to_faces} vs {tolerance}");
    let disc = std::f64::consts::PI * 0.008 * 0.008;
    let mut names = Vec::new();
    for p in report["patches"].as_array().unwrap() {
        let name = p["name"].as_str().unwrap();
        names.push(name);
        if name != "wall" {
            let a = p["area"].as_f64().unwrap();
            assert!((a / disc - 1.0).abs() < 2e-3, "{name}: {a} vs {disc}");
        }
    }
    names.sort_unstable();
    assert_eq!(names, ["branch", "inlet", "outlet_2", "wall"]);
    // the starter case for FoehnCraft has the same names, from the same file
    std::fs::write(
        work.0.join("case.json"),
        r#"{"surface": "part.flow.toml", "output": "case.toml", "mesh": "mesh/foehncraft.vtkhdf"}"#,
    )
    .unwrap();
    let case = work.run(&["call", "bc.skeleton", "--input", "case.json"]);
    let kinds: Vec<String> = case["result"]["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| format!("{} {}", p["name"], p["foehncraft_type"]).replace('"', ""))
        .collect();
    assert_eq!(
        kinds,
        [
            "inlet velocity-inlet",
            "branch static-pressure-outlet",
            "outlet_2 static-pressure-outlet",
            "wall wall"
        ]
    );
}

/// Keep rule (FS-13, FS-14). Invariant: a port cut into a round wall is no flat
/// opening, and the refusal says what to do; with the duct it asks for the
/// same part is a closed space whose opening lies in one plane, moved out
/// by the duct's length. Breaks when the refusal comes as a failed cell
/// check after minutes, or a duct ends in a copy of the curved mouth. The
/// file's own tests cannot know what the mesher refuses.
#[test]
fn a_part_with_a_short_side_port_needs_a_duct() {
    let work = Work::with("side_port");
    let proposed = work.run(&["flow", "propose", "part.step", "part.flow.toml"]);
    assert!(proposed["problem"].is_null(), "{proposed}");
    let refused = work.refused(&["mesh", "part.flow.toml", "mesh", "--level", "coarse"]);
    assert!(refused.contains("extend_mm"), "{refused}");
    let found = work.run(&["flow", "find", "part.step"]);
    let port = found["openings"]
        .as_array()
        .unwrap()
        .iter()
        .position(|o| o["flat"] == false)
        .unwrap();
    let file = work.0.join("part.flow.toml");
    let text = std::fs::read_to_string(&file).unwrap();
    let mut n = 0;
    let text: Vec<String> = text
        .lines()
        .map(|l| {
            if l.starts_with("extend_mm") {
                n += 1;
                if n == port + 1 {
                    return "extend_mm = 12.0".into();
                }
            }
            l.to_string()
        })
        .collect();
    std::fs::write(&file, text.join("\n")).unwrap();
    let checked = work.run(&[
        "--check",
        "mesh",
        "part.flow.toml",
        "mesh",
        "--level",
        "coarse",
    ]);
    assert!(checked["error"].is_null(), "{checked}");
    let after = work.run(&["flow", "check", "part.flow.toml"]);
    assert!(
        after["volume"].as_f64().unwrap() > 25229.9e-9 + 0.9 * 0.012 * 1.13e-4,
        "{after}"
    );
}

/// Keep rule (FS-15, FS-16; card 9). Invariant: a tank with a pipe in two
/// halves through it and a block that floats in it, all with play of
/// 0.1 mm, is proposed as two spaces; no mesh is made before every gap is
/// decided or while nobody has said which of the two is meant; then each is
/// meshed by its name, with a wall patch per part and the CAD kernel's
/// volume, the floating block taken off the one it is in. Breaks when a gap
/// is closed in silence, both fluids end in one mesh, or the inside of the
/// block is meshed as fluid. The crates' tests see the spaces and never mesh
/// one with a body in it. The proposed file holds the table of regions
/// (MD-26): the tank's wall of 5 mm and the pipes of 1 mm are thin, the
/// float is compact, both spaces are fluids with layers, and a file with
/// the table still meshes. Of the thin ones only the pipes can be swept
/// (MD-24): the tank is five walls in one body and keeps polyhedral
/// cells, with the wall that is in the way named. Breaks when the
/// proposal leaves the table out, measures a part with the faces of
/// another, calls a small block thin, or promises swept prisms for a
/// body that has no single direction to sweep along.
#[test]
fn tank_and_pipe_of_an_assembly_are_meshed_one_by_one() {
    let work = Work::of("flow-assemblies", "loose_pipe");
    let proposed = work.run(&["flow", "propose", "part.step", "part.flow.toml"]);
    assert!(proposed["problem"].is_null(), "{proposed}");
    let rows: Vec<(&str, &str, f64)> = (proposed["solids"].as_array().unwrap().iter())
        .map(|s| {
            (
                s["name"].as_str().unwrap(),
                s["mesher"].as_str().unwrap(),
                (s["thickness"].as_f64().unwrap() * 1e4).round() / 10.0,
            )
        })
        .collect();
    assert_eq!(
        rows,
        [
            ("tank", "polyhedral", 5.0),
            ("pipe_left", "thin_prisms", 1.0),
            ("pipe_right", "thin_prisms", 1.0),
            ("float", "polyhedral", 4.0),
        ]
    );
    let note = proposed["solids"][3]["note"].as_str().unwrap();
    assert!(note.starts_with("A compact solid"), "{note}");
    let note = proposed["solids"][0]["note"].as_str().unwrap();
    assert!(
        note.starts_with("A thin solid that cannot be swept")
            && note.contains("As a plate 5.00 mm thick it cannot be swept: CAD face"),
        "{note}"
    );
    let note = proposed["solids"][1]["note"].as_str().unwrap();
    assert!(
        note.ends_with("swept from the bore to the outside."),
        "{note}"
    );
    let refused = work.refused(&["mesh", "part.flow.toml", "mesh", "--space", "fluid_1"]);
    assert!(refused.contains("3 gaps between parts"), "{refused}");
    assert!(
        refused.contains("between tank and pipe_left at (2.5, 20, 20) mm, 0.1 mm wide"),
        "{refused}"
    );
    for _ in 0..3 {
        work.edit("state = \"ask\"", "state = \"close\"");
    }
    work.edit("material = \"\"", "material = \"steel\"");
    let check = work.run(&["flow", "check", "part.flow.toml"]);
    assert_eq!(check["gaps_to_decide"], serde_json::json!([]), "{check}");
    assert_eq!(check["solids"][0]["material"], "steel");
    assert_eq!(check["solids"][0]["mesher"], "polyhedral");
    assert_eq!(check["solids"][1]["mesher"], "thin_prisms");
    let fluids: Vec<(&str, &str)> = (check["fluids"].as_array().unwrap().iter())
        .map(|f| (f["name"].as_str().unwrap(), f["mesher"].as_str().unwrap()))
        .collect();
    assert_eq!(
        fluids,
        [
            ("fluid_1", "polyhedral_layers"),
            ("fluid_2", "polyhedral_layers")
        ]
    );
    let refused = work.refused(&["mesh", "part.flow.toml", "mesh"]);
    assert!(refused.contains("--space fluid_1"), "{refused}");
    let refused = work.refused(&["mesh", "part.step", "mesh", "--space", "fluid_1"]);
    assert!(refused.contains("flow space file"), "{refused}");
    // the CAD kernel's volumes (mm3, `make.py`)
    let both = [
        (
            "fluid_1",
            57604.867681,
            &[
                "float_wall",
                "pipe_left_wall",
                "pipe_right_wall",
                "tank_wall",
            ][..],
        ),
        (
            "fluid_2",
            4021.238597,
            &["pipe_left_wall", "pipe_right_wall"][..],
        ),
    ];
    std::thread::scope(|s| {
        for (space, volume, walls) in both {
            let work = &work;
            s.spawn(move || {
                let args = ["mesh", "part.flow.toml", space, "--space", space];
                let out = work.run(&[&args[..], &["--level", "coarse"]].concat());
                let report = &out["report"];
                let mesh = report["volume"].as_f64().unwrap() * 1e9;
                assert!((mesh / volume - 1.0).abs() < 2e-3, "{mesh} vs {volume}");
                let mut names: Vec<&str> = (report["patches"].as_array().unwrap().iter())
                    .map(|p| p["name"].as_str().unwrap())
                    .filter(|n| n.ends_with("_wall"))
                    .collect();
                names.sort_unstable();
                assert_eq!(names, walls);
            });
        }
    });
    // the starter case of one of them
    std::fs::write(
        work.0.join("case.json"),
        r#"{"surface": "part.flow.toml", "space": "fluid_2", "output": "case.toml"}"#,
    )
    .unwrap();
    let case = work.run(&["call", "bc.skeleton", "--input", "case.json"]);
    let names: Vec<&str> = (case["result"]["patches"].as_array().unwrap().iter())
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert_eq!(names.len(), 4, "{names:?}");
    assert!(names.contains(&"fluid_2_inlet"), "{names:?}");
}
