//! The flow space of CAD parts end to end (FS-09 to FS-16, FS-18): the four
//! commands a person types, through the `kofl` binary, on two of the parts
//! of `test-fixtures/flow-parts` and an assembly of
//! `test-fixtures/flow-assemblies`.

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::{Value, json};

struct Work(PathBuf);

impl Work {
    fn with(part: &str) -> Self {
        Self::of("flow-parts", part)
    }

    fn of(folder: &str, part: &str) -> Self {
        Self::named(folder, part, part)
    }

    /// [`Self::of`] in a folder of its own, for a second test on one part.
    fn named(folder: &str, part: &str, name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("kofl-flow-{name}-{}", std::process::id()));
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
/// decided; then each is meshed by its name, with a wall patch per part
/// and the CAD kernel's volume, the floating block taken off the one it
/// is in, and with no space named both are zones of one mesh with the
/// two volumes together. Breaks when a gap is closed in silence, the two
/// fluids end in one zone, or the inside of the block is meshed as fluid. The crates' tests see the spaces and never mesh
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
        // with no space named, both are zones of one mesh (MD-08): they
        // touch nowhere, the pipe between them is left out
        let all = &work;
        s.spawn(move || {
            let out = all.run(&["mesh", "part.flow.toml", "all", "--level", "coarse"]);
            let report = &out["report"];
            let mut names: Vec<&str> = (report["domains"]["regions"].as_array().unwrap().iter())
                .map(|r| r["name"].as_str().unwrap())
                .collect();
            names.sort_unstable();
            assert_eq!(names, ["fluid_1", "fluid_2"]);
            assert_eq!(report["domains"]["groups"].as_array().unwrap().len(), 2);
            let mesh = report["volume"].as_f64().unwrap() * 1e9;
            let volume = 57604.867681 + 4021.238597;
            assert!((mesh / volume - 1.0).abs() < 2e-3, "{mesh} vs {volume}");
        });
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

/// Keep rule (MD-06, MD-08, FS-16). Invariant: the spaces of a flow space
/// file that touch nowhere are meshed in one mesh. Two tubes with their
/// own fluids through one block: with every part left out the mesh is
/// the two fluids, each a zone with its volume, its inlet and its outlet,
/// and the walls named after the parts; `--space` still gives one of them
/// alone. The report lists the groups and the answer names them. Breaks
/// when several spaces are refused again ("one mesh holds one of them"),
/// or when a fluid that touches no other region gets no cells or the
/// cells of the other. No other test meshes regions that no contact
/// names.
#[test]
fn fluids_that_touch_nowhere_are_meshed_in_one_mesh() {
    use std::f64::consts::PI;
    let work = Work::of("step-assemblies", "two_tubes_in_block");
    work.run(&["flow", "propose", "part.step", "part.flow.toml"]);
    let regions = |out: &Value| -> Vec<(String, String)> {
        (out["report"]["domains"]["regions"].as_array())
            .map(|list| {
                (list.iter())
                    .map(|r| {
                        assert!(r["cells"].as_u64().unwrap() > 0, "{r}");
                        let text = |k: &str| r[k].as_str().unwrap().to_string();
                        (text("name"), text("kind"))
                    })
                    .collect()
            })
            .unwrap_or_default()
    };
    let named = |list: &[(&str, &str)]| -> Vec<(String, String)> {
        (list.iter())
            .map(|(n, k)| (n.to_string(), k.to_string()))
            .collect()
    };
    let with = |out: &Value, role: &str| {
        (out["report"]["patches"].as_array().unwrap().iter())
            .filter(|p| p["role"] == role)
            .count()
    };
    // millimetres: a bore of 6 mm radius, 40 mm long
    let bore = 1440.0 * PI * 1e-9;
    let volume = |out: &Value| out["report"]["volume"].as_f64().unwrap();
    // every part left out: the two fluids
    let two = work.run(&["mesh", "part.flow.toml", "two"]);
    assert_eq!(regions(&two), named(&[("hot", "fluid"), ("cold", "fluid")]));
    assert_eq!(
        two["report"]["domains"]["groups"],
        json!([["hot"], ["cold"]])
    );
    assert_eq!((with(&two, "inlet"), with(&two, "outlet")), (2, 2));
    assert!(
        (volume(&two) / (2.0 * bore) - 1.0).abs() < 2e-3,
        "{}",
        volume(&two)
    );
    let next = two["next"].as_str().unwrap();
    assert!(
        next.starts_with("The mesh holds 2 groups of regions that touch nowhere: (hot), (cold)."),
        "{next}"
    );
    // one of them alone, as before
    let hot = work.run(&["mesh", "part.flow.toml", "hot", "--space", "hot"]);
    assert!(regions(&hot).is_empty(), "{:?}", regions(&hot));
    assert!((volume(&hot) / bore - 1.0).abs() < 2e-3, "{}", volume(&hot));
    assert!(hot["next"].as_str().unwrap().starts_with("Open "), "{hot}");
}

/// Keep rule (MD-06, MD-08, FS-16). Invariant: regions in groups that
/// touch nowhere because the part between them is left out are meshed in
/// one mesh: the two tube walls of two tubes through one block switched
/// on, the block left out, give four zones in two groups of a wall and
/// its fluid, with one contact in each. Breaks when such regions are
/// refused again ("the regions do not hang together"), or when the
/// boundary of the mesh must be one closed shell. The test above has
/// groups of one region only, which no contact names.
#[test]
fn groups_with_a_part_left_out_between_them_are_meshed_in_one_mesh() {
    let work = Work::named("step-assemblies", "two_tubes_in_block", "two-tubes-groups");
    work.run(&["flow", "propose", "part.step", "part.flow.toml"]);
    for tube in ["tube_hot", "tube_cold"] {
        work.edit(
            &format!("name = \"{tube}\"\nkind = \"solid\"\nmaterial = \"\"\nmeshed = false"),
            &format!("name = \"{tube}\"\nkind = \"solid\"\nmaterial = \"\"\nmeshed = true"),
        );
    }
    let four = work.run(&["mesh", "part.flow.toml", "four"]);
    let domains = &four["report"]["domains"];
    let names: Vec<(&str, &str)> = (domains["regions"].as_array().unwrap().iter())
        .map(|r| {
            assert!(r["cells"].as_u64().unwrap() > 0, "{r}");
            (r["name"].as_str().unwrap(), r["kind"].as_str().unwrap())
        })
        .collect();
    assert_eq!(
        names,
        [
            ("tube_hot", "solid"),
            ("tube_cold", "solid"),
            ("hot", "fluid"),
            ("cold", "fluid")
        ]
    );
    assert_eq!(
        domains["groups"],
        json!([["tube_hot", "hot"], ["tube_cold", "cold"]])
    );
    assert_eq!(domains["contacts"].as_array().unwrap().len(), 2);
}

/// Keep rule (MD-06, MD-26, FS-16). Invariant: the table of regions in the
/// flow space file decides what `kofl mesh` builds. A proposal leaves every
/// solid out (`meshed = false`) and the mesh is the fluid alone; a row
/// switched on makes that part a region of the same mesh, with the kind,
/// the material and the mesher of its row, and the parts still left out
/// stay walls of the fluid under the names the file gives them;
/// `--solids` switches all on at once. Openings keep the names and roles of
/// the file, and the space its name. Breaks when the rows are read and not
/// used (the mesh stays the fluid alone), when a part that is left out is
/// taken away before the join (the plate on it is then not cut where the
/// two touch, and the cap beside it closes nothing), or when the faces of
/// such a part are meshed as a region. The crates' tests never mesh a
/// flow space with its solids.
#[test]
fn the_solids_of_a_flow_file_are_meshed_row_by_row() {
    let work = Work::of("step-assemblies", "duct");
    let proposed = work.run(&["flow", "propose", "part.step", "part.flow.toml"]);
    let rows = proposed["solids"].as_array().unwrap();
    assert_eq!(rows.len(), 4);
    assert!(rows.iter().all(|s| s["meshed"] == false), "{proposed}");
    let regions = |out: &Value| -> Vec<(String, String, u64)> {
        (out["report"]["domains"]["regions"].as_array())
            .map(|list| {
                (list.iter())
                    .map(|r| {
                        (
                            r["name"].as_str().unwrap().to_string(),
                            r["kind"].as_str().unwrap().to_string(),
                            r["cells"].as_u64().unwrap(),
                        )
                    })
                    .collect()
            })
            .unwrap_or_default()
    };
    let patches = |out: &Value, role: &str| -> Vec<String> {
        let mut names: Vec<String> = (out["report"]["patches"].as_array().unwrap().iter())
            .filter(|p| p["role"] == role)
            .map(|p| p["name"].as_str().unwrap().to_string())
            .collect();
        names.sort_unstable();
        names
    };
    let volume = |out: &Value| out["report"]["volume"].as_f64().unwrap();
    // nothing switched on: the fluid alone, as before
    let alone = work.run(&["mesh", "part.flow.toml", "alone"]);
    assert!(regions(&alone).is_empty(), "{:?}", regions(&alone));
    assert!((volume(&alone) - 2.0).abs() < 1e-6, "{}", volume(&alone));
    // the roof alone, of steel
    work.edit(
        "name = \"roof\"\nkind = \"solid\"\nmaterial = \"\"\nmeshed = false",
        "name = \"roof\"\nkind = \"solid\"\nmaterial = \"steel\"\nmeshed = true",
    );
    let check = work.run(&["flow", "check", "part.flow.toml"]);
    let on: Vec<bool> = (check["solids"].as_array().unwrap().iter())
        .map(|s| s["meshed"].as_bool().unwrap())
        .collect();
    assert_eq!(on, [false, true, false, false]);
    let one = work.run(&["mesh", "part.flow.toml", "one"]);
    let found = regions(&one);
    let names: Vec<(&str, &str)> = (found.iter())
        .map(|(n, k, _)| (n.as_str(), k.as_str()))
        .collect();
    assert_eq!(names, [("roof", "solid"), ("water", "fluid")]);
    assert!(found.iter().all(|r| r.2 > 0), "{found:?}");
    assert!((volume(&one) - 2.56).abs() < 1e-6, "{}", volume(&one));
    assert_eq!(
        patches(&one, "wall"),
        ["floor_wall", "north_wall", "roof_wall", "south_wall"]
    );
    assert_eq!(patches(&one, "inlet"), ["water_inlet"]);
    assert_eq!(patches(&one, "outlet"), ["water_outlet"]);
    let steel = (one["report"]["domains"]["regions"]
        .as_array()
        .unwrap()
        .iter())
    .find(|r| r["name"] == "roof")
    .unwrap();
    assert_eq!(steel["material"], "steel");
    let swept = one["report"]["swept_cells"].as_array().unwrap();
    assert_eq!(swept.len(), 1, "{swept:?}");
    // all four at once
    std::fs::remove_file(work.0.join("part.flow.toml")).unwrap();
    let all = work.run(&["flow", "propose", "part.step", "part.flow.toml", "--solids"]);
    assert!(
        (all["solids"].as_array().unwrap().iter()).all(|s| s["meshed"] == true),
        "{all}"
    );
    let four = work.run(&["mesh", "part.flow.toml", "four"]);
    let found = regions(&four);
    let names: Vec<&str> = found.iter().map(|r| r.0.as_str()).collect();
    assert_eq!(names, ["floor", "roof", "south", "north", "water"]);
    assert!((volume(&four) - 3.92).abs() < 1e-6, "{}", volume(&four));
    assert_eq!(four["report"]["swept_cells"].as_array().unwrap().len(), 4);
    assert_eq!(patches(&four, "inlet"), ["water_inlet"]);
}

/// Keep rule (MD-06, FS-16). Invariant: two meshed parts with a closed
/// gap between them touch in the mesh. The roof of the duct lies 2 mm
/// above its two side walls; with both gaps closed and all four plates
/// meshed, the filling of each gap is part of the side wall under it (the
/// part whose faces at the gap are the smaller), so the volume is that of
/// the parts, the fluid and the two fillings to the last digit, roof and
/// side wall share their faces, and the wall of the side wall runs on over
/// the end of the filling: no edge of the surface is as short as the gap
/// is wide. A side wall with a filling is not swept and says why; roof
/// and floor are. Breaks when the filling stays a body of its own or goes
/// to the roof (a strip 2 mm wide and 2 m long between two regions, and
/// every tenth face of the mesh steeper than 70 degrees), or when the
/// face between a part and its filling still makes a line on the wall.
#[test]
fn a_closed_gap_between_two_meshed_parts_joins_them() {
    let work = Work::of("step-assemblies", "duct_gap");
    let proposed = work.run(&["flow", "propose", "part.step", "part.flow.toml", "--solids"]);
    assert_eq!(proposed["found"]["gaps"].as_array().unwrap().len(), 2);
    for _ in 0..2 {
        work.edit("state = \"ask\"", "state = \"close\"");
    }
    let out = work.run(&["mesh", "part.flow.toml", "mesh"]);
    let report = &out["report"];
    let names: Vec<&str> = (report["domains"]["regions"].as_array().unwrap().iter())
        .map(|r| r["name"].as_str().unwrap())
        .collect();
    assert_eq!(names, ["floor", "roof", "south", "north", "fluid"]);
    // fluid 2 x 1 x 1.002, four plates, two fillings of 2 x 0.2 x 0.002
    let volume = report["volume"].as_f64().unwrap();
    assert!((volume - 3.9256).abs() < 1e-9, "{volume}");
    let build = &report["scaffold"]["build"];
    let shortest = build["wall_edge_range"][0].as_f64().unwrap();
    assert!(shortest > 0.01, "{shortest}");
    assert_eq!(build["short_edges"], 0);
    let rows = build["swept_surfaces"].as_array().unwrap();
    let swept = |body: &str| {
        let row = rows.iter().find(|r| r["body"] == body).unwrap();
        (
            row["swept"].as_bool().unwrap(),
            row["why"].as_str().unwrap_or("").to_string(),
        )
    };
    assert!(swept("floor").0 && swept("roof").0, "{rows:?}");
    for wall in ["south", "north"] {
        let (built, why) = swept(wall);
        assert!(
            !built && why.contains("the filling of the closed gap"),
            "{why}"
        );
    }
}

/// Keep rule (MD-06, MD-24, MD-26). Invariant: the heat exchanger drawn
/// as metal only, with open nozzles and no caps, is meshed with all its 13
/// parts and both fluids from its flow space file: 15 cell zones, the
/// seven tube walls and five plates as swept prisms as their rows say,
/// two inlets and two outlets under the names of the file. Breaks when
/// the caps the flow space makes do not close the spaces of the joined
/// parts (a cap edge that lies on no edge of a part), or when a row's
/// mesher is lost on the way to the mesher. The fast test has flat
/// plates only. About two and a half minutes and 4 GB: run it with
/// `--ignored`.
#[test]
#[ignore = "about two and a half minutes and 4 GB"]
fn the_open_heat_exchanger_is_meshed_with_its_metal_from_the_flow_file() {
    let work = Work::of("heat-exchanger", "SHELL_TUBE_HX");
    let proposed = work.run(&["flow", "propose", "part.step", "part.flow.toml", "--solids"]);
    assert_eq!(proposed["solids"].as_array().unwrap().len(), 13);
    std::fs::write(
        work.0.join("hx.json"),
        r#"{"size": {"min": 0.0015, "max": 0.0055}, "advanced": {"tolerance": 0.00027, "max_wall_deviation": 0.0006, "max_relative_geometry_error": 0.005}}"#,
    )
    .unwrap();
    let out = work.run(&["mesh", "part.flow.toml", "mesh", "--settings", "hx.json"]);
    let report = &out["report"];
    let regions = report["domains"]["regions"].as_array().unwrap();
    assert_eq!(regions.len(), 15);
    let mut fluids: Vec<&str> = (regions.iter())
        .filter(|r| r["kind"] == "fluid")
        .map(|r| r["name"].as_str().unwrap())
        .collect();
    fluids.sort_unstable();
    assert_eq!(fluids, ["fluid_1", "fluid_2"]);
    assert!(regions.iter().all(|r| r["cells"].as_u64().unwrap() > 0));
    assert_eq!(report["swept_cells"].as_array().unwrap().len(), 12);
    let with = |role: &str| {
        (report["patches"].as_array().unwrap().iter())
            .filter(|p| p["role"] == role)
            .count()
    };
    assert_eq!((with("inlet"), with("outlet")), (2, 2));
}
