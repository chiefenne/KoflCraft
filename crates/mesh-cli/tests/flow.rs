//! The flow space of a CAD part end to end (FS-09 to FS-14, FS-18): the four
//! commands a person types, through the `kofl` binary, on two of the parts
//! of `test-fixtures/flow-parts`.

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

struct Work(PathBuf);

impl Work {
    fn with(part: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("kofl-flow-{part}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fixture = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../test-fixtures/flow-parts")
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
