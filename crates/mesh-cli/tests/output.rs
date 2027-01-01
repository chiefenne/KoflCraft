//! The output folder of `kofl mesh` and what a person reads in the
//! terminal.

use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn kofl(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(dir)
        .env_remove("KOFL_JOURNAL")
        .args(args)
        .output()
        .unwrap()
}

fn error(out: &Output) -> Value {
    assert!(!out.status.success());
    let v: Value = serde_json::from_slice(&out.stderr).unwrap();
    v["error"].clone()
}

fn fresh(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("kofl-output-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn names(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    names
}

/// The block topology of an elbow: the quickest mesh.
fn topology(dir: &Path) {
    let input = json!({"config": {"template": "elbow", "radius": 0.5,
        "core_cells": 4, "radial_cells": 4, "axial_cells": 12,
        "wall_spacing": 0.01, "bend_radius": 1.5, "angle": 90,
        "inlet_length": 1, "outlet_length": 1}, "output": "elbow.json"});
    std::fs::write(dir.join("in.json"), input.to_string()).unwrap();
    let out = kofl(dir, &["call", "block.template", "--input", "in.json"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stdout)
    );
}

/// Keep rule: an output that is there is refused before the geometry is
/// even read (here there is none), with its name and the way out. Before,
/// the whole mesh was computed and then thrown away with "File exists (os
/// error 17)".
#[test]
fn an_output_folder_that_exists_is_refused_before_the_work() {
    let dir = fresh("early");
    std::fs::create_dir(dir.join("mesh")).unwrap();
    let e = error(&kofl(&dir, &["mesh", "no-such-part.stl", "mesh"]));
    assert_eq!(e["code"], "output_exists");
    assert_eq!(e["diagnostic"], "IO005");
    assert_eq!(e["path"], "mesh");
    assert!(e["fix"].as_str().unwrap().contains("--overwrite"));
}

/// Keep rule: `--overwrite` gives the new mesh the old name, leaves the
/// old mesh alone when the new one fails, and never takes files that are
/// not its own.
#[test]
fn overwrite_replaces_a_mesh_once_the_new_one_is_done() {
    let dir = fresh("overwrite");
    topology(&dir);
    let mesh = |extra: &[&str]| kofl(&dir, &[&["mesh", "elbow.json", "mesh"], extra].concat());
    let first = mesh(&[]);
    assert!(
        first.status.success(),
        "{}",
        String::from_utf8_lossy(&first.stderr)
    );
    let before = names(&dir);
    let old = std::fs::read(dir.join("mesh/report.json")).unwrap();

    // the settings of the mesh that is replaced can be the ones it reads
    let again = mesh(&["--settings", "mesh/settings.json", "--gmsh", "--overwrite"]);
    assert!(
        again.status.success(),
        "{}",
        String::from_utf8_lossy(&again.stderr)
    );
    assert_eq!(names(&dir), before, "nothing is left beside the mesh");
    assert!(dir.join("mesh/mesh.msh").exists());
    let said = String::from_utf8_lossy(&again.stdout).to_string();
    assert!(said.contains("mesh/settings.json") && !said.contains(".mesh.new"));
    for file in ["report.json", "settings.json", "mesh-evidence.json"] {
        let text = std::fs::read_to_string(dir.join("mesh").join(file)).unwrap();
        assert!(!text.contains(".mesh.new"), "{file}");
    }

    // a build that fails leaves the old mesh
    std::fs::write(dir.join("bad.json"), "{\"sise\": {}}").unwrap();
    let kept = names(&dir.join("mesh"));
    let failed = mesh(&["--settings", "bad.json", "--overwrite"]);
    assert_eq!(error(&failed)["code"], "invalid_json");
    assert_eq!(names(&dir.join("mesh")), kept);
    assert_eq!(std::fs::read(dir.join("mesh/report.json")).unwrap(), old);

    // a file of somebody else
    std::fs::write(dir.join("mesh/notes.txt"), "mine").unwrap();
    let e = error(&mesh(&["--overwrite"]));
    assert_eq!(e["code"], "output_exists");
    assert!(e["message"].as_str().unwrap().contains("notes.txt"));
    assert!(dir.join("mesh/notes.txt").exists());

    // a folder that kofl mesh did not make, with files of familiar names
    std::fs::create_dir(dir.join("case")).unwrap();
    std::fs::write(dir.join("case/settings.json"), "{}").unwrap();
    let e = error(&kofl(&dir, &["mesh", "elbow.json", "case", "--overwrite"]));
    assert_eq!(e["code"], "output_exists");
    assert!(dir.join("case/settings.json").exists());

    // the part itself lies in the folder
    std::fs::remove_file(dir.join("mesh/notes.txt")).unwrap();
    std::fs::copy(dir.join("elbow.json"), dir.join("mesh/blocks.json")).unwrap();
    let e = error(&kofl(
        &dir,
        &["mesh", "mesh/blocks.json", "mesh", "--overwrite"],
    ));
    assert_eq!(e["code"], "output_exists");
    assert!(dir.join("mesh/blocks.json").exists());
}

/// Keep rule: a person reads sentences and the name of the file with the
/// numbers, a program that reads the output keeps getting JSON, and either
/// can ask for the other.
#[test]
fn the_terminal_gets_text_and_a_pipe_gets_json() {
    let dir = fresh("text");
    topology(&dir);
    let out = kofl(&dir, &["mesh", "elbow.json", "mesh", "--text"]);
    let text = String::from_utf8(out.stdout).unwrap();
    assert!(text.contains("The mesh is in mesh."), "{text}");
    assert!(text.contains("Cells"), "{text}");
    assert!(text.contains("mesh/report.json"), "{text}");
    assert!(!text.contains('{'), "{text}");
    assert!(text.lines().count() < 40, "{text}");

    let out = kofl(&dir, &["mesh", "elbow.json", "mesh", "--text"]);
    let text = String::from_utf8(out.stderr).unwrap();
    assert!(
        text.starts_with("Error: The output folder mesh exists already"),
        "{text}"
    );
    assert!(text.contains("What to do: "), "{text}");
    assert!(!text.contains('{'), "{text}");

    // a pipe, asked and not asked
    for args in [&["info"][..], &["info", "--json"]] {
        let out = kofl(&dir, args);
        let v: Value = serde_json::from_slice(&out.stdout).unwrap();
        assert!(v["result"]["version"].is_string());
    }
}

/// Keep rule: `--version` names the program and its version, every way to
/// ask for help exits with success, and a mistyped line is answered with
/// what is wrong in it. Before, `--version` was an error and any mistake
/// printed the whole usage text of 130 lines.
#[test]
fn version_help_and_mistyped_lines_answer_shortly() {
    let dir = fresh("help");
    let said = |args: &[&str]| {
        let out = kofl(&dir, args);
        assert!(out.status.success(), "{args:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let version = format!("kofl {}\n", env!("CARGO_PKG_VERSION"));
    for ask in ["--version", "-V", "version"] {
        assert_eq!(said(&[ask]), version);
    }
    let overview = said(&["--help"]);
    assert!(overview.contains("Usage: kofl COMMAND"));
    assert_eq!(said(&["-h"]), overview);
    assert_eq!(said(&["help"]), overview);
    let mesh = said(&["mesh", "--help"]);
    assert!(mesh.contains("--level coarse|medium|fine"));
    assert_eq!(said(&["help", "mesh"]), mesh);
    assert_eq!(said(&["mesh", "a.stl", "b", "-h"]), mesh);
    assert!(said(&["mcp", "--help"]).contains("--read-root"));

    let wrong = |args: &[&str]| error(&kofl(&dir, args));
    let e = wrong(&["mehs", "a.stl", "b"]);
    assert_eq!(e["message"], "there is no command `mehs`");
    assert_eq!(e["code"], "usage");
    let e = wrong(&["mesh", "a.stl", "b", "--levle", "fine"]);
    assert_eq!(e["message"], "`kofl mesh` has no option --levle");
    assert_eq!(e["fix"], "Run `kofl mesh --help`.");
    let e = wrong(&["flow", "check"]);
    let message = e["message"].as_str().unwrap();
    assert!(message.contains("kofl flow check FILE.flow.toml"));
    assert!(!message.contains("propose"), "{message}");
    assert!(!kofl(&dir, &[]).status.success());
}
