//! OpenFOAM round trip (FC-03): the exported `polyMesh` of every box fixture
//! is read by OpenFOAM's own `checkMesh`, run as a separate process like
//! Gmsh. It must call the topology and the geometry of the mesh in order and
//! report the counts, the volume and the patches of KoflCraft's own summary
//! (`mesh-evidence.json`). A skewness above its limit of 4 is a measure of
//! the cells and not of the file (the clustered box of 256 sites has one
//! small face at 4.4): it is kept in the evidence and does not fail.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::{Value, json};

use crate::{RunResult, require};

/// Relative tolerance on the volume: `checkMesh` prints six digits.
pub const TOLERANCE: f64 = 1e-5;
/// Where Ubuntu's package `openfoam` keeps the global settings, which the
/// program finds only over `WM_PROJECT_DIR`.
const PACKAGE_DIR: &str = "/usr/share/openfoam";

/// `$CHECKMESH`, else `checkMesh` on PATH, when it runs.
pub fn find() -> Option<PathBuf> {
    let path = std::env::var_os("CHECKMESH")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("checkMesh"));
    let out = command(&path).arg("-help").output().ok()?;
    out.status.success().then_some(path)
}

fn command(path: &Path) -> Command {
    let mut command = Command::new(path);
    if std::env::var_os("WM_PROJECT_DIR").is_none() && Path::new(PACKAGE_DIR).is_dir() {
        command.env("WM_PROJECT_DIR", PACKAGE_DIR);
    }
    command
}

/// Read the `polyMesh` directory `mesh` with `checkMesh`, in the new case
/// folder `case`, and compare it with `expected` (the `summary` of
/// `mesh-evidence.json`).
pub fn check(program: &Path, mesh: &Path, expected: &Value, case: &Path) -> RunResult<Value> {
    let poly = case.join("constant/polyMesh");
    fs::create_dir_all(&poly)?;
    fs::create_dir(case.join("system"))?;
    for entry in fs::read_dir(mesh)? {
        let entry = entry?;
        fs::copy(entry.path(), poly.join(entry.file_name()))?;
    }
    let settings = [
        (
            "controlDict",
            "application checkMesh; startFrom startTime; startTime 0; stopAt endTime; \
             endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;",
        ),
        (
            "fvSchemes",
            "gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} \
             snGradSchemes {}",
        ),
        ("fvSolution", ""),
    ];
    for (name, body) in settings {
        let head =
            format!("FoamFile {{ version 2.0; format ascii; class dictionary; object {name}; }}\n");
        fs::write(case.join("system").join(name), head + body + "\n")?;
    }
    let output = command(program)
        .args(["-allTopology", "-constant", "-case"])
        .arg(case)
        .output()?;
    let log = String::from_utf8_lossy(&output.stdout).into_owned();
    fs::write(case.join("checkMesh.log"), &log)?;
    let name = mesh.display();
    let skewed = objections(&log);
    require(
        output.status.success() && skewed.is_some(),
        &format!(
            "checkMesh does not accept {name}:\n{log}{}",
            String::from_utf8_lossy(&output.stderr)
        ),
    )?;
    for (label, key) in [
        ("points:", "points"),
        ("faces:", "faces"),
        ("internal faces:", "interior_faces"),
        ("cells:", "cells"),
    ] {
        let found = after(&log, label).and_then(|v| v.parse::<u64>().ok());
        require(
            found.is_some() && found == expected[key].as_u64(),
            &format!(
                "{name}: checkMesh reads {found:?} {key}, KoflCraft wrote {}",
                expected[key]
            ),
        )?;
    }
    let volume: f64 = (log.split_once("Total volume = "))
        .and_then(|(_, rest)| rest.split(". ").next()?.trim().parse().ok())
        .ok_or("checkMesh reports no total volume")?;
    let wanted = expected["total_volume"].as_f64().ok_or("missing volume")?;
    let difference = (volume / wanted - 1.0).abs();
    require(
        difference <= TOLERANCE,
        &format!("{name}: checkMesh finds a volume of {volume}, KoflCraft {wanted}"),
    )?;
    let patches = expected["patches"].as_array().ok_or("missing patches")?;
    for patch in patches.iter().filter(|p| p["faces"] != 0) {
        let id = patch["name"].as_str().unwrap_or_default();
        let faces = log.lines().find_map(|l| {
            let mut words = l.split_whitespace();
            (words.next() == Some(id)).then(|| words.next()?.parse::<u64>().ok())?
        });
        require(
            faces.is_some() && faces == patch["faces"].as_u64(),
            &format!(
                "{name}: checkMesh reads {faces:?} faces on the patch {id}, KoflCraft wrote {}",
                patch["faces"]
            ),
        )?;
    }
    Ok(json!({
        "file": name.to_string(),
        "cells": expected["cells"],
        "patches": patches.len(),
        "relative_volume_difference": difference,
        "skewness_above_the_limit": skewed,
    }))
}

/// What `checkMesh` holds against a mesh whose file is in order: nothing
/// ("Mesh OK."), or skewed faces. `None` when it did not come to an end or
/// objects to anything else.
fn objections(log: &str) -> Option<Vec<&str>> {
    let starred: Vec<&str> = log
        .lines()
        .filter_map(|l| l.trim().strip_prefix("***"))
        .collect();
    let verdict = |text: String| log.lines().any(|l| l.trim() == text);
    let ended = if starred.is_empty() {
        verdict("Mesh OK.".into())
    } else {
        verdict(format!("Failed {} mesh checks.", starred.len()))
    };
    (ended && starred.iter().all(|l| l.starts_with("Max skewness"))).then_some(starred)
}

/// The word behind the label that begins a line of `log`.
fn after<'a>(log: &'a str, label: &str) -> Option<&'a str> {
    log.lines()
        .find_map(|l| l.trim().strip_prefix(label))
        .map(str::trim)
}

#[cfg(test)]
mod tests {
    use super::{after, objections};

    /// Invariant: "faces:" is the line of all faces, not the one of the
    /// internal faces or the faces per cell. Breaks when a label is looked
    /// for anywhere in a line.
    #[test]
    fn a_label_begins_its_line() {
        let log = "    internal faces:   6\n    faces:            22\n    cells:            4\n";
        assert_eq!(after(log, "faces:"), Some("22"));
        assert_eq!(after(log, "internal faces:"), Some("6"));
        assert_eq!(after(log, "points:"), None);
    }

    /// Invariant: a mesh passes with "Mesh OK." or with skewed faces as the
    /// only objection; any other objection, or a log that ends early, does
    /// not. Breaks when only the skewness line is looked for.
    #[test]
    fn only_skewed_faces_are_let_through() {
        let skew = " ***Max skewness = 4.4, 1 highly skew faces detected\n";
        let turned = " ***Error in face pyramids: 2 faces are incorrectly oriented.\n";
        assert_eq!(objections("Mesh OK.\n"), Some(vec![]));
        let log = format!("{skew}Failed 1 mesh checks.\n");
        assert_eq!(objections(&log).map(|o| o.len()), Some(1));
        assert_eq!(
            objections(&format!("{turned}{skew}Failed 2 mesh checks.\n")),
            None
        );
        // an objection without stars counts in the verdict
        assert_eq!(objections(&format!("{skew}Failed 2 mesh checks.\n")), None);
        assert_eq!(objections(skew), None);
        assert_eq!(objections(""), None);
    }
}
