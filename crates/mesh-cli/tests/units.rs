//! The unit of an STL (GEO-07): millimetres unless something says another
//! one, and the mesh for the solver always in metres.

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
    let dir = std::env::temp_dir().join(format!("kofl-units-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn read(path: PathBuf) -> Value {
    serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
}

/// A bar of 2 x 1 x 1 along x, each side a solid of its own.
fn bar_stl() -> String {
    let p = |i: usize| {
        [
            2.0 * (i & 1) as f64,
            ((i >> 1) & 1) as f64,
            ((i >> 2) & 1) as f64,
        ]
    };
    let mut s = String::new();
    for (name, [a, b, c, d]) in [
        ("inlet", [0, 4, 6, 2]),
        ("outlet", [1, 3, 7, 5]),
        ("wall_front", [0, 1, 5, 4]),
        ("wall_back", [2, 6, 7, 3]),
        ("wall_floor", [0, 2, 3, 1]),
        ("wall_roof", [4, 5, 7, 6]),
    ] {
        s += &format!("solid {name}\n");
        for t in [[a, b, c], [a, c, d]] {
            s += "facet normal 0 0 0\nouter loop\n";
            for i in t {
                let v = p(i);
                s += &format!("vertex {} {} {}\n", v[0], v[1], v[2]);
            }
            s += "endloop\nendfacet\n";
        }
        s += &format!("endsolid {name}\n");
    }
    s
}

fn near(a: &Value, b: f64) {
    let a = a.as_f64().unwrap();
    assert!((a / b - 1.0).abs() < 1e-9, "{a} instead of {b}");
}

/// Keep rule (SW-18). Invariant (GEO-07): the numbers of an STL are
/// millimetres unless the settings, the command or the file say another
/// unit, and the mesh for the solver is in metres: the bar of 2 x 1 x 1
/// has a volume of 2e-9 m3 by itself, 2 m3 with `--units m`, and 2 m3 with
/// a settings file of version 1, whose meshes had the numbers of the STL
/// before (existing cases keep theirs). The report keeps the numbers of
/// the STL, beside the run report that is shown on it, and says both
/// units; the result says the size in metres. The settings a build writes
/// say the unit, so meshing again with them gives the same mesh.
/// Breaks if the scale is left out of one of the files, is applied twice
/// (a build with the written settings), or reaches the report.
#[test]
fn an_stl_is_in_millimetres_and_its_mesh_in_metres() {
    let dir = fresh("stl");
    std::fs::write(dir.join("bar.stl"), bar_stl()).unwrap();
    let old = json!({"format": "koflcraft.mesh-settings", "format_version": 1, "size": {"level": "coarse"}});
    std::fs::write(dir.join("old.json"), old.to_string()).unwrap();
    for (out, args, unit, metre) in [
        ("mm", vec!["--level", "coarse"], "mm", 1e-3),
        (
            "inch",
            vec!["--level", "coarse", "--units", "in"],
            "in",
            0.0254,
        ),
        ("m", vec!["--level", "coarse", "--units", "m"], "m", 1.0),
        ("old", vec!["--settings", "old.json"], "m", 1.0),
        ("again", vec!["--settings", "mm/settings.json"], "mm", 1e-3),
    ] {
        let mut call = vec!["mesh", "bar.stl", out];
        call.extend(args);
        let (ok, result) = kofl(&dir, &call);
        assert!(ok, "{out}: {result}");
        let units = &result["units"];
        assert_eq!(units["geometry"], unit, "{out}: {units}");
        assert_eq!(units["mesh"], "m");
        near(&units["size"][0], 2.0 * metre);
        let summary = &read(dir.join(out).join("mesh-evidence.json"))["summary"];
        near(&summary["total_volume"], 2.0 * metre.powi(3));
        let report = read(dir.join(out).join("report.json"));
        near(&report["volume"], 2.0);
        if metre != 1.0 {
            assert_eq!(report["units"]["report"], unit, "{out}");
        }
        assert_eq!(read(dir.join(out).join("settings.json"))["units"], unit);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep rule (SW-18). Invariant (GEO-07, STP-02): a STEP file says its
/// unit itself and is read in metres, so another unit for it is refused by
/// name, with nothing written; metres are taken.
/// Breaks if the default of an STL is applied to a STEP file (a mesh 1000
/// times too small) or `units` is passed over in silence.
#[test]
fn a_step_file_keeps_its_own_unit() {
    let dir = fresh("step");
    let step =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/step-shapes/capsule.step");
    std::fs::copy(step, dir.join("part.step")).unwrap();
    let (ok, e) = kofl(&dir, &["mesh", "part.step", "out", "--units", "mm"]);
    assert!(!ok, "{e}");
    assert!(e.to_string().contains("a STEP file says its unit"), "{e}");
    assert!(!dir.join("out").exists());
    let (ok, e) = kofl(&dir, &["--check", "mesh", "part.step", "out"]);
    assert!(ok, "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep rule (SW-18). Invariant (GEO-07, BS-24): blocks proposed on an STL
/// say its unit (topology 1.4) and keep its numbers; their grid is in
/// metres without a word from the person. Without a unit the topology is
/// in metres, as before.
/// Breaks if the unit is lost between the plan and the grid, or the
/// corners are scaled in the topology too.
#[test]
fn proposed_blocks_say_the_unit_of_their_stl() {
    let dir = fresh("blocks");
    std::fs::write(dir.join("bar.stl"), bar_stl()).unwrap();
    for (name, args, unit, metre) in [
        ("mm", vec![], Some("mm"), 1e-3_f64),
        ("m", vec!["--units", "m"], None, 1.0),
    ] {
        let plan = format!("plan-{name}");
        let mut call = vec!["mesh", "bar.stl", &plan, "--mesher", "block", "--plan"];
        call.extend(args);
        let (ok, e) = kofl(&dir, &call);
        assert!(ok, "{e}");
        let blocks = read(dir.join(&plan).join("blocks.json"));
        assert_eq!(blocks["units"].as_str(), unit);
        let longest = blocks["vertices"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v[0].as_f64().unwrap())
            .fold(0.0, f64::max);
        assert!((longest - 2.0).abs() < 1e-6, "{longest}");
        let topology = format!("{plan}/blocks.json");
        let grid = format!("grid-{name}");
        let (ok, e) = kofl(&dir, &["mesh", &topology, &grid, "--confirm"]);
        assert!(ok, "{e}");
        let evidence = read(dir.join(&grid).join("mesh-evidence.json"));
        // the corners of a proposal lie on the STL to 1e-7 of its size
        let volume = evidence["summary"]["total_volume"].as_f64().unwrap();
        assert!(
            (volume / (2.0 * metre.powi(3)) - 1.0).abs() < 1e-6,
            "{volume}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep rule (SW-18). Invariant (GEO-07): every node of the Gmsh file is in
/// metres, also the points it adds inside the polyhedral cells. They kept
/// the millimetres of the STL, so the tetrahedra round them reached a
/// thousand times out of the mesh.
#[test]
fn every_node_of_the_gmsh_file_is_in_metres() {
    let dir = fresh("gmsh");
    std::fs::write(dir.join("bar.stl"), bar_stl()).unwrap();
    let (ok, out) = kofl(&dir, &["mesh", "bar.stl", "bar", "--gmsh"]);
    assert!(ok, "{out}");
    let text = std::fs::read_to_string(dir.join("bar/mesh.msh")).unwrap();
    let nodes = text
        .split_once("$Nodes\n")
        .and_then(|(_, rest)| rest.split_once("$EndNodes"))
        .unwrap()
        .0;
    // the coordinate lines are the ones of three numbers
    let mut count = 0;
    for line in nodes.lines() {
        let numbers: Vec<f64> = line
            .split_whitespace()
            .map(|n| n.parse().unwrap())
            .collect();
        if let [x, y, z] = numbers[..] {
            count += 1;
            let inside = |v: f64, end: f64| (-1e-12..=end + 1e-12).contains(&v);
            assert!(
                inside(x, 2e-3) && inside(y, 1e-3) && inside(z, 1e-3),
                "node at {line}"
            );
        }
    }
    let report = read(dir.join("bar/report.json"));
    let report = report.get("report").unwrap_or(&report);
    assert!(report["polyhedra"].as_u64().unwrap() > 0, "{report}");
    assert!(count > 100, "{count}");
    std::fs::remove_dir_all(dir).unwrap();
}
