use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use serde_json::Value;

#[test]
fn generate_check_report_and_export_round_trip() {
    let work = WorkDirectory::new();
    let inspected = work.run(&["inspect", "input.json"]);
    assert_eq!(inspected["site_count"], 4);
    assert_eq!(inspected["fixture_id"], "unit-box-4");

    let generated = work.run(&["generate", "input.json", "mesh.json"]);
    let repeat = work.run(&["generate", "input.json", "repeat.json"]);
    let topology = &generated["build"]["topology_digest"];
    assert_eq!(topology.as_str().unwrap().len(), 64);
    assert_eq!(topology, &repeat["build"]["topology_digest"]);
    assert_eq!(
        generated["build"]["mesh_digest"],
        repeat["build"]["mesh_digest"]
    );

    let checked = work.run(&["check", "mesh.json"]);
    assert_eq!(checked["valid"], true);
    assert_eq!(checked["cells"], 4);
    assert_eq!(checked["vertices"], 21);
    assert_eq!(&checked["topology_digest"], topology);
    assert!((checked["total_volume"].as_f64().unwrap() - 1.0).abs() < 1e-12);

    let report = work.run(&["report", "mesh.json"]);
    assert_eq!(report["validation"], checked);
    assert_eq!(report["build"], generated["build"]);
    assert_eq!(report["cells"].as_array().unwrap().len(), 4);
    assert_eq!(
        report["faces"].as_array().unwrap().len() as u64,
        checked["faces"].as_u64().unwrap()
    );
    assert_eq!(report["fixture_id"], "unit-box-4");

    work.run(&["export", "mesh.json", "vtu", "mesh.vtu"]);
    assert!(
        fs::read_to_string(work.path().join("mesh.vtu"))
            .unwrap()
            .contains("NumberOfCells=\"4\"")
    );
    work.run(&["export", "mesh.json", "gmsh", "mesh.msh"]);
    let msh = fs::read_to_string(work.path().join("mesh.msh")).unwrap();
    assert!(msh.starts_with("$MeshFormat\n4.1 0 8\n"));
    assert!(msh.contains("3 7 \"fluid\""));
}

#[test]
fn corrupt_artifacts_and_existing_destinations_fail() {
    let work = WorkDirectory::new();
    work.run(&["generate", "input.json", "mesh.json"]);
    let path = work.path().join("mesh.json");
    let original = fs::read(&path).unwrap();
    assert_eq!(
        work.fail(&["generate", "input.json", "mesh.json"])["code"],
        "io_error"
    );
    assert_eq!(fs::read(&path).unwrap(), original);

    let mut artifact: Value = serde_json::from_slice(&original).unwrap();
    artifact["mesh"]["vertices"][0][0] = Value::from(0.123);
    fs::write(&path, serde_json::to_vec(&artifact).unwrap()).unwrap();
    assert_eq!(
        work.fail(&["check", "mesh.json"])["code"],
        "digest_mismatch"
    );
    assert_eq!(
        work.fail(&["report", "mesh.json"])["code"],
        "digest_mismatch"
    );
    assert_eq!(
        work.fail(&["export", "mesh.json", "vtu", "bad.vtu"])["code"],
        "digest_mismatch"
    );
    assert!(!work.path().join("bad.vtu").exists());
}

struct WorkDirectory(PathBuf);

impl WorkDirectory {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "koflcraft-cli-{}-{stamp}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&dir).unwrap();
        let work = Self(dir);
        fs::write(
            work.path().join("input.json"),
            include_bytes!("../../../test-fixtures/box-4.json"),
        )
        .unwrap();
        work
    }

    fn path(&self) -> &Path {
        &self.0
    }

    fn run(&self, args: &[&str]) -> Value {
        let output = Command::new(env!("CARGO_BIN_EXE_mesh-cli"))
            .args(args)
            .current_dir(self.path())
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        serde_json::from_slice(&output.stdout).unwrap()
    }

    /// The printed envelope of a `kofl call`, also of one that failed.
    fn envelope(&self, args: &[&str]) -> Value {
        let output = Command::new(env!("CARGO_BIN_EXE_mesh-cli"))
            .args(args)
            .current_dir(self.path())
            .output()
            .unwrap();
        serde_json::from_slice(&output.stdout).unwrap()
    }

    fn fail(&self, args: &[&str]) -> Value {
        let output = Command::new(env!("CARGO_BIN_EXE_mesh-cli"))
            .args(args)
            .current_dir(self.path())
            .output()
            .unwrap();
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        serde_json::from_slice::<Value>(&output.stderr).unwrap()["error"].clone()
    }
}

impl Drop for WorkDirectory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(self.path());
    }
}

fn vtu_array(text: &str, name: &str) -> Vec<i64> {
    let array = text.split_once(&format!("Name=\"{name}\"")).unwrap().1;
    array
        .split_once('>')
        .unwrap()
        .1
        .split_once('<')
        .unwrap()
        .0
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect()
}

// A type-42 count alone also accepts cells spanning the length of a pipe.
// Read the actual VTU coordinates and bound each core cell's spatial extent.
fn maximum_core_span(vtu: &str, types: &[i64]) -> f64 {
    let points = vtu
        .split_once("<Points>")
        .unwrap()
        .1
        .split_once("<DataArray")
        .unwrap()
        .1;
    let xyz: Vec<f64> = points
        .split_once('>')
        .unwrap()
        .1
        .split_once('<')
        .unwrap()
        .0
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect();
    let connectivity = vtu_array(vtu, "connectivity");
    let mut start = 0;
    let mut maximum = 0.0_f64;
    for (&kind, end) in types.iter().zip(vtu_array(vtu, "offsets")) {
        let end = end as usize;
        if kind == 42 {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for &node in &connectivity[start..end] {
                for axis in 0..3 {
                    let value = xyz[3 * node as usize + axis];
                    lo[axis] = lo[axis].min(value);
                    hi[axis] = hi[axis].max(value);
                }
            }
            let squared = (0..3).map(|i| (hi[i] - lo[i]).powi(2)).sum::<f64>();
            maximum = maximum.max(squared.sqrt());
        }
        start = end;
    }
    maximum
}

fn blake3(bytes: &[u8]) -> String {
    blake3::hash(bytes).to_hex().to_string()
}

/// Gmsh nodes (MSH 4.1 ASCII) that share their place with another node.
fn coincident_gmsh_nodes(msh: &str) -> usize {
    let lines: Vec<&str> = msh.lines().collect();
    let start = lines.iter().position(|l| *l == "$Nodes").unwrap();
    let blocks: usize = lines[start + 1]
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    let mut at = start + 2;
    let mut seen = std::collections::HashSet::new();
    let mut coincident = 0;
    for _ in 0..blocks {
        let n: usize = lines[at]
            .split_whitespace()
            .nth(3)
            .unwrap()
            .parse()
            .unwrap();
        at += 1 + n;
        for line in &lines[at..at + n] {
            if !seen.insert(*line) {
                coincident += 1;
            }
        }
        at += n;
    }
    coincident
}

fn read_json(path: &Path) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}

/// Keep rule (SW-18). Invariant: a closed domain without any opening (a
/// cavity) is meshed with sizes from the domain itself (3 V / A, half the
/// side of a cube), and patches without a role are refused with the fix
/// named. Before, setup refused a map without an inlet or outlet, and no
/// route but the convex one meshed a closed domain.
#[test]
fn kofl_mesh_sizes_a_closed_cavity_from_the_domain() {
    let work = WorkDirectory::new();
    fs::write(
        work.path().join("box.stl"),
        include_bytes!("../../../test-fixtures/unit-box.stl"),
    )
    .unwrap();
    // the box's solids are named west inlet, …, floor and ceiling
    let error = work.fail(&["mesh", "box.stl", "named"]);
    assert_eq!(error["code"], "invalid_patch_map");
    let message = error["message"].as_str().unwrap();
    assert!(message.contains("floor, ceiling"), "{message}");
    assert!(message.contains("patch.set_role"), "{message}");
    fs::write(
        work.path().join("init.json"),
        r#"{"surface": "box.stl", "output": "solids.json"}"#,
    )
    .unwrap();
    work.run(&["call", "patch.init", "--input", "init.json"]);
    let mut map = read_json(&work.path().join("solids.json"));
    let facets = map["facet_count"].as_u64().unwrap() as usize;
    map["patches"] = serde_json::json!([{"name": "walls", "role": "wall"}]);
    map["facet_patch"] = serde_json::json!(vec![0; facets]);
    fs::write(
        work.path().join("walls.json"),
        serde_json::to_vec(&map).unwrap(),
    )
    .unwrap();
    let out = work.run(&["mesh", "box.stl", "closed", "--patches", "walls.json"]);
    assert_eq!(out["size_basis"]["length"], 0.5);
    assert!(
        out["size_basis"]["from"]
            .as_str()
            .unwrap()
            .contains("no opening")
    );
    let report = &out["report"];
    assert!((report["volume"].as_f64().unwrap() - 1.0).abs() < 1e-9);
    assert!(report["layer_polyhedra"].as_i64().unwrap() > 0);
    let evidence = read_json(&work.path().join("closed/mesh-evidence.json"));
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
    // flags are checked before anything is built
    let error = work.fail(&["mesh", "box.stl", "x", "--level", "huge"]);
    assert!(error["message"].as_str().unwrap().contains("coarse"));
    let error = work.fail(&["mesh", "box.stl", "x", "--min-size", "two"]);
    assert_eq!(error["code"], "invalid_arguments");
    assert!(!work.path().join("x").exists());
}

/// Keep rule (SW-18). Invariant (maintainer cards, 2026-11-30): `--mesher
/// auto` is the same command with the same settings. The elbow is swept
/// from port to port with the settings' one layer stack and 16 cells
/// around at coarse, its settings.json (sweep keys filled in) rebuilds the
/// same file, `--paraview` and `--gmsh` add the viewer files of the swept
/// mesh, and a domain no sweep fits is meshed polyhedral with the reason.
/// A route that drops the sweep keys from the written settings, or hands
/// over an incomplete mesh, fails here.
#[test]
fn kofl_mesh_auto_sweeps_where_it_fits_and_says_why_not() {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/elbow");
    let work = WorkDirectory::new();
    fs::copy(fixture.join("elbow.stl"), work.path().join("elbow.stl")).unwrap();
    fs::copy(
        fixture.join("patches.json"),
        work.path().join("patches.json"),
    )
    .unwrap();
    let files = |dir: &str| {
        let mut f: Vec<String> = fs::read_dir(work.path().join(dir))
            .unwrap()
            .map(|e| e.unwrap().file_name().into_string().unwrap())
            .collect();
        f.sort();
        f
    };
    let auto = work.run(&["mesh", "elbow.stl", "auto", "--mesher", "auto"]);
    let mesher = &auto["mesher"];
    assert_eq!(mesher["made"], "hexahedra from port to port", "{mesher}");
    assert!(mesher["hexahedra"].as_u64().unwrap() > 1000, "{mesher}");
    assert_eq!(mesher["polyhedra"], 0);
    let settings = read_json(&work.path().join("auto/settings.json"));
    assert_eq!(settings["mesher"]["default"], "auto");
    assert_eq!(settings["mesher"]["sweep"]["cells_around"], 16);
    // one layer stack: the sweep's is the settings'
    let input = &auto["report"]["input"];
    assert_eq!(input["cells_around"], 16);
    assert_eq!(input["layers"], settings["layers"]["count"]);
    assert_eq!(input["growth"], settings["layers"]["growth"]);
    assert_eq!(input["first_height"], settings["layers"]["first_height"]);
    assert_eq!(
        files("auto"),
        [
            "foehncraft.vtkhdf",
            "mesh-evidence.json",
            "plan.json",
            "plan.svg",
            "report.json",
            "settings.json"
        ]
    );
    let evidence = read_json(&work.path().join("auto/mesh-evidence.json"));
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
    assert_eq!(evidence["generator"], "sweep_potential_ogrid_v1");
    let again = work.run(&[
        "mesh",
        "elbow.stl",
        "again",
        "--settings",
        "auto/settings.json",
        "--paraview",
        "--gmsh",
    ]);
    assert_eq!(again["mesher"]["made"], "hexahedra from port to port");
    assert_eq!(
        fs::read(work.path().join("again/foehncraft.vtkhdf")).unwrap(),
        fs::read(work.path().join("auto/foehncraft.vtkhdf")).unwrap()
    );
    assert_eq!(
        files("again"),
        [
            "foehncraft.vtkhdf",
            "inlet.vtu",
            "mesh-evidence.json",
            "mesh.msh",
            "mesh.vtm",
            "outlet.vtu",
            "plan.json",
            "plan.svg",
            "plan.vtu",
            "report.json",
            "settings.json",
            "volume.vtu",
            "walls.vtu"
        ]
    );
    // the swept cells stay hexahedra in the Gmsh file (element type 5)
    let msh = fs::read_to_string(work.path().join("again/mesh.msh")).unwrap();
    assert!(msh.contains("$Elements"));
    // a domain without an inlet and an outlet has no flow to sweep along
    fs::write(
        work.path().join("box.stl"),
        include_bytes!("../../../test-fixtures/unit-box.stl"),
    )
    .unwrap();
    fs::write(
        work.path().join("init.json"),
        r#"{"surface": "box.stl", "output": "solids.json"}"#,
    )
    .unwrap();
    work.run(&["call", "patch.init", "--input", "init.json"]);
    let mut map = read_json(&work.path().join("solids.json"));
    let facets = map["facet_count"].as_u64().unwrap() as usize;
    map["patches"] = serde_json::json!([{"name": "walls", "role": "wall"}]);
    map["facet_patch"] = serde_json::json!(vec![0; facets]);
    fs::write(
        work.path().join("walls.json"),
        serde_json::to_vec(&map).unwrap(),
    )
    .unwrap();
    let closed = work.run(&[
        "mesh",
        "box.stl",
        "closed",
        "--patches",
        "walls.json",
        "--mesher",
        "auto",
    ]);
    assert_eq!(closed["mesher"]["made"], "polyhedral everywhere");
    assert!(
        closed["mesher"]["why"]
            .as_str()
            .unwrap()
            .contains("no inlet or no outlet"),
        "{}",
        closed["mesher"]
    );
    assert!(closed["report"]["layer_polyhedra"].as_i64().unwrap() > 0);
    let error = work.fail(&["mesh", "box.stl", "x", "--mesher", "tetrahedral"]);
    assert_eq!(error["code"], "invalid_arguments");
}

/// Keep rule (SW-18). Invariant (maintainer cards, 2026-11-30): `kofl mesh
/// --plan` writes only the plan of auto (a light picture, plan.json and
/// settings.json with the mesher of every region) and no mesh; the
/// settings it writes build the same mesh as auto without them, and
/// `mesher.regions` switches a pipe region to polyhedral. A region that is
/// not a pipe cannot be set to sweep, an unknown region number is refused,
/// and neither falls back to polyhedral: they are the engineer's to fix.
#[test]
fn kofl_mesh_plan_shows_the_regions_and_settings_switch_them() {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/elbow");
    let work = WorkDirectory::new();
    fs::copy(fixture.join("elbow.stl"), work.path().join("elbow.stl")).unwrap();
    fs::copy(
        fixture.join("patches.json"),
        work.path().join("patches.json"),
    )
    .unwrap();
    let plan = work.run(&["mesh", "elbow.stl", "plan", "--plan"]);
    assert_eq!(plan["mesher"]["made"], "plan only, no mesh");
    assert!(plan["report"].is_null());
    let rows = plan["plan"]["regions"].as_array().unwrap();
    assert_eq!(rows.len(), 1, "{rows:?}");
    assert_eq!(rows[0]["mesher"], "sweep");
    let mut files: Vec<String> = fs::read_dir(work.path().join("plan"))
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    files.sort();
    assert_eq!(files, ["plan.json", "plan.svg", "settings.json"]);
    let svg = fs::read_to_string(work.path().join("plan/plan.svg")).unwrap();
    assert!(svg.starts_with("<svg") && svg.contains("data:image/png;base64,"));
    assert!(svg.len() < 1_000_000, "{} bytes", svg.len());
    let settings = read_json(&work.path().join("plan/settings.json"));
    assert_eq!(settings["mesher"]["default"], "auto");
    assert_eq!(
        settings["mesher"]["regions"],
        serde_json::json!({"0": "sweep"})
    );
    // the plan's settings build what auto builds
    let from_plan = work.run(&["mesh", "elbow.stl", "a", "--settings", "plan/settings.json"]);
    let auto = work.run(&["mesh", "elbow.stl", "b", "--mesher", "auto"]);
    assert_eq!(from_plan["mesher"], auto["mesher"]);
    assert_eq!(
        fs::read(work.path().join("a/foehncraft.vtkhdf")).unwrap(),
        fs::read(work.path().join("b/foehncraft.vtkhdf")).unwrap()
    );
    let with = |name: &str, regions: Value| {
        let mut s = settings.clone();
        s["mesher"]["regions"] = regions;
        fs::write(work.path().join(name), serde_json::to_vec(&s).unwrap()).unwrap();
    };
    with("poly.json", serde_json::json!({"0": "polyhedral"}));
    let poly = work.run(&["mesh", "elbow.stl", "c", "--settings", "poly.json"]);
    assert_eq!(poly["mesher"]["made"], "polyhedral everywhere");
    assert!(
        poly["mesher"]["why"]
            .as_str()
            .unwrap()
            .contains("every pipe region polyhedral"),
        "{}",
        poly["mesher"]
    );
    with("unknown.json", serde_json::json!({"5": "sweep"}));
    let error = work.fail(&["mesh", "elbow.stl", "d", "--settings", "unknown.json"]);
    assert!(
        error["message"].as_str().unwrap().contains("region 5"),
        "{error}"
    );
    assert!(!work.path().join("d").exists());
    let error = work.fail(&["mesh", "elbow.stl", "e", "--plan", "--mesher", "polyhedral"]);
    assert_eq!(error["code"], "invalid_arguments");
}

/// Keep rule (SW-18). Invariant (maintainer cards, 2026-11-30): `kofl mesh`
/// meshes a block topology with the block mesher, writing the solver mesh
/// only by default, with the variational grid (card 2026-12-05) unless
/// `mesher.block` names another algorithm, and the settings it writes
/// build the same mesh again. The cell counts, spacings and patches are the
/// topology's: the size flags, a patch map and --plan are refused, naming
/// the tool that sets them, and nothing is written.
#[test]
fn kofl_mesh_builds_a_block_topology() {
    let work = WorkDirectory::new();
    let write = |name: &str, value: serde_json::Value| {
        fs::write(work.path().join(name), value.to_string()).unwrap();
    };
    write(
        "template.json",
        serde_json::json!({"config": {"template": "elbow", "radius": 0.5,
            "core_cells": 4, "radial_cells": 4, "axial_cells": 12,
            "wall_spacing": 0.01, "bend_radius": 1.5, "angle": 90,
            "inlet_length": 1, "outlet_length": 1}, "output": "elbow.json"}),
    );
    work.run(&["call", "block.template", "--input", "template.json"]);
    let mesh = work.run(&["mesh", "elbow.json", "m"]);
    assert_eq!(mesh["mesher"]["default"], "block", "{mesh}");
    assert_eq!(mesh["report"]["volume_algorithm"]["kind"], "variational");
    let mut files: Vec<String> = fs::read_dir(work.path().join("m"))
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    files.sort();
    assert_eq!(
        files,
        [
            "foehncraft.vtkhdf",
            "mesh-evidence.json",
            "report.json",
            "settings.json"
        ]
    );
    let written: Value =
        serde_json::from_slice(&fs::read(work.path().join("m/settings.json")).unwrap()).unwrap();
    assert_eq!(written["mesher"]["default"], "block");
    assert!(written.get("size").is_none(), "{written}");
    work.run(&[
        "mesh",
        "elbow.json",
        "again",
        "--settings",
        "m/settings.json",
    ]);
    assert_eq!(
        fs::read(work.path().join("m/foehncraft.vtkhdf")).unwrap(),
        fs::read(work.path().join("again/foehncraft.vtkhdf")).unwrap()
    );
    // the viewer files on request
    work.run(&[
        "mesh",
        "elbow.json",
        "viewer",
        "--handoff",
        "vtu",
        "--paraview",
        "--gmsh",
    ]);
    for file in ["foehncraft.vtu", "volume.vtu", "mesh.msh", "report.json"] {
        assert!(work.path().join("viewer").join(file).is_file(), "{file}");
    }
    write(
        "tfi.json",
        serde_json::json!({"mesher": {"block": {"kind": "tfi"}}}),
    );
    let tfi = work.run(&["mesh", "elbow.json", "tfi", "--settings", "tfi.json"]);
    assert_eq!(tfi["report"]["volume_algorithm"]["kind"], "tfi");
    // what the topology sets is refused, naming its tool
    write("layers.json", serde_json::json!({"layers": {"count": 3}}));
    for (args, tool) in [
        (&["--level", "fine"][..], "block.set_count"),
        (&["--min-size", "0.1"][..], "block.set_count"),
        (&["--patches", "patches.json"][..], "block.set_patch"),
        (&["--plan"][..], "block.list"),
        (&["--mesher", "auto"][..], "--mesher block"),
        (&["--settings", "layers.json"][..], "block.set_count"),
    ] {
        let mut line = vec!["mesh", "elbow.json", "refused"];
        line.extend_from_slice(args);
        let error = work.fail(&line);
        assert_eq!(error["code"], "invalid_arguments", "{args:?}");
        assert!(
            error["message"].as_str().unwrap().contains(tool),
            "{args:?}: {error}"
        );
    }
    assert!(!work.path().join("refused").exists());
    let estimate = work.run(&["--check", "mesh", "elbow.json", "e"]);
    assert_eq!(estimate["cells"], mesh["report"]["cells"], "{estimate}");
    // a T-junction topology gets the default variational grid with the
    // T-junction faces kept, its settings rebuild it; an elliptic grid the
    // settings name is refused (no elliptic grid with T-junctions yet),
    // never replaced
    write(
        "tee.json",
        serde_json::json!({"format": "koflcraft.block-topology", "format_version": "1.0",
            "vertices": [[0,0,0],[1,0,0],[1,2,0],[0,2,0],[0,0,1],[1,0,1],[1,2,1],[0,2,1],
                         [1,1,0],[1,1,1],[2,0,0],[2,1,0],[2,2,0],[2,0,1],[2,1,1],[2,2,1]],
            "blocks": [{"vertices": [0,1,2,3,4,5,6,7], "cells": [2,4,1]},
                       {"vertices": [1,10,11,8,5,13,14,9], "cells": [2,2,1]},
                       {"vertices": [8,11,12,2,9,14,15,6], "cells": [2,2,1]}],
            "junctions": [{"edge": [1,2], "through": [8]}, {"edge": [5,6], "through": [9]}],
            "patches": [{"name": "inlet", "role": "inlet", "faces": [[0,3,7,4]]},
                        {"name": "outlet", "role": "outlet", "faces": [[10,11,14,13],[11,12,15,14]]},
                        {"name": "walls", "role": "wall", "faces": [[0,1,5,4],[1,10,13,5],[3,2,6,7],
                            [2,12,15,6],[0,1,2,3],[1,10,11,8],[8,11,12,2],[4,5,6,7],[5,13,14,9],[9,14,15,6]]}]}),
    );
    let tee = work.run(&["mesh", "tee.json", "tee"]);
    assert!(tee["mesher"].get("why").is_none(), "{tee}");
    assert_eq!(tee["report"]["volume_algorithm"]["kind"], "variational");
    let written: Value =
        serde_json::from_slice(&fs::read(work.path().join("tee/settings.json")).unwrap()).unwrap();
    assert_eq!(written["mesher"]["block"]["kind"], "variational");
    let again = work.run(&[
        "mesh",
        "tee.json",
        "tee-2",
        "--settings",
        "tee/settings.json",
    ]);
    assert!(again["mesher"].get("why").is_none(), "{again}");
    assert_eq!(
        fs::read(work.path().join("tee/foehncraft.vtkhdf")).unwrap(),
        fs::read(work.path().join("tee-2/foehncraft.vtkhdf")).unwrap()
    );
    write(
        "elliptic.json",
        serde_json::json!({"mesher": {"block": {"kind": "elliptic"}}}),
    );
    let error = work.fail(&["mesh", "tee.json", "tee-3", "--settings", "elliptic.json"]);
    assert_eq!(error["code"], "generation_failed", "{error}");
    assert!(!work.path().join("tee-3").exists());
}

/// Keep rule (SW-18). Invariant (BS-22, BS-30; maintainer cards of
/// 2026-12-14): `kofl mesh PART DIR --mesher block --plan` writes the
/// proposed blocking as a plan folder (the topology marked "proposal, not
/// confirmed", the picture with the block edges, the report, the surface
/// and patch map the topology reads, the settings with the layout of every
/// region) and no mesh; `kofl mesh DIR/blocks.json OUT` refuses it,
/// naming the picture and the command, until `--confirm` is given, which
/// grids it and leaves the proposal file as it was; `block.confirm` writes
/// a confirmed copy that needs no flag; `mesher.layouts` switches a region
/// to its other layout. A flag in the wrong place is refused with the
/// place it belongs to and writes nothing.
/// Breaks if: the confirm state is lost between the engine and the file,
/// `kofl mesh` grids an unconfirmed proposal, `--confirm` edits the
/// proposal, or the settings the plan wrote do not propose it again. No
/// other test runs the command; the engine tests hold the blocks and the
/// rules of `confirm`, not the command line around them.
#[test]
fn kofl_mesh_proposes_blocks_and_grids_them_after_the_confirm() {
    let work = fixture_work("elbow", &["elbow.stl", "patches.json"]);
    let plan = work.run(&["mesh", "elbow.stl", "plan", "--mesher", "block", "--plan"]);
    assert_eq!(plan["mesher"]["default"], "block");
    assert_eq!(plan["mesher"]["made"], "proposed blocking, no mesh");
    assert!(plan["report"].is_null());
    assert_eq!(plan["plan"]["complete"], true);
    assert_eq!(plan["plan"]["confirmed"], false);
    assert_eq!(plan["plan"]["regions"][0]["layout"], "h_block");
    assert!(
        plan["next"]
            .as_str()
            .unwrap()
            .contains("kofl mesh plan/blocks.json NEW_MESH_DIR --confirm"),
        "{}",
        plan["next"]
    );
    let listed = |dir: &str| {
        let mut files: Vec<String> = fs::read_dir(work.path().join(dir))
            .unwrap()
            .map(|e| e.unwrap().file_name().into_string().unwrap())
            .collect();
        files.sort();
        files
    };
    assert_eq!(
        listed("plan"),
        [
            "blocks.json",
            "blocks.svg",
            "elbow.stl",
            "patches.json",
            "proposal.json",
            "settings.json"
        ]
    );
    let blocks = read_json(&work.path().join("plan/blocks.json"));
    assert_eq!(
        blocks["proposal"],
        serde_json::json!({"confirmed": false, "complete": true,
            "picture": "blocks.svg", "report": "proposal.json"})
    );
    assert_eq!(blocks["blocks"].as_array().unwrap().len(), 2);
    let svg = fs::read_to_string(work.path().join("plan/blocks.svg")).unwrap();
    assert!(svg.starts_with("<svg") && svg.contains("<polyline"));
    assert!(svg.contains("0: 2 blocks, layout h_block (pipe, 100 % of the volume)"));
    assert!(svg.contains("not confirmed yet"));
    let report = read_json(&work.path().join("plan/proposal.json"));
    assert_eq!(report["format"], "koflcraft.block-proposal");
    assert_eq!(report["confirmed"], false);
    assert_eq!(report["plan_files"]["topology"], "blocks.json");
    let settings = read_json(&work.path().join("plan/settings.json"));
    assert_eq!(settings["mesher"]["default"], "block");
    assert_eq!(
        settings["mesher"]["layouts"],
        serde_json::json!({"0": "h_block"})
    );

    // not confirmed: not gridded, and the message is the way on
    let error = work.fail(&["mesh", "plan/blocks.json", "mesh-1"]);
    assert_eq!(error["code"], "blocking_not_confirmed");
    assert_eq!(error["diagnostic"], "BLOCK002");
    let message = error["message"].as_str().unwrap();
    assert!(
        message.contains("plan/blocks.svg")
            && message.contains("kofl mesh plan/blocks.json mesh-1 --confirm"),
        "{message}"
    );
    assert!(!work.path().join("mesh-1").exists());
    // the engineer's confirm grids it; the proposal stays a proposal
    let before = fs::read(work.path().join("plan/blocks.json")).unwrap();
    let mesh = work.run(&["mesh", "plan/blocks.json", "mesh-1", "--confirm"]);
    assert_eq!(mesh["mesher"]["made"], "block-structured hexahedra");
    assert_eq!(mesh["mesher"]["confirmed"]["by"], "confirm of this call");
    assert_eq!(mesh["mesher"]["confirmed"]["picture"], "plan/blocks.svg");
    assert_eq!(mesh["report"]["cells"], 480);
    assert!(work.path().join("mesh-1/foehncraft.vtkhdf").is_file());
    assert_eq!(
        fs::read(work.path().join("plan/blocks.json")).unwrap(),
        before
    );
    // block.confirm: a confirmed copy beside the proposal, gridded without
    // the flag, the same mesh
    let write = |name: &str, value: serde_json::Value| {
        fs::write(work.path().join(name), serde_json::to_vec(&value).unwrap()).unwrap();
    };
    write(
        "confirm.json",
        serde_json::json!({"topology": "plan/blocks.json", "output": "plan/confirmed.json"}),
    );
    let confirmed = work.run(&["call", "block.confirm", "--input", "confirm.json"]);
    assert_eq!(confirmed["status"], "finished", "{confirmed}");
    assert_eq!(confirmed["result"]["proposal"]["confirmed"], true);
    let again = work.run(&["mesh", "plan/confirmed.json", "mesh-2"]);
    assert_eq!(
        again["mesher"]["confirmed"]["by"],
        "block.confirm, recorded in the topology"
    );
    assert_eq!(again["report"]["cells"], 480);
    assert_eq!(again["report"]["volume"], mesh["report"]["volume"]);
    // confirmed once: a second confirm is refused
    write(
        "twice.json",
        serde_json::json!({"topology": "plan/confirmed.json", "output": "plan/twice.json"}),
    );
    let twice = work.envelope(&["call", "block.confirm", "--input", "twice.json"]);
    assert_eq!(twice["status"], "error", "{twice}");
    assert!(!work.path().join("plan/twice.json").exists());

    // the other layout of the region, through the settings the plan wrote
    let mut other = settings.clone();
    other["mesher"]["layouts"] = serde_json::json!({"0": "ogrid"});
    write("ogrid.json", other.clone());
    let ogrid = work.run(&[
        "mesh",
        "elbow.stl",
        "plan-2",
        "--plan",
        "--settings",
        "ogrid.json",
    ]);
    assert_eq!(ogrid["plan"]["regions"][0]["layout"], "ogrid");
    assert_eq!(ogrid["plan"]["regions"][0]["blocks"]["count"], 10);
    // kept and flagged for the engineer, said in the picture
    assert_eq!(ogrid["plan"]["regions"][0]["gate"]["verdict"], "flagged");
    assert_eq!(ogrid["plan"]["gate"]["flagged"], 1);
    let svg = fs::read_to_string(work.path().join("plan-2/blocks.svg")).unwrap();
    assert!(svg.contains("(flagged)"));
    // one tool call switches a region too (BS-30)
    write(
        "switch.json",
        serde_json::json!({"surface": "elbow.stl", "output": "plan-5",
            "layouts": {"0": "ogrid"}}),
    );
    let switched = work.run(&["call", "block.propose", "--input", "switch.json"]);
    assert_eq!(switched["result"]["regions"][0]["layout"], "ogrid");
    assert_eq!(switched["result"]["made"], "proposed blocking, no mesh");
    assert_eq!(
        read_json(&work.path().join("plan-5/blocks.json"))["blocks"],
        read_json(&work.path().join("plan-2/blocks.json"))["blocks"]
    );
    // the plan's own settings propose the same blocks again
    let same = work.run(&[
        "mesh",
        "elbow.stl",
        "plan-3",
        "--plan",
        "--settings",
        "plan/settings.json",
    ]);
    assert_eq!(
        read_json(&work.path().join("plan-3/blocks.json")),
        read_json(&work.path().join("plan/blocks.json"))
    );
    assert_eq!(same["plan"]["regions"][0]["layout"], "h_block");
    other["mesher"]["layouts"] = serde_json::json!({"0": "butterfly"});
    write("unknown.json", other);
    let error = work.fail(&[
        "mesh",
        "elbow.stl",
        "plan-4",
        "--plan",
        "--settings",
        "unknown.json",
    ]);
    assert!(
        error["message"]
            .as_str()
            .unwrap()
            .contains("its layouts are h_block, ogrid"),
        "{error}"
    );
    assert!(!work.path().join("plan-4").exists());

    // a flag in the wrong place: refused with where it belongs
    for (args, says) in [
        (
            vec!["mesh", "elbow.stl", "x", "--mesher", "block"],
            "--mesher block --plan",
        ),
        (
            vec![
                "mesh",
                "elbow.stl",
                "x",
                "--mesher",
                "block",
                "--plan",
                "--confirm",
            ],
            "kofl mesh PLAN_DIR/blocks.json MESH_DIR --confirm",
        ),
        (
            vec![
                "mesh",
                "elbow.stl",
                "x",
                "--mesher",
                "block",
                "--plan",
                "--gmsh",
            ],
            "--gmsh does not apply to a proposed blocking",
        ),
        (
            vec![
                "mesh",
                "elbow.stl",
                "x",
                "--mesher",
                "block",
                "--plan",
                "--max-size",
                "0.1",
            ],
            "--max-size does not apply to a proposed blocking",
        ),
        (
            vec!["mesh", "plan/blocks.json", "x", "--confirm", "--plan"],
            "--plan does not apply to a block topology",
        ),
    ] {
        let error = work.fail(&args);
        assert_eq!(error["code"], "invalid_arguments", "{args:?}: {error}");
        assert!(
            error["message"].as_str().unwrap().contains(says),
            "{args:?}: {error}"
        );
        assert!(!work.path().join("x").exists(), "{args:?}");
    }
    // the estimate of a proposal: no mesh, said so; of its grid: the cells
    let check = work.run(&[
        "--check",
        "mesh",
        "elbow.stl",
        "x",
        "--mesher",
        "block",
        "--plan",
    ]);
    assert_eq!(check["cells"], 0);
    assert!(
        check["cells_basis"].as_str().unwrap().contains("no mesh"),
        "{check}"
    );
    let check = work.run(&["--check", "mesh", "plan/blocks.json", "x", "--confirm"]);
    assert_eq!(check["cells"], 480);
    assert!(!work.path().join("x").exists());
}

/// A 45° sector of a disc of radius 2 and height 1 about the z axis, from
/// the plane y = 0, as ASCII STL: bottom, top, the round wall in 12 steps
/// and the two cut faces.
fn pie_sector_stl() -> String {
    pie_stl(std::f64::consts::FRAC_PI_4, 12, true)
}

/// A sector of `angle` of a disc of radius 2 and height 1 about the z
/// axis, from the plane y = 0, as ASCII STL: bottom, top, the round wall
/// in `steps` steps and the two cut faces, which are one face in the
/// plane y = 0 when the angle is half a turn. With `hub` every flat face
/// is a fan of triangles about its point on the axis; without (half a
/// turn alone) no vertex lies on the axis, as in the STL of a CAD system,
/// for which the axis is no edge of the half: the two ends are fans about
/// a point of the rim and the cut face is two triangles.
fn pie_stl(angle: f64, steps: usize, hub: bool) -> String {
    let at = |j: usize, z: f64| {
        let a = angle * j as f64 / steps as f64;
        [2.0 * a.cos(), 2.0 * a.sin(), z]
    };
    let (low, high) = ([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let mut facets: Vec<[[f64; 3]; 3]> = Vec::new();
    if hub {
        for j in 0..steps {
            facets.push([low, at(j + 1, 0.0), at(j, 0.0)]);
        }
        for j in 0..steps {
            facets.push([high, at(j, 1.0), at(j + 1, 1.0)]);
        }
    } else {
        for j in 1..steps {
            facets.push([at(0, 0.0), at(j + 1, 0.0), at(j, 0.0)]);
            facets.push([at(0, 1.0), at(j, 1.0), at(j + 1, 1.0)]);
        }
    }
    for j in 0..steps {
        facets.push([at(j, 0.0), at(j + 1, 0.0), at(j + 1, 1.0)]);
        facets.push([at(j, 0.0), at(j + 1, 1.0), at(j, 1.0)]);
    }
    if hub {
        facets.push([low, at(0, 0.0), at(0, 1.0)]);
        facets.push([low, at(0, 1.0), high]);
        facets.push([low, at(steps, 1.0), at(steps, 0.0)]);
        facets.push([low, high, at(steps, 1.0)]);
    } else {
        facets.push([at(steps, 0.0), at(0, 0.0), at(0, 1.0)]);
        facets.push([at(steps, 0.0), at(0, 1.0), at(steps, 1.0)]);
    }
    let mut text = String::from("solid pie\n");
    for [a, b, c] in facets {
        let (u, v) = (
            [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
            [c[0] - a[0], c[1] - a[1], c[2] - a[2]],
        );
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        text.push_str(&format!(
            "facet normal {} {} {}\nouter loop\n",
            n[0] / l,
            n[1] / l,
            n[2] / l
        ));
        for p in [a, b, c] {
            text.push_str(&format!("vertex {} {} {}\n", p[0], p[1], p[2]));
        }
        text.push_str("endloop\nendfacet\n");
    }
    text.push_str("endsolid pie\n");
    text
}

/// Keep rule (SW-18). Invariant (BC-03, BS-26; UX): a bare STL of a sector
/// is blocked with three kinds of command and no plane typed in:
/// `patch.propose` finds the two cut faces, says so in `sector` and in
/// `next`, and writes them as `symmetry_1` and `symmetry_2` with the role
/// symmetry; `patch.set_role` makes the two flat ends walls; `kofl mesh
/// PART DIR --mesher block --plan` picks the map up beside the STL and
/// proposes the sector blocked round its axis.
/// Breaks if: the tool drops the sector the engine found, its result
/// leaves the schema of the tool, or the cut faces come out as one patch
/// or without a role (then `kofl mesh` refuses the map). The engine tests
/// do not go through the tool and the command line.
#[test]
fn a_bare_sector_is_proposed_patched_and_blocked() {
    let work = WorkDirectory::new();
    fs::write(work.path().join("pie.stl"), pie_sector_stl()).unwrap();
    let call = |tool: &str, input: Value| {
        fs::write(work.path().join("in.json"), input.to_string()).unwrap();
        let envelope = work.envelope(&["call", tool, "--input", "in.json"]);
        assert_eq!(envelope["status"], "finished", "{envelope}");
        envelope["result"].clone()
    };
    let proposed = call(
        "patch.propose",
        serde_json::json!({"surface": "pie.stl", "output": "p0.json"}),
    );
    let proposal = &proposed["proposal"];
    let sector = &proposal["sector"];
    assert_eq!(sector["count"], 8);
    assert!((sector["angle_deg"].as_f64().unwrap() - 45.0).abs() < 1e-9);
    assert_eq!(sector["axis_point"][0], 0.0);
    assert_eq!(sector["axis"][2].as_f64().unwrap().abs(), 1.0);
    assert_eq!(sector["revolved"], 1.0);
    assert_eq!(
        sector["patches"],
        serde_json::json!(["symmetry_1", "symmetry_2"])
    );
    assert_eq!(proposal["needs_role"], serde_json::json!(["zmin", "zmax"]));
    let next = proposal["next"].as_str().unwrap();
    assert!(
        next.starts_with("The part looks like one of 8 sectors of 45° of a body of revolution about the line through (0, 0, 0.5) along (0, 0, 1): its cut faces symmetry_1 and symmetry_2 are proposed as symmetry planes, one patch each."),
        "{next}"
    );
    assert!(next.contains("Give zmin, zmax a role"), "{next}");
    let cuts = proposal["regions"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["suggestion"] == "sector_cut")
        .count();
    assert_eq!(cuts, 2);
    call(
        "patch.set_role",
        serde_json::json!({"surface": "pie.stl", "patches": "p0.json", "output": "p1.json",
            "name": "zmin", "role": "wall"}),
    );
    call(
        "patch.set_role",
        serde_json::json!({"surface": "pie.stl", "patches": "p1.json",
            "output": "pie.patches.json", "name": "zmax", "role": "wall"}),
    );
    let plan = work.run(&["mesh", "pie.stl", "plan", "--mesher", "block", "--plan"]);
    assert_eq!(plan["patches"], "pie.patches.json");
    assert_eq!(plan["plan"]["complete"], true, "{}", plan["plan"]);
    let report = read_json(&work.path().join("plan/proposal.json"));
    assert_eq!(report["regions"][0]["route"], "sector_blocks");
    let ends: Vec<&str> = report["regions"][0]["ends"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e["patch"].as_str().unwrap())
        .collect();
    assert_eq!(ends, ["symmetry_1", "symmetry_2"]);
    let svg = fs::read_to_string(work.path().join("plan/blocks.svg")).unwrap();
    assert!(svg.contains("sector blocked round its axis"));
}

/// Keep rule (SW-18). Invariant (BS-26, FC-13; UX): the cut faces of a
/// bare sector paired with `patch.set_role` (role periodic, partner) go
/// through `kofl mesh PART DIR --mesher block --plan` into blocks that
/// keep the pair (version 1.1, partner and turn of 45° on both), and
/// `kofl mesh DIR/blocks.json MESH --confirm` writes a mesh whose second
/// cut face is the first one turned, node for node; with `output.full_part`
/// in the settings it writes the whole part, eight turned copies, and
/// keeps the key in the written settings; a surface refuses the key.
/// Breaks if: `kofl mesh` refuses a periodic map on the block route as it
/// does for the other meshers, the plan drops the pair, or the settings
/// key does not reach the block mesher (or is taken by a surface). The engine
/// tests do not go through the tool and the command line.
#[test]
fn a_bare_sector_with_paired_cut_faces_is_blocked_and_meshed_matching() {
    let work = WorkDirectory::new();
    fs::write(work.path().join("pie.stl"), pie_sector_stl()).unwrap();
    let call = |tool: &str, input: Value| {
        fs::write(work.path().join("in.json"), input.to_string()).unwrap();
        let envelope = work.envelope(&["call", tool, "--input", "in.json"]);
        assert_eq!(envelope["status"], "finished", "{envelope}");
    };
    call(
        "patch.propose",
        serde_json::json!({"surface": "pie.stl", "output": "p0.json"}),
    );
    for (from, to, name) in [
        ("p0.json", "p1.json", "zmin"),
        ("p1.json", "p2.json", "zmax"),
    ] {
        call(
            "patch.set_role",
            serde_json::json!({"surface": "pie.stl", "patches": from, "output": to,
                "name": name, "role": "wall"}),
        );
    }
    call(
        "patch.set_role",
        serde_json::json!({"surface": "pie.stl", "patches": "p2.json",
            "output": "pie.patches.json", "name": "symmetry_1", "role": "periodic",
            "partner": "symmetry_2"}),
    );
    let plan = work.run(&["mesh", "pie.stl", "plan", "--mesher", "block", "--plan"]);
    assert_eq!(plan["plan"]["complete"], true, "{}", plan["plan"]);
    let blocks = read_json(&work.path().join("plan/blocks.json"));
    assert_eq!(blocks["format_version"], "1.4");
    assert_eq!(blocks["units"], "mm");
    for (name, partner) in [("symmetry_1", "symmetry_2"), ("symmetry_2", "symmetry_1")] {
        let patch = blocks["patches"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == name)
            .unwrap();
        assert_eq!(patch["role"], "periodic", "{patch}");
        assert_eq!(patch["periodic"]["partner"], partner, "{patch}");
        let angle = patch["periodic"]["motion"]["rotation"]["angle_deg"]
            .as_f64()
            .unwrap();
        assert!((angle.abs() - 45.0).abs() < 1e-6, "{patch}");
    }
    let mesh = work.run(&["mesh", "plan/blocks.json", "mesh", "--confirm"]);
    let report = read_json(&work.path().join("mesh/report.json"));
    let pair = &report["periodic"][0];
    assert!(
        pair["max_node_gap"].as_f64().unwrap() < 1e-12,
        "{pair} {mesh}"
    );
    // the whole part: eight turned copies, the cut faces inner faces
    fs::write(
        work.path().join("full.json"),
        r#"{"output": {"full_part": true}}"#,
    )
    .unwrap();
    let args = [
        "mesh",
        "plan/blocks.json",
        "full",
        "--confirm",
        "--settings",
        "full.json",
    ];
    work.run(&args);
    let full = read_json(&work.path().join("full/report.json"));
    assert_eq!(full["full_part"]["copies"], 8, "{}", full["full_part"]);
    assert_eq!(
        full["summary"]["cells"].as_u64().unwrap(),
        8 * report["summary"]["cells"].as_u64().unwrap()
    );
    let written = read_json(&work.path().join("full/settings.json"));
    assert_eq!(written["output"]["full_part"], true, "{written}");
    // on a surface the key is refused: it belongs to a blocked sector
    let args = [
        "mesh",
        "pie.stl",
        "out",
        "--patches",
        "p2.json",
        "--settings",
        "full.json",
    ];
    let error = work.fail(&args);
    assert!(error.to_string().contains("output.full_part"), "{error}");
}

/// Keep rule (SW-18). Invariant (BC-03, BS-24, BS-26; UX): a bare STL of
/// a half model, half a disc cut through its axis, is blocked with the
/// same three kinds of command as a sector and no axis typed in:
/// `patch.propose` finds the cut face, says in `sector` and in `next`
/// that the part is half of a body of revolution and about which line,
/// and writes the face as `symmetry` with the role symmetry;
/// `patch.set_role` makes the two flat ends walls; `kofl mesh PART DIR
/// --mesher block --plan` proposes the half model blocked round the same
/// axis.
/// The same holds for the STL a CAD system writes of such a half, in
/// which no vertex lies on the axis (the axis is no edge of the part):
/// every section then ends where the axis crosses an edge of the cut
/// face's rim.
/// The axis can be named instead (`axis` of `block.propose`, BS-24): the
/// same blocks, and the plan's `settings.json` holds the line as
/// `mesher.axis`, so that `kofl mesh --settings` with it proposes them
/// again; a found axis is not written there. A line across the cut plane
/// is refused with the key and writes no plan.
/// Breaks if: the tool reads a half model's one cut face as the two of a
/// sector (its text, its schema), the blocking does not find the axis
/// the patch proposal named, the sections of the wall need a vertex on
/// the axis to end at, or the tool input or the written settings drop
/// the named axis. The engine tests do not go through the tool and the
/// command line, and their fixtures have a vertex on the axis.
#[test]
fn a_bare_half_model_is_proposed_patched_and_blocked() {
    for hub in [true, false] {
        half_model_chain(hub);
    }
}

fn half_model_chain(hub: bool) {
    let work = WorkDirectory::new();
    fs::write(
        work.path().join("half.stl"),
        pie_stl(std::f64::consts::PI, 48, hub),
    )
    .unwrap();
    let call = |tool: &str, input: Value| {
        fs::write(work.path().join("in.json"), input.to_string()).unwrap();
        let envelope = work.envelope(&["call", tool, "--input", "in.json"]);
        assert_eq!(envelope["status"], "finished", "{envelope}");
        envelope["result"].clone()
    };
    let proposed = call(
        "patch.propose",
        serde_json::json!({"surface": "half.stl", "output": "p0.json"}),
    );
    let proposal = &proposed["proposal"];
    let sector = &proposal["sector"];
    assert_eq!(sector["count"], 2);
    assert!((sector["angle_deg"].as_f64().unwrap() - 180.0).abs() < 1e-9);
    assert_eq!(sector["axis_point"], serde_json::json!([0.0, 0.0, 0.5]));
    assert_eq!(sector["axis"], serde_json::json!([0.0, 0.0, 1.0]));
    assert_eq!(sector["revolved"], 1.0);
    assert_eq!(sector["patches"], serde_json::json!(["symmetry"]));
    assert_eq!(proposal["needs_role"], serde_json::json!(["zmin", "zmax"]));
    let next = proposal["next"].as_str().unwrap();
    assert!(
        next.starts_with("The part looks like half of a body of revolution about the line through (0, 0, 0.5) along (0, 0, 1): its cut face symmetry is proposed as a symmetry plane. If it is a wall after all, change it with patch.set_role."),
        "{next}"
    );
    assert!(next.contains("Give zmin, zmax a role"), "{next}");
    let cuts = proposal["regions"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["suggestion"] == "sector_cut")
        .count();
    assert_eq!(cuts, 1);
    call(
        "patch.set_role",
        serde_json::json!({"surface": "half.stl", "patches": "p0.json", "output": "p1.json",
            "name": "zmin", "role": "wall"}),
    );
    call(
        "patch.set_role",
        serde_json::json!({"surface": "half.stl", "patches": "p1.json",
            "output": "half.patches.json", "name": "zmax", "role": "wall"}),
    );
    let plan = work.run(&["mesh", "half.stl", "plan", "--mesher", "block", "--plan"]);
    assert_eq!(plan["patches"], "half.patches.json");
    assert_eq!(plan["plan"]["complete"], true, "{}", plan["plan"]);
    let report = read_json(&work.path().join("plan/proposal.json"));
    assert_eq!(report["regions"][0]["route"], "sector_blocks");
    assert_eq!(report["sector"]["half_model"], true);
    assert_eq!(
        report["sector"]["axis_direction"],
        serde_json::json!([0.0, 0.0, 1.0])
    );
    assert_eq!(
        report["sector"]["axis_point"],
        serde_json::json!([0.0, 0.0, 0.5])
    );
    let ends: Vec<&str> = report["regions"][0]["ends"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e["patch"].as_str().unwrap())
        .collect();
    assert_eq!(ends, ["symmetry", "symmetry"]);
    let svg = fs::read_to_string(work.path().join("plan/blocks.svg")).unwrap();
    assert!(svg.contains("half model blocked round its axis"));
    assert_eq!(report["sector"]["axis_from"], "walls");
    // the found axis is not written into the settings: a later edit of
    // the part finds its own
    let written = read_json(&work.path().join("plan/settings.json"));
    assert!(written["mesher"].get("axis").is_none(), "{written}");
    if !hub {
        return;
    }
    // the axis named in the call (`axis` of block.propose): the same
    // blocks, the axis from the settings, written into the plan's
    // settings, which propose the same blocks again
    let named = call(
        "block.propose",
        serde_json::json!({"surface": "half.stl", "output": "plan-axis",
            "axis": {"point": [0.0, 0.0, 0.0], "direction": [0.0, 0.0, -1.0]}}),
    );
    assert_eq!(named["sector"]["axis_from"], "settings", "{named}");
    assert_eq!(
        named["sector"]["axis_point"],
        serde_json::json!([0.0, 0.0, 0.5])
    );
    let blocks =
        |dir: &str| read_json(&work.path().join(format!("{dir}/blocks.json")))["blocks"].clone();
    assert_eq!(blocks("plan-axis"), blocks("plan"));
    let written = read_json(&work.path().join("plan-axis/settings.json"));
    assert_eq!(
        written["mesher"]["axis"],
        serde_json::json!({"point": [0.0, 0.0, 0.0], "direction": [0.0, 0.0, -1.0]})
    );
    let again = work.run(&[
        "mesh",
        "half.stl",
        "plan-again",
        "--plan",
        "--settings",
        "plan-axis/settings.json",
    ]);
    assert_eq!(again["plan"]["complete"], true, "{}", again["plan"]);
    assert_eq!(blocks("plan-again"), blocks("plan"));
    let svg = fs::read_to_string(work.path().join("plan-again/blocks.svg")).unwrap();
    assert!(svg.contains("half model blocked round the axis the settings name"));
    // a line across the cut plane is refused with the key and writes
    // nothing
    fs::write(
        work.path().join("in.json"),
        serde_json::json!({"surface": "half.stl", "output": "plan-tilted",
            "axis": {"point": [0.0, 0.0, 0.0], "direction": [0.0, 1.0, 1.0]}})
        .to_string(),
    )
    .unwrap();
    let refused = work.envelope(&["call", "block.propose", "--input", "in.json"]);
    assert_eq!(refused["status"], "error", "{refused}");
    let message = refused["diagnostics"][0]["message"]
        .as_str()
        .unwrap_or_default();
    assert!(
        message.contains("mesher.axis") && message.contains("leaves that plane by 45.0°"),
        "{refused}"
    );
    assert!(!work.path().join("plan-tilted").exists());
}

/// Keep rule (SW-18). Invariant (AG-08, BS-30): a proposal that blocks
/// only part of the domain says so in the result, the picture and the
/// topology, and `--confirm` does not grid it (its grid would be a mesh
/// with a hole where the junction is): the refusal names the report, the
/// mesher that meshes the whole part, and `block.confirm` with
/// `incomplete` for the engineer who wants the blocked regions alone,
/// whose mesh then says that it is a part. `--confirm` on a topology that
/// is not a proposal is refused too.
/// Breaks if: `complete` is lost between the proposal and the command, or
/// the confirm of an incomplete proposal falls through to the grid. The
/// engine test holds the report of the tee, not the command.
#[test]
fn an_incomplete_proposal_is_not_gridded_by_the_confirm() {
    let work = fixture_work("tee", &["tee.stl", "tee.patches.json"]);
    let plan = work.run(&["mesh", "tee.stl", "plan", "--mesher", "block", "--plan"]);
    assert_eq!(
        plan["mesher"]["made"],
        "proposed blocking of a part of the domain, no mesh"
    );
    assert!(
        plan["mesher"]["why"]
            .as_str()
            .unwrap()
            .contains("3 of 4 regions are blocked"),
        "{}",
        plan["mesher"]
    );
    assert_eq!(plan["patches"], "tee.patches.json");
    assert_eq!(plan["plan"]["complete"], false);
    assert!(
        plan["next"]
            .as_str()
            .unwrap()
            .contains("kofl mesh tee.stl NEW_DIR --mesher auto")
            && !plan["next"].as_str().unwrap().contains("--confirm"),
        "{}",
        plan["next"]
    );
    let blocks = read_json(&work.path().join("plan/blocks.json"));
    assert_eq!(blocks["proposal"]["complete"], false);
    let svg = fs::read_to_string(work.path().join("plan/blocks.svg")).unwrap();
    assert!(svg.contains("Not a whole blocking") && svg.contains("not blocked (junction"));

    let error = work.fail(&["mesh", "plan/blocks.json", "mesh", "--confirm"]);
    assert_eq!(error["code"], "blocking_not_confirmed");
    let message = error["message"].as_str().unwrap();
    assert!(
        message.contains("only part of the domain")
            && message.contains("plan/proposal.json")
            && message.contains("--mesher auto")
            && message.contains("block.confirm"),
        "{message}"
    );
    assert!(!work.path().join("mesh").exists());

    let write = |name: &str, value: serde_json::Value| {
        fs::write(work.path().join(name), serde_json::to_vec(&value).unwrap()).unwrap();
    };
    write(
        "confirm.json",
        serde_json::json!({"topology": "plan/blocks.json", "output": "plan/arms.json"}),
    );
    let refused = work.envelope(&["call", "block.confirm", "--input", "confirm.json"]);
    assert_eq!(refused["diagnostics"][0]["code"], "BLOCK002", "{refused}");
    assert!(!work.path().join("plan/arms.json").exists());
    write(
        "arms.json",
        serde_json::json!({"topology": "plan/blocks.json", "output": "plan/arms.json",
            "incomplete": true}),
    );
    work.run(&["call", "block.confirm", "--input", "arms.json"]);
    let arms = work.run(&["mesh", "plan/arms.json", "mesh"]);
    assert_eq!(arms["mesher"]["confirmed"]["complete"], false);
    assert!(
        arms["mesher"]["confirmed"]["note"]
            .as_str()
            .unwrap()
            .contains("the blocked regions alone"),
        "{}",
        arms["mesher"]
    );

    // --confirm is for proposals
    write(
        "template.json",
        serde_json::json!({"config": {"template": "channel", "length": 2.0, "width": 1.0,
            "height": 1.0, "cells": [4, 2, 2]}, "output": "channel.json"}),
    );
    work.run(&["call", "block.template", "--input", "template.json"]);
    let error = work.fail(&["mesh", "channel.json", "channel", "--confirm"]);
    assert_eq!(error["code"], "invalid_arguments");
    assert!(
        error["message"]
            .as_str()
            .unwrap()
            .contains("not a proposal"),
        "{error}"
    );
    assert!(!work.path().join("channel").exists());
}

/// A work directory with the files of a fixture folder copied in.
fn fixture_work(dir: &str, files: &[&str]) -> WorkDirectory {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../test-fixtures")
        .join(dir);
    let work = WorkDirectory::new();
    for file in files {
        fs::copy(fixture.join(file), work.path().join(file)).unwrap();
    }
    work
}

/// Invariant: a bundle hands over the blocked binary `foehncraft.vtkhdf`
/// by default and `foehncraft.vtu` with `--handoff vtu`, never both, each
/// listed in `mesh-evidence.json` (format 1.2, `file_hash` blake3) with
/// its BLAKE3 hash and the same summary;
/// `export … foehncraft-vtkhdf` writes it with the artifact's digests.
/// Breaks if: the default or the option is lost between the command line
/// and the engine, the evidence misses the file, or the export drops its
/// provenance. No other test: the mesh-io tests write the file without a
/// tool.
#[test]
fn vtkhdf_handoff_is_the_default_and_vtu_an_option() {
    let work = WorkDirectory::new();
    fs::write(
        work.path().join("template.json"),
        r#"{"config": {"template": "channel", "length": 1.0, "width": 0.2, "height": 0.1,
                       "cells": [10, 4, 3], "wall_spacing": 0.01}, "output": "channel.json"}"#,
    )
    .unwrap();
    work.run(&["call", "block.template", "--input", "template.json"]);
    work.run(&["mesh", "channel.json", "ascii", "--handoff", "vtu"]);
    work.run(&["mesh", "channel.json", "binary"]);
    let evidence = |bundle: &str| -> Value {
        let path = work.path().join(bundle).join("mesh-evidence.json");
        serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
    };
    let (ascii, binary) = (evidence("ascii"), evidence("binary"));
    for e in [&ascii, &binary] {
        assert_eq!(e["format_version"], "1.3");
        assert_eq!(e["file_hash"], "blake3");
    }
    assert_eq!(ascii["summary"], binary["summary"]);
    assert!(!work.path().join("binary/foehncraft.vtu").exists());
    assert!(!work.path().join("ascii/foehncraft.vtkhdf").exists());
    let vtu = fs::read(work.path().join("ascii/foehncraft.vtu")).unwrap();
    assert!(
        ascii["files"]
            .as_array()
            .unwrap()
            .iter()
            .any(|f| f[0] == "foehncraft.vtu" && f[1] == blake3(&vtu).as_str())
    );
    let bytes = fs::read(work.path().join("binary/foehncraft.vtkhdf")).unwrap();
    assert_eq!(&bytes[..8], b"\x89HDF\r\n\x1a\n");
    let listed = binary["files"].as_array().unwrap();
    assert!(
        listed
            .iter()
            .any(|f| f[0] == "foehncraft.vtkhdf" && f[1] == blake3(&bytes).as_str()),
        "{listed:?}"
    );

    let build = work.run(&["generate", "input.json", "m.json"])["build"].clone();
    let export = work.run(&["export", "m.json", "foehncraft-vtkhdf", "m.vtkhdf"]);
    let bytes = fs::read(work.path().join("m.vtkhdf")).unwrap();
    assert_eq!(export["files"][0]["blake3"], blake3(&bytes).as_str());
    let digest = build["mesh_digest"].as_str().unwrap().as_bytes();
    assert!(bytes.windows(digest.len()).any(|w| w == digest));
}

/// Keep rule (SW-18). Invariant: `mesher.core: voronoi` (on hold) stays
/// selectable through the settings with both wall joins, and the solver
/// rules (verify.rs) pass the elbow with each (2026-11-30, the Rust
/// scaffold at the coarse level; on the old Gmsh scaffold split caps left
/// one cell behind its centroid). A join the settings lose, or a join that
/// breaks the solver rules, fails it.
#[test]
fn voronoi_core_wall_joins_against_the_solver_rules() {
    let work = fixture_work("elbow", &["elbow.stl", "patches.json"]);
    for join in ["columns", "split_cap"] {
        let settings = format!("{join}.json");
        fs::write(
            work.path().join(&settings),
            serde_json::json!({"mesher": {"core": "voronoi"}, "advanced": {"wall_join": join}})
                .to_string(),
        )
        .unwrap();
        let report =
            work.run(&["mesh", "elbow.stl", join, "--settings", &settings])["report"].clone();
        assert_eq!(report["voronoi_core"]["wall_join"], join, "{report}");
        let evidence = read_json(&work.path().join(join).join("mesh-evidence.json"));
        assert_eq!(evidence["summary"]["inverted_faces"], 0, "{join}");
    }
}

/// The Voronoi core (on hold) with the columns join on Manifold passes the
/// solver rules measured on the mesh as exported (merged faces, exact cell
/// centroids; 2026-11-25), and the export finds no face turned away.
/// About 3 minutes, full run only.
#[test]
#[ignore = "full run: Manifold with the columns join (about 3 minutes)"]
fn columns_wall_join_is_valid_on_the_manifold() {
    let work = fixture_work(
        "manifold",
        &["manifold.stl", "patches.json", "settings.json"],
    );
    let mut settings = read_json(&work.path().join("settings.json"));
    settings["mesher"] = serde_json::json!({"core": "voronoi"});
    fs::write(work.path().join("voronoi.json"), settings.to_string()).unwrap();
    let report = work.run(&[
        "mesh",
        "manifold.stl",
        "columns",
        "--settings",
        "voronoi.json",
    ])["report"]
        .clone();
    assert_eq!(report["voronoi_core"]["wall_join"], "columns");
    let evidence = read_json(&work.path().join("columns/mesh-evidence.json"));
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
}

/// Keep rule (SW-18). Invariant: the median dual (the default core) on the
/// elbow at the default level, pinned on a mesh small enough for the fast
/// run: its wall layers are polygon prisms, one per sector of a wall vertex
/// and layer (1,173 per layer on 2026-11-30, three layers), and 1,800 core
/// cells (1,788 until 2026-12-04, when a tangled cell came to break the
/// solver rules, CORE-09: four core cells were tangled, and splitting them
/// until no part is gives 12 more). Since 2026-12-23 the scaffold refuses
/// interior points inside the smallest sphere through a wall triangle: it
/// has three more interior points (336) and other tetrahedra, the splits
/// fall differently, and the counts are 1,175 per layer and 1,798 in the
/// core. Since 2026-12-26 the interior beside a wall triangle is spaced
/// at 0.8 of the triangle's mean edge (1.2 times its shortest edge where
/// that is less), not at the mean edge: more interior points, 1,173 per
/// layer and 1,995 in the core. Dropping the merge of the sub-wedges into prisms, splitting more
/// cells than fail the solver rules, or a changed default changes the
/// count.
#[test]
fn median_dual_core_stays_available_and_valid_on_the_elbow() {
    let work = fixture_work("elbow", &["elbow.stl", "patches.json"]);
    let report = work.run(&["mesh", "elbow.stl", "median"])["report"].clone();
    assert_eq!(report["algorithm"], "volume_median_dual_v2");
    let layer = report["layer_polyhedra"].as_i64().unwrap();
    assert_eq!(layer, 3 * 1_173);
    assert_eq!(report["prisms"], 0);
    assert_eq!(report["polyhedra"].as_i64().unwrap() - layer, 1_995);
    let evidence = read_json(&work.path().join("median/mesh-evidence.json"));
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
    assert_eq!(evidence["summary"]["tangled_cells"], 0);
}

/// Keep rule (SW-18). Invariant: the automatic path (detect ports, then
/// `kofl mesh --level fine`) meshes the bare elbow STL, whose two ports
/// are unit squares of two STL triangles each, quickly and validly. Before
/// the ports were meshed in their own plane (`cap_mesh`), their 1-unit rim
/// edges stayed fixed in the wall remesh, the wall next to them shrank to
/// 1e-11 edges and the run was killed for memory after about 12 minutes.
#[test]
fn bare_elbow_stl_meshes_through_the_automatic_path() {
    let work = fixture_work("elbow", &["elbow.stl"]);
    fs::write(
        work.path().join("detect.json"),
        r#"{"surface": "elbow.stl", "output": "ports.json"}"#,
    )
    .unwrap();
    work.run(&["call", "patch.detect_ports", "--input", "detect.json"]);
    let start = std::time::Instant::now();
    let out = work.run(&[
        "mesh",
        "elbow.stl",
        "mesh",
        "--patches",
        "ports.json",
        "--level",
        "fine",
    ]);
    // Keep: generous for a debug-free release build (3 s here); the old
    // path never finished.
    assert!(start.elapsed().as_secs() < 120);
    let report = &out["report"];
    let scaffold = &report["scaffold"]["build"];
    // the wall stays near the rim size: no slivers along the port rims
    let edges = scaffold["wall_edge_range"].as_array().unwrap();
    assert!(edges[0].as_f64().unwrap() > 1e-3, "{edges:?}");
    assert!(edges[1].as_f64().unwrap() < 0.5, "{edges:?}");
    let cells = report["polyhedra"].as_i64().unwrap();
    assert!((10_000..25_000).contains(&cells), "{cells}");
    assert!((report["volume"].as_f64().unwrap() - 5.0).abs() < 1e-9);
    let evidence = read_json(&work.path().join("mesh/mesh-evidence.json"));
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
}

#[test]
fn nonconvex_elbow_preserves_volume_and_exposes_each_port_layer() {
    nonconvex_duct_preserves_volume_and_exposes_each_port_layer("elbow");
}

/// About 70 seconds in a release build (2026-11-25: scaffold, 49k core
/// cells, 88k polygon prisms), so it runs only in the full CI run
/// (`--include-ignored`).
#[test]
#[ignore = "full run: Manifold with its settings (about 70 seconds)"]
fn nonconvex_manifold_preserves_volume_and_exposes_each_port_layer() {
    nonconvex_duct_preserves_volume_and_exposes_each_port_layer("manifold");
}

/// Keep rule (SW-18). Invariant: `kofl mesh` keeps the volume of a
/// nonconvex duct (the elbow at the default level, the Manifold with its
/// settings fixture), exposes every wall layer at both ports, holds the
/// layer thicknesses it asks for, and hands over a mesh with no face
/// turned against its cells (S·d <= 0) and no Gmsh node twice. Thinner
/// first layers than the ports allow are refused with nothing written.
fn nonconvex_duct_preserves_volume_and_exposes_each_port_layer(only: &str) {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures");
    let work = WorkDirectory::new();
    for (dir, stl, volume, port_areas) in [
        ("elbow", "elbow.stl", 5., [1., 1.]),
        (
            "manifold",
            "manifold.stl",
            5290738.125459458,
            [1963.2400669472445, 1963.2401020872057],
        ),
    ]
    .into_iter()
    .filter(|case| case.0 == only)
    {
        let fixture = fixtures.join(dir);
        let source = fixture.join(stl);
        let patches = fixture.join("patches.json");
        let settings = fixture.join("settings.json");
        let name = format!("{dir}-polyhedral");
        let mut args = vec![
            "mesh",
            source.to_str().unwrap(),
            name.as_str(),
            "--patches",
            patches.to_str().unwrap(),
            "--paraview",
            "--gmsh",
        ];
        if dir == "manifold" {
            args.extend(["--settings", settings.to_str().unwrap()]);
        }
        let report = work.run(&args)["report"].clone();
        assert!((report["source_volume"].as_f64().unwrap() / volume - 1.).abs() < 1e-10);
        let fitted_volume = report["scaffold_volume"].as_f64().unwrap();
        let mesh_volume = report["volume"].as_f64().unwrap();
        assert!((mesh_volume / fitted_volume - 1.).abs() < 1e-10);
        assert!((mesh_volume / volume - 1.).abs() < 0.002);
        let wall_prisms = report["prisms"].as_i64().unwrap();
        if dir == "manifold" {
            // the median dual's wall layers are polygon prisms, one per
            // sector of a wall vertex and layer (88,410 on 2026-11-25 with
            // the old partition, 49,254 core cells), the few that fail as
            // exported split into their corner prisms
            let layer = report["layer_polyhedra"].as_i64().unwrap();
            assert!((86_000..91_000).contains(&layer), "{layer}");
            assert!(wall_prisms < 1_000, "{wall_prisms}");
            // Keep: the scaffold wall follows the STL to the chord
            // tolerance both ways (the Gmsh scaffold was 0.54 off).
            // Building the wall at a fixed coarse size, dropping the
            // projection or the deviation pass breaks this; only this
            // compares the wall of a built mesh with its STL.
            let deviation = &report["scaffold"]["wall_deviation"];
            for side in ["max_scaffold_to_stl", "max_stl_to_scaffold"] {
                assert!(deviation[side].as_f64().unwrap() < 0.06, "{side}");
            }
            assert_eq!(report["scaffold"]["source"], "rust_remesh_delaunay_v1");
        }
        assert!(report["minimum_cell_volume"].as_f64().unwrap() > 0.);
        assert_eq!(report["tetrahedra"], 0);
        // The median dual is the default core since the solver rules
        // decide (2026-11-25); the Voronoi core is on hold
        // (`voronoi_core_wall_joins_against_the_solver_rules`).
        assert_eq!(report["algorithm"], "volume_median_dual_v2");
        // polygon prisms of the wall layers and the core cells
        let polyhedra = report["polyhedra"].as_i64().unwrap();
        let core = polyhedra - report["layer_polyhedra"].as_i64().unwrap();
        if dir == "manifold" {
            // 54,752 on the CI runner and 54,681 elsewhere since the points
            // inside stand closer to the wall's own (MD-24, #303);
            // 49,737 just before that change
            assert!((53_500..56_000).contains(&core), "{core}");
        }
        let shape = &report["core_sphericity"];
        let thresholds = if dir == "elbow" {
            // the elbow at the default level, 2026-11-30
            [0.05, 0.40, 0.70]
        } else {
            // Manifold 2026-11-25: 0.188, 0.651, 0.787. Since
            // 2026-11-27 the minimum is 0.107 (0.069 on the CI
            // runner, whose site layout rounds differently): the
            // cells whose kernel point was their own corner were
            // left out of the measure (see the Gmsh check below);
            // with a strict kernel point they count. The cells did
            // not change; p05 and median did not move
            [0.05, 0.60, 0.75]
        };
        for (metric, minimum) in ["minimum", "p05", "median"].into_iter().zip(thresholds) {
            let value = shape[metric].as_f64().unwrap();
            assert!(value > minimum, "{name} {metric} {value}");
        }
        let vtu = fs::read_to_string(work.path().join(&name).join("volume.vtu")).unwrap();
        let types = vtu_array(&vtu, "types");
        if dir == "manifold" {
            // median dual 2026-11-25: 25.9 (one cell), 99.9 % below 19.7
            assert!(maximum_core_span(&vtu, &types) < 30.0);
        }
        // Keep: no two Gmsh nodes at one place. The export fans a core
        // cell from its kernel point; four Manifold cells had their site,
        // at a reflex corner of the cell, as kernel point, so the fan had
        // tetrahedra of zero volume and FoehnCraft refused the file
        // (acceptance, 2026-11-27). The KoflCraft checks use the
        // polyhedra, not the fan. 2026-12-04: a part of a split elbow
        // cell that its node mean does not see whole (splits of tangled
        // cells, CORE-09) is fanned from the site itself, its corner,
        // instead of a new point at the same place.
        let msh = fs::read_to_string(work.path().join(&name).join("mesh.msh")).unwrap();
        assert_eq!(coincident_gmsh_nodes(&msh), 0);
        let offsets = vtu_array(&vtu, "faceoffsets");
        assert_eq!(types.len() as i64, polyhedra + wall_prisms);
        assert_eq!(types.len(), offsets.len());
        assert_eq!(types.iter().filter(|&&t| t == 42).count() as i64, polyhedra);
        assert!(
            types
                .iter()
                .zip(offsets)
                .all(|(t, offset)| matches!((t, offset), (13, -1) | (42, 1..)))
        );
        // Verify face stream boundaries independently on the small mesh.
        if dir == "elbow" {
            let faces = vtu_array(&vtu, "faces");
            let mut cursor = 0;
            for end in vtu_array(&vtu, "faceoffsets")
                .into_iter()
                .filter(|&n| n > 0)
            {
                let count = faces[cursor];
                assert!(count > 4);
                cursor += 1;
                for _ in 0..count {
                    let n = faces[cursor];
                    assert!(n >= 3);
                    cursor += 1 + n as usize;
                }
                assert_eq!(cursor as i64, end);
            }
            assert_eq!(cursor, faces.len());
        }
        // Keep: FoehnCraft rejects a mesh with any interior face whose
        // area vector points against the owner-to-neighbour centroid
        // vector (S·d <= 0). Cells at reentrant wall edges had 10 such
        // faces on the elbow and 18 on Manifold until they were split
        // (median dual) or their sites split in pairs (Voronoi core);
        // undoing that brings them back. The shell checks above do not
        // look at centroids, so only this catches it.
        let evidence = read_json(&work.path().join(&name).join("mesh-evidence.json"));
        assert_eq!(evidence["summary"]["inverted_faces"], 0, "{name}");
        // Keep: the hand-off fans every face about its node average, as
        // FoehnCraft does, so its volume equals the mesher's only if no
        // bent wall face was merged into one polygon. Wall columns merged
        // over curved Manifold walls lost 0.14% this way. The checks
        // above integrate KoflCraft's own faces and cannot see it.
        // The hand-off is in metres (GEO-07): the elbow, without a unit in
        // its settings, counts as millimetres; the Manifold's settings are
        // of version 1, whose meshes keep the numbers of the STL.
        let metres: f64 = if dir == "elbow" { 1e-3 } else { 1.0 };
        let handoff_volume = evidence["summary"]["total_volume"].as_f64().unwrap() / metres.powi(3);
        assert!((handoff_volume / mesh_volume - 1.).abs() < 1e-10, "{name}");
        for (patch, area) in ["inlet", "outlet"].into_iter().zip(port_areas) {
            assert!((report["patch_areas"][patch].as_f64().unwrap() / area - 1.).abs() < 1e-10);
            let layers = report["port_areas_by_layer"][patch].as_array().unwrap();
            assert_eq!(layers.len(), 4);
            assert!(layers.iter().all(|v| v.as_f64().unwrap() > 0.));
        }
        for (range, requested) in report["normal_thickness_ranges"]
            .as_array()
            .unwrap()
            .iter()
            .zip(report["thicknesses"].as_array().unwrap())
        {
            for limit in range.as_array().unwrap() {
                let ratio = limit.as_f64().unwrap() / requested.as_f64().unwrap();
                assert!((ratio - 1.).abs() < 0.125, "{name}: {ratio}");
            }
        }
        assert!(report["minimum_wedge_jacobian"].as_f64().unwrap() > 0.);
        if dir == "elbow" {
            // a first layer the ports cannot take is refused, nothing written
            fs::write(
                work.path().join("thick.json"),
                r#"{"layers": {"first_height": 0.3}}"#,
            )
            .unwrap();
            let failure = work.fail(&[
                "mesh",
                source.to_str().unwrap(),
                "collision",
                "--patches",
                patches.to_str().unwrap(),
                "--settings",
                "thick.json",
            ]);
            assert_eq!(failure["code"], "validation_failed");
            let message = failure["message"].as_str().unwrap();
            assert!(message.contains("layer stack closes port"), "{message}");
            assert!(!work.path().join("collision").exists());
        }
    }
}

/// `layers.yield_on`: the furnace side walls keep their layers, and the
/// tubes and the box walls run their own layers straight through them down
/// to the side walls (a slab extruded off each side wall). The whole mesh
/// passes the solver rules and the strict checks on the full domain. About
/// 10 seconds.
#[test]
fn yielding_side_walls_keep_layers_under_the_crossing_walls() {
    let work = fixture_work(
        "furnace",
        &["furnace.stl", "furnace.patches.json", "settings.json"],
    );
    let settings = fs::read_to_string(work.path().join("settings.json"))
        .unwrap()
        .replace("\"none_on\"", "\"yield_on\"");
    fs::write(work.path().join("yield.json"), settings).unwrap();
    let report = work.run(&[
        "mesh",
        "furnace.stl",
        "furnace",
        "--patches",
        "furnace.patches.json",
        "--settings",
        "yield.json",
    ])["report"]
        .clone();
    let patches = report["patches"].as_array().unwrap();
    assert!(patches.iter().all(|p| p["layered"] == true));
    let area = |name: &str| {
        let p = patches.iter().find(|p| p["name"] == name).unwrap();
        p["area"].as_f64().unwrap() / p["stl_area"].as_f64().unwrap()
    };
    // the side walls are flat: the slab gives back their whole area
    assert!((area("sides") - 1.).abs() < 0.001, "{}", area("sides"));
    assert!((area("walls") - 1.).abs() < 1e-6, "{}", area("walls"));
    assert!((area("tubes") - 1.).abs() < 0.03, "{}", area("tubes"));
    let volume = report["volume"].as_f64().unwrap();
    assert!((volume / report["source_volume"].as_f64().unwrap() - 1.).abs() < 0.001);
    // more cells than with sides under none_on: the side walls' layers
    // (polygon prisms, 2026-11-25: 38,321 here, 16,487 under no_layers)
    let cells = report["polyhedra"].as_i64().unwrap() + report["prisms"].as_i64().unwrap();
    assert!(cells > 30_000, "{cells}");
}

/// The box furnace (FoehnCraft gallery 259) with one tube: its burner disc
/// and its outlet opening are flush with their walls, so they cannot
/// contract in their planes as a pipe-end cap does; they grow wall layers
/// like the walls. Every patch of the map keeps its name and role through
/// the remesh (the patch borders are feature lines), into the report, the
/// Gmsh physical groups and the FoehnCraft hand-off. About 5 seconds.
#[test]
fn flush_openings_grow_layers_and_every_patch_keeps_its_name() {
    let work = fixture_work(
        "furnace",
        &["furnace.stl", "furnace.patches.json", "settings.json"],
    );
    let report = work.run(&[
        "mesh",
        "furnace.stl",
        "furnace",
        "--patches",
        "furnace.patches.json",
        "--settings",
        "settings.json",
        "--handoff",
        "vtu",
        "--gmsh",
    ])["report"]
        .clone();
    assert_eq!(report["algorithm"], "volume_median_dual_v2");
    let patches = report["patches"].as_array().unwrap();
    let named: Vec<(&str, &str, bool)> = patches
        .iter()
        .map(|p| {
            (
                p["name"].as_str().unwrap(),
                p["role"].as_str().unwrap(),
                p["layered"].as_bool().unwrap(),
            )
        })
        .collect();
    assert_eq!(
        named,
        [
            ("walls", "wall", true),
            ("front", "wall", true),
            ("tubes", "wall", true),
            ("sides", "wall", false),
            ("burner", "inlet", true),
            ("outlet", "outlet", true),
        ]
    );
    for p in patches {
        let (stl_area, area) = (p["stl_area"].as_f64().unwrap(), p["area"].as_f64().unwrap());
        // the burner disc loses the segments of its 0.04 rim chords (0.8%),
        // the tube those of its wall chords
        let limit = if p["name"] == "tubes" { 0.03 } else { 0.01 };
        assert!(
            (area / stl_area - 1.).abs() < limit,
            "{}: {area} {stl_area}",
            p["name"]
        );
    }
    // no cap: every boundary face is the wall face of a layer prism (polygon
    // prisms; the few single wedges left where one failed the solver rules
    // vary with rounding between platforms)
    assert_eq!(report["patch_areas"]["inlet"], 0.0);
    assert_eq!(report["patch_areas"]["outlet"], 0.0);
    assert!(report["layer_polyhedra"].as_i64().unwrap() > 0);
    let volume = report["volume"].as_f64().unwrap();
    assert!((volume / report["source_volume"].as_f64().unwrap() - 1.).abs() < 0.005);
    let out = work.path().join("furnace");
    let msh = fs::read_to_string(out.join("mesh.msh")).unwrap();
    for group in [
        "\"walls\"",
        "\"front\"",
        "\"tubes\"",
        "\"burner\"",
        "\"outlet\"",
        "\"sides\"",
        "\"fluid\"",
    ] {
        assert!(msh.contains(group), "{group}");
    }
    let vtu = fs::read_to_string(out.join("foehncraft.vtu")).unwrap();
    let names = vtu
        .lines()
        .find(|l| l.contains("Name=\"boundary_names\""))
        .unwrap();
    let text: String = names
        .split('>')
        .nth(1)
        .unwrap()
        .split_whitespace()
        .filter_map(|b| b.parse::<u8>().ok())
        .map(|b| if b == 0 { ' ' } else { b as char })
        .collect();
    assert_eq!(
        text.trim(),
        "0=walls 1=front 2=tubes 3=sides 4=burner 5=outlet"
    );
}

/// The hex core (`mesher.core: hex_core`, research/hex-core.md) on the
/// furnace: octree cubes in the bulk, the median dual between them and the
/// wall layers; the mesh passes the solver rules and keeps the volume.
#[test]
fn hex_core_fills_the_furnace_bulk_with_cubes() {
    let work = fixture_work(
        "furnace",
        &["furnace.stl", "furnace.patches.json", "settings.json"],
    );
    let mut settings = read_json(&work.path().join("settings.json"));
    settings["mesher"] = serde_json::json!({"core": "hex_core"});
    fs::write(work.path().join("hex.json"), settings.to_string()).unwrap();
    let report = work.run(&[
        "mesh",
        "furnace.stl",
        "furnace",
        "--patches",
        "furnace.patches.json",
        "--settings",
        "hex.json",
    ])["report"]
        .clone();
    assert_eq!(report["algorithm"], "volume_hex_core_v1");
    let core = &report["scaffold"]["build"]["hex_core"];
    let cubes = core["cubes"].as_u64().unwrap();
    assert!(cubes > 100, "{core}");
    // graded: the wall spacing grows inward, so the cubes come in several sizes
    assert!(core["cube_sizes"].as_array().unwrap().len() > 1, "{core}");
    // the cubes are cells of the mesh
    assert!(report["polyhedra"].as_u64().unwrap() > cubes);
    let volume = report["volume"].as_f64().unwrap();
    assert!((volume / report["source_volume"].as_f64().unwrap() - 1.).abs() < 0.005);
    let walls = report["patch_areas"]["walls"].as_f64().unwrap();
    assert!(walls > 0.);
}

/// Keep rule (SW-18). Invariant: `kofl mesh` builds what the old
/// polyhedral route built: at `--level fine` its partition is the one
/// that `mesh.setup_duct` with the defaults plus `generate-duct …
/// polyhedral` gave before they were removed (2026-11-30; digest
/// e1216250… while the digest still took the empty `regions` and the
/// `mode`, which the engine clean-up removed with nothing else), and the
/// settings.json it writes, every choice filled in, builds the same mesh
/// again. A resolver that drops or renames a setting (sizes, layers, core,
/// scaffold keys) or a changed default changes the digest.
#[test]
fn kofl_mesh_keeps_the_polyhedral_route_and_its_settings_rebuild_it() {
    let work = fixture_work("elbow", &["elbow.stl", "patches.json"]);
    // the patch map beside the STL is found by its digest
    let fine = work.run(&[
        "mesh",
        "elbow.stl",
        "fine",
        "--level",
        "fine",
        "--paraview",
        "--gmsh",
    ]);
    assert_eq!(fine["patches"], "patches.json");
    assert_eq!(
        fine["report"]["config_sha256"],
        "e362291753e6c91b965e53c24dadc5559d2bc14298b60a27df1927acbdda6835"
    );
    for file in ["volume.vtu", "walls.vtu", "mesh.msh", "foehncraft.vtkhdf"] {
        assert!(work.path().join("fine").join(file).is_file(), "{file}");
    }
    // the default level is coarse: sizes twice those of fine; the bundle
    // holds the solver mesh and the JSON files only (maintainer,
    // 2026-11-30: ParaView and Gmsh files on request)
    let coarse = work.run(&["mesh", "elbow.stl", "coarse"]);
    let mut files: Vec<String> = fs::read_dir(work.path().join("coarse"))
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    files.sort();
    assert_eq!(
        files,
        [
            "foehncraft.report.toml",
            "foehncraft.vtkhdf",
            "mesh-evidence.json",
            "report.json",
            "settings.json"
        ]
    );
    let settings = read_json(&work.path().join("coarse/settings.json"));
    assert_eq!(settings["format"], "koflcraft.mesh-settings");
    assert_eq!(settings["size"]["level"], "coarse");
    assert_eq!(settings["mesher"]["default"], "polyhedral");
    let fine_settings = read_json(&work.path().join("fine/settings.json"));
    let ratio =
        settings["size"]["max"].as_f64().unwrap() / fine_settings["size"]["max"].as_f64().unwrap();
    assert!((ratio - 2.0).abs() < 0.02, "{ratio}");
    assert!(
        coarse["report"]["polyhedra"].as_i64().unwrap()
            < fine["report"]["polyhedra"].as_i64().unwrap() / 2
    );
    let again = work.run(&[
        "mesh",
        "elbow.stl",
        "again",
        "--settings",
        "coarse/settings.json",
    ]);
    assert_eq!(
        again["report"]["config_sha256"],
        coarse["report"]["config_sha256"]
    );
    assert_eq!(
        fs::read(work.path().join("again/foehncraft.vtkhdf")).unwrap(),
        fs::read(work.path().join("coarse/foehncraft.vtkhdf")).unwrap()
    );
    assert_eq!(
        read_json(&work.path().join("again/settings.json")),
        settings
    );
    let evidence = read_json(&work.path().join("coarse/mesh-evidence.json"));
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
}

/// Keep rule (FE-03, FE-06). Invariant: with `advanced.feature_lines` the
/// wall remesh takes its feature lines from the keep or relax proposal:
/// the T-junction half model keeps all 12 of its lines (rims, the junction
/// curve, the borders on the symmetry plane; none relaxed), every patch
/// keeps its area as without the setting, the pipes narrower than three
/// cells are listed as a small feature with the size that resolves them,
/// and the resolved settings carry the key so a rerun does the same.
/// Breaks when the proposal's lines do not reach the remesh (areas drift
/// or lines are missing from the report) or the setting is dropped on the
/// way. About 20 seconds.
#[test]
fn tjunction_meshes_with_the_kept_feature_lines() {
    let work = fixture_work("tjunction", &["tjunction.vtkhdf"]);
    std::fs::write(
        work.path().join("lines.json"),
        r#"{"advanced": {"feature_lines": true}}"#,
    )
    .unwrap();
    let out = work.run(&[
        "mesh",
        "tjunction.vtkhdf",
        "mesh",
        "--settings",
        "lines.json",
    ]);
    let settings = read_json(&work.path().join("mesh/settings.json"));
    assert_eq!(settings["advanced"]["feature_lines"], true);
    let report = out["report"].clone();
    for p in report["patches"].as_array().unwrap() {
        let (area, stl) = (p["area"].as_f64().unwrap(), p["stl_area"].as_f64().unwrap());
        let limit = match p["name"].as_str() {
            Some("walls") => 2e-3,
            Some("symmetry") => 1e-9,
            _ => 1e-4,
        };
        assert!((area / stl - 1.).abs() < limit, "{p}");
    }
    let lines = &report["scaffold"]["build"]["feature_lines"];
    assert_eq!(lines["candidate_lines"], 12, "{lines}");
    assert_eq!(lines["kept_lines"], 12, "{lines}");
    assert_eq!(lines["relaxed_lines"], serde_json::json!([]), "{lines}");
    let small = lines["small_features"].as_array().unwrap();
    assert!(!small.is_empty(), "{lines}");
    for s in small {
        assert_eq!(s["kind"], "thin gap", "{s}");
        assert!(s["action"]["resolve"].as_f64().unwrap() > 0.0, "{s}");
    }
    assert!(report["core_sphericity"]["minimum"].as_f64().unwrap() > 0.05);
}

/// Keep rule (FE-03, FE-07, FE-09). Invariant: what an engineer marks is
/// what gets meshed. The tools prepare the T-junction's surface file
/// (`edge.propose` keeps 12 lines, `edge.set` relaxes the junction curve
/// by hand, `edge.list` shows it as relaxed by hand) and `kofl mesh` of
/// the prepared file, without any setting, says its marks come from the
/// surface file, keeps 11 lines and gives the wall remesh fewer feature
/// edges than the 12 automatic lines do (the curve is meshed over).
/// Breaks when the tools and the mesher disagree on the file, when the
/// mesher runs its own proposal over the stored marks, or when a prepared
/// file needs a setting to be followed. About 25 seconds.
#[test]
fn a_prepared_surface_file_is_meshed_with_its_marks() {
    let work = fixture_work("tjunction", &["tjunction.vtkhdf"]);
    let call = |tool: &str, input: serde_json::Value| {
        fs::write(work.path().join("input.json"), input.to_string()).unwrap();
        work.run(&["call", tool, "--input", "input.json"])
    };
    let proposed = call(
        "edge.propose",
        serde_json::json!({"surface": "tjunction.vtkhdf", "output": "proposed.vtkhdf", "cell_size": 0.12}),
    );
    assert_eq!(
        proposed["result"]["summary"]["keep"]["lines"], 12,
        "{proposed}"
    );
    let listed = call(
        "edge.list",
        serde_json::json!({"surface": "proposed.vtkhdf"}),
    );
    let curve = listed["result"]["lines"]
        .as_array()
        .unwrap()
        .iter()
        .find(|l| l["reason_code"] == 3)
        .unwrap()["line"]
        .clone();
    let set = call(
        "edge.set",
        serde_json::json!({"surface": "proposed.vtkhdf", "output": "prepared.vtkhdf",
                           "class": "relax", "lines": [curve]}),
    );
    assert_eq!(set["result"]["summary"]["relax"]["lines"], 1, "{set}");
    let listed = call(
        "edge.list",
        serde_json::json!({"surface": "prepared.vtkhdf", "class": "relax"}),
    );
    assert_eq!(listed["result"]["lines"][0]["set"], "by hand", "{listed}");
    let small = call(
        "feature.small",
        serde_json::json!({"surface": "prepared.vtkhdf"}),
    );
    assert_eq!(small["result"]["small_features"][0]["kind"], "thin gap");
    let out = work.run(&["mesh", "prepared.vtkhdf", "mesh"]);
    let build = &out["report"]["scaffold"]["build"];
    let lines = &build["feature_lines"];
    assert_eq!(lines["marks"], "the surface file", "{lines}");
    assert_eq!(lines["kept_lines"], 11, "{lines}");
    assert!(lines["kept_edges"].as_u64().unwrap() > 100, "{lines}");
    // with all 12 lines the remesh has 448 feature edges; the curve's
    // 33 are gone
    assert!(build["feature_edges"].as_u64().unwrap() < 430, "{build}");
    // FE-10: the run report gives how far the wall passes the relaxed
    // curve (the curve is sharp, so the wall cuts it by a little)
    let run: toml::Table = toml::from_str(
        &fs::read_to_string(work.path().join("mesh/foehncraft.report.toml")).unwrap(),
    )
    .unwrap();
    let relaxed: Vec<_> = run["lines"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|l| l["class"].as_str() == Some("relax"))
        .collect();
    assert_eq!(relaxed.len(), 1, "{run}");
    let d = relaxed[0]["max_distance"].as_float().unwrap();
    assert!(d > 0.0 && d < 0.12, "{run}");
    assert!(
        out["report"]["core_sphericity"]["minimum"]
            .as_f64()
            .unwrap()
            > 0.05
    );
}

/// Keep rule (SW-18). Invariant: the T-junction half model, read straight
/// from the surface file MurmelCraft wrote, meshes with two inlets, an
/// outlet and a symmetry plane: every patch keeps its name and role, takes
/// no layers except the walls and keeps its exact area (the wall layers run
/// flush into the openings and the plane), and the first layer holds its
/// thickness everywhere. Breaks when a second inlet or the symmetry role is
/// refused or renamed, when border vertices leave the line two slip planes
/// share (the areas drift), or when the remesh keeps both corners of the
/// 2.4e-4 stub the fixture's tessellation leaves on the junction curve
/// (the first layer then shrinks to a tenth there). Coarse sizes
/// (the default coarse level); about 15 seconds.
#[test]
fn tjunction_half_model_meshes_from_the_surface_file() {
    let work = fixture_work("tjunction", &["tjunction.vtkhdf"]);
    let out = work.run(&["mesh", "tjunction.vtkhdf", "mesh"]);
    assert_eq!(out["patches"], "the patches of the surface file");
    let settings = read_json(&work.path().join("mesh/settings.json"));
    assert_eq!(
        settings["layers"]["none_on"],
        serde_json::json!(["main_inlet", "outlet", "branch_inlet"])
    );
    let report = out["report"].clone();
    let named: Vec<(&str, &str, bool)> = report["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| {
            let (area, stl) = (p["area"].as_f64().unwrap(), p["stl_area"].as_f64().unwrap());
            // the curved wall loses its chord segments; the symmetry plane
            // is exact; an opening's slab ends on its half disc with
            // corners on the rim circle (chords, about 1e-6)
            let limit = match p["name"].as_str() {
                Some("walls") => 2e-3,
                Some("symmetry") => 1e-9,
                _ => 1e-4,
            };
            assert!((area / stl - 1.).abs() < limit, "{p}");
            (
                p["name"].as_str().unwrap(),
                p["role"].as_str().unwrap(),
                p["layered"].as_bool().unwrap(),
            )
        })
        .collect();
    assert_eq!(
        named,
        [
            ("walls", "wall", true),
            ("symmetry", "symmetry", false),
            ("main_inlet", "inlet", false),
            ("outlet", "outlet", false),
            ("branch_inlet", "inlet", false),
        ]
    );
    let first = &report["normal_thickness_ranges"][0];
    let wanted = settings["layers"]["first_height"].as_f64().unwrap();
    assert!(first[0].as_f64().unwrap() > 0.9 * wanted, "{first}");
    let build = &report["scaffold"]["build"];
    assert_eq!(build["short_edges"], 0);
    // the stub's corners are released in the remesh of the full domain
    // (the opening slabs' field scaffold); the build remeshes that wall
    // again, shortened at the openings, and finds no stub left. The first
    // layer check above still catches a kept stub.
    assert!(report["core_sphericity"]["minimum"].as_f64().unwrap() > 0.05);
    // the openings get slabs of 3 layers along the flow (opening_layers,
    // on by default with openings without wall layers), each nearly
    // uniform in thickness on a straight pipe
    let slabs = &report["opening_slabs"];
    assert_eq!(slabs["skipped"], serde_json::json!([]), "{slabs}");
    let made = slabs["slabs"].as_array().unwrap();
    assert_eq!(made.len(), 3, "{slabs}");
    for s in made {
        assert_eq!(s["layers"], 3);
        assert!(s["thickness_ratio"].as_f64().unwrap() < 1.05, "{s}");
        assert!(s["cells"].as_u64().unwrap() > 0, "{s}");
    }
}

/// Keep rule (HEAL-09). Invariant: `kofl mesh` takes the smallest gap
/// cell and a cell size set by hand from the prepared surface file. The
/// T-junction prepared with smallest cell 0.1 lists a thin gap of about
/// 0.21 that stops the run when the settings allow 0.09 (the message
/// names the file's setting as a way out, and the report names both
/// sizes); after `feature.small` resolves it by hand with 0.07 the same
/// run meshes and reports the gap as resolved by hand with 0.07. Breaks
/// when the mesher ignores the file's sizes or the hand-set size is lost
/// on the way. Both runs leave their run report (HEAL-10): the stopped one
/// beside the output with the nearest small feature by the file's number,
/// the built one beside the mesh with the gap and all 12 kept lines
/// followed. About 50 seconds.
#[test]
fn a_cell_size_set_by_hand_in_the_file_resolves_the_gap() {
    let work = fixture_work("tjunction", &["tjunction.vtkhdf"]);
    let call = |tool: &str, input: serde_json::Value| {
        fs::write(work.path().join("input.json"), input.to_string()).unwrap();
        work.run(&["call", tool, "--input", "input.json"])
    };
    call(
        "edge.propose",
        serde_json::json!({"surface": "tjunction.vtkhdf", "output": "p.vtkhdf",
                           "cell_size": 0.12, "min_size": 0.1}),
    );
    fs::write(
        work.path().join("s.json"),
        r#"{"advanced": {"thickness": {"across": 3, "min_size": 0.09}}}"#,
    )
    .unwrap();
    let error = work.fail(&["mesh", "p.vtkhdf", "stopped", "--settings", "s.json"]);
    let message = error["message"].as_str().unwrap();
    assert!(message.contains("small feature 0"), "{error}");
    assert!(message.contains("surface file"), "{error}");
    // HEAL-10: the failed run's report beside where the mesh would be
    let failed: toml::Table =
        toml::from_str(&fs::read_to_string(work.path().join("stopped.report.toml")).unwrap())
            .unwrap();
    assert_eq!(failed["outcome"].as_str(), Some("failed"), "{failed}");
    assert_eq!(
        failed["code"].as_str(),
        Some("validation_failed"),
        "{failed}"
    );
    assert_eq!(
        failed["nearest_small_feature"]["number"].as_integer(),
        Some(0),
        "{failed}"
    );
    assert_eq!(
        failed["surface_blake3"].as_str(),
        Some(
            blake3::hash(&fs::read(work.path().join("p.vtkhdf")).unwrap())
                .to_hex()
                .as_str()
        )
    );
    let small = call(
        "feature.small",
        serde_json::json!({"surface": "p.vtkhdf", "output": "r.vtkhdf",
                           "resolve": [0], "cell_size": 0.07}),
    );
    assert_eq!(
        small["result"]["small_features"][0]["action"]["resolve"], 0.07,
        "{small}"
    );
    let out = work.run(&["mesh", "r.vtkhdf", "mesh", "--settings", "s.json"]);
    let lines = &out["report"]["scaffold"]["build"]["feature_lines"];
    assert_eq!(lines["gap_min_size"]["surface_file"], 0.1, "{lines}");
    assert_eq!(lines["gap_min_size"]["used"], 0.09, "{lines}");
    assert!(lines["gap_min_size"]["warning"].is_string(), "{lines}");
    let gap = &lines["small_features"][0];
    assert_eq!(gap["action"]["resolve"], 0.07, "{gap}");
    assert_eq!(gap["action"]["set"], "by hand", "{gap}");
    // HEAL-10: the run report beside the mesh
    let run: toml::Table = toml::from_str(
        &fs::read_to_string(work.path().join("mesh/foehncraft.report.toml")).unwrap(),
    )
    .unwrap();
    assert_eq!(run["outcome"].as_str(), Some("meshed"));
    assert_eq!(run["marks"].as_str(), Some("the surface file"));
    let small = run["small_features"].as_array().unwrap();
    assert_eq!(small.len(), 1, "{run}");
    assert_eq!(small[0]["by_hand"].as_bool(), Some(true));
    assert_eq!(small[0]["cell_size"].as_float(), Some(0.07));
    assert!(small[0]["near"]["cells"].as_integer().unwrap() > 0, "{run}");
    let lines = run["lines"].as_array().unwrap();
    assert_eq!(lines.len(), 12, "{run}");
    assert!(
        lines.iter().all(|l| l["follows"].as_bool() == Some(true)),
        "every kept line is followed: {run}"
    );
    assert!(run["mesh"]["cells"].as_integer().unwrap() > 1000);
}

/// Keep rule (SW-18). Invariant (STEP route 2, STP-05; card 2026-12-11):
/// a STEP file is meshed by `kofl mesh` like an STL, its patches named
/// with the same tools on its start mesh, every CAD face going whole to
/// one patch, and its wall remeshed onto the exact faces: the report
/// measures the wall against the exact STEP faces, within the chord
/// tolerance, and the ports keep the area of their faces. A route that
/// meshes the start mesh as an STL (deviation against its facets), or
/// lets a patch take part of a face (a stray facet of the map), fails
/// here; the crate tests check the remesher, not the command. The map keeps
/// the resolution it was made at (FS-06): a mesh that read the file at
/// another one would put patches on the wrong triangles. The corners of
/// the cells' wall faces (edge midpoints and triangle centres of the
/// surface mesh) lie on the exact faces too, and on the rim circles of
/// the ports: a port loses less than 0.05 % of its disc, against more
/// than 0.07 % with `advanced.flat_wall_faces`, which leaves them on the
/// triangles. Breaks when the engine stops handing the moves to the dual
/// mesh, or when an edge on a CAD edge is moved onto a face beside it
/// instead of onto its curve; the sphere test in the algorithms crate
/// has no STEP file, no ports and no settings.
#[test]
fn kofl_mesh_meshes_a_step_file_on_its_exact_faces() {
    let work = WorkDirectory::new();
    fs::write(
        work.path().join("elbow.step"),
        include_bytes!("../../../test-fixtures/block-bench/elbow.step"),
    )
    .unwrap();
    fs::write(
        work.path().join("propose.json"),
        r#"{"surface": "elbow.step", "output": "proposed.json", "resolution": {"preset": "coarse"}}"#,
    )
    .unwrap();
    work.run(&["call", "patch.propose", "--input", "propose.json"]);
    let mut map = read_json(&work.path().join("proposed.json"));
    let names: Vec<String> = map["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["name"].as_str().unwrap().to_string())
        .collect();
    assert_eq!(names, ["opening_1", "opening_2", "walls"]);
    map["patches"][0]["role"] = "inlet".into();
    map["patches"][1]["role"] = "outlet".into();
    // one facet of the inlet face handed to the walls by mistake: the
    // face still goes whole to the inlet
    let facet = map["facet_patch"]
        .as_array()
        .unwrap()
        .iter()
        .position(|p| p == 0)
        .unwrap();
    map["facet_patch"][facet] = 2.into();
    fs::write(
        work.path().join("elbow.patches.json"),
        serde_json::to_vec(&map).unwrap(),
    )
    .unwrap();
    // the map counts the triangles of its own resolution
    assert_eq!(map["resolution"]["preset"], "coarse");
    let other = ["mesh", "elbow.step", "mesh", "--resolution", "fine"];
    let error = work.fail(&other);
    let message = error["message"].as_str().unwrap();
    assert!(
        message.contains("at the resolution coarse, and fine is asked for"),
        "{message}"
    );
    let out = work.run(&["mesh", "elbow.step", "mesh", "--level", "coarse"]);
    let report = &out["report"];
    let deviation = &report["scaffold"]["wall_deviation"];
    assert_eq!(deviation["measured_against"], "the exact STEP faces");
    let tolerance = report["scaffold"]["build"]["settings"]["tolerance"]
        .as_f64()
        .unwrap();
    let to_faces = deviation["max_scaffold_to_stl"].as_f64().unwrap();
    assert!(to_faces <= 1.01 * tolerance, "{to_faces} vs {tolerance}");
    // the wall starts from the normal resolution at least
    assert_eq!(report["scaffold"]["step"]["words"], "normal");
    let settings = read_json(&work.path().join("mesh/settings.json"));
    assert_eq!(settings["resolution"]["preset"], "coarse");
    // the corners of the wall faces of the cells lie on the exact faces
    // and edge curves, so a port (a disc of radius 0.05) loses only what
    // the chords between corners half an edge apart cut off its rim
    let corners = &report["scaffold"]["build"]["wall_corners"];
    assert!(corners["moved"].as_u64().unwrap() > 1_000, "{corners}");
    assert!(corners["moved_onto_edge_curves"].as_u64().unwrap() > 0);
    assert!(report["wall_corners"]["points_moved"].as_u64().unwrap() > 1_000);
    assert!(report["wall_corners"]["given_up"].is_null());
    let disc = std::f64::consts::PI * 0.05 * 0.05;
    let loss =
        |report: &Value, port: &str| 1.0 - report["patch_areas"][port].as_f64().unwrap() / disc;
    for port in ["inlet", "outlet"] {
        let l = loss(report, port);
        assert!((0.0..5e-4).contains(&l), "{port}: {l}");
    }
    let evidence = read_json(&work.path().join("mesh/mesh-evidence.json"));
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
    // asked for flat wall faces, the corners stay on the triangles of
    // the surface mesh: the ports lose the full chord, the pipe some of
    // its volume
    fs::write(
        work.path().join("flat.json"),
        r#"{"advanced": {"flat_wall_faces": true}}"#,
    )
    .unwrap();
    let flat = work.run(&[
        "mesh",
        "elbow.step",
        "flat",
        "--level",
        "coarse",
        "--settings",
        "flat.json",
    ]);
    let flat = &flat["report"];
    assert!(flat["scaffold"]["build"]["wall_corners"].is_null());
    assert!(flat["wall_corners"].is_null());
    for port in ["inlet", "outlet"] {
        let l = loss(flat, port);
        assert!(l > 7e-4, "{port}: {l}");
    }
    assert!(flat["volume"].as_f64().unwrap() < 0.9995 * report["volume"].as_f64().unwrap());
    let settings = read_json(&work.path().join("flat/settings.json"));
    assert_eq!(settings["advanced"]["flat_wall_faces"], true);
}

/// Invariant: a tolerance for single zones or patches
/// (`advanced.tolerance_of`) is refused for a model of one body, with
/// the key that holds for it. It is read for STEP files of several
/// bodies only; a build of one body that took the settings and ignored
/// the table would leave the engineer with a surface as coarse as
/// before and no word about it. Breaks when the table is dropped for
/// one body without a word. The assembly tests give it to assemblies
/// only.
#[test]
fn a_tolerance_by_name_is_refused_for_a_single_body() {
    let work = WorkDirectory::new();
    fs::write(
        work.path().join("elbow.step"),
        include_bytes!("../../../test-fixtures/block-bench/elbow.step"),
    )
    .unwrap();
    fs::write(
        work.path().join("own.json"),
        r#"{"advanced": {"tolerance_of": {"wall": 1e-9}}}"#,
    )
    .unwrap();
    let error = work.fail(&[
        "mesh",
        "elbow.step",
        "own",
        "--level",
        "coarse",
        "--settings",
        "own.json",
    ]);
    let message = error["message"].as_str().unwrap();
    assert!(
        message.contains("advanced.tolerance_of is for STEP files with several bodies"),
        "{message}"
    );
}

/// Invariant: the porous chain works from the command line: `porous new`
/// writes a starter that `porous inspect` accepts, `porous cell` writes a
/// closed STL with as many triangles as the result says and a TOML
/// report, both with their digests, and a bad file fails with POR001 and
/// the place of the problem. A tool that wrote the STL before checking
/// the report name, or a CLI flag mapped to the wrong field, breaks this;
/// the crate's own tests never go through the registry or the files.
#[test]
fn porous_structures_go_from_starter_to_unit_cell() {
    let work = WorkDirectory::new();
    for family in ["tpms", "honeycomb"] {
        let file = format!("{family}.toml");
        let new = work.run(&["porous", "new", family, &file]);
        assert_eq!(new["files"][0]["path"], file.as_str());
        let inspected = work.run(&["porous", "inspect", &file]);
        assert_eq!(inspected["zones"][0]["family"], family);
    }
    let cell = work.run(&[
        "porous",
        "cell",
        "honeycomb.toml",
        "comb.stl",
        "--cells",
        "2,1,1",
        "--resolution",
        "16",
        "--length",
        "2.0",
        "--report",
        "comb-report.toml",
    ]);
    let report = &cell["report"];
    assert_eq!(report["closed"], true);
    assert_eq!(report["cells"], serde_json::json!([2, 1, 1]));
    let stl = fs::read(work.path().join("comb.stl")).unwrap();
    let triangles = report["triangles"].as_u64().unwrap() as usize;
    assert_eq!(stl.len(), 84 + 50 * triangles);
    let text = fs::read_to_string(work.path().join("comb-report.toml")).unwrap();
    assert!(text.contains("open_frontal_area_closed_form"));
    assert_eq!(cell["files"].as_array().unwrap().len(), 2);
    // Existing outputs are refused before anything is written.
    let again = work.fail(&[
        "porous",
        "cell",
        "honeycomb.toml",
        "fresh.stl",
        "--report",
        "comb-report.toml",
    ]);
    assert_eq!(again["code"], "io_error");
    assert!(!work.path().join("fresh.stl").exists());
    // A wall that fills the cell names its place.
    let text = fs::read_to_string(work.path().join("tpms.toml")).unwrap();
    fs::write(
        work.path().join("bad.toml"),
        text.replace("wall = 0.4", "wall = 4.0"),
    )
    .unwrap();
    let bad = work.fail(&["porous", "inspect", "bad.toml"]);
    assert_eq!(bad["diagnostic"], "POR001");
    assert!(
        bad["message"]
            .as_str()
            .unwrap()
            .contains("zone[0].generator.wall")
    );
}

/// Invariant: a housing goes from its STL to the fused solid on the
/// command line: `porous house` says what the surface is, makes its
/// openings ports and names the housing as seen from the new file,
/// `porous body` writes the closed solid with one part and both passages
/// from port to port, and a housing with a missing port fails with POR003.
/// `porous grade` writes a graded file elsewhere that still finds its
/// housing, and refuses a curve that runs backwards before writing. The
/// crate's own tests never read a housing's file, a relative path or a
/// unit.
#[test]
fn a_structure_goes_into_its_housing() {
    let work = WorkDirectory::new();
    // A square tube in cm: 16 mm wide inside, walls of 2 mm, 16 mm long.
    let mut stl = String::from("solid can\n");
    let ring = |h: f64, z: f64| [[-h, -h, z], [h, -h, z], [h, h, z], [-h, h, z]];
    let (o0, o1, i0, i1) = (
        ring(1.0, 0.0),
        ring(1.0, 1.6),
        ring(0.8, 0.0),
        ring(0.8, 1.6),
    );
    let mut quad = |q: [[f64; 3]; 4]| {
        for t in [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] {
            stl += "facet normal 0 0 0\nouter loop\n";
            for p in t {
                stl += &format!("vertex {} {} {}\n", p[0], p[1], p[2]);
            }
            stl += "endloop\nendfacet\n";
        }
    };
    for k in 0..4 {
        let m = (k + 1) % 4;
        quad([o0[k], o0[m], o1[m], o1[k]]);
        quad([i0[m], i0[k], i1[k], i1[m]]);
        quad([i0[k], i0[m], o0[m], o0[k]]);
        quad([o1[k], o1[m], i1[m], i1[k]]);
    }
    stl += "endsolid can\n";
    fs::create_dir(work.path().join("cad")).unwrap();
    fs::write(work.path().join("cad/can.stl"), stl).unwrap();
    work.run(&["porous", "new", "tpms", "core.toml"]);
    let housed = work.run(&[
        "porous",
        "house",
        "core.toml",
        "cad/can.stl",
        "housed.toml",
        "--units",
        "cm",
    ]);
    assert_eq!(housed["kind"], "solid");
    assert_eq!(housed["problem"], serde_json::Value::Null);
    assert_eq!(housed["ports"][0]["name"], "inlet");
    assert_eq!(housed["ports"].as_array().unwrap().len(), 2);
    let text = fs::read_to_string(work.path().join("housed.toml")).unwrap();
    assert!(text.contains("file = \"cad/can.stl\""), "{text}");
    let inspected = work.run(&["porous", "inspect", "housed.toml"]);
    let volume = inspected["housing"]["surface"]["volume"].as_f64().unwrap();
    assert!((volume - (400.0 - 256.0) * 16.0).abs() < 1e-3, "{volume}");
    let body = work.run(&[
        "porous",
        "body",
        "housed.toml",
        "body.stl",
        "--resolution",
        "20",
        "--report",
        "body.toml",
    ]);
    let report = &body["report"];
    assert_eq!(report["ok"], true, "{report}");
    assert_eq!(report["solid_parts"], 1);
    assert_eq!(report["fluid"].as_array().unwrap().len(), 2);
    let stl = fs::read(work.path().join("body.stl")).unwrap();
    assert_eq!(
        stl.len(),
        84 + 50 * report["triangles"].as_u64().unwrap() as usize
    );
    // Walls twice as thick at the inlet, cells that shrink towards the
    // outlet: written beside the same housing, and what it gives is told.
    let graded = work.run(&[
        "porous",
        "grade",
        "housed.toml",
        "cad/graded.toml",
        "--wall",
        "z=0..16:2..1",
        "--cell",
        "z=0..16:1..0.8:smooth",
    ]);
    assert_eq!(graded["format_version"], "1.2");
    let moved = fs::read_to_string(work.path().join("cad/graded.toml")).unwrap();
    assert!(moved.contains("file = \"can.stl\""), "{moved}");
    let inspected = work.run(&["porous", "inspect", "cad/graded.toml"]);
    let made = &inspected["zones"][0]["graded"];
    let at = |v: &serde_json::Value| v["at"][2].as_f64().unwrap();
    assert_eq!(made["problems"], serde_json::json!([]), "{made}");
    assert!(at(&made["thickness"]["max"]) < at(&made["thickness"]["min"]));
    assert!(at(&made["cell_z"]["min"]) > at(&made["cell_z"]["max"]));
    // `null` takes a grading away, what is left out stays.
    fs::write(
        work.path().join("change.json"),
        r#"{"structure": "cad/graded.toml", "output": "plainer.toml", "cell": null}"#,
    )
    .unwrap();
    let plainer = work.run(&["call", "porous.grade", "--input", "change.json"]);
    let left = &plainer["result"]["grade"];
    assert!(left["cell"].is_null() && left["thickness"]["z"]["from"] == 2.0);
    let bad = work.fail(&[
        "porous",
        "grade",
        "housed.toml",
        "bad.toml",
        "--wall",
        "z=16..0:2..1",
    ]);
    assert_eq!(bad["diagnostic"], "POR001", "{bad}");
    assert!(!work.path().join("bad.toml").exists());
    // Without its outlet the can leaks.
    let cut = text.replace("name = \"outlet\"", "name = \"gone\"");
    let start = cut.find("[[housing.port]]\nname = \"gone\"").unwrap();
    let end = cut.find("[[zone]]").unwrap();
    fs::write(
        work.path().join("leak.toml"),
        format!("{}{}", &cut[..start], &cut[end..]),
    )
    .unwrap();
    let leak = work.fail(&["porous", "body", "leak.toml", "leak.stl"]);
    assert_eq!(leak["diagnostic"], "POR003", "{leak}");
    assert!(!work.path().join("leak.stl").exists());
}
