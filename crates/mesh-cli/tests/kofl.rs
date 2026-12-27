//! The `kofl` front end of the registry (AG-12).

use std::process::Command;

use serde_json::Value;

fn kofl(args: &[&str]) -> (bool, Value, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .args(args)
        .output()
        .unwrap();
    let stdout = String::from_utf8(out.stdout).unwrap();
    (
        out.status.success(),
        serde_json::from_str(&stdout).unwrap_or(Value::Null),
        stdout,
    )
}

/// Invariant: `docs/tools.md` is what the registry generates, so the
/// published catalogue never drifts from the code (as FoehnCraft's
/// `tools.md`). Editing a tool without regenerating breaks it.
#[test]
fn tools_md_is_generated_from_the_registry() {
    let (ok, _, markdown) = kofl(&["commands", "--markdown"]);
    assert!(ok);
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../docs/tools.md");
    let file = std::fs::read_to_string(path).unwrap_or_default();
    assert!(
        file == markdown,
        "docs/tools.md is out of date: run `cargo run -p mesh-cli --bin kofl -- commands --markdown > docs/tools.md`"
    );
}

/// Invariant: the catalogue lists every id `kofl call` accepts, and a call
/// returns the envelope with status, exit code and diagnostics; a failing
/// call exits non-zero with its registered code.
#[test]
fn commands_and_call_agree() {
    let (ok, catalogue, _) = kofl(&["commands"]);
    assert!(ok);
    assert_eq!(catalogue["format"], "koflcraft.tool-catalogue");
    let ids: Vec<&str> = catalogue["tools"]
        .as_array()
        .unwrap()
        .iter()
        .map(|t| t["id"].as_str().unwrap())
        .collect();
    for id in ["system.info", "diag.codes", "mesh.generate", "mesh.export"] {
        assert!(ids.contains(&id), "{id}");
    }
    let (ok, envelope, _) = kofl(&["call", "system.info"]);
    assert!(ok);
    assert_eq!(envelope["format"], "koflcraft.tool-result");
    assert_eq!(envelope["status"], "finished");
    assert_eq!(envelope["result"]["format"], "koflcraft.info");
    let (ok, envelope, _) = kofl(&["call", "mesh.check", "--input", "/nonexistent.json"]);
    assert!(!ok);
    assert!(envelope.is_null());
    let (ok, envelope, _) = kofl(&["call", "no.such"]);
    assert!(!ok);
    assert_eq!(envelope["diagnostics"][0]["code"], "TOOL001");
}

fn kofl_in(dir: &std::path::Path, args: &[&str]) -> (bool, Value) {
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(dir)
        .env_remove("KOFL_JOURNAL")
        .args(args)
        .output()
        .unwrap();
    // a call that fails writes its error to the other stream: a test
    // that expected success then shows why it did not get it
    let value = serde_json::from_slice(&out.stdout)
        .or_else(|_| serde_json::from_slice(&out.stderr))
        .unwrap_or(Value::Null);
    (out.status.success(), value)
}

fn fresh(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("kofl-journal-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(
        dir.join("box.json"),
        include_bytes!("../../../test-fixtures/box-4.json"),
    )
    .unwrap();
    dir
}

/// Invariant (AG-13): a journal recorded in one directory replays in a
/// fresh one with every call ending the same (status, exit code, result
/// digest), and a call whose input was changed is reported as TOOL005
/// with a failing exit. A digest that kept timings, or a replay that
/// compared only statuses, breaks it; no other test runs a journal.
#[test]
fn journal_replays_and_detects_a_changed_call() {
    let rec = fresh("rec");
    let journal = rec.join("j.jsonl");
    let j = journal.to_str().unwrap();
    for args in [
        &["--journal", j, "generate", "box.json", "m.json"][..],
        &["--journal", j, "export", "m.json", "foehncraft", "m.vtu"],
        &["--journal", j, "check", "missing.json"],
    ] {
        kofl_in(&rec, args);
    }
    let text = std::fs::read_to_string(&journal).unwrap();
    let rows: Vec<Value> = text
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(rows[0]["format"], "koflcraft.journal");
    assert_eq!(rows.len(), 4);
    assert_eq!(rows[3]["status"], "error");

    let same = fresh("same");
    let (ok, envelope) = kofl_in(&same, &["run", "--script", j]);
    assert!(ok, "{envelope:#}");
    assert_eq!(envelope["result"]["format"], "koflcraft.replay");
    assert_eq!(envelope["result"]["replayed"], 3);
    assert_eq!(envelope["result"]["different"], 0);

    // change the export format of the second call
    let changed = text.replace("\"format\":\"foehncraft\"", "\"format\":\"vtu\"");
    assert_ne!(changed, text);
    let edited = rec.join("edited.jsonl");
    std::fs::write(&edited, changed).unwrap();
    let other = fresh("other");
    let (ok, envelope) = kofl_in(
        &other,
        &["run", "--script", edited.to_str().unwrap(), "--keep-going"],
    );
    assert!(!ok);
    assert_eq!(envelope["status"], "error");
    assert_eq!(envelope["diagnostics"][0]["code"], "TOOL005");
    assert_eq!(envelope["result"]["different"], 1);
    assert_eq!(envelope["result"]["replayed"], 3);
    for d in [rec, same, other] {
        let _ = std::fs::remove_dir_all(d);
    }
}

/// Invariant: `kofl mcp` is the registry's MCP server; it refuses to start
/// without roots, and with `--journal` records its calls with `via: mcp`.
/// Routing `kofl mcp` around `call_journaled` breaks it.
#[test]
fn kofl_mcp_serves_the_registry_and_journals() {
    use std::io::Write;
    use std::process::Stdio;
    let dir = fresh("mcp");
    let refused = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .arg("mcp")
        .stdin(Stdio::null())
        .output()
        .unwrap();
    assert!(!refused.status.success());
    let journal = dir.join("mcp.jsonl");
    let mut server = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .env_remove("KOFL_JOURNAL")
        .arg("--journal")
        .arg(&journal)
        .args(["mcp", "--read-root"])
        .arg(&dir)
        .arg("--write-root")
        .arg(&dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    {
        let mut input = server.stdin.take().unwrap();
        for line in [
            r#"{"jsonrpc":"2.0","id":0,"method":"initialize","params":{"protocolVersion":"2025-11-25","capabilities":{},"clientInfo":{"name":"t","version":"1"}}}"#,
            r#"{"jsonrpc":"2.0","method":"notifications/initialized"}"#,
            r#"{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"system.info","arguments":{}}}"#,
        ] {
            writeln!(input, "{line}").unwrap();
        }
    }
    let out = server.wait_with_output().unwrap();
    assert!(out.status.success());
    let last: Value = serde_json::from_str(
        String::from_utf8(out.stdout)
            .unwrap()
            .lines()
            .last()
            .unwrap(),
    )
    .unwrap();
    assert_eq!(last["result"]["structuredContent"]["tool"], "system.info");
    let text = std::fs::read_to_string(&journal).unwrap();
    let row: Value = serde_json::from_str(text.lines().last().unwrap()).unwrap();
    assert_eq!(row["via"], "mcp");
    assert_eq!(row["tool"], "system.info");
    let _ = std::fs::remove_dir_all(dir);
}

/// Invariant (AG-15): `kofl --check` predicts the cells each build then
/// makes: exactly for the box sites and a block topology, exactly up to
/// the cells split at reentrant edges for a polyhedral mesh (the basis says
/// so), and for `auto` the polyhedral count with a basis that says it. A
/// build change that alters its cell count without its estimate breaks it;
/// no other test compares the two.
#[test]
fn estimates_match_the_built_cell_counts() {
    let dir = fresh("estimate");
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../test-fixtures");
    for f in ["elbow/elbow.stl", "elbow/patches.json"] {
        let name = std::path::Path::new(f).file_name().unwrap();
        std::fs::copy(format!("{root}/{f}"), dir.join(name)).unwrap();
    }
    std::fs::write(
        dir.join("template.json"),
        r#"{"config": {"template": "pipe_ogrid", "radius": 0.05, "length": 0.5, "core_cells": 4,
                       "radial_cells": 4, "axial_cells": 10, "wall_spacing": 0.002},
            "output": "pipe.json"}"#,
    )
    .unwrap();
    let (ok, e) = kofl_in(
        &dir,
        &["call", "block.template", "--input", "template.json"],
    );
    assert!(ok, "{e}");
    let built = |v: &Value| -> u64 {
        let r = &v["report"];
        if r["cells"].is_u64() {
            return r["cells"].as_u64().unwrap();
        }
        if r["validity"]["cells"].is_u64() {
            return r["validity"]["cells"].as_u64().unwrap();
        }
        ["tetrahedra", "prisms", "polyhedra"]
            .iter()
            .map(|k| r[k].as_u64().unwrap_or(0))
            .sum()
    };
    let cases: [(&[&str], Option<u64>); 4] = [
        (&["generate", "box.json", "m.json"], Some(4)),
        (&["mesh", "pipe.json", "pipe"], None),
        (&["mesh", "elbow.stl", "poly"], None),
        (&["mesh", "elbow.stl", "auto", "--mesher", "auto"], None),
    ];
    for (args, fixed) in cases {
        let mut check = vec!["--check"];
        check.extend_from_slice(args);
        let (ok, estimate) = kofl_in(&dir, &check);
        assert!(ok, "{args:?}: {estimate}");
        assert_eq!(estimate["format"], "koflcraft.estimate");
        let output = args[2];
        assert!(!dir.join(output).exists(), "--check must not build");
        let (ok, result) = kofl_in(&dir, args);
        assert!(ok, "{args:?}");
        let actual = fixed.unwrap_or_else(|| built(&result));
        let predicted = estimate["cells"].as_u64().unwrap();
        let basis = estimate["cells_basis"].as_str().unwrap();
        if basis == "exact" {
            assert_eq!(predicted, actual, "{args:?}");
        } else if args.contains(&"auto") {
            // auto counts the polyhedral mesh of the whole domain; the
            // swept elbow has more cells, and the basis says so
            assert!(
                basis.contains("polyhedral mesh of the whole domain"),
                "{basis}"
            );
            assert!(actual > predicted, "{actual} {predicted}");
        } else {
            // Polyhedral: cells split at reentrant edges or where they
            // break the solver rules come after the estimate (29 on the
            // elbow at the default level: 26 until CORE-09 made a tangled
            // cell break the rules, 12 more from splitting those, one
            // more since the scaffold refuses interior points inside the
            // smallest sphere through a wall triangle, and 10 fewer since
            // the interior beside the wall stands closer to the wall's
            // own points and fewer cells are tangled); the basis must
            // say so.
            assert!(basis.contains("solver rules"), "{basis}");
            assert_eq!(actual, predicted + 29, "{args:?}");
        }
    }
    let (ok, _) = kofl_in(&dir, &["--check", "check", "m.json"]);
    assert!(!ok, "only build tools have an estimate");
    let _ = std::fs::remove_dir_all(dir);
}

/// Keep rule (SW-18). Invariant (BC-02, AG-13): the boundary of a case is
/// defined by `patch.*` calls alone, each writes a new map, the mesh built
/// with the last map (`kofl mesh --patches`) names its patches after it, and the journal
/// of the whole session replays in a fresh directory with equal results.
/// A patch tool missing from the registry, a nondeterministic result or a
/// `--patches` flag that is not passed on breaks it; the engine tests do
/// not go through the command line or the journal.
#[test]
fn patch_tools_define_a_boundary_that_meshes_and_replays() {
    let rec = fresh("patch");
    let stl = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../test-fixtures/unit-box.stl"
    );
    let journal = rec.join("j.jsonl");
    let j = journal.to_str().unwrap();
    let calls = [
        (
            "patch.init",
            serde_json::json!({"surface": stl, "output": "p0.json"}),
        ),
        (
            "patch.select_plane",
            serde_json::json!({"surface": stl, "patches": "p0.json", "output": "p1.json",
                "name": "inlet", "role": "inlet", "point": [0, 0, 0], "normal": [1, 0, 0]}),
        ),
        (
            "patch.merge",
            serde_json::json!({"surface": stl, "patches": "p1.json", "output": "p2.json",
                "merge": ["south_wall", "north_wall", "floor", "ceiling"], "name": "walls", "role": "wall"}),
        ),
        (
            "patch.rename",
            serde_json::json!({"surface": stl, "patches": "p2.json", "output": "p3.json",
                "from": "east_outlet", "to": "outlet"}),
        ),
        (
            "patch.list",
            serde_json::json!({"surface": stl, "patches": "p3.json"}),
        ),
    ];
    let mut last = Value::Null;
    for (k, (id, input)) in calls.iter().enumerate() {
        let file = rec.join(format!("in{k}.json"));
        std::fs::write(&file, input.to_string()).unwrap();
        let (ok, envelope) = kofl_in(
            &rec,
            &[
                "--journal",
                j,
                "call",
                id,
                "--input",
                file.to_str().unwrap(),
            ],
        );
        assert!(ok, "{id}: {envelope:#}");
        last = envelope;
    }
    let names: Vec<&str> = last["result"]["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert_eq!(names, ["outlet", "walls", "inlet"]);
    assert_eq!(last["result"]["every_facet_in_one_patch"], true);

    let (ok, built) = kofl_in(
        &rec,
        &["--journal", j, "mesh", stl, "m", "--patches", "p3.json"],
    );
    assert!(ok, "{built:#}");
    let evidence: Value =
        serde_json::from_slice(&std::fs::read(rec.join("m/mesh-evidence.json")).unwrap()).unwrap();
    let mut patches: Vec<(&str, &str)> = evidence["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| (p["name"].as_str().unwrap(), p["role"].as_str().unwrap()))
        .collect();
    patches.sort_unstable();
    assert_eq!(
        patches,
        [("inlet", "inlet"), ("outlet", "outlet"), ("walls", "wall")]
    );

    // an unknown field of a selection tool is refused, not ignored
    let bad = rec.join("bad.json");
    std::fs::write(
        &bad,
        serde_json::json!({"surface": stl, "patches": "p3.json", "output": "p9.json",
            "name": "x", "direction": [1, 0, 0], "max_angle_deg": 1, "angle": 3})
        .to_string(),
    )
    .unwrap();
    let (ok, envelope) = kofl_in(
        &rec,
        &[
            "call",
            "patch.select_normal",
            "--input",
            bad.to_str().unwrap(),
        ],
    );
    assert!(!ok);
    assert_eq!(envelope["diagnostics"][0]["code"], "TOOL002");

    let again = fresh("patch-again");
    let (ok, envelope) = kofl_in(&again, &["run", "--script", j]);
    assert!(ok, "{envelope:#}");
    assert_eq!(envelope["result"]["replayed"], 6);
    assert_eq!(envelope["result"]["different"], 0);
    for d in [rec, again] {
        let _ = std::fs::remove_dir_all(d);
    }
}

/// Invariant (BS-02..BS-05, BS-14): the block tools chain through files
/// from the command line: a template is written and checked, `kofl mesh`
/// builds its grid into a new directory with the FoehnCraft files and
/// evidence that names every block's cell range, the default grid is the
/// converged variational one, and a broken chain is refused with BLOCK001
/// before any grid is built. No other test runs the block tools through
/// the registry.
#[test]
fn block_tools_build_a_pipe_from_a_template() {
    let dir = fresh("block");
    let write = |name: &str, v: Value| std::fs::write(dir.join(name), v.to_string()).unwrap();
    write(
        "t.json",
        serde_json::json!({"config": {"template": "pipe_ogrid", "radius": 0.05, "length": 0.2,
            "core_cells": 4, "radial_cells": 3, "axial_cells": 6, "wall_spacing": 0.002},
            "output": "pipe.json"}),
    );
    let (ok, e) = kofl_in(&dir, &["call", "block.template", "--input", "t.json"]);
    assert!(ok, "{e}");
    assert_eq!(e["result"]["check"]["cells"], 6 * (16 + 4 * 12));
    write(
        "tfi.json",
        serde_json::json!({"mesher": {"block": {"kind": "tfi"}}}),
    );
    let (ok, e) = kofl_in(
        &dir,
        &[
            "mesh",
            "pipe.json",
            "mesh",
            "--settings",
            "tfi.json",
            "--handoff",
            "vtu",
            "--paraview",
            "--gmsh",
        ],
    );
    assert!(ok, "{e}");
    let r = &e["report"];
    assert_eq!(r["summary"]["inverted_faces"], 0);
    assert!(r["relative_conservation_error"].as_f64().unwrap() < 1e-10);
    let evidence: Value =
        serde_json::from_slice(&std::fs::read(dir.join("mesh/mesh-evidence.json")).unwrap())
            .unwrap();
    assert_eq!(
        evidence["block_structure"]["blocks"]
            .as_array()
            .unwrap()
            .len(),
        5
    );
    for f in ["volume.vtu", "mesh.msh", "foehncraft.vtu", "report.json"] {
        assert!(dir.join("mesh").join(f).is_file(), "{f}");
    }
    let (ok, e) = kofl_in(&dir, &["mesh", "pipe.json", "smooth"]);
    assert!(ok, "{e}");
    assert!(e["mesher"]["why"].is_null(), "{e}");
    assert_eq!(e["report"]["algorithm"], "block_variational_v1");
    assert_eq!(e["report"]["smoothing"]["converged"], true);
    let mut topo: Value =
        serde_json::from_slice(&std::fs::read(dir.join("pipe.json")).unwrap()).unwrap();
    topo["blocks"][2]["cells"][1] = 7.into();
    write("bad.json", topo);
    write("c.json", serde_json::json!({"topology": "bad.json"}));
    let (ok, e) = kofl_in(&dir, &["call", "block.check", "--input", "c.json"]);
    assert!(!ok);
    assert_eq!(e["diagnostics"][0]["code"], "BLOCK001");
    assert!(
        e["diagnostics"][0]["message"]
            .as_str()
            .unwrap()
            .contains("count_chain")
    );
}

/// Invariant (B2, BS-07): a block topology whose wall is an STL patch
/// (`{"kind": "stl"}` surface, set with `block.set_surface`) reads the STL
/// relative to its own folder, `kofl mesh` grids it with the default variational smoother without
/// inverted faces, and a patch name the STL lacks is refused by
/// `block.check` with the patches it has.
#[test]
fn block_stl_walls_mesh_from_the_command_line() {
    let dir = fresh("block-stl");
    std::fs::create_dir_all(dir.join("case")).unwrap();
    let write = |name: &str, v: Value| std::fs::write(dir.join(name), v.to_string()).unwrap();
    write(
        "t.json",
        serde_json::json!({"config": {"template": "pipe_ogrid", "radius": 0.05, "length": 0.2,
            "core_cells": 4, "radial_cells": 3, "axial_cells": 6, "wall_spacing": 0.002},
            "output": "pipe.json"}),
    );
    let (ok, e) = kofl_in(&dir, &["call", "block.template", "--input", "t.json"]);
    assert!(ok, "{e}");
    // the pipe wall as 64 x 8 facets in the solid `wall`
    let (r, l, around, along) = (0.05, 0.2, 64, 8);
    let p = |i: usize, j: usize| {
        let a = std::f64::consts::TAU * (i % around) as f64 / around as f64;
        [l * j as f64 / along as f64, r * a.cos(), r * a.sin()]
    };
    let mut stl = String::from("solid wall\n");
    for j in 0..along {
        for i in 0..around {
            for t in [
                [p(i, j), p(i + 1, j), p(i + 1, j + 1)],
                [p(i, j), p(i + 1, j + 1), p(i, j + 1)],
            ] {
                stl.push_str("facet normal 0 0 0\nouter loop\n");
                for v in t {
                    stl.push_str(&format!("vertex {} {} {}\n", v[0], v[1], v[2]));
                }
                stl.push_str("endloop\nendfacet\n");
            }
        }
    }
    stl.push_str("endsolid wall\n");
    std::fs::write(dir.join("case/pipe.stl"), stl).unwrap();
    std::fs::copy(dir.join("pipe.json"), dir.join("case/cyl.json")).unwrap();
    let topo: Value =
        serde_json::from_slice(&std::fs::read(dir.join("pipe.json")).unwrap()).unwrap();
    let name = topo["surfaces"][0]["name"].as_str().unwrap().to_string();
    // block.set_surface: the wall patch's faces onto the STL's `wall`
    let stl = serde_json::json!({"kind": "stl", "file": "pipe.stl", "patches": ["wall"]});
    write(
        "s.json",
        serde_json::json!({"topology": "case/cyl.json", "output": "case/pipe.json",
            "name": name, "shape": stl, "patch": "walls"}),
    );
    let (ok, e) = kofl_in(&dir, &["call", "block.set_surface", "--input", "s.json"]);
    assert!(ok, "{e}");
    let mut topo: Value =
        serde_json::from_slice(&std::fs::read(dir.join("case/pipe.json")).unwrap()).unwrap();
    assert_eq!(topo["surfaces"].as_array().unwrap().len(), 1, "{topo}");
    assert_eq!(topo["surfaces"][0]["shape"], stl);
    // an output in another folder would lose the STL
    write(
        "s2.json",
        serde_json::json!({"topology": "case/pipe.json", "output": "elsewhere.json",
            "name": name, "patch": "walls"}),
    );
    let (ok, e) = kofl_in(&dir, &["call", "block.set_surface", "--input", "s2.json"]);
    assert!(!ok && e.to_string().contains("same folder"), "{e}");
    let (ok, e) = kofl_in(&dir, &["mesh", "case/pipe.json", "mesh"]);
    assert!(ok, "{e}");
    assert_eq!(e["report"]["algorithm"], "block_variational_v1");
    assert_eq!(e["report"]["summary"]["inverted_faces"], 0);
    for s in topo["surfaces"].as_array_mut().unwrap() {
        s["shape"]["patches"] = serde_json::json!(["walls"]);
    }
    write("case/bad.json", topo);
    write("c.json", serde_json::json!({"topology": "case/bad.json"}));
    let (ok, e) = kofl_in(&dir, &["call", "block.check", "--input", "c.json"]);
    assert!(!ok);
    let m = e["diagnostics"][0]["message"].as_str().unwrap();
    assert!(m.contains("no patch walls") && m.contains("wall"), "{e}");
}

/// Invariant (BS-42, format 1.3): the recipes of the blocking editor go
/// in and out through `kofl call` (a corner tied to the STL wall, an edge
/// way with a must-pass point, a block name), `block.list` shows them, the
/// file says 1.3 while it holds one, `kofl mesh` grids it to the same mesh
/// as the file without them, and with the last one cleared the file is
/// byte for byte the 1.0 file it came from. Breaks if the grid starts to
/// read a recipe, if a tool writes 1.3 for a plain file (older builds and
/// MurmelCraft's pin could no longer read it), or if clearing leaves
/// traces; the crate tests work in memory and never write a file.
#[test]
fn block_recipes_round_trip_through_kofl() {
    let dir = fresh("block-recipes");
    let write = |name: &str, v: Value| std::fs::write(dir.join(name), v.to_string()).unwrap();
    let call = |name: &str, id: &str, v: Value| {
        write(name, v);
        kofl_in(&dir, &["call", id, "--input", name])
    };
    let (ok, e) = call(
        "t.json",
        "block.template",
        serde_json::json!({"config": {"template": "pipe_ogrid", "radius": 0.05, "length": 0.2,
            "core_cells": 4, "radial_cells": 3, "axial_cells": 3}, "output": "cyl.json"}),
    );
    assert!(ok, "{e}");
    // the pipe wall as 64 x 8 facets in the solid `wall`
    let (r, l, around, along) = (0.05, 0.2, 64, 8);
    let p = |i: usize, j: usize| {
        let a = std::f64::consts::TAU * (i % around) as f64 / around as f64;
        [l * j as f64 / along as f64, r * a.cos(), r * a.sin()]
    };
    let mut stl = String::from("solid wall\n");
    for j in 0..along {
        for i in 0..around {
            for t in [
                [p(i, j), p(i + 1, j), p(i + 1, j + 1)],
                [p(i, j), p(i + 1, j + 1), p(i, j + 1)],
            ] {
                stl.push_str("facet normal 0 0 0\nouter loop\n");
                for v in t {
                    stl.push_str(&format!("vertex {} {} {}\n", v[0], v[1], v[2]));
                }
                stl.push_str("endloop\nendfacet\n");
            }
        }
    }
    stl.push_str("endsolid wall\n");
    std::fs::write(dir.join("pipe.stl"), stl).unwrap();
    let topo: Value =
        serde_json::from_slice(&std::fs::read(dir.join("cyl.json")).unwrap()).unwrap();
    let wall = topo["surfaces"][0]["name"].as_str().unwrap().to_string();
    let (ok, e) = call(
        "s.json",
        "block.set_surface",
        serde_json::json!({"topology": "cyl.json", "output": "plain.json", "name": wall,
            "shape": {"kind": "stl", "file": "pipe.stl", "patches": ["wall"]}, "patch": "walls"}),
    );
    assert!(ok, "{e}");
    let plain = std::fs::read(dir.join("plain.json")).unwrap();
    let face = serde_json::from_slice::<Value>(&plain).unwrap()["surfaces"][0]["faces"][0].clone();
    let (a, b) = (face[0].as_u64().unwrap(), face[1].as_u64().unwrap());
    let (ok, e) = call(
        "1.json",
        "block.set_tie",
        serde_json::json!({"topology": "plain.json", "output": "r1.json", "vertex": a,
            "tie": {"on": "wall", "surface": wall}}),
    );
    assert!(ok, "{e}");
    let (ok, e) = call(
        "2.json",
        "block.set_edge_way",
        serde_json::json!({"topology": "r1.json", "output": "r2.json", "edge": [b, a],
            "way": {"kind": "shortest", "surface": wall}, "must_pass": [[0.0, 0.05, 0.0]]}),
    );
    assert!(ok, "{e}");
    let (ok, e) = call(
        "3.json",
        "block.set_block_name",
        serde_json::json!({"topology": "r2.json", "output": "r3.json", "block": 0, "name": "core"}),
    );
    assert!(ok, "{e}");
    let r3: Value = serde_json::from_slice(&std::fs::read(dir.join("r3.json")).unwrap()).unwrap();
    assert_eq!(r3["format_version"], "1.3");
    assert_eq!(r3["ties"][a.to_string()]["on"], "wall", "{r3}");
    assert_eq!(r3["blocks"][0]["name"], "core");
    let (ok, listed) = call(
        "l.json",
        "block.list",
        serde_json::json!({"topology": "r3.json"}),
    );
    assert!(ok, "{listed}");
    assert_eq!(listed["result"]["ties"][0]["vertex"], a);
    assert_eq!(listed["result"]["ties"][0]["surface"], wall);
    let routed: Vec<&Value> = listed["result"]["edges"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|x| x.get("way").is_some())
        .collect();
    assert_eq!(routed.len(), 1);
    assert_eq!(
        routed[0]["must_pass"],
        serde_json::json!([[0.0, 0.05, 0.0]])
    );
    assert_eq!(listed["result"]["blocks"][0]["name"], "core");
    // the grid reads no recipe: the same mesh from both files
    let (ok, m0) = kofl_in(&dir, &["mesh", "plain.json", "mesh0"]);
    assert!(ok, "{m0}");
    let (ok, m1) = kofl_in(&dir, &["mesh", "r3.json", "mesh1"]);
    assert!(ok, "{m1}");
    let mesh = |d: &str| std::fs::read(dir.join(d).join("foehncraft.vtkhdf")).unwrap();
    assert!(
        mesh("mesh0") == mesh("mesh1"),
        "the recipes changed the mesh"
    );
    for key in ["cells", "min_scaled_jacobian", "summary"] {
        assert_eq!(m0["report"][key], m1["report"][key], "{key}");
    }
    // cleared again: the 1.0 file it came from, byte for byte
    let (ok, e) = call(
        "4.json",
        "block.set_tie",
        serde_json::json!({"topology": "r3.json", "output": "c1.json", "vertex": a}),
    );
    assert!(ok, "{e}");
    let (ok, e) = call(
        "5.json",
        "block.set_edge_way",
        serde_json::json!({"topology": "c1.json", "output": "c2.json", "edge": [a, b]}),
    );
    assert!(ok, "{e}");
    let (ok, e) = call(
        "6.json",
        "block.set_block_name",
        serde_json::json!({"topology": "c2.json", "output": "c3.json", "block": 0}),
    );
    assert!(ok, "{e}");
    let cleared = std::fs::read(dir.join("c3.json")).unwrap();
    assert!(cleared == plain, "{}", String::from_utf8_lossy(&cleared));
}

/// Invariant (BS-38, MurmelCraft BE-26): two unit cubes written side by
/// side with their own corners are welded at a face through `kofl`: the
/// four welded vertices go, the face is shared and leaves the patch, and
/// the welded topology meshes as one block-structured grid of both cubes
/// whose report shows no tangled cell. Breaks if the tool is not
/// registered, if a face brought together stays on its patch (the check
/// refuses the output and no file is written), or if the two blocks do
/// not share their face nodes in the grid (twice the cells' faces there).
#[test]
fn two_blocks_are_welded_at_a_face_through_kofl() {
    let dir = fresh("block-weld");
    let cube = |x0: f64| -> Vec<[f64; 3]> {
        vec![
            [x0, 0.0, 0.0],
            [x0 + 1.0, 0.0, 0.0],
            [x0 + 1.0, 1.0, 0.0],
            [x0, 1.0, 0.0],
            [x0, 0.0, 1.0],
            [x0 + 1.0, 0.0, 1.0],
            [x0 + 1.0, 1.0, 1.0],
            [x0, 1.0, 1.0],
        ]
    };
    let faces = |o: usize| -> Vec<[usize; 4]> {
        // the six faces of a block of corners o..o + 8, each wound outwards
        vec![
            [o, o + 3, o + 2, o + 1],
            [o + 4, o + 5, o + 6, o + 7],
            [o, o + 1, o + 5, o + 4],
            [o + 1, o + 2, o + 6, o + 5],
            [o + 2, o + 3, o + 7, o + 6],
            [o + 3, o, o + 4, o + 7],
        ]
    };
    let mut vertices = cube(0.0);
    vertices.extend(cube(1.0));
    let mut walls = faces(0);
    walls.extend(faces(8));
    let topo = serde_json::json!({
        "format": "koflcraft.block-topology",
        "format_version": "1.0",
        "vertices": vertices,
        "blocks": [
            {"vertices": [0, 1, 2, 3, 4, 5, 6, 7], "cells": [4, 4, 4]},
            {"vertices": [8, 9, 10, 11, 12, 13, 14, 15], "cells": [4, 4, 4]}
        ],
        "patches": [{"name": "walls", "role": "wall", "faces": walls}]
    });
    std::fs::write(dir.join("two.json"), topo.to_string()).unwrap();
    std::fs::write(
        dir.join("weld.json"),
        serde_json::json!({"topology": "two.json", "output": "one.json",
            "pairs": [[8, 1], [11, 2], [12, 5], [15, 6]]})
        .to_string(),
    )
    .unwrap();
    let (ok, e) = kofl_in(
        &dir,
        &["call", "block.weld_vertices", "--input", "weld.json"],
    );
    assert!(ok, "{e}");
    let one: Value = serde_json::from_slice(&std::fs::read(dir.join("one.json")).unwrap()).unwrap();
    assert_eq!(one["vertices"].as_array().unwrap().len(), 12);
    assert_eq!(
        one["blocks"][1]["vertices"],
        serde_json::json!([1, 8, 9, 2, 5, 10, 11, 6])
    );
    assert_eq!(one["patches"][0]["faces"].as_array().unwrap().len(), 10);
    let (ok, m) = kofl_in(&dir, &["mesh", "one.json", "mesh"]);
    assert!(ok, "{m}");
    assert_eq!(m["report"]["cells"], serde_json::json!(128), "{m}");
    let jacobian = m["report"]["min_scaled_jacobian"].as_f64().unwrap();
    assert!(jacobian > 0.99, "min scaled Jacobian {jacobian}");
}

/// Invariant (BS-40, MurmelCraft BE-35): `block.set_faces` moves a block
/// face given in any winding from its patch onto a new patch, wound as
/// the block has it, refuses a face of no block without writing a file,
/// and the result meshes with both patches. Breaks if the tool is not
/// registered, if the face stays on its old patch too (the check refuses a
/// face named twice), or if a wrong face is quietly accepted.
#[test]
fn a_face_is_set_on_a_new_patch_through_kofl() {
    let dir = fresh("block-set-faces");
    let walls = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let topo = serde_json::json!({
        "format": "koflcraft.block-topology",
        "format_version": "1.0",
        "vertices": [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
                     [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]],
        "blocks": [{"vertices": [0, 1, 2, 3, 4, 5, 6, 7], "cells": [4, 4, 4]}],
        "patches": [{"name": "walls", "role": "wall", "faces": walls}]
    });
    std::fs::write(dir.join("cube.json"), topo.to_string()).unwrap();
    let set = |name: &str, faces: Value, output: &str| {
        std::fs::write(
            dir.join(name),
            serde_json::json!({"topology": "cube.json", "output": output,
                "faces": faces, "patch": "open", "role": "outlet"})
            .to_string(),
        )
        .unwrap();
        kofl_in(&dir, &["call", "block.set_faces", "--input", name])
    };
    let (ok, e) = set(
        "bad.json",
        serde_json::json!([[0, 1, 2, 4]]),
        "bad-out.json",
    );
    assert!(!ok, "{e}");
    assert!(!dir.join("bad-out.json").exists());
    let (ok, e) = set("top.json", serde_json::json!([[7, 6, 5, 4]]), "open.json");
    assert!(ok, "{e}");
    let open: Value =
        serde_json::from_slice(&std::fs::read(dir.join("open.json")).unwrap()).unwrap();
    let patches = open["patches"].as_array().unwrap();
    assert_eq!(patches.len(), 2, "{open}");
    assert_eq!(patches[0]["faces"].as_array().unwrap().len(), 5);
    assert_eq!(patches[1]["name"], "open");
    assert_eq!(patches[1]["role"], "outlet");
    assert_eq!(patches[1]["faces"], serde_json::json!([[4, 5, 6, 7]]));
    let (ok, m) = kofl_in(&dir, &["mesh", "open.json", "mesh"]);
    assert!(ok, "{m}");
    assert_eq!(m["report"]["cells"], serde_json::json!(64), "{m}");
}

/// Invariant (BS-04, AG-13): the block edit tools chain through files from
/// the command line with a journal: list, set a chain count, a law and a
/// patch role, refuse a move that turns a block inside out (no file
/// written), split a block through its chain, build the edited topology
/// with `mesh.build`, and the journal replays in a fresh directory with the same results.
#[test]
fn block_edit_tools_chain_and_replay() {
    let dir = fresh("block-edit");
    let journal = dir.join("j.jsonl");
    let j = journal.to_str().unwrap();
    let call = |k: usize, id: &str, v: Value| {
        let file = dir.join(format!("in{k}.json"));
        std::fs::write(&file, v.to_string()).unwrap();
        kofl_in(
            &dir,
            &[
                "--journal",
                j,
                "call",
                id,
                "--input",
                file.to_str().unwrap(),
            ],
        )
    };
    let (ok, e) = call(
        0,
        "block.template",
        serde_json::json!({"config": {"template": "pipe_ogrid", "radius": 0.05, "length": 0.2,
            "core_cells": 4, "radial_cells": 3, "axial_cells": 6}, "output": "t0.json"}),
    );
    assert!(ok, "{e}");
    let (ok, listed) = call(1, "block.list", serde_json::json!({"topology": "t0.json"}));
    assert!(ok, "{listed}");
    let core = listed["result"]["blocks"][0]["vertices"].clone();
    let axial = [core[0].clone(), core[4].clone()];
    let (ok, e) = call(
        2,
        "block.set_count",
        serde_json::json!({"topology": "t0.json", "output": "t1.json", "edge": axial, "cells": 10}),
    );
    assert!(ok, "{e}");
    assert_eq!(e["result"]["check"]["cells"], 10 * (16 + 4 * 12));
    assert_eq!(
        e["result"]["change"]["blocks"],
        serde_json::json!([0, 1, 2, 3, 4])
    );
    let (ok, e) = call(
        3,
        "block.set_distribution",
        serde_json::json!({"topology": "t1.json", "output": "t2.json", "edge": axial,
            "distribution": {"law": "tanh", "first": 0.005, "last": 0.005}}),
    );
    assert!(ok, "{e}");
    let (ok, e) = call(
        4,
        "block.set_patch",
        serde_json::json!({"topology": "t2.json", "output": "t3.json", "name": "walls",
            "rename": "pipe_wall", "role": "wall"}),
    );
    assert!(ok, "{e}");
    // the core corner moved across the opposite face turns the block over
    let opposite =
        listed["result"]["vertices"][core[1].as_u64().unwrap() as usize]["point"].clone();
    let mut far = opposite.clone();
    far[0] = (opposite[0].as_f64().unwrap() * 3.0).into();
    let (ok, e) = call(
        5,
        "block.move_vertex",
        serde_json::json!({"topology": "t3.json", "output": "bad.json", "vertex": core[0], "to": far}),
    );
    assert!(!ok, "{e}");
    assert!(
        e["diagnostics"][0]["message"]
            .as_str()
            .unwrap()
            .contains("right-handed"),
        "{e}"
    );
    assert!(!dir.join("bad.json").exists());
    let (ok, e) = call(
        6,
        "block.split_block",
        serde_json::json!({"topology": "t3.json", "output": "t4.json", "block": 0, "axis": 2, "at": 4}),
    );
    assert!(ok, "{e}");
    assert_eq!(e["result"]["check"]["cells"], 10 * (16 + 4 * 12));
    assert_eq!(e["result"]["check"]["blocks"], 10);
    let (ok, e) = call(
        7,
        "mesh.build",
        serde_json::json!({"geometry": "t4.json", "output": "mesh"}),
    );
    assert!(ok, "{e}");
    assert_eq!(e["result"]["report"]["summary"]["inverted_faces"], 0);
    let edited: Value =
        serde_json::from_slice(&std::fs::read(dir.join("t3.json")).unwrap()).unwrap();
    let wall = edited["patches"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == "pipe_wall")
        .unwrap();
    assert_eq!(wall["role"], "wall");

    let again = fresh("block-edit-replay");
    // the refused move replays as the same refusal
    let (_, envelope) = kofl_in(&again, &["run", "--script", j, "--keep-going"]);
    assert_eq!(
        envelope["result"]["format"], "koflcraft.replay",
        "{envelope:#}"
    );
    assert_eq!(envelope["result"]["replayed"], 8, "{envelope:#}");
    assert_eq!(envelope["result"]["different"], 0, "{envelope:#}");
}

/// Invariant (BS-03, BS-07): the elbow and the airfoil C-grid run through
/// the registry: the elbow file carries its projection surfaces, and an
/// airfoil read from a Selig coordinate file in the working directory
/// builds a mesh with the airfoil as wall.
#[test]
fn block_templates_build_an_elbow_and_an_airfoil_from_a_file() {
    let dir = fresh("block-templates");
    let write = |name: &str, v: Value| std::fs::write(dir.join(name), v.to_string()).unwrap();
    write(
        "e.json",
        serde_json::json!({"config": {"template": "elbow", "radius": 0.05, "bend_radius": 0.15,
            "angle": 90, "inlet_length": 0.1, "core_cells": 4, "radial_cells": 3,
            "axial_cells": 12}, "output": "elbow.json"}),
    );
    let (ok, e) = kofl_in(&dir, &["call", "block.template", "--input", "e.json"]);
    assert!(ok, "{e}");
    assert_eq!(e["result"]["check"]["blocks"], 20);
    let elbow: Value =
        serde_json::from_slice(&std::fs::read(dir.join("elbow.json")).unwrap()).unwrap();
    assert_eq!(elbow["surfaces"][1]["shape"]["kind"], "torus");
    // a NACA 0012 in Selig order, trailing edge over the upper side
    let n = 60;
    let y = |x: f64| {
        0.6 * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3)
            - 0.1036 * x.powi(4))
    };
    let mut dat = String::from("NACA 0012\n");
    for i in (0..=n).rev() {
        let x = 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / n as f64).cos());
        dat += &format!("{x:.8} {:.8}\n", y(x));
    }
    for i in 1..=n {
        let x = 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / n as f64).cos());
        dat += &format!("{x:.8} {:.8}\n", -y(x));
    }
    std::fs::write(dir.join("n0012.dat"), dat).unwrap();
    write(
        "a.json",
        serde_json::json!({"config": {"template": "airfoil_cgrid", "coordinates": "n0012.dat",
            "span": 0.1, "farfield": 5, "wake_length": 5, "surface_cells": 24,
            "normal_cells": 12, "wake_cells": 12, "wall_spacing": 0.002}, "output": "af.json"}),
    );
    let (ok, e) = kofl_in(&dir, &["call", "block.template", "--input", "a.json"]);
    assert!(ok, "{e}");
    assert_eq!(e["result"]["check"]["blocks"], 6);
    let (ok, e) = kofl_in(&dir, &["mesh", "af.json", "af"]);
    assert!(ok, "{e}");
    assert_eq!(e["report"]["summary"]["inverted_faces"], 0);
    // a slat (NACA) in front of a main element read from the coordinate file
    write(
        "m.json",
        serde_json::json!({"config": {"template": "multi_element_airfoil",
            "main": {"coordinates": "n0012.dat"},
            "slat": {"naca": "4410", "chord": 0.16, "deflection": 25, "gap": 0.05, "overlap": -0.04},
            "span": 0.1, "farfield": 5, "wake_length": 5, "surface_cells": 24,
            "normal_cells": 12, "wake_cells": 12, "wall_spacing": 0.002}, "output": "multi.json"}),
    );
    let (ok, e) = kofl_in(&dir, &["call", "block.template", "--input", "m.json"]);
    assert!(ok, "{e}");
    assert_eq!(e["result"]["check"]["blocks"], 28);
    // the template's layout optimisation reports its result
    assert_eq!(e["result"]["layout"]["after"]["cells_over_70_deg"], 0);
    assert_eq!(e["result"]["layout"]["after"]["folded_corners"], 0);
    // the wall rings leave no triangle block: the trigger keeps none
    assert_eq!(
        e["result"]["layout"]["triangle_splits"]["kept"],
        serde_json::json!([])
    );
    let (ok, e) = kofl_in(&dir, &["mesh", "multi.json", "multi"]);
    assert!(ok, "{e}");
    assert_eq!(e["report"]["summary"]["inverted_faces"], 0);
}

/// Invariant (BS-03, BS-13, MB1h): the tri-center tools and templates run
/// through the registry: a tetrahedron becomes four hexahedra and a valid
/// mesh (no inverted face, the volume conserved), a triangle three, and a
/// triangle block split by hand and by `block.optimize_layout` gives a
/// checked topology whose grid validates. A missing registry entry or
/// schema, or a split whose blocks fail the mesh validation, breaks it;
/// the engine tests do not build meshes or go through the command line.
#[test]
fn tri_center_tools_split_blocks_and_build_meshes() {
    let dir = fresh("block-tri-center");
    let write = |name: &str, v: Value| std::fs::write(dir.join(name), v.to_string()).unwrap();
    write(
        "t.json",
        serde_json::json!({"config": {"template": "tetrahedron", "cells": [3, 4, 5, 6]},
            "output": "tet.json"}),
    );
    let (ok, e) = kofl_in(&dir, &["call", "block.template", "--input", "t.json"]);
    assert!(ok, "{e}");
    assert_eq!(e["result"]["check"]["blocks"], 4);
    assert_eq!(
        e["result"]["check"]["cells"],
        4 * 5 * 6 + 3 * 5 * 6 + 3 * 4 * 6 + 3 * 4 * 5
    );
    let (ok, e) = kofl_in(&dir, &["mesh", "tet.json", "tet"]);
    assert!(ok, "{e}");
    assert_eq!(e["report"]["summary"]["inverted_faces"], 0);
    assert!(e["report"]["relative_conservation_error"].as_f64().unwrap() < 1e-10);
    write(
        "p.json",
        serde_json::json!({"config": {"template": "triangle", "cells": [4, 5, 6], "span": 0.1},
            "output": "tri.json"}),
    );
    let (ok, e) = kofl_in(&dir, &["call", "block.template", "--input", "p.json"]);
    assert!(ok, "{e}");
    assert_eq!(e["result"]["check"]["cells"], 5 * 6 + 4 * 6 + 4 * 5);
    // a triangle as one block (171° at vertex 1) beside a quadrilateral
    let plane = [
        [0.0, 0.0],
        [1.0, -0.08],
        [2.0, 0.0],
        [1.0, 1.7],
        [3.2, 0.0],
        [2.4, 1.8],
    ];
    let vertices: Vec<[f64; 3]> = [0.0, 0.1]
        .iter()
        .flat_map(|&z| plane.iter().map(move |p| [p[0], p[1], z]))
        .collect();
    let b = |q: [usize; 4]| {
        [
            q[0],
            q[1],
            q[2],
            q[3],
            q[0] + 6,
            q[1] + 6,
            q[2] + 6,
            q[3] + 6,
        ]
    };
    let side = |p: usize, q: usize| [p, q, q + 6, p + 6];
    let (b0, b1) = (b([0, 1, 2, 3]), b([2, 4, 5, 3]));
    write(
        "w.json",
        serde_json::json!({"format": "koflcraft.block-topology", "format_version": "1.0",
            "vertices": vertices,
            "blocks": [{"vertices": b0, "cells": [8, 8, 1], "domain": "fluid"},
                       {"vertices": b1, "cells": [10, 8, 1], "domain": "fluid"}],
            "patches": [
                {"name": "inlet", "faces": [side(0, 1), side(1, 2), side(3, 0)]},
                {"name": "outlet", "faces": [side(2, 4), side(4, 5), side(5, 3)]},
                {"name": "symmetry", "faces": [&b0[..4], &b0[4..], &b1[..4], &b1[4..]]}]}),
    );
    write(
        "s.json",
        serde_json::json!({"topology": "w.json", "output": "split.json", "block": 0, "vertex": 1}),
    );
    let (ok, e) = kofl_in(&dir, &["call", "block.split_triangle", "--input", "s.json"]);
    assert!(ok, "{e}");
    assert_eq!(e["result"]["check"]["blocks"], 5);
    write(
        "o.json",
        serde_json::json!({"topology": "w.json", "output": "opt.json"}),
    );
    let (ok, e) = kofl_in(
        &dir,
        &["call", "block.optimize_layout", "--input", "o.json"],
    );
    assert!(ok, "{e}");
    let layout = &e["result"]["layout"];
    assert_eq!(
        layout["triangle_splits"]["kept"].as_array().unwrap().len(),
        1
    );
    assert!(
        layout["after"]["max_nonorthogonality_deg"]
            .as_f64()
            .unwrap()
            < 30.0
    );
    for (topology, output) in [("split.json", "split"), ("opt.json", "opt")] {
        let (ok, e) = kofl_in(&dir, &["mesh", topology, output]);
        assert!(ok, "{e}");
        assert_eq!(e["report"]["summary"]["inverted_faces"], 0);
    }
}

/// Keep rule (SW-18). Invariant (BC-04, BC-05, FC-13): through the
/// registry, `patch.set_role` with the role periodic and a partner pairs
/// the floor and the ceiling of the unit box by the translation between
/// them (found, not given), the summary shows the pair, `bc.skeleton`
/// writes the FoehnCraft periodic boundary with its partner and
/// translation, and `kofl mesh` refuses the map with the fix, writing
/// nothing, because only block grids make the faces of a pair match
/// (the block route is `a_bare_sector_with_paired_cut_faces_is_blocked_and_meshed_matching`).
/// Breaking change: the tool dropping `partner` or `motion`, the schema
/// refusing the role, a skeleton without the partner or the translation,
/// or a mesh written with an unmatched pair. The engine tests do not go
/// through the command line.
#[test]
fn a_periodic_pair_is_set_written_to_the_case_and_refused_by_the_mesher() {
    let rec = fresh("periodic");
    let stl = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../test-fixtures/unit-box.stl"
    );
    let calls = [
        (
            "patch.propose",
            serde_json::json!({"surface": stl, "output": "p0.json"}),
        ),
        (
            "patch.set_role",
            serde_json::json!({"surface": stl, "patches": "p0.json", "output": "p1.json",
                "name": "xmin", "role": "inlet"}),
        ),
        (
            "patch.set_role",
            serde_json::json!({"surface": stl, "patches": "p1.json", "output": "p2.json",
                "name": "xmax", "role": "outlet"}),
        ),
        (
            "patch.merge",
            serde_json::json!({"surface": stl, "patches": "p2.json", "output": "p3.json",
                "merge": ["ymin", "ymax"], "name": "walls", "role": "wall"}),
        ),
        (
            "patch.set_role",
            serde_json::json!({"surface": stl, "patches": "p3.json", "output": "p4.json",
                "name": "zmin", "role": "periodic", "partner": "zmax"}),
        ),
        (
            "bc.skeleton",
            serde_json::json!({"surface": stl, "patches": "p4.json", "output": "case.toml"}),
        ),
    ];
    let mut results = Vec::new();
    for (k, (id, input)) in calls.iter().enumerate() {
        let file = rec.join(format!("in{k}.json"));
        std::fs::write(&file, input.to_string()).unwrap();
        let (ok, envelope) = kofl_in(&rec, &["call", id, "--input", file.to_str().unwrap()]);
        assert!(ok, "{id}: {envelope:#}");
        results.push(envelope);
    }
    let summary = &results[4]["result"]["summary"]["patches"];
    let zmin = summary
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == "zmin")
        .unwrap();
    assert_eq!(zmin["role"], "periodic");
    assert_eq!(zmin["periodic"]["partner"], "zmax");
    let t = &zmin["periodic"]["motion"]["translation"];
    assert_eq!(t.as_array().map(Vec::len), Some(3), "{zmin}");
    assert!((t[2].as_f64().unwrap() - 1.0).abs() < 1e-9, "{zmin}");
    let case = std::fs::read_to_string(rec.join("case.toml")).unwrap();
    let far = case.split("[boundary.zmax]\n").nth(1).unwrap();
    assert!(
        far.starts_with(
            "type = \"periodic\"\npartner = \"zmin\"\n# the motion of the pair is given on zmin\n"
        ),
        "{case}"
    );
    let block = case.split("[boundary.zmin]\n").nth(1).unwrap();
    assert!(
        block.starts_with("type = \"periodic\"\npartner = \"zmax\"\ntranslation = [0.000000e0, 0.000000e0, 1.000000e-3]"),
        "{case}"
    );
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(&rec)
        .env_remove("KOFL_JOURNAL")
        .args(["mesh", stl, "out", "--patches", "p4.json"])
        .output()
        .unwrap();
    assert!(!out.status.success());
    let error: Value = serde_json::from_slice(&out.stderr).unwrap();
    assert_eq!(error["error"]["code"], "invalid_patch_map", "{error:#}");
    let message = error["error"]["message"].as_str().unwrap();
    assert!(
        message.contains("only block grids mesh periodic pairs")
            && message.contains("--mesher block --plan"),
        "{message}"
    );
    assert!(message.contains("zmin, zmax"), "{message}");
    assert!(!rec.join("out").exists());
    // a partner goes with the role periodic only
    let file = rec.join("wall-with-partner.json");
    let input = serde_json::json!({"surface": stl, "patches": "p3.json", "output": "p5.json",
        "name": "zmin", "role": "wall", "partner": "zmax"});
    std::fs::write(&file, input.to_string()).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(&rec)
        .env_remove("KOFL_JOURNAL")
        .args(["call", "patch.set_role", "--input", file.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!out.status.success());
    let result: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(result["status"], "error", "{result:#}");
    let message = result["diagnostics"][0]["message"].as_str().unwrap();
    assert!(
        message.contains("go with the role periodic only"),
        "{message}"
    );
    assert!(!rec.join("p5.json").exists());
    let _ = std::fs::remove_dir_all(rec);
}

/// Keep rule (SW-18). Invariant (BC-03, BC-05, AG-13): an agent goes from a
/// bare STL to a FoehnCraft boundary skeleton with registry calls only:
/// `patch.propose` names the six box sides and asks for their roles,
/// `patch.set_role` and `patch.merge` decide, `bc.skeleton` writes a case
/// whose types follow the roles, and the session replays. A missing
/// registry entry, a skeleton that ignores the roles or a nondeterministic
/// proposal breaks it; the engine tests do not go through the command line.
#[test]
fn propose_roles_and_skeleton_through_the_registry() {
    let rec = fresh("propose");
    let stl = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../test-fixtures/unit-box.stl"
    );
    let journal = rec.join("j.jsonl");
    let j = journal.to_str().unwrap();
    let calls = [
        (
            "patch.propose",
            serde_json::json!({"surface": stl, "output": "p0.json"}),
        ),
        (
            "patch.set_role",
            serde_json::json!({"surface": stl, "patches": "p0.json", "output": "p1.json",
                "name": "xmin", "role": "inlet"}),
        ),
        (
            "patch.set_role",
            serde_json::json!({"surface": stl, "patches": "p1.json", "output": "p2.json",
                "name": "xmax", "role": "outlet"}),
        ),
        (
            "patch.merge",
            serde_json::json!({"surface": stl, "patches": "p2.json", "output": "p3.json",
                "merge": ["ymin", "ymax", "zmin"], "name": "walls", "role": "wall"}),
        ),
        (
            "bc.skeleton",
            serde_json::json!({"surface": stl, "patches": "p3.json", "output": "case.toml"}),
        ),
    ];
    let mut results = Vec::new();
    for (k, (id, input)) in calls.iter().enumerate() {
        let file = rec.join(format!("in{k}.json"));
        std::fs::write(&file, input.to_string()).unwrap();
        let (ok, envelope) = kofl_in(
            &rec,
            &[
                "--journal",
                j,
                "call",
                id,
                "--input",
                file.to_str().unwrap(),
            ],
        );
        assert!(ok, "{id}: {envelope:#}");
        results.push(envelope);
    }
    let proposal = &results[0]["result"]["proposal"];
    assert_eq!(
        proposal["needs_role"],
        serde_json::json!(["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"])
    );
    assert_eq!(proposal["regions"].as_array().unwrap().len(), 6);
    let skeleton = &results[4]["result"];
    assert_eq!(skeleton["needs_role"], serde_json::json!(["zmax"]));
    let case = std::fs::read_to_string(rec.join("case.toml")).unwrap();
    for (name, kind) in [
        ("xmin", "velocity-inlet"),
        ("xmax", "static-pressure-outlet"),
        ("walls", "wall"),
    ] {
        let block = case.split(&format!("[boundary.{name}]\n")).nth(1).unwrap();
        assert!(
            block.starts_with(&format!("type = \"{kind}\"")),
            "{name}: {case}"
        );
    }
    assert!(case.contains("[boundary.zmax]\n# TODO type"));

    let again = fresh("propose-again");
    let (ok, envelope) = kofl_in(&again, &["run", "--script", j]);
    assert!(ok, "{envelope:#}");
    assert_eq!(envelope["result"]["replayed"], 5);
    assert_eq!(envelope["result"]["different"], 0);
    for d in [rec, again] {
        let _ = std::fs::remove_dir_all(d);
    }
}

/// Keep rule (SW-18). Invariant (SHL-01, AG-13): an agent adds, lists and
/// removes the shells of the settings of `kofl mesh` by name through the
/// registry, starting from no settings; the listing fills in the default
/// sizes from the STL; a repeated name (also through the `_back` side), a
/// nonconvex polygon and a shell touching another are refused; the
/// settings the tools wrote mesh the shell as two wall patches; the
/// session replays. The engine test checks the shell mesh; only this test
/// runs the tools.
#[test]
fn shell_tools_add_list_and_remove_shells() {
    let rec = fresh("shells");
    let stl = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../test-fixtures/elbow/elbow.stl"
    );
    let journal = rec.join("j.jsonl");
    let j = journal.to_str().unwrap();
    let call = |k: &str, id: &str, input: Value| {
        let file = rec.join(format!("in-{k}.json"));
        std::fs::write(&file, input.to_string()).unwrap();
        kofl_in(
            &rec,
            &[
                "--journal",
                j,
                "call",
                id,
                "--input",
                file.to_str().unwrap(),
            ],
        )
    };
    let square =
        |z: f64| serde_json::json!([[0.2, 0.2, z], [0.6, 0.2, z], [0.6, 0.6, z], [0.2, 0.6, z]]);
    let steps = [
        (
            "shell.add",
            serde_json::json!({"output": "s1.json",
                "shell": {"name": "plate", "polygon": square(0.3)}}),
        ),
        (
            "shell.add",
            serde_json::json!({"settings": "s1.json", "output": "s2.json",
                "shell": {"name": "fin", "polygon": square(0.7), "size": 0.05, "edge_size": 0.02}}),
        ),
        (
            "shell.remove",
            serde_json::json!({"settings": "s2.json", "output": "s3.json", "name": "plate"}),
        ),
        (
            "shell.list",
            serde_json::json!({"settings": "s3.json", "geometry": stl}),
        ),
        ("shell.list", serde_json::json!({"settings": "s2.json"})),
    ];
    let mut results = Vec::new();
    for (k, (id, input)) in steps.into_iter().enumerate() {
        let (ok, e) = call(&k.to_string(), id, input);
        assert!(ok, "{id}: {e:#}");
        results.push(e);
    }
    let names = |v: &Value| -> Vec<String> {
        v["shells"]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| s["name"].as_str().unwrap().to_string())
            .collect()
    };
    assert_eq!(names(&results[1]["result"]), ["plate", "fin"]);
    assert_eq!(names(&results[3]["result"]), ["fin"]);
    let fin = &results[3]["result"]["shells"][0];
    assert_eq!(fin["sides"]["back"], "fin_back");
    assert_eq!(fin["size_from"], "set");
    assert_eq!(fin["edge_size"], 0.02);
    assert!((fin["polygon_area"].as_f64().unwrap() - 0.16).abs() < 1e-12);
    assert_eq!(fin["normal"], serde_json::json!([0.0, 0.0, 1.0]));
    // without the STL the default size of the plate is not known
    let plate = &results[4]["result"]["shells"][0];
    assert!(plate["size"].is_null(), "{plate}");
    let written: Value =
        serde_json::from_slice(&std::fs::read(rec.join("s3.json")).unwrap()).unwrap();
    assert_eq!(written["format"], "koflcraft.mesh-settings");

    for (k, shell, why) in [
        (
            "dup",
            serde_json::json!({"name": "fin", "polygon": square(0.9)}),
            "exists",
        ),
        (
            "back",
            serde_json::json!({"name": "fin_back", "polygon": square(0.9)}),
            "exists",
        ),
        (
            "dent",
            serde_json::json!({"name": "bow", "polygon": [[0.2, 0.2, 0.9], [0.6, 0.2, 0.9], [0.3, 0.3, 0.9], [0.2, 0.6, 0.9]]}),
            "convex",
        ),
        (
            "touch",
            serde_json::json!({"name": "cross", "polygon": [[0.4, 0.1, 0.5], [0.4, 0.7, 0.5], [0.4, 0.7, 0.9], [0.4, 0.1, 0.9]]}),
            "touches shell fin",
        ),
    ] {
        let (ok, e) = call(
            k,
            "shell.add",
            serde_json::json!({"settings": "s3.json", "output": format!("bad-{k}.json"), "shell": shell}),
        );
        assert!(!ok, "{k}: {e}");
        let message = e["diagnostics"][0]["message"].as_str().unwrap();
        assert!(message.contains(why), "{k}: {message}");
    }

    // the settings the tools wrote mesh the fin as two wall patches
    let (ok, built) = kofl_in(
        &rec,
        &["--journal", j, "mesh", stl, "m", "--settings", "s3.json"],
    );
    assert!(ok, "{built:#}");
    let evidence: Value =
        serde_json::from_slice(&std::fs::read(rec.join("m/mesh-evidence.json")).unwrap()).unwrap();
    let walls: Vec<&str> = evidence["patches"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|p| p["role"] == "wall")
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert!(
        walls.contains(&"fin") && walls.contains(&"fin_back"),
        "{walls:?}"
    );

    let again = fresh("shells-again");
    let (ok, envelope) = kofl_in(&again, &["run", "--script", j, "--keep-going"]);
    assert!(ok, "{envelope:#}");
    assert_eq!(envelope["result"]["different"], 0, "{envelope:#}");
    for d in [rec, again] {
        let _ = std::fs::remove_dir_all(d);
    }
}

/// Keep rule (SW-18). Invariant (GRD-08, AG-13): an agent adds, lists and
/// removes the size sources of the settings of `kofl mesh` by name through
/// the registry, starting from no settings; a frame comes with the source
/// that names it and goes with it; a second source of the same name and a
/// source derived from a surface are refused; the settings the tools
/// wrote mesh with the source; the session replays. The engine test
/// checks the graded mesh; only this test runs the tools.
#[test]
fn grading_tools_add_list_and_remove_sources() {
    let rec = fresh("grading");
    let stl = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../test-fixtures/elbow/elbow.stl"
    );
    let journal = rec.join("j.jsonl");
    let j = journal.to_str().unwrap();
    let call = |k: &str, id: &str, input: Value| {
        let file = rec.join(format!("in-{k}.json"));
        std::fs::write(&file, input.to_string()).unwrap();
        kofl_in(
            &rec,
            &[
                "--journal",
                j,
                "call",
                id,
                "--input",
                file.to_str().unwrap(),
            ],
        )
    };
    let steps = [
        (
            "grading.add",
            serde_json::json!({"output": "g1.json",
            "source": {"kind": "datum", "name": "probe", "size": 0.05, "distance": 0.3,
                       "shape": {"type": "sphere", "centre": [0.5, 0.5, 0.5], "radius": 0.1}}}),
        ),
        (
            "grading.add",
            serde_json::json!({"settings": "g1.json", "output": "g2.json",
            "frame": {"name": "tilted", "origin": [0, 0, 0], "x_axis": [1, 1, 0], "y_axis": [-1, 1, 0]},
            "source": {"kind": "region", "name": "wake", "size": 0.08, "frame": "tilted",
                       "shape": {"type": "slab", "axis": "z", "min": 0.4, "max": 0.6}}}),
        ),
        (
            "grading.remove",
            serde_json::json!({"settings": "g2.json", "output": "g3.json", "name": "wake"}),
        ),
        ("grading.list", serde_json::json!({"settings": "g3.json"})),
    ];
    let mut results = Vec::new();
    for (k, (id, input)) in steps.into_iter().enumerate() {
        let (ok, e) = call(&k.to_string(), id, input);
        assert!(ok, "{id}: {e:#}");
        results.push(e);
    }
    let names = |v: &Value| -> Vec<String> {
        v["sources"]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| s["name"].as_str().unwrap().to_string())
            .collect()
    };
    assert_eq!(names(&results[1]["result"]["grading"]), ["probe", "wake"]);
    assert_eq!(
        results[1]["result"]["grading"]["frames"][0]["name"],
        "tilted"
    );
    assert_eq!(names(&results[3]["result"]), ["probe"]);
    assert_eq!(results[3]["result"]["frames"], serde_json::json!([]));

    let (ok, e) = call(
        "dup",
        "grading.add",
        serde_json::json!({"settings": "g3.json", "output": "g9.json",
        "source": {"kind": "datum", "name": "probe", "size": 0.2,
                   "shape": {"type": "point", "point": [0, 0, 0]}}}),
    );
    assert!(!ok);
    assert!(
        e["diagnostics"][0]["message"]
            .as_str()
            .unwrap()
            .contains("exists"),
        "{e}"
    );
    let (ok, e) = call(
        "gap",
        "grading.add",
        serde_json::json!({"settings": "g3.json", "output": "g9.json",
        "source": {"kind": "gap", "name": "g", "cells_across": 3}}),
    );
    assert!(!ok, "{e}");
    assert!(!rec.join("g9.json").exists());

    // the settings the tools wrote mesh with the probe
    let (ok, built) = kofl_in(
        &rec,
        &["--journal", j, "mesh", stl, "m", "--settings", "g3.json"],
    );
    assert!(ok, "{built:#}");
    let probe = &built["report"]["grading"]["sources"][0];
    assert_eq!(probe["name"], "probe", "{built:#}");
    assert!(probe["cells"].as_u64().unwrap() > 0, "{probe}");

    let again = fresh("grading-again");
    let (_, envelope) = kofl_in(&again, &["run", "--script", j, "--keep-going"]);
    assert_eq!(envelope["result"]["different"], 0, "{envelope:#}");
    for d in [rec, again] {
        let _ = std::fs::remove_dir_all(d);
    }
}

/// The round pipe of the gallery and the chats (radius 5, length 40, a
/// 96-gon wall of long strips, fan caps) as ASCII STL.
fn pipe_stl() -> String {
    let (r, l, n) = (5.0_f64, 40.0_f64, 96);
    let point = |i: usize, z: f64| {
        let a = std::f64::consts::TAU * (i % n) as f64 / n as f64;
        [r * a.cos(), r * a.sin(), z]
    };
    let mut facets = Vec::new();
    for i in 0..n {
        let (b0, b1, t0, t1) = (
            point(i, 0.0),
            point(i + 1, 0.0),
            point(i, l),
            point(i + 1, l),
        );
        facets.extend([
            [b0, b1, t1],
            [b0, t1, t0],
            [[0.0, 0.0, 0.0], b1, b0],
            [[0.0, 0.0, l], t0, t1],
        ]);
    }
    let mut s = String::from("solid pipe\n");
    for [a, b, c] in facets {
        let (u, w) = (
            [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
            [c[0] - a[0], c[1] - a[1], c[2] - a[2]],
        );
        let nrm = [
            u[1] * w[2] - u[2] * w[1],
            u[2] * w[0] - u[0] * w[2],
            u[0] * w[1] - u[1] * w[0],
        ];
        let len = (nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2]).sqrt();
        s += &format!(
            "facet normal {:e} {:e} {:e}\nouter loop\n",
            nrm[0] / len,
            nrm[1] / len,
            nrm[2] / len
        );
        for p in [a, b, c] {
            s += &format!("vertex {:e} {:e} {:e}\n", p[0], p[1], p[2]);
        }
        s += "endloop\nendfacet\n";
    }
    s + "endsolid pipe\n"
}

/// Invariant: a wall that misses the STL's volume
/// at the default level is remeshed with a tighter chord tolerance instead
/// of failing the build, the result says why, and the written settings
/// keep the tolerance used, so building with them gives the same mesh
/// without a retry. A retry that is dropped fails the first build (the
/// round pipe at coarse misses by 0.23 %, limit 0.2 %); settings that kept
/// the set tolerance retry again or differ. No other test meshes a round
/// pipe at coarse.
#[test]
fn a_coarse_round_pipe_retries_its_wall_and_settings_keep_the_tolerance() {
    let dir = fresh("coarse-pipe");
    std::fs::write(dir.join("pipe.stl"), pipe_stl()).unwrap();
    std::fs::write(
        dir.join("detect.json"),
        r#"{"surface": "pipe.stl", "output": "ports.json"}"#,
    )
    .unwrap();
    let (ok, e) = kofl_in(
        &dir,
        &["call", "patch.detect_ports", "--input", "detect.json"],
    );
    assert!(ok, "{e}");
    let (ok, first) = kofl_in(&dir, &["mesh", "pipe.stl", "m1", "--patches", "ports.json"]);
    assert!(ok, "{first}");
    let w = &first["size_basis"]["wall_tolerance"];
    let (set, used) = (w["set"].as_f64().unwrap(), w["used"].as_f64().unwrap());
    assert!(used < set, "{w}");
    assert!(
        w["misses"][0].as_f64().unwrap() > w["limit"].as_f64().unwrap(),
        "{w}"
    );
    assert!(w["why"].as_str().unwrap().contains("divided by √2"), "{w}");
    let settings: Value =
        serde_json::from_slice(&std::fs::read(dir.join("m1/settings.json")).unwrap()).unwrap();
    assert_eq!(settings["advanced"]["tolerance"].as_f64(), Some(used));
    let (ok, second) = kofl_in(
        &dir,
        &[
            "mesh",
            "pipe.stl",
            "m2",
            "--patches",
            "ports.json",
            "--settings",
            "m1/settings.json",
        ],
    );
    assert!(ok, "{second}");
    assert!(second["size_basis"]["wall_tolerance"].is_null(), "{second}");
    let evidence = |m: &str| -> Value {
        serde_json::from_slice(&std::fs::read(dir.join(m).join("mesh-evidence.json")).unwrap())
            .unwrap()
    };
    let (a, b) = (evidence("m1"), evidence("m2"));
    assert_eq!(a["summary"]["cells"], b["summary"]["cells"]);
    assert_eq!(a["file_hash"], b["file_hash"]);
}

/// A straight duct whose cross-section is a triangle with the base 1 and
/// the angle `apex_deg` opposite it, `length` long, as ASCII STL with the
/// solids `inlet`, `outlet` and `wall`; with its volume.
fn wedge_duct_stl(apex_deg: f64, length: f64) -> (String, f64) {
    let h = 0.5 / (apex_deg.to_radians() / 2.0).tan();
    let corner = [[-0.5, 0.0], [0.5, 0.0], [0.0, h]];
    let at = |k: usize, z: f64| [corner[k % 3][0], corner[k % 3][1], z];
    let solid = |name: &str, triangles: &[[[f64; 3]; 3]]| {
        let mut s = format!("solid {name}\n");
        for t in triangles {
            s += "facet normal 0 0 0\nouter loop\n";
            for p in t {
                s += &format!("vertex {:e} {:e} {:e}\n", p[0], p[1], p[2]);
            }
            s += "endloop\nendfacet\n";
        }
        s + &format!("endsolid {name}\n")
    };
    let mut wall = Vec::new();
    for k in 0..3 {
        wall.push([at(k, 0.0), at(k + 1, 0.0), at(k + 1, length)]);
        wall.push([at(k, 0.0), at(k + 1, length), at(k, length)]);
    }
    let stl = solid("inlet", &[[at(0, 0.0), at(2, 0.0), at(1, 0.0)]])
        + &solid("outlet", &[[at(0, length), at(1, length), at(2, length)]])
        + &solid("wall", &wall);
    (stl, 0.5 * h * length)
}

/// Keep rule (SW-18). Invariant (PRI-02, CORE-09): a duct with an edge of
/// 40° between two of its walls is meshed with wall layers: at the tip of
/// a sharp wedge of fluid the layers take the share of the height their
/// neighbours on the wall take, not none. The gap in front of a wall
/// point on such an edge reads zero (the other wall begins at the point,
/// and walls that face each other at 45° or less count as opposite), and
/// a layer height squeezed to a share of that gap is no height: the
/// layer cells along the edge were flat, and the build ended with
/// "804 of 12092 cells fail the solver rules (pyramids 600, turned away
/// 408)". The closed valve of the STEP assemblies shows the same at the
/// rim where its plug lies on the seat, in a run of half a minute; no
/// other fast test has two walls at less than 45°.
#[test]
fn a_duct_with_a_sharp_edge_keeps_its_wall_layers_at_the_edge() {
    sharp_duct_is_meshed("sharp-edge", 40.0);
}

/// Mesh a duct whose section is a wedge with the given angle at its apex
/// and check it: no inverted face, no tangled cell, the volume of the
/// wedge, and a ring of every wall layer on the inlet.
fn sharp_duct_is_meshed(name: &str, apex_deg: f64) {
    let dir = fresh(name);
    let (stl, volume) = wedge_duct_stl(apex_deg, 0.5);
    std::fs::write(dir.join("wedge.stl"), stl).unwrap();
    let (ok, e) = kofl_in(&dir, &["mesh", "wedge.stl", "out", "--units", "m"]);
    assert!(ok, "{apex_deg}°: {e}");
    let read = |file: &str| -> Value {
        serde_json::from_slice(&std::fs::read(dir.join("out").join(file)).unwrap()).unwrap()
    };
    let s = &read("mesh-evidence.json")["summary"];
    assert_eq!(s["inverted_faces"], 0, "{s}");
    assert_eq!(s["tangled_cells"], 0, "{s}");
    let built = s["total_volume"].as_f64().unwrap();
    assert!((built / volume - 1.0).abs() < 1e-6, "{built} {volume}");
    // every layer covers a ring of the inlet, down into the sharp corner
    let report = read("report.json");
    assert!(report["layer_polyhedra"].as_u64().unwrap() > 0, "{report}");
    let rings = report["port_areas_by_layer"]["inlet"].as_array().unwrap();
    assert!(rings.len() > 1, "{rings:?}");
    assert!(rings.iter().all(|a| a.as_f64().unwrap() > 0.0), "{rings:?}");
}

/// Keep rule (SW-18). Invariant (PRI-02, CORE-09): a duct is meshed
/// whatever the angle between two of its walls: here 43°, just under the
/// 45° up to which two walls count as a gap, and 30°. Along such an edge
/// the wall is meshed down to the gap, and three things must hold at the
/// inlet and the outlet: their rims are cut as fine as the wall beside
/// them (an even rim met the fine wall with one long piece, and the wall
/// recovery of the inner mesh ended with "it needs more than 50000 extra
/// points"), the layers on the rim give way with the wall (they ran into
/// each other: "layer 2 front: surface collision ... near the tip on the
/// inlet"), and the wall beside the rim slides along with it. Every duct
/// from 40.01° to 45° failed, and the one at 30°, while 40° and 46°
/// meshed: the test of 40° above passed by the luck of its inner mesh.
/// The unit tests name each rule on a surface built by hand; only these
/// two runs take a duct through the whole build.
#[test]
fn a_duct_is_meshed_whatever_the_angle_of_its_sharp_edge() {
    sharp_duct_is_meshed("sharp-edge-43", 43.0);
    sharp_duct_is_meshed("sharp-edge-30", 30.0);
}

/// Keep rule (SW-18). Invariant (MOT-09, MOT-11, AG-12, AG-15): the motion
/// bundle is built and replayed through the command line alone: the
/// estimate of `--check` is the cell count the build reports and builds
/// nothing, `kofl motion check` passes on the bundle and fails with
/// `MOT002` once a file is changed, a configuration that cannot be built
/// fails with `MOT001`, and the journal of the session replays. A tool
/// missing from the registry, a `motion` command that does not reach it
/// or an estimate without the `motion.build` arm breaks it; the engine
/// tests do not go through the command line.
#[test]
fn motion_tools_build_and_check_a_bundle() {
    let dir = fresh("motion");
    std::fs::write(
        dir.join("valve.json"),
        r#"{"case": "valve_in_pipe", "core_cells": 2, "radial_cells": [1, 2, 1, 2],
            "port_cells": 3, "side_cells": 1, "below_cells": 4, "layers": {"spacing": 0.0015}}"#,
    )
    .unwrap();
    let (ok, estimate) = kofl_in(&dir, &["--check", "motion", "build", "valve.json", "valve"]);
    assert!(ok, "{estimate}");
    assert_eq!(estimate["cells_basis"], "exact");
    assert_eq!(estimate["files"][0], "valve");
    assert!(!dir.join("valve").exists(), "--check must not build");
    let (ok, built) = kofl_in(
        &dir,
        &[
            "--journal",
            "j.jsonl",
            "motion",
            "build",
            "valve.json",
            "valve",
        ],
    );
    assert!(ok, "{built}");
    assert_eq!(built["format"], "koflcraft.motion-result");
    assert_eq!(built["cells"], estimate["cells"]);
    let epochs = built["epochs"].as_array().unwrap().len();
    assert!(epochs > 2);
    for file in built["files"].as_array().unwrap() {
        assert!(dir.join(file["path"].as_str().unwrap()).is_file(), "{file}");
    }
    let (ok, checked) = kofl_in(&dir, &["--journal", "j.jsonl", "motion", "check", "valve"]);
    assert!(ok, "{checked}");
    assert_eq!(checked["passed"], true);
    assert_eq!(checked["events"].as_array().unwrap().len(), epochs);

    // the session replays in a fresh directory
    let again = fresh("motion-replay");
    std::fs::copy(dir.join("valve.json"), again.join("valve.json")).unwrap();
    std::fs::copy(dir.join("j.jsonl"), again.join("j.jsonl")).unwrap();
    let (ok, replay) = kofl_in(&again, &["run", "--script", "j.jsonl"]);
    assert!(ok, "{replay}");

    // a changed file is found, and the envelope says which
    let path = dir.join("valve/transfer_000.h5");
    let mut bytes = std::fs::read(&path).unwrap();
    let last = bytes.len() - 1;
    bytes[last] ^= 1;
    std::fs::write(&path, bytes).unwrap();
    std::fs::write(dir.join("check.json"), r#"{"bundle": "valve"}"#).unwrap();
    let (ok, envelope) = kofl_in(&dir, &["call", "motion.check", "--input", "check.json"]);
    assert!(!ok);
    assert_eq!(envelope["diagnostics"][0]["code"], "MOT002", "{envelope}");

    std::fs::write(
        dir.join("bad.json"),
        r#"{"config": {"case": "cylinder_piston", "motion": {"kind": "harmonic", "amplitude": -0.03}},
            "output": "bad"}"#,
    )
    .unwrap();
    let (ok, envelope) = kofl_in(&dir, &["call", "motion.build", "--input", "bad.json"]);
    assert!(!ok);
    assert_eq!(envelope["diagnostics"][0]["code"], "MOT001", "{envelope}");
    assert!(!dir.join("bad").exists());
    let _ = std::fs::remove_dir_all(dir);
    let _ = std::fs::remove_dir_all(again);
}

/// The cylinder of the engine chamber fixture, a coarse `kofl mesh`
/// setting and a piston on a crank-slider stored at bottom dead centre:
/// the `case` `stl` of the command-line tests, with `plan` as given.
fn piston_plan(dir: &std::path::Path, plan: &str) {
    std::fs::write(
        dir.join("cylinder.stl"),
        include_bytes!("../../../test-fixtures/engine-chamber/cylinder.stl"),
    )
    .unwrap();
    std::fs::write(
        dir.join("cylinder.patches.json"),
        include_bytes!("../../../test-fixtures/engine-chamber/cylinder.patches.json"),
    )
    .unwrap();
    std::fs::write(
        dir.join("coarse.json"),
        r#"{"size": {"max": 0.01}, "advanced": {"feature_angle": 2}}"#,
    )
    .unwrap();
    std::fs::write(
        dir.join("plan.json"),
        format!(
            r#"{{"case": "stl", "geometry": "cylinder.stl", "settings": "coarse.json", "rest": 180,
                "sliding_patches": ["liner"],
                "bodies": [{{"name": "piston", "patches": ["piston"],
                            "axis": [-1, 0, 0],
                            "motion": {{"kind": "crank_slider", "stroke": 0.03, "rod": 0.1}}}}],
                "plan": {plan}}}"#
        ),
    )
    .unwrap();
}

/// Keep rule (SW-18). Invariant (MOT-21, AG-15): `kofl motion build` with
/// `case` `stl` names both directories it would write before it runs
/// (`--check`: the bundle and `<bundle>-plan`, or the directory of
/// `--work`), says that its estimate is the cells of one mesh, and refuses
/// without writing an STL without its patch map, a patch map of another
/// STL and a work directory that exists. A `--work` flag that does not
/// reach the tool, effects without the work directory or an estimate
/// called exact break it. The planning itself is in
/// `mesh-engine/tests/motion_plan.rs` and in the full run below.
#[test]
fn motion_build_from_an_stl_names_its_work_and_refuses_bad_input() {
    let dir = fresh("motion-stl");
    piston_plan(&dir, r#"{"step": 10}"#);
    let (ok, estimate) = kofl_in(&dir, &["--check", "motion", "build", "plan.json", "p"]);
    assert!(ok, "{estimate}");
    assert!(
        estimate["cells_basis"]
            .as_str()
            .unwrap()
            .starts_with("the cells of one mesh of the STL"),
        "{estimate}"
    );
    assert_eq!(estimate["files"], serde_json::json!(["p", "p-plan"]));
    let (ok, estimate) = kofl_in(
        &dir,
        &[
            "--check",
            "motion",
            "build",
            "plan.json",
            "p",
            "--work",
            "w",
        ],
    );
    assert!(ok, "{estimate}");
    assert_eq!(estimate["files"], serde_json::json!(["p", "w"]));
    assert!(!dir.join("p").exists() && !dir.join("p-plan").exists());

    // a work directory that exists is not reused
    std::fs::create_dir(dir.join("p-plan")).unwrap();
    let plan: Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("plan.json")).unwrap()).unwrap();
    let call = |name: &str, config: &Value| {
        std::fs::write(
            dir.join(format!("{name}.json")),
            serde_json::json!({"config": config, "output": name}).to_string(),
        )
        .unwrap();
        let input = format!("{name}.json");
        kofl_in(&dir, &["call", "motion.build", "--input", &input])
    };
    let refused = |envelope: &Value, name: &str, words: &str| {
        let diagnostic = &envelope["diagnostics"][0];
        assert_eq!(diagnostic["name"], name, "{envelope}");
        assert!(
            diagnostic["message"].as_str().unwrap().contains(words),
            "{envelope}"
        );
    };
    let (ok, envelope) = call("p", &plan);
    assert!(!ok);
    refused(&envelope, "invalid_arguments", "p-plan exists");

    // an STL without its patch map, and a patch map of another STL
    let stl = std::fs::read_to_string(dir.join("cylinder.stl")).unwrap();
    std::fs::write(dir.join("bare.stl"), &stl).unwrap();
    let mut bare = plan.clone();
    bare["geometry"] = Value::from("bare.stl");
    let (ok, envelope) = call("q", &bare);
    assert!(!ok);
    refused(
        &envelope,
        "invalid_patch_map",
        "no patch map beside the STL",
    );
    std::fs::write(
        dir.join("other.stl"),
        stl.replacen("solid chamber", "solid other", 1),
    )
    .unwrap();
    let mut other = plan.clone();
    other["geometry"] = Value::from("other.stl");
    other["patches"] = Value::from("cylinder.patches.json");
    let (ok, envelope) = call("r", &other);
    assert!(!ok);
    refused(&envelope, "invalid_patch_map", "belongs to another STL");
    for name in ["p", "q", "q-plan", "r", "r-plan"] {
        assert!(!dir.join(name).exists(), "{name} was written");
    }
    let _ = std::fs::remove_dir_all(dir);
}

/// Keep rule (SW-18). Invariant (MOT-21, MOT-22): a plan given as
/// `plan.epochs` is built through the command line: `kofl mesh` meshes the
/// moved STL at both rest angles, the work directory holds each moved STL
/// with its patch map and mesh and `plan.json`, and the bundle replays
/// with `kofl motion check`. About 10 seconds in a release build, two
/// minutes in a debug build (two meshes, two polyhedral hand-overs).
/// The second mesh is stored at 420 degrees: with the tie flips of CORE-10
/// the coarse cylinder meshes differently, and one stored at 360 reaches only
/// to 440 degrees.
#[test]
fn motion_build_meshes_a_planned_stl_and_checks() {
    let dir = fresh("motion-stl-full");
    piston_plan(
        &dir,
        r#"{"epochs": [{"rest": 180, "start": 180}, {"rest": 420, "start": 300}]}"#,
    );
    let (ok, built) = kofl_in(&dir, &["motion", "build", "plan.json", "p", "--work", "w"]);
    assert!(ok, "{built}");
    assert_eq!(built["case"], "stl");
    assert_eq!(built["plan_file"], "w/plan.json");
    let epochs = built["plan"]["epochs"].as_array().unwrap();
    assert_eq!(epochs.len(), 2);
    assert_eq!(built["plan"]["meshes_built"], 2);
    for k in 0..2 {
        for file in [
            "geometry.stl",
            "geometry.patches.json",
            "mesh/foehncraft.vtkhdf",
        ] {
            assert!(
                dir.join(format!("w/mesh_00{k}/{file}")).is_file(),
                "{k} {file}"
            );
        }
    }
    let plan: Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("w/plan.json")).unwrap()).unwrap();
    assert_eq!(plan["format"], "koflcraft.motion-plan");
    for event in built["events"].as_array().unwrap() {
        assert!(
            event["closure"]["rows"].as_f64().unwrap() < 1e-12,
            "{event}"
        );
    }
    let (ok, checked) = kofl_in(&dir, &["motion", "check", "p"]);
    assert!(ok, "{checked}");
    assert_eq!(checked["passed"], true);
    let _ = std::fs::remove_dir_all(dir);
}

/// Keep rule (SW-18). Invariant (MOT-17, AG-12, AG-15): the hand-over
/// between two mesh files is written through the command line alone:
/// `--check` gives the cell count of the new mesh as an exact estimate and
/// writes nothing, `kofl motion transfer ... --back` writes both
/// operators and the report, and two meshes of different domains fail
/// with `MOT004` and leave no directory. A tool missing from the
/// registry, a `motion transfer` command that does not reach it or an
/// estimate without its arm breaks it; the engine tests do not go through
/// the command line.
#[test]
fn motion_transfer_hands_over_between_two_mesh_files() {
    let dir = fresh("motion-transfer");
    let cylinder = |name: &str, radial: usize, axial: usize, ratio: f64| {
        std::fs::write(
            dir.join(format!("{name}.json")),
            format!(
                r#"{{"case": "cylinder_piston", "core_cells": 2, "radial_cells": {radial},
                    "axial_cells": {axial}, "compression_ratio": {ratio}}}"#
            ),
        )
        .unwrap();
        let (ok, built) = kofl_in(&dir, &["motion", "build", &format!("{name}.json"), name]);
        assert!(ok, "{built}");
        built["cells"].as_u64().unwrap()
    };
    cylinder("a", 2, 3, 10.0);
    let cells = cylinder("b", 3, 4, 10.0);
    cylinder("c", 3, 4, 8.0);
    let (a, b, c) = (
        "a/epoch_000.vtkhdf",
        "b/epoch_000.vtkhdf",
        "c/epoch_000.vtkhdf",
    );
    let (ok, estimate) = kofl_in(&dir, &["--check", "motion", "transfer", a, b, "ab"]);
    assert!(ok, "{estimate}");
    assert_eq!(estimate["cells"], cells);
    assert_eq!(estimate["cells_basis"], "exact");
    assert_eq!(estimate["files"][0], "ab");
    assert!(!dir.join("ab").exists(), "--check must not build");
    let (ok, written) = kofl_in(&dir, &["motion", "transfer", a, b, "ab", "--back"]);
    assert!(ok, "{written}");
    assert_eq!(written["format"], "koflcraft.motion-result");
    assert_eq!(written["new"]["cells"], cells);
    assert_eq!(written["cells"]["rows"], cells);
    for measure in ["rows", "columns", "moments", "identity", "domain_volume"] {
        assert!(
            written["closure"][measure].as_f64().unwrap() < 1e-11,
            "{measure}: {written}"
        );
    }
    let files = written["files"].as_array().unwrap();
    assert_eq!(files.len(), 3, "{written}");
    for file in files {
        assert!(dir.join(file["path"].as_str().unwrap()).is_file(), "{file}");
    }
    std::fs::write(
        dir.join("ac.json"),
        format!(r#"{{"old": "{a}", "new": "{c}", "output": "ac"}}"#),
    )
    .unwrap();
    let (ok, envelope) = kofl_in(&dir, &["call", "motion.transfer", "--input", "ac.json"]);
    assert!(!ok);
    assert_eq!(envelope["diagnostics"][0]["code"], "MOT004", "{envelope}");
    assert!(!dir.join("ac").exists());
    let _ = std::fs::remove_dir_all(dir);
}
