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

#[test]
fn saved_stl_artifact_checks_and_exports_from_embedded_geometry() {
    let work = WorkDirectory::new();
    let source = work.path().join("box.stl");
    fs::write(
        &source,
        include_bytes!("../../../test-fixtures/unit-box.stl"),
    )
    .unwrap();
    fs::write(
        work.path().join("stl.json"),
        include_bytes!("../../../test-fixtures/stl-sites.json"),
    )
    .unwrap();
    let inspected = work.run(&["inspect-stl", "box.stl", "stl.json"]);
    assert_eq!(inspected["facet_count"], 12);
    assert_eq!(inspected["patches"][0]["name"], "west inlet");
    let generated = work.run(&["generate-stl", "box.stl", "stl.json", "stl.mesh.json"]);
    assert_eq!(generated["artifact_schema_version"], 2);
    fs::remove_file(source).unwrap();
    let checked = work.run(&["check", "stl.mesh.json"]);
    assert_eq!(checked["valid"], true);
    assert_eq!(checked["cells"], 4);
    work.run(&["export", "stl.mesh.json", "vtu", "stl.vtu"]);
    work.run(&["export", "stl.mesh.json", "gmsh", "stl.msh"]);
    let msh = fs::read_to_string(work.path().join("stl.msh")).unwrap();
    assert!(msh.contains("2 1 \"west inlet\""));

    let path = work.path().join("stl.mesh.json");
    let mut artifact: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    artifact["surface"]["vertices"][0][0] = Value::from(0.02);
    fs::write(path, serde_json::to_vec(&artifact).unwrap()).unwrap();
    assert_eq!(
        work.fail(&["check", "stl.mesh.json"])["code"],
        "digest_mismatch"
    );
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

#[test]
fn channel_exports_both_full_ports_and_rejects_colliding_layers() {
    let work = WorkDirectory::new();
    let config = include_bytes!("../../../test-fixtures/straight-channel.json");
    let path = work.path().join("duct.json");
    fs::write(&path, config).unwrap();
    let result = work.run(&["generate-channel", "duct.json", "duct"]);
    let report = &result["report"];
    assert_eq!(report["prisms"], 768);
    assert_eq!(report["core_cells"], 8);
    assert!(report["minimum_cell_volume"].as_f64().unwrap() > 0.0);
    assert!((report["total_volume"].as_f64().unwrap() - 8.0).abs() < 1e-12);
    let bundle = work.path().join("duct");
    let volume = fs::read_to_string(bundle.join("volume.vtu")).unwrap();
    let types = vtu_array(&volume, "types");
    let offsets = vtu_array(&volume, "faceoffsets");
    let layers = vtu_array(&volume, "LayerIndex");
    assert_eq!(types.len(), 776);
    assert_eq!(offsets.len(), types.len());
    assert_eq!(layers.len(), types.len());
    for i in 0..types.len() {
        assert_eq!(
            (types[i], offsets[i] > 0),
            if layers[i] == 0 {
                (42, true)
            } else {
                (13, false)
            }
        );
    }

    for (patch, id) in [("inlet", 1), ("outlet", 2)] {
        let data = fs::read_to_string(bundle.join(format!("{patch}.vtu"))).unwrap();
        assert_eq!(vtu_array(&data, "PatchId"), vec![id; 85]);
        let owners = vtu_array(&data, "OwnerCellId");
        let patch_layers = vtu_array(&data, "LayerIndex");
        assert_eq!(owners.len(), 85);
        assert_eq!(patch_layers.len(), 85);
        assert!(
            owners
                .iter()
                .zip(&patch_layers)
                .all(|(&owner, &layer)| layers[owner as usize] == layer)
        );
        let mut face_counts = [0; 4];
        for layer in patch_layers {
            face_counts[layer as usize] += 1;
        }
        assert_eq!(face_counts, [1, 44, 28, 12]);
        assert_eq!(report[patch]["faces"], 85);
        assert!((report[patch]["core_area"].as_f64().unwrap() - 1.0044).abs() < 1e-12);
        for (i, expect) in [0.2336, 0.3264, 0.4356].into_iter().enumerate() {
            assert!((report[patch]["layer_areas"][i].as_f64().unwrap() - expect).abs() < 1e-12);
        }
    }
    let mut collision: Value = serde_json::from_slice(config).unwrap();
    collision["first_thickness"] = Value::from(0.5);
    fs::write(&path, serde_json::to_vec(&collision).unwrap()).unwrap();
    assert_eq!(
        work.fail(&["generate-channel", "duct.json", "collision"])["code"],
        "invalid_domain"
    );
    assert!(!work.path().join("collision").exists());
}

fn blake3(bytes: &[u8]) -> String {
    blake3::hash(bytes).to_hex().to_string()
}

/// Invariant: a bundle hands over the blocked binary `foehncraft.vtkhdf`
/// by default and `foehncraft.vtu` with `--handoff vtu`, never both, each
/// listed in `mesh-evidence.json` (format 1.1, `file_hash` blake3) with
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
        work.path().join("duct.json"),
        include_bytes!("../../../test-fixtures/straight-channel.json"),
    )
    .unwrap();
    work.run(&["generate-channel", "duct.json", "ascii", "--handoff", "vtu"]);
    work.run(&["generate-channel", "duct.json", "binary"]);
    let evidence = |bundle: &str| -> Value {
        let path = work.path().join(bundle).join("mesh-evidence.json");
        serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
    };
    let (ascii, binary) = (evidence("ascii"), evidence("binary"));
    for e in [&ascii, &binary] {
        assert_eq!(e["format_version"], "1.1");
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

/// Keep rule (SW-18). Invariant: `"core": "voronoi"` stays selectable with
/// both wall joins, and the solver rules (verify.rs) reject what breaks them.
#[test]
fn voronoi_core_wall_joins_against_the_solver_rules() {
    // On hold since the solver rules decide (2026-11-25). Measured on the
    // mesh as exported (merged faces, exact cell centroids), the columns
    // join passes on the elbow and split caps leave 1 core cell with a face
    // pyramid behind its centroid, which the old kernel test accepted. When
    // the Voronoi core is fixed, split caps must pass too.
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/elbow");
    let work = WorkDirectory::new();
    for (join, failing) in [("columns", 0), ("split_cap", 1)] {
        let mut partition: Value =
            serde_json::from_slice(&fs::read(fixture.join("partition.json")).unwrap()).unwrap();
        let scaffold = &mut partition["volume_scaffold"];
        scaffold["file"] = fixture.join("volume-scaffold.msh").to_str().unwrap().into();
        scaffold["core"] = "voronoi".into();
        scaffold["wall_join"] = join.into();
        let config = work.path().join(format!("{join}.json"));
        fs::write(&config, serde_json::to_vec(&partition).unwrap()).unwrap();
        let (stl, patches) = (fixture.join("elbow.stl"), fixture.join("patches.json"));
        let args = [
            "generate-duct",
            stl.to_str().unwrap(),
            patches.to_str().unwrap(),
            config.to_str().unwrap(),
            "polyhedral",
            join,
        ];
        if failing == 0 {
            work.run(&args);
            continue;
        }
        let error = work.fail(&args);
        let message = error["message"].as_str().unwrap().to_owned();
        assert!(
            message.starts_with(&format!("{failing} of ")) && message.contains("solver rules"),
            "{join}: {message}"
        );
    }
}

/// The Voronoi core (on hold) with the columns join on Manifold passes the
/// solver rules measured on the mesh as exported (merged faces, exact cell
/// centroids; 2026-11-25), and the export finds no face turned away.
/// About 3 minutes, full run only.
#[test]
#[ignore = "full run: Manifold with the columns join (about 3 minutes)"]
fn columns_wall_join_is_valid_on_the_manifold() {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/manifold");
    let work = WorkDirectory::new();
    let mut partition: Value =
        serde_json::from_slice(&fs::read(fixture.join("partition.json")).unwrap()).unwrap();
    partition["volume_scaffold"]
        .as_object_mut()
        .unwrap()
        .remove("wall_join");
    partition["volume_scaffold"]["core"] = "voronoi".into();
    let config = work.path().join("columns.json");
    fs::write(&config, serde_json::to_vec(&partition).unwrap()).unwrap();
    let (stl, patches) = (fixture.join("manifold.stl"), fixture.join("patches.json"));
    let args = [
        "generate-duct",
        stl.to_str().unwrap(),
        patches.to_str().unwrap(),
        config.to_str().unwrap(),
        "polyhedral",
        "columns",
    ];
    let report = work.run(&args)["report"].clone();
    assert_eq!(report["voronoi_core"]["wall_join"], "columns");
    let evidence: Value =
        serde_json::from_slice(&fs::read(work.path().join("columns/mesh-evidence.json")).unwrap())
            .unwrap();
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
}

#[test]
fn median_dual_core_stays_available_and_valid_on_the_elbow() {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/elbow");
    let work = WorkDirectory::new();
    let mut partition: Value =
        serde_json::from_slice(&fs::read(fixture.join("partition.json")).unwrap()).unwrap();
    let scaffold = &mut partition["volume_scaffold"];
    scaffold["file"] = fixture.join("volume-scaffold.msh").to_str().unwrap().into();
    scaffold["core"] = "median_dual".into();
    let config = work.path().join("median.json");
    fs::write(&config, serde_json::to_vec(&partition).unwrap()).unwrap();
    let (stl, patches) = (fixture.join("elbow.stl"), fixture.join("patches.json"));
    let args = [
        "generate-duct",
        stl.to_str().unwrap(),
        patches.to_str().unwrap(),
        config.to_str().unwrap(),
        "polyhedral",
        "median",
    ];
    let report = work.run(&args)["report"].clone();
    assert_eq!(report["algorithm"], "volume_median_dual_v2");
    // Keep: the wall layers are polygon prisms, one per sector of a wall
    // vertex and layer (272 per layer), and the 6 of them that fail the
    // solver rules as exported split into their corner prisms (24 more);
    // the 6,768 sub-wedges were each a cell before. Dropping the merge or
    // splitting more than the failing columns changes the count, and only
    // this test pins it on a mesh small enough for the fast run.
    let layer = report["layer_polyhedra"].as_i64().unwrap();
    assert_eq!(layer, 816);
    assert_eq!(report["prisms"], 0);
    // core: 237 before cells failing the solver rules were split into
    // valid parts
    assert_eq!(report["polyhedra"].as_i64().unwrap() - layer, 238);
    let evidence: Value =
        serde_json::from_slice(&fs::read(work.path().join("median/mesh-evidence.json")).unwrap())
            .unwrap();
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
}

/// Keep rule (SW-18). Invariant: the automatic path (detect ports, setup,
/// polyhedral) meshes the bare elbow STL, whose two ports are unit squares
/// of two STL triangles each, quickly and validly. Before the ports were
/// meshed in their own plane (`cap_mesh`), their 1-unit rim edges stayed
/// fixed in the wall remesh, the wall next to them shrank to 1e-11 edges
/// and the run was killed for memory after about 12 minutes. The other
/// elbow tests use the hand-made Gmsh scaffold and never reach this path.
#[test]
fn bare_elbow_stl_meshes_through_the_automatic_path() {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/elbow");
    let work = WorkDirectory::new();
    fs::copy(fixture.join("elbow.stl"), work.path().join("elbow.stl")).unwrap();
    fs::write(
        work.path().join("detect.json"),
        r#"{"surface": "elbow.stl", "output": "ports.json"}"#,
    )
    .unwrap();
    fs::write(
        work.path().join("setup.json"),
        r#"{"surface": "elbow.stl", "patches": "ports.json", "output": "partition.json"}"#,
    )
    .unwrap();
    work.run(&["call", "patch.detect_ports", "--input", "detect.json"]);
    work.run(&["call", "mesh.setup_duct", "--input", "setup.json"]);
    let start = std::time::Instant::now();
    let out = work.run(&[
        "generate-duct",
        "elbow.stl",
        "ports.json",
        "partition.json",
        "polyhedral",
        "mesh",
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
    let evidence: Value =
        serde_json::from_slice(&fs::read(work.path().join("mesh/mesh-evidence.json")).unwrap())
            .unwrap();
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
#[ignore = "full run: Manifold builds three duct meshes (about 70 seconds)"]
fn nonconvex_manifold_preserves_volume_and_exposes_each_port_layer() {
    nonconvex_duct_preserves_volume_and_exposes_each_port_layer("manifold");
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

fn nonconvex_duct_preserves_volume_and_exposes_each_port_layer(only: &str) {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures");
    let work = WorkDirectory::new();
    for (dir, stl, volume, tets, wedges, port_areas) in [
        ("elbow", "elbow.stl", 5., 52, 120, [1., 1.]),
        (
            "manifold",
            "manifold.stl",
            5290738.125459458,
            93326,
            269616,
            [1963.2400669472445, 1963.2401020872057],
        ),
    ]
    .into_iter()
    .filter(|case| case.0 == only)
    {
        let fixture = fixtures.join(dir);
        let source = fixture.join(stl);
        let patches = fixture.join("patches.json");
        let config = fixture.join("partition.json");
        let cmd = [
            "generate-duct",
            source.to_str().unwrap(),
            patches.to_str().unwrap(),
            config.to_str().unwrap(),
        ];
        for mode in ["bulk", "layered", "polyhedral"] {
            let name = format!("{dir}-{mode}");
            let args = [cmd.as_slice(), &[mode, name.as_str()]].concat();
            let report = work.run(&args)["report"].clone();
            assert!((report["source_volume"].as_f64().unwrap() / volume - 1.).abs() < 1e-10);
            let fitted_volume = report["scaffold_volume"].as_f64().unwrap_or(volume);
            let mesh_volume = report["volume"].as_f64().unwrap();
            assert!((mesh_volume / fitted_volume - 1.).abs() < 1e-10);
            assert!((mesh_volume / volume - 1.).abs() < 0.002);
            // Polyhedral: a wall triangle covered by one Voronoi core cell
            // keeps its native wedges; the others are cut into poly-prism
            // columns under the core cells (none native on the elbow).
            // Manifold's Voronoi core repairs its reentrant edge from the
            // site layout, which rounding can shift between platforms, so its
            // counts are checked within a band.
            let wall_prisms = match (mode, dir) {
                ("bulk", _) => 0,
                ("polyhedral", _) => report["prisms"].as_i64().unwrap(),
                _ => wedges,
            };
            if (mode, dir) == ("polyhedral", "manifold") {
                // Manifold builds its scaffold in Rust; the median dual's
                // wall layers are polygon prisms, one per sector of a wall
                // vertex and layer (88,410 on 2026-11-25, 49,254 core cells;
                // 1,020,168 sub-wedges before), the few that fail as
                // exported split into their corner prisms.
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
            let expected_tets = if mode == "polyhedral" { 0 } else { tets };
            assert_eq!(report["tetrahedra"], expected_tets);
            if mode == "polyhedral" {
                // The median dual is the default core since the solver
                // rules decide (2026-11-25); the Voronoi core is on hold
                // (`voronoi_core_wall_joins_against_the_solver_rules`).
                assert_eq!(report["algorithm"], "volume_median_dual_v2");
                // polygon prisms of the wall layers and the core cells
                let polyhedra = report["polyhedra"].as_i64().unwrap();
                let core = polyhedra - report["layer_polyhedra"].as_i64().unwrap();
                if dir == "elbow" {
                    // Keep: 237 before the cells that break the solver rules
                    // were split into valid parts (one on the elbow).
                    assert_eq!(core, 238);
                    assert!(report["minimum_cell_volume"].as_f64().unwrap() > 1e-4);
                } else {
                    assert!((48_500..50_500).contains(&core), "{core}");
                }
                let expected = polyhedra;
                let shape = &report["core_sphericity"];
                // Median dual (2026-11-25): elbow 0.476, 0.566, 0.762.
                let thresholds = if dir == "elbow" {
                    [0.45, 0.55, 0.75]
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
                    // Keep: no two Gmsh nodes at one place. The export fans a
                    // core cell from its kernel point; four Manifold cells had
                    // their site, at a reflex corner of the cell, as kernel
                    // point, so the fan had tetrahedra of zero volume and
                    // FoehnCraft refused the file (acceptance, 2026-11-27).
                    // The KoflCraft checks use the polyhedra, not the fan.
                    let msh = fs::read_to_string(work.path().join(&name).join("mesh.msh")).unwrap();
                    assert_eq!(coincident_gmsh_nodes(&msh), 0);
                }
                let offsets = vtu_array(&vtu, "faceoffsets");
                assert_eq!(types.len() as i64, expected + wall_prisms);
                assert_eq!(types.len(), offsets.len());
                assert_eq!(types.iter().filter(|&&t| t == 42).count() as i64, expected);
                assert!(
                    types
                        .iter()
                        .zip(offsets)
                        .all(|(t, offset)| matches!((t, offset), (13, -1) | (42, 1..)))
                );
                // Verify face stream boundaries independently on the small reference mesh.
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
            }
            assert_eq!(report["prisms"], wall_prisms);
            // Keep: FoehnCraft rejects a mesh with any interior face whose
            // area vector points against the owner-to-neighbour centroid
            // vector (S·d <= 0). Cells at reentrant wall edges had 10 such
            // faces on the elbow and 18 on Manifold until they were split
            // (median dual) or their sites split in pairs (Voronoi core);
            // undoing that brings them back. The shell checks above do not
            // look at centroids, so only this catches it.
            let evidence: Value = serde_json::from_slice(
                &fs::read(work.path().join(&name).join("mesh-evidence.json")).unwrap(),
            )
            .unwrap();
            assert_eq!(evidence["summary"]["inverted_faces"], 0, "{name}");
            // Keep: the hand-off fans every face about its node average, as
            // FoehnCraft does, so its volume equals the mesher's only if no
            // bent wall face was merged into one polygon. Wall columns merged
            // over curved Manifold walls lost 0.14% this way. The checks
            // above integrate KoflCraft's own faces and cannot see it.
            let handoff_volume = evidence["summary"]["total_volume"].as_f64().unwrap();
            assert!((handoff_volume / mesh_volume - 1.).abs() < 1e-10, "{name}");
            for (patch, area) in ["inlet", "outlet"].into_iter().zip(port_areas) {
                assert!((report["patch_areas"][patch].as_f64().unwrap() / area - 1.).abs() < 1e-10);
                let layers = report["port_areas_by_layer"][patch].as_array().unwrap();
                assert_eq!(layers.len(), if mode == "bulk" { 1 } else { 4 });
                assert!(layers.iter().all(|v| v.as_f64().unwrap() > 0.));
            }
            if mode != "bulk" {
                for (range, requested) in report["normal_thickness_ranges"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .zip(report["thicknesses"].as_array().unwrap())
                {
                    for limit in range.as_array().unwrap() {
                        assert!(
                            (limit.as_f64().unwrap() / requested.as_f64().unwrap() - 1.).abs()
                                < if mode == "polyhedral" && dir != "elbow" {
                                    0.125
                                } else {
                                    0.001
                                }
                        );
                    }
                }
                assert!(report["minimum_wedge_jacobian"].as_f64().unwrap() > 0.);
            }
        }
        if dir == "manifold" {
            let mut bad: Value = serde_json::from_slice(&fs::read(config).unwrap()).unwrap();
            bad["first_thickness"] = 1.0.into();
            fs::write(
                work.path().join("oversized.json"),
                serde_json::to_vec(&bad).unwrap(),
            )
            .unwrap();
            let failure = work.fail(&[
                "generate-duct",
                source.to_str().unwrap(),
                patches.to_str().unwrap(),
                "oversized.json",
                "layered",
                "collision",
            ]);
            assert_eq!(failure["code"], "validation_failed");
            let message = failure["message"].as_str().unwrap();
            assert!(message.contains("collision"), "{message}");
            assert!(!work.path().join("collision").exists());
        }
    }
}

#[test]
fn analytic_benchmarks_have_fine_graded_cores_and_named_openings() {
    let work = WorkDirectory::new();
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/analytic");
    for (name, volume, core_spacing, minimum_core) in [
        ("block", 100_000., 1., 80_000),
        (
            "pipe",
            std::f64::consts::PI * 25_f64.powi(2) * 150.,
            1.25,
            120_000,
        ),
    ] {
        let config = fixtures.join(format!("{name}.json"));
        let report =
            work.run(&["generate-sweep", config.to_str().unwrap(), name])["report"].clone();
        let dir = work.path().join(name);
        assert_eq!(
            serde_json::from_slice::<Value>(&fs::read(dir.join("report.json")).unwrap()).unwrap(),
            report
        );
        assert!(report["core_cells"].as_u64().unwrap() >= minimum_core);
        assert!(report["core_cell_size_mm"]["max"].as_f64().unwrap() <= core_spacing);
        assert!(report["neighbour_size_ratio"]["max"].as_f64().unwrap() < 1.15);
        assert!(
            (report["volume_mm3"].as_f64().unwrap() / volume - 1.).abs()
                < if name == "block" { 1e-10 } else { 0.001 }
        );
        let inlet = &report["inlet_area_by_layer_mm2"];
        assert_eq!(inlet.as_array().unwrap().len(), 6);
        assert!(
            inlet
                .as_array()
                .unwrap()
                .iter()
                .all(|v| v.as_f64().unwrap() > 0.)
        );
        let vtm = fs::read_to_string(dir.join("mesh.vtm")).unwrap();
        assert!(vtm.contains("inlet.vtu") && vtm.contains("walls.vtu"));
        assert_eq!(vtm.contains("outlet.vtu"), name == "pipe");
        assert_eq!(dir.join("outlet.vtu").exists(), name == "pipe");
        if name == "pipe" {
            assert_eq!(inlet, &report["outlet_area_by_layer_mm2"]);
        } else {
            assert_eq!(
                report["axial_intervals"].as_u64().unwrap()
                    - report["core_axial_intervals"].as_u64().unwrap(),
                5
            );
        }
    }
}

#[test]
fn sweep_refinement_reduces_cell_size_and_rejects_abrupt_grading() {
    let work = WorkDirectory::new();
    let mut c: Value =
        serde_json::from_str(include_str!("../../../test-fixtures/analytic/block.json")).unwrap();
    c["geometry"]["dimensions_mm"] = serde_json::json!([12., 12., 8.]);
    c["geometry"]["inlet"] = "x_min".into();
    c["wall_layers"] = 2.into();
    c["max_neighbour_size_ratio"] = 1.5.into();
    let mut medians = Vec::new();
    for (name, h) in [("coarse", 1.5), ("fine", 0.75)] {
        c["core_spacing_mm"] = h.into();
        c["first_layer_mm"] = (h * 0.55).into();
        fs::write(
            work.path().join("sweep.json"),
            serde_json::to_vec(&c).unwrap(),
        )
        .unwrap();
        let r = work.run(&["generate-sweep", "sweep.json", name]);
        medians.push(r["report"]["core_cell_size_mm"]["median"].as_f64().unwrap());
    }
    assert!(medians[1] < 0.6 * medians[0]);
    c["max_neighbour_size_ratio"] = 1.0.into();
    fs::write(
        work.path().join("sweep.json"),
        serde_json::to_vec(&c).unwrap(),
    )
    .unwrap();
    let error = work.fail(&["generate-sweep", "sweep.json", "steep"]);
    assert!(
        error["message"]
            .as_str()
            .unwrap()
            .contains("neighbour size ratio")
    );
    assert!(!work.path().join("steep").exists());
}

/// Keep rule (SW-18). Invariant: `generate-duct` reads a
/// `koflcraft.patch-map` (BC-01) as it reads a port file: the elbow's port
/// ranges written as a map, with other patch names, give the same bulk mesh.
/// Breaking the map branch of the duct input fails the run or changes the
/// counts. (Scattered port facets: `ports.rs` in mesh-engine.)
#[test]
fn generate_duct_reads_a_patch_map_like_a_port_file() {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/elbow");
    let work = WorkDirectory::new();
    let ports: Value =
        serde_json::from_slice(&fs::read(fixture.join("patches.json")).unwrap()).unwrap();
    let count = ports["facet_count"].as_u64().unwrap() as usize;
    let mut facet_patch = vec![0; count];
    for (p, port) in ports["ports"].as_array().unwrap().iter().enumerate() {
        let r = &port["facet_range"];
        for f in r[0].as_u64().unwrap()..r[1].as_u64().unwrap() {
            facet_patch[f as usize] = p + 1;
        }
    }
    let map = serde_json::json!({
        "format": "koflcraft.patch-map", "format_version": "1.0",
        "source_sha256": ports["source_sha256"], "facet_count": count,
        "patches": [{"name": "walls", "role": "wall"}, {"name": "in", "role": "inlet"},
                    {"name": "out", "role": "outlet"}],
        "facet_patch": facet_patch,
    });
    let map_path = work.path().join("map.json");
    fs::write(&map_path, serde_json::to_vec(&map).unwrap()).unwrap();
    let (stl, partition) = (fixture.join("elbow.stl"), fixture.join("partition.json"));
    let run = |patches: &Path, out: &str| {
        work.run(&[
            "generate-duct",
            stl.to_str().unwrap(),
            patches.to_str().unwrap(),
            partition.to_str().unwrap(),
            "bulk",
            out,
        ])["report"]
            .clone()
    };
    let a = run(&fixture.join("patches.json"), "ports");
    let b = run(&map_path, "map");
    for key in ["tetrahedra", "volume", "patch_areas", "source_facets"] {
        assert_eq!(a[key], b[key], "{key}");
    }
    assert_eq!(b["patch_areas"]["inlet"], 1.0);
}

/// `layers_yield`: the furnace side walls keep their layers, and the tubes
/// and the box walls run their own layers straight through them down to the
/// side walls (a slab extruded off each side wall). The whole mesh passes
/// the solver rules and the strict checks on the full domain. About 10
/// seconds.
#[test]
fn yielding_side_walls_keep_layers_under_the_crossing_walls() {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/furnace");
    let work = WorkDirectory::new();
    let path = |f: &str| fixture.join(f).to_str().unwrap().to_string();
    let partition = fs::read_to_string(fixture.join("partition.json"))
        .unwrap()
        .replace("\"no_layers\"", "\"layers_yield\"");
    let yielding = work.path().join("partition.json");
    fs::write(&yielding, partition).unwrap();
    let report = work.run(&[
        "generate-duct",
        &path("furnace.stl"),
        &path("furnace.patches.json"),
        yielding.to_str().unwrap(),
        "polyhedral",
        "furnace",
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
    // more cells than with sides under no_layers: the side walls' layers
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
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/furnace");
    let work = WorkDirectory::new();
    let path = |f: &str| fixture.join(f).to_str().unwrap().to_string();
    let (stl, map, partition) = (
        path("furnace.stl"),
        path("furnace.patches.json"),
        path("partition.json"),
    );
    let report = work.run(&[
        "generate-duct",
        &stl,
        &map,
        &partition,
        "polyhedral",
        "furnace",
        "--handoff",
        "vtu",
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

/// The hex core (`"core": "hex_core"`, research/hex-core.md) on the furnace:
/// octree cubes in the bulk, the median dual between them and the wall
/// layers; the mesh passes the solver rules and keeps the volume.
#[test]
fn hex_core_fills_the_furnace_bulk_with_cubes() {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/furnace");
    let work = WorkDirectory::new();
    let mut partition: Value =
        serde_json::from_str(&fs::read_to_string(fixture.join("partition.json")).unwrap()).unwrap();
    partition["volume_scaffold"]["core"] = "hex_core".into();
    let hex = work.path().join("hex.json");
    fs::write(&hex, partition.to_string()).unwrap();
    let path = |f: &str| fixture.join(f).to_str().unwrap().to_string();
    let report = work.run(&[
        "generate-duct",
        &path("furnace.stl"),
        &path("furnace.patches.json"),
        hex.to_str().unwrap(),
        "polyhedral",
        "furnace",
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

fn read_json(path: &Path) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}

/// Keep rule (SW-18). Invariant: `kofl mesh` is the one meshing command
/// and builds exactly what the old polyhedral route built: at `--level
/// fine` its partition (and so every file) equals `mesh.setup_duct` with
/// the defaults plus `generate-duct … polyhedral`, and the settings.json it
/// writes, every choice filled in, builds the same mesh again. A resolver
/// that drops or renames a setting (sizes, layers, core, scaffold keys)
/// changes the partition digest; no other test compares the two routes.
#[test]
fn kofl_mesh_equals_the_polyhedral_route_and_its_settings_rebuild_it() {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures/elbow");
    let work = WorkDirectory::new();
    fs::copy(fixture.join("elbow.stl"), work.path().join("elbow.stl")).unwrap();
    fs::copy(
        fixture.join("patches.json"),
        work.path().join("patches.json"),
    )
    .unwrap();
    fs::write(
        work.path().join("setup.json"),
        r#"{"surface": "elbow.stl", "patches": "patches.json", "output": "partition.json"}"#,
    )
    .unwrap();
    work.run(&["call", "mesh.setup_duct", "--input", "setup.json"]);
    let old = work.run(&[
        "generate-duct",
        "elbow.stl",
        "patches.json",
        "partition.json",
        "polyhedral",
        "old",
    ]);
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
        old["report"]["config_sha256"]
    );
    for file in ["volume.vtu", "walls.vtu", "mesh.msh", "foehncraft.vtkhdf"] {
        assert_eq!(
            fs::read(work.path().join("fine").join(file)).unwrap(),
            fs::read(work.path().join("old").join(file)).unwrap(),
            "{file}"
        );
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
        read_json(&work.path().join("again/settings.json")),
        settings
    );
    let evidence = read_json(&work.path().join("coarse/mesh-evidence.json"));
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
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
/// only by default, with an elliptic grid whose wall nodes slide unless
/// `mesher.block` names another algorithm. With the same algorithm it
/// writes the files of `block.grid`, and the settings it writes build the
/// same mesh again. The cell counts, spacings and patches are the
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
    assert_eq!(mesh["report"]["volume_algorithm"]["kind"], "elliptic");
    assert_eq!(mesh["report"]["volume_algorithm"]["wall_sliding"], true);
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
    // the files of block.grid with the same algorithm
    write(
        "grid.json",
        serde_json::json!({"topology": "elbow.json", "output": "grid",
            "algorithm": {"kind": "elliptic", "wall_sliding": true}}),
    );
    work.run(&["call", "block.grid", "--input", "grid.json"]);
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
        assert_eq!(
            fs::read(work.path().join("grid").join(file)).unwrap(),
            fs::read(work.path().join("viewer").join(file)).unwrap(),
            "{file}"
        );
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
    // a T-junction topology has no elliptic grid yet: the default takes
    // TFI and says why, its settings name TFI and rebuild it; an elliptic
    // grid the settings name is refused, never replaced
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
    assert!(
        tee["mesher"]["why"]
            .as_str()
            .unwrap()
            .contains("T-junctions"),
        "{tee}"
    );
    assert_eq!(tee["report"]["volume_algorithm"]["kind"], "tfi");
    let written: Value =
        serde_json::from_slice(&fs::read(work.path().join("tee/settings.json")).unwrap()).unwrap();
    assert_eq!(written["mesher"]["block"]["kind"], "tfi");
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
