//! Cells merged across poor faces (`advanced.merge_cells_above`).

use std::ffi::OsStr;
use std::path::PathBuf;

use mesh_algorithms::overlap::{Options, TetSoup, overlap};
use mesh_engine::MeshDirectory;
use mesh_engine::duct::{self, PatchMap};
use mesh_engine::handoff::HandoffFormat;
use mesh_engine::settings::{self, MeshSettings};
use mesh_io::motion::read_mesh;
use serde_json::{Value, json};

const STL: &[u8] = include_bytes!("../../../test-fixtures/elbow/elbow.stl");
const PATCHES: &[u8] = include_bytes!("../../../test-fixtures/elbow/patches.json");

/// The elbow meshed with `settings` in a fresh directory: the report, the
/// evidence and the hand-off mesh.
fn mesh(settings: Value, name: &str) -> (Value, Value, mesh_io::motion::EpochMesh) {
    let patches: PatchMap = serde_json::from_slice(PATCHES).unwrap();
    let settings: MeshSettings = serde_json::from_value(settings).unwrap();
    let resolved = settings::resolve(STL, &patches, &settings).unwrap();
    let dir: PathBuf =
        std::env::temp_dir().join(format!("kofl-merge-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let directory = MeshDirectory::open(&dir).unwrap();
    duct::generate(
        STL,
        &patches,
        &resolved.partition,
        &directory,
        OsStr::new("m"),
        HandoffFormat::Vtkhdf,
    )
    .unwrap();
    let read = |file: &str| std::fs::read(dir.join("m").join(file)).unwrap();
    let report: Value = serde_json::from_slice(&read("report.json")).unwrap();
    let evidence: Value = serde_json::from_slice(&read("mesh-evidence.json")).unwrap();
    let mesh = read_mesh(&read("foehncraft.vtkhdf")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    (report, evidence, mesh)
}

/// Keep rule (SW-18). Invariant: with `advanced.merge_cells_above` the
/// mesher merges cells across faces more non-orthogonal than the angle,
/// and only where that helps: on the elbow at 55° the merges leave fewer
/// interior faces above it and a smaller worst angle (13 and 82.1°
/// before, 12 and 78.5° after; at 50° the worst angle falls as well and
/// the count stays at 30, since the inner points stand closer to the
/// wall and the elbow has 30 such faces, not 40), the mesh has as
/// many fewer cells as the report says were removed, still passes every
/// solver rule (the build checks them), and every merged cell covers its
/// own space once (the overlap operator of MOT-14 hands the mesh over to
/// itself exactly, as for the unmerged mesh in tests/tangle.rs). The
/// setting also comes back in the resolved settings. Breaks when a merge
/// makes a face worse than the worst before, loses a boundary face or a
/// piece of volume, or leaves a cell that the hand-off merges into a
/// tangled shell. No other test merges cells. About 5 seconds.
#[test]
fn the_elbow_merges_cells_across_its_poor_faces() {
    let (plain, _, plain_mesh) = mesh(json!({}), "plain");
    assert!(plain["merged_cells"].is_null(), "{}", plain["merged_cells"]);
    let (report, evidence, merged_mesh) =
        mesh(json!({"advanced": {"merge_cells_above": 55.0}}), "merged");
    let m = &report["merged_cells"];
    let count = |v: &Value| v.as_u64().unwrap() as usize;
    assert_eq!(m["above_deg"], 55.0, "{m}");
    assert!(count(&m["merges"]) >= 5, "{m}");
    assert!(
        count(&m["faces_above"]["after"]) < count(&m["faces_above"]["before"]),
        "{m}"
    );
    assert!(
        m["worst_deg"]["after"].as_f64().unwrap() < m["worst_deg"]["before"].as_f64().unwrap(),
        "{m}"
    );
    let removed = count(&m["cells_removed"]);
    assert!(removed >= count(&m["merges"]), "{m}");
    let cells = merged_mesh.mesh.cell_count();
    assert_eq!(cells + removed, plain_mesh.mesh.cell_count());
    assert_eq!(evidence["summary"]["cells"], cells);
    assert_eq!(evidence["summary"]["tangled_cells"], 0);
    let volume = |r: &Value| r["volume"].as_f64().unwrap();
    assert!((volume(&report) / volume(&plain) - 1.0).abs() < 1e-9);

    let mesh = &merged_mesh.mesh;
    let faces = mesh.cell_faces();
    let rings: Vec<&[usize]> = (0..mesh.face_count()).map(|f| mesh.face(f)).collect();
    let soup = TetSoup::new(&mesh.points, &rings, &faces).unwrap();
    let rows: Vec<usize> = (0..cells).collect();
    let options = Options {
        drop: -1.0,
        ..Options::default()
    };
    let (pairs, _) = overlap(&soup, &soup, &rows, &vec![true; cells], options);
    let off: Vec<usize> = rows
        .iter()
        .zip(&pairs)
        .filter(|&(&c, row)| {
            let volume = soup.volume(c);
            let sum: f64 = row.iter().map(|pair| pair.volume).sum();
            let itself = row
                .iter()
                .find(|pair| pair.cell == c)
                .map_or(0.0, |pair| pair.volume);
            ((sum - volume) / volume).abs() > 1e-9 || ((itself - volume) / volume).abs() > 1e-9
        })
        .map(|(&c, _)| c)
        .collect();
    assert_eq!(
        off,
        Vec::<usize>::new(),
        "cells that do not cover themselves once"
    );
    let resolved = settings::resolve(
        STL,
        &serde_json::from_slice(PATCHES).unwrap(),
        &serde_json::from_value(json!({"advanced": {"merge_cells_above": 50.0}})).unwrap(),
    )
    .unwrap();
    assert_eq!(resolved.settings.advanced.merge_cells_above, Some(50.0));
}

/// Keep rule (SW-18). Invariant: a merge angle outside (0°, 90°) is
/// refused with the setting's name, and the Voronoi core, which has no
/// merge, refuses the setting instead of ignoring it. Breaks when a bad
/// angle reaches the mesher (every face above 0° would merge) or the
/// setting is silently dropped. Under a second.
#[test]
fn a_merge_angle_outside_its_range_or_on_the_voronoi_core_is_refused() {
    let patches: PatchMap = serde_json::from_slice(PATCHES).unwrap();
    for bad in [0.0, 90.0, -5.0] {
        let s: MeshSettings =
            serde_json::from_value(json!({"advanced": {"merge_cells_above": bad}})).unwrap();
        let error = settings::resolve(STL, &patches, &s).err().unwrap();
        assert!(
            error.to_string().contains("merge_cells_above"),
            "{bad}: {error}"
        );
    }
    let s: MeshSettings = serde_json::from_value(
        json!({"mesher": {"core": "voronoi"}, "advanced": {"merge_cells_above": 80.0}}),
    )
    .unwrap();
    let resolved = settings::resolve(STL, &patches, &s).unwrap();
    let dir = std::env::temp_dir().join(format!("kofl-merge-voronoi-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let error = duct::generate(
        STL,
        &patches,
        &resolved.partition,
        &MeshDirectory::open(&dir).unwrap(),
        OsStr::new("m"),
        HandoffFormat::Vtkhdf,
    )
    .err()
    .unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(error.to_string().contains("merge_cells_above"), "{error}");
}
