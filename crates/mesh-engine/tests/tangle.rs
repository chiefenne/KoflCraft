//! No tangled cells in a mesh that is written (CORE-09).

use std::ffi::OsStr;

use mesh_algorithms::overlap::{Options, TetSoup, overlap};
use mesh_engine::MeshDirectory;
use mesh_engine::duct::{self, PatchMap};
use mesh_engine::handoff::HandoffFormat;
use mesh_engine::settings::{self, MeshSettings};
use mesh_io::motion::read_mesh;
use serde_json::{Value, json};

const STL: &[u8] = include_bytes!("../../../test-fixtures/elbow/elbow.stl");
const PATCHES: &[u8] = include_bytes!("../../../test-fixtures/elbow/patches.json");

/// Keep rule (SW-18). Invariant (CORE-09): every cell of the polyhedral
/// mesh covers its own space once, measured by a reference that shares
/// nothing with the tangle check: the overlap operator of MOT-14 hands the
/// mesh over to itself with no cell taken as unchanged, and every cell's
/// overlap with itself is its volume and its row adds up to its volume.
/// Until 2026-12-04 the elbow at the default level had four cells of which
/// two faces passed through each other (the fan of a bent face between two
/// cells cut through a neighbouring face, on top of the wall layers at the
/// convex edges): closed, of positive volume, no inverted face, but a
/// piece of such a cell counted twice, so no hand-over between two such
/// meshes closed. The tangle check must name the same cells as the
/// reference (none), and the evidence must carry the count.
#[test]
fn the_elbow_mesh_hands_over_to_itself_exactly() {
    let patches: PatchMap = serde_json::from_slice(PATCHES).unwrap();
    let settings: MeshSettings = serde_json::from_value(json!({})).unwrap();
    let plan = settings::resolve(STL, &patches, &settings)
        .unwrap()
        .partition;
    let dir = std::env::temp_dir().join(format!("kofl-tangle-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let directory = MeshDirectory::open(&dir).unwrap();
    duct::generate(
        STL,
        &patches,
        &plan,
        &directory,
        OsStr::new("m"),
        HandoffFormat::Vtkhdf,
    )
    .unwrap();
    let data = std::fs::read(dir.join("m/foehncraft.vtkhdf")).unwrap();
    let evidence: Value =
        serde_json::from_slice(&std::fs::read(dir.join("m/mesh-evidence.json")).unwrap()).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let mesh = read_mesh(&data).unwrap().mesh;
    let count = mesh.cell_count();
    assert!(count > 5_000, "{count}");

    let faces = mesh.cell_faces();
    let rings: Vec<&[usize]> = (0..mesh.face_count()).map(|f| mesh.face(f)).collect();
    let soup = TetSoup::new(&mesh.points, &rings, &faces).unwrap();
    let rows: Vec<usize> = (0..count).collect();
    let options = Options {
        // keep every pair, also the negative ones a tangled cell gives
        drop: -1.0,
        ..Options::default()
    };
    let (pairs, _) = overlap(&soup, &soup, &rows, &vec![true; count], options);
    let mut off = Vec::new();
    for (&c, row) in rows.iter().zip(&pairs) {
        let volume = soup.volume(c);
        let sum: f64 = row.iter().map(|pair| pair.volume).sum();
        let itself = row
            .iter()
            .find(|pair| pair.cell == c)
            .map_or(0.0, |pair| pair.volume);
        if ((sum - volume) / volume).abs() > 1e-9 || ((itself - volume) / volume).abs() > 1e-9 {
            off.push(c);
        }
    }
    assert_eq!(
        off,
        Vec::<usize>::new(),
        "cells that do not cover themselves once"
    );
    assert_eq!(mesh.tangled_cells(), off);
    assert_eq!(evidence["summary"]["tangled_cells"], 0);
    assert_eq!(evidence["summary"]["cells"], count);
}
