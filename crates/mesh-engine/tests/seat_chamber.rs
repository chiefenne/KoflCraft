//! The engine chamber with a 45 degree valve seat meshes at the valve lifts
//! where `kofl mesh` failed until 2026-12-05 (research/flat-wall-recovery.md).

use std::ffi::OsStr;

use mesh_engine::MeshDirectory;
use mesh_engine::duct::{self, PatchMap};
use mesh_engine::handoff::HandoffFormat;
use mesh_engine::settings::{self, MeshSettings};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

#[path = "../../../test-fixtures/chamber.rs"]
mod chamber;

/// Meshes the seat chamber (height 40 mm) at `lift` with the fixture's
/// settings and returns the evidence summary.
fn mesh(lift: f64) -> Value {
    let patches = chamber::seat_chamber(0.040, lift);
    let (stl, facet_patch) = chamber::stl(&patches);
    let map: PatchMap = serde_json::from_value(json!({
        "format": "koflcraft.patch-map",
        "format_version": "1.0",
        "source_sha256": Sha256::digest(&stl).iter().map(|b| format!("{b:02x}")).collect::<String>(),
        "facet_count": facet_patch.len(),
        "patches": patches.iter().map(|(name, _)| json!({"name": name, "role": "wall"})).collect::<Vec<_>>(),
        "facet_patch": facet_patch,
    }))
    .unwrap();
    let settings: MeshSettings = serde_json::from_slice(include_bytes!(
        "../../../test-fixtures/engine-chamber/settings.json"
    ))
    .unwrap();
    let plan = settings::resolve(&stl, &map, &settings).unwrap().partition;
    let dir = std::env::temp_dir().join(format!(
        "kofl-seat-chamber-{}-{}",
        std::process::id(),
        (lift * 1e5) as u64
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let directory = MeshDirectory::open(&dir).unwrap();
    let built = duct::generate(
        &stl,
        &map,
        &plan,
        &directory,
        OsStr::new("m"),
        HandoffFormat::Vtkhdf,
    );
    let evidence = built.map(|_| std::fs::read(dir.join("m/mesh-evidence.json")).unwrap());
    let _ = std::fs::remove_dir_all(&dir);
    let evidence: Value =
        serde_json::from_slice(&evidence.unwrap_or_else(|e| panic!("lift {lift}: {}", e.message)))
            .unwrap();
    evidence["summary"].clone()
}

/// Keep rule (SW-18). Invariant: `kofl mesh` meshes the seat chamber at
/// every valve lift; the epoch planner of KE2b remeshes the moved STL at
/// any crank angle. All three lifts failed on main before 2026-12-05, from
/// four wall points on one circle (every facet of the round walls is such a
/// quadrilateral; research/flat-wall-recovery.md): at 2.0 and 4.1 mm the
/// wall recovery split the long planar strips of the stem into ever
/// thinner triangles until it gave up (the tie flip mends it); at 3.9 mm,
/// and at 2.0 mm with only the flip, a tetrahedron of no volume on a planar
/// wall quadrilateral was inside and left a cell of no volume that failed
/// the solver rules; at 4.1 mm with the flip a tetrahedron of no volume
/// across the gap between the valve and the seat did the same. Taking out
/// any of the three repairs fails this test. The other tests mesh walls
/// whose facets are no such circles (elbow, Manifold, furnace) or none of
/// the chamber. About 30 s in a release build. A cell of no volume fails
/// the solver rules and with them the build; the limit on the smallest
/// cell stands beside that and is a millionth of a cubic millimetre. The
/// chamber has flat cells with faces near 90° at every lift, and the
/// thinnest at 2 mm lift has 4e-5 mm³ (9e-4 mm³ until 2026-12-26, when
/// the interior came to stand closer to the wall; the three lifts have
/// 1,434 faces above 70° in sum, 1,406 before).
#[test]
fn the_seat_chamber_meshes_where_the_flat_tetrahedra_broke_it() {
    for lift in [0.0020, 0.0039, 0.0041] {
        let summary = mesh(lift);
        let cells = summary["cells"].as_u64().unwrap();
        assert!(cells > 20_000, "lift {lift}: {cells} cells");
        assert_eq!(summary["tangled_cells"], 0, "lift {lift}");
        assert!(
            summary["min_volume"].as_f64().unwrap() > 1e-15,
            "lift {lift}: {summary}"
        );
    }
}
