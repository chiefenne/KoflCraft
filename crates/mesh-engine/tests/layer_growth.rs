//! Wall layers grown with a smooth field (BL-12).

use std::ffi::OsStr;

use mesh_engine::MeshDirectory;
use mesh_engine::duct::{self, PatchMap};
use mesh_engine::handoff::HandoffFormat;
use mesh_engine::settings::{self, MeshSettings};
use serde_json::{Value, json};

const STL: &[u8] = include_bytes!("../../../test-fixtures/tee/tee.stl");
const PATCHES: &[u8] = include_bytes!("../../../test-fixtures/tee/tee.patches.json");

/// The square tee with a layer stack about as high as its wall edges are
/// long: the settings that came back and the report.
fn mesh(advanced: Value, name: &str) -> (MeshSettings, Value) {
    let patches: PatchMap = serde_json::from_slice(PATCHES).unwrap();
    let settings: MeshSettings = serde_json::from_value(json!({
        "size": {"min": 0.06, "max": 0.15},
        "layers": {"count": 6, "first_height": 0.01, "growth": 1.3},
        "advanced": advanced,
    }))
    .unwrap();
    let resolved = settings::resolve(STL, &patches, &settings).unwrap();
    let dir = std::env::temp_dir().join(format!("kofl-growth-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    duct::generate(
        STL,
        &patches,
        &resolved.partition,
        &MeshDirectory::open(&dir).unwrap(),
        OsStr::new("m"),
        HandoffFormat::Vtkhdf,
    )
    .unwrap();
    let report = std::fs::read(dir.join("m/report.json")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    (resolved.settings, serde_json::from_slice(&report).unwrap())
}

/// Keep rule (SW-18, BL-12). Invariant: in the concave corners of a square
/// tee the layers beside the edges turn towards the mitre, so they keep
/// more than 95 % of the asked height over the wall area where the plain
/// growth keeps about 80 %, with fewer than half as many faces above 70
/// degrees between layer cells. The report names the method, and
/// `advanced.plain_layer_growth` gives the plain growth and comes back in
/// the settings. Breaks when the slide of the mitres is lost, reaches the
/// wrong way or is undone by the squeeze; every mesh stays valid then, so
/// no validity test sees it. About 20 seconds.
#[test]
fn layers_keep_their_height_beside_concave_edges() {
    let (smooth_settings, smooth) = mesh(json!({}), "smooth");
    let (plain_settings, plain) = mesh(json!({"plain_layer_growth": true}), "plain");
    assert_eq!(smooth_settings.advanced.plain_layer_growth, None);
    assert_eq!(plain_settings.advanced.plain_layer_growth, Some(true));
    let (s, p) = (&smooth["layer_growth"], &plain["layer_growth"]);
    assert_eq!(s["method"], "smooth_field_v1", "{s}");
    assert_eq!(p["method"], "wall_normals_v1", "{p}");
    let number = |v: &Value| v.as_f64().unwrap();
    assert!(number(&s["mean_share"]) > 0.95, "{s}");
    assert!(number(&p["mean_share"]) < 0.85, "{p}");
    assert!(
        number(&s["sliding"]) > 1000.0 && p["sliding"] == 0,
        "{s} {p}"
    );
    let poor = |v: &Value| number(&v["non_orthogonality"]["beside"]["above_70"]);
    assert!(2.0 * poor(s) < poor(p), "{s} {p}");
}
