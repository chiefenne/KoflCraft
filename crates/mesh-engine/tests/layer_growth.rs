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
    mesh_with(
        json!({"count": 6, "first_height": 0.01, "growth": 1.3}),
        advanced,
        name,
    )
}

fn mesh_with(layers: Value, advanced: Value, name: &str) -> (MeshSettings, Value) {
    let patches: PatchMap = serde_json::from_slice(PATCHES).unwrap();
    let settings: MeshSettings = serde_json::from_value(json!({
        "size": {"min": 0.06, "max": 0.15},
        "layers": layers,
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

/// Keep rule (BL-05). Invariant: with `layers.keep_first` 1 the first cell
/// at the wall keeps its height at most of the wall points where the stack
/// is squeezed (on the square tee at nine of ten), the stack is as high as
/// without it, and the setting comes back. Without the setting the first
/// cell is thinner wherever the stack is. Breaks when the rows are placed
/// by the even share again or the squeeze no longer sees the kept rows;
/// the mesh stays valid then, so no validity test sees it. A count of kept
/// layers that leaves none outside is refused. About 20 seconds.
#[test]
fn the_first_layer_keeps_its_height_where_the_stack_is_squeezed() {
    let layers = |keep: Option<usize>| {
        let mut l = json!({"count": 6, "first_height": 0.01, "growth": 1.3});
        if let Some(k) = keep {
            l["keep_first"] = json!(k);
        }
        l
    };
    let (even_settings, even) = mesh_with(layers(None), json!({}), "even");
    let (kept_settings, kept) = mesh_with(layers(Some(1)), json!({}), "kept");
    assert_eq!(even_settings.layers.keep_first, None);
    assert_eq!(kept_settings.layers.keep_first, Some(1));
    let (e, k) = (&even["layer_growth"], &kept["layer_growth"]);
    let number = |v: &Value| v.as_f64().unwrap();
    assert_eq!(e["kept_first"], 0, "{e}");
    assert_eq!(k["kept_first"], 1, "{k}");
    assert_eq!(e["first_thinner"], e["squeezed"], "{e}");
    assert!(number(&e["squeezed"]) > 100.0, "{e}");
    assert!(
        5.0 * number(&k["first_thinner"]) < number(&k["squeezed"]),
        "{k}"
    );
    assert!(
        number(&k["least_first_share"]) > number(&e["least_first_share"]),
        "{e} {k}"
    );
    assert!(
        (number(&k["mean_share"]) - number(&e["mean_share"])).abs() < 0.01,
        "{e} {k}"
    );

    let patches: PatchMap = serde_json::from_slice(PATCHES).unwrap();
    let all: MeshSettings = serde_json::from_value(json!({
        "size": {"min": 0.06, "max": 0.15},
        "layers": layers(Some(6)),
    }))
    .unwrap();
    let refused = match settings::resolve(STL, &patches, &all) {
        Ok(_) => panic!("six kept layers of six must be refused"),
        Err(e) => e.to_string(),
    };
    assert!(
        refused.contains("layers.keep_first (6) must be below layers.count (6)"),
        "{refused}"
    );
}
