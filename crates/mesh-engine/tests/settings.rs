//! The one settings file of `kofl mesh` (`koflcraft.mesh-settings`): what
//! it resolves to and what it refuses.

use mesh_engine::duct::{self, PatchMap as DuctPatches, SetupOptions};
use mesh_engine::settings::{self, Level, MeshSettings};
use serde_json::{Value, json};

const STL: &[u8] = include_bytes!("../../../test-fixtures/elbow/elbow.stl");
const PATCHES: &[u8] = include_bytes!("../../../test-fixtures/elbow/patches.json");

fn patches() -> DuctPatches {
    serde_json::from_slice(PATCHES).unwrap()
}

fn settings(v: Value) -> MeshSettings {
    serde_json::from_value(v).unwrap()
}

fn partition(s: &MeshSettings) -> Value {
    serde_json::to_value(&settings::resolve(STL, &patches(), s).unwrap().partition).unwrap()
}

fn refused(v: Value) -> String {
    match settings::resolve(STL, &patches(), &settings(v)) {
        Ok(_) => panic!("accepted"),
        Err(e) => e.message,
    }
}

/// Keep rule (SW-18). Invariant: the settings written out next to a mesh
/// resolve to the same partition again, whatever was set, and an empty
/// file is the coarse level of `mesh.setup_duct`. A key the resolver reads
/// but does not write out (or writes under another name) breaks the
/// rebuild; the CLI test checks one default run only.
#[test]
fn written_settings_resolve_to_the_same_partition() {
    let (setup, _) = duct::setup(
        STL,
        &patches(),
        SetupOptions {
            size_factor: Level::Coarse.factor(),
            ..SetupOptions::default()
        },
    )
    .unwrap();
    assert_eq!(
        partition(&MeshSettings::default()),
        serde_json::to_value(&setup).unwrap()
    );
    let full = settings(json!({
        "size": {"level": "medium", "min": 0.02, "max": 0.2,
                 "sources": [{"kind": "datum", "name": "bend", "shape": {"type": "point", "point": [1.0, 1.0, 0.5]}, "size": 0.05, "distance": 0.3}]},
        "layers": {"count": 4, "first_height": 0.002, "growth": 1.3, "none_on": [], "yield_on": []},
        "mesher": {"default": "polyhedral", "core": "hex_core"},
        "shells": [{"name": "plate", "polygon": [[0.2, 0.0, 0.0], [0.2, 1.0, 0.0], [0.2, 1.0, 1.0], [0.2, 0.0, 1.0]]}],
        "output": {"handoff": "vtu", "gmsh": true},
        "advanced": {"rate": 0.3, "feature_angle": 40.0, "lloyd_iterations": 5,
                     "hex_core": {"size_factor": 1.5}}
    }));
    let resolved = settings::resolve(STL, &patches(), &full).unwrap();
    let again = settings::resolve(STL, &patches(), &resolved.settings).unwrap();
    assert_eq!(
        serde_json::to_value(&again.partition).unwrap(),
        serde_json::to_value(&resolved.partition).unwrap()
    );
    assert_eq!(again.settings, resolved.settings);
    let p = serde_json::to_value(&resolved.partition).unwrap();
    let build = &p["volume_scaffold"]["build"];
    assert_eq!(build["min_size"], 0.02);
    assert_eq!(build["max_size"], 0.2);
    assert_eq!(build["rate"], 0.3);
    assert_eq!(build["grading"]["sources"][0]["name"], "bend");
    assert_eq!(p["volume_scaffold"]["core"], "hex_core");
    assert_eq!(p["layers"], 4);
    assert_eq!(p["first_thickness"], 0.002);
    assert_eq!(p["shells"][0]["name"], "plate");
    assert_eq!(resolved.settings.size.level, Some(Level::Medium));
    assert_eq!(
        (resolved.extra.paraview, resolved.extra.gmsh),
        (false, true)
    );
    assert_eq!(resolved.size_basis["factor"], std::f64::consts::SQRT_2);
}

#[test]
fn settings_that_cannot_build_are_refused_with_their_key() {
    assert!(refused(json!({"format": "koflcraft.partition"})).contains("koflcraft.mesh-settings"));
    assert!(refused(json!({"format_version": 2})).contains("format_version"));
    assert!(refused(json!({"size": {"min": 0.5, "max": 0.1}})).contains("size.min"));
    assert!(refused(json!({"size": {"max": -1.0}})).contains("size.max"));
    assert!(refused(json!({"layers": {"count": 0}})).contains("none_on"));
    assert!(refused(json!({"layers": {"growth": 0.0}})).contains("layers.growth"));
    let twice = json!({"size": {"sources": [
        {"kind": "datum", "name": "a", "shape": {"type": "point", "point": [1.0, 1.0, 0.5]}, "size": 0.05, "distance": 0.3},
        {"kind": "datum", "name": "a", "shape": {"type": "point", "point": [1.0, 1.0, 0.5]}, "size": 0.05, "distance": 0.3}
    ]}});
    assert!(refused(twice).contains("two size sources"));
    // unknown keys never pass silently
    assert!(serde_json::from_value::<MeshSettings>(json!({"layer": {"count": 3}})).is_err());
    assert!(
        serde_json::from_value::<MeshSettings>(json!({"mesher": {"default": "tetrahedral"}}))
            .is_err()
    );
}
