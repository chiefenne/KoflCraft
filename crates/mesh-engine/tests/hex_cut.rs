//! `mesher.core hex_cut`: cubes cut at the top of the wall layers, from the
//! settings to the files of a build.

use mesh_engine::MeshDirectory;
use mesh_engine::duct::{self, ExtraFiles, PatchMap};
use mesh_engine::handoff::HandoffFormat;
use mesh_engine::settings::{self, MeshSettings};
use serde_json::{Value, json};
use std::path::PathBuf;

const STL: &[u8] = include_bytes!("../../../test-fixtures/furnace/furnace.stl");
const PATCHES: &[u8] = include_bytes!("../../../test-fixtures/furnace/furnace.patches.json");
const SETTINGS: &[u8] = include_bytes!("../../../test-fixtures/furnace/settings.json");

fn settings_with(extra: &[(&str, &str, Value)]) -> MeshSettings {
    let mut s: Value = serde_json::from_slice(SETTINGS).unwrap();
    for (part, key, value) in extra {
        s[part][key] = value.clone();
    }
    serde_json::from_value(s).unwrap()
}

fn build(s: &MeshSettings, name: &str) -> Result<(Value, PathBuf), String> {
    let map: PatchMap = serde_json::from_slice(PATCHES).unwrap();
    let plan = settings::resolve(STL, &map, s).map_err(|e| e.message)?;
    let out = std::env::temp_dir().join(format!("kofl-hex-cut-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&out);
    let dir = MeshDirectory::open(&std::env::temp_dir()).unwrap();
    let extra = ExtraFiles::default();
    let format = HandoffFormat::Vtkhdf;
    let file = out.file_name().unwrap();
    duct::generate_with(STL, &map, &plan.partition, &dir, file, format, extra)
        .map(|r| (r, out))
        .map_err(|e| e.message)
}

/// Keep rule. Invariant: the furnace, whose burner and opening are flush
/// with layered walls and whose side walls take none, becomes a mesh with
/// the volume and the patch areas of the part, no tangled and no inverted
/// cell, and the file says that two cells may share several faces. Without
/// the mark FoehnCraft refuses the file, and a flush opening that is taken
/// for a wall without layers loses its area; the tests of the mesher itself
/// see neither.
#[test]
fn the_furnace_is_cut_at_the_layer_top() {
    let s = settings_with(&[
        ("mesher", "core", json!("hex_cut")),
        ("size", "max", json!(0.125)),
        ("advanced", "max_relative_geometry_error", json!(0.02)),
    ]);
    let (r, out) = build(&s, "furnace").unwrap();
    assert_eq!(r["algorithm"], "volume_hex_cut_v1");
    for p in r["patches"].as_array().unwrap() {
        let of = |k: &str| p[k].as_f64().unwrap();
        let limit = if p["name"] == "tubes" { 0.02 } else { 1e-4 };
        assert!((of("area") / of("stl_area") - 1.0).abs() < limit, "{p}");
    }
    let read = |f: &str| std::fs::read(out.join(f)).unwrap();
    let evidence: Value = serde_json::from_slice(&read("mesh-evidence.json")).unwrap();
    assert_eq!(evidence["summary"]["tangled_cells"], 0);
    assert_eq!(evidence["summary"]["inverted_faces"], 0);
    assert!(r["cell_pairs_with_several_faces"].as_u64().unwrap() > 0);
    let mark = b"several_faces_per_cell_pair";
    let file = read("foehncraft.vtkhdf");
    assert!(file.windows(mark.len()).any(|w| w == mark));
    std::fs::remove_dir_all(out).unwrap();
}

/// Keep rule. Invariant: what the core cannot do yet is refused by name
/// before the build, not dropped in silence.
#[test]
fn what_the_core_cannot_do_yet_is_refused_by_name() {
    let s = settings_with(&[
        ("mesher", "core", json!("hex_cut")),
        ("advanced", "merge_cells_above", json!(80.0)),
        ("layers", "yield_on", json!(["front"])),
    ]);
    let e = build(&s, "refused").unwrap_err();
    for key in ["layers.yield_on", "advanced.merge_cells_above"] {
        assert!(e.contains(key), "{e}");
    }
}
