//! The finned pipe template (BS-03) as a topology with three materials
//! (MD-01, MD-07), periodic ends (MD-17) and its FoehnCraft case (BC-05).

use std::f64::consts::PI;
use std::ffi::OsStr;

use mesh_engine::MeshDirectory;
use mesh_engine::block::{self, TemplateConfig, TopologyFile, VolumeAlgorithm};
use mesh_engine::skeleton::topology_skeleton;
use serde_json::{Value, json};

/// The pipe of the showcase with `fins`, on a coarse grid.
fn pipe(fins: Value, more: Value) -> Result<TopologyFile, String> {
    let mut config = json!({
        "template": "finned_pipe", "outer_diameter": 0.02, "wall_thickness": 0.002,
        "length": 0.06, "fins": fins, "refine": 0.5,
        "air_box": {"upstream": 0.08, "downstream": 0.16, "side": 0.08}
    });
    for (k, v) in more.as_object().unwrap() {
        config[k] = v.clone();
    }
    let config: TemplateConfig = serde_json::from_value(config).map_err(|e| e.to_string())?;
    block::template(&config).map_err(|e| e.to_string())
}

fn eight() -> Value {
    json!({"count": 8, "thickness": 0.001, "length": 0.02})
}

/// Eight fins, each with its own angle, thickness and length.
fn uneven() -> Value {
    (0..8)
        .map(|k| {
            json!({"angle": 45.0 * k as f64 + [0.0, 4.0, -3.0][k % 3],
                   "thickness": 0.0008 + 0.0001 * k as f64, "length": 0.010 + 0.0015 * k as f64})
        })
        .collect()
}

#[test]
fn equal_and_different_fins_give_three_zones_with_periodic_ends() {
    for fins in [eight(), uneven()] {
        let file = pipe(fins, json!({})).unwrap();
        assert_eq!(file.format_version, "1.2");
        let zones = serde_json::to_value(&file.zones).unwrap();
        let mut seen: Vec<_> = zones
            .as_array()
            .unwrap()
            .iter()
            .map(|z| {
                (
                    z["name"].as_str().unwrap(),
                    z["kind"].as_str().unwrap(),
                    z["material"].as_str().unwrap(),
                )
            })
            .collect();
        seen.sort_unstable();
        assert_eq!(
            seen,
            [
                ("air", "fluid", "air"),
                ("metal", "solid", "aluminium"),
                ("water", "fluid", "water")
            ]
        );
        for zone in ["air", "metal", "water"] {
            for (side, other) in [("z0", "z1"), ("z1", "z0")] {
                let p = file
                    .patches
                    .iter()
                    .find(|p| p.name == format!("{zone}_{side}"))
                    .unwrap();
                assert_eq!(
                    p.periodic.as_ref().unwrap().partner,
                    format!("{zone}_{other}")
                );
            }
        }
        block::check(&file).unwrap();
    }
}

/// Invariant (MD-01, MD-08, MD-17): the mesh has the volumes of the parts,
/// its contacts are the pipe's wall and the wetted metal, and the two ends
/// of every zone repeat.
#[test]
fn the_mesh_has_the_parts_volumes_and_contacts() {
    let root = std::env::temp_dir().join(format!("kofl-finned-{}", std::process::id()));
    std::fs::create_dir_all(&root).unwrap();
    let dir = MeshDirectory::open(&root).unwrap();
    for (name, fins) in [("equal", eight()), ("uneven", uneven())] {
        let file = pipe(fins, json!({})).unwrap();
        assert!(block::laid_out_for_tfi(&file));
        let report = block::generate(&file, &VolumeAlgorithm::Tfi, &dir, OsStr::new(name)).unwrap();
        let summary = &report["summary"];
        let zone = |n: &str| {
            let zones = summary["zones"].as_array().unwrap();
            zones.iter().find(|z| z["name"] == n).unwrap()["volume"]
                .as_f64()
                .unwrap()
        };
        let box_volume = 0.24 * 0.16 * 0.06;
        let whole = zone("air") + zone("metal") + zone("water");
        assert!((whole / box_volume - 1.0).abs() < 1e-9);
        assert!((zone("water") / (PI * 0.008f64.powi(2) * 0.06) - 1.0).abs() < 0.01);
        assert_eq!(report["periodic"].as_array().unwrap().len(), 3);
        assert_eq!(report["undeclared_fluid_contacts"], json!([]));
        let contacts = summary["contacts"].as_array().unwrap();
        assert_eq!(contacts.len(), 2);
        let inner = contacts
            .iter()
            .find(|c| c["zones"] == json!(["water", "metal"]))
            .unwrap();
        let wall = 2.0 * PI * 0.008 * 0.06;
        assert!((inner["area"].as_f64().unwrap() / wall - 1.0).abs() < 0.005);
    }
    std::fs::remove_dir_all(&root).unwrap();
}

#[test]
fn a_file_round_trips_and_wrong_sizes_are_refused() {
    let file = pipe(eight(), json!({"separate_fins": true})).unwrap();
    assert_eq!(file.zones.len(), 2 + 1 + 8);
    let text = serde_json::to_string(&file).unwrap();
    assert_eq!(serde_json::from_str::<TopologyFile>(&text).unwrap(), file);
    for (fins, more) in [
        (
            json!({"count": 0, "thickness": 0.001, "length": 0.02}),
            json!({}),
        ),
        (
            json!({"count": 100000000000u64, "thickness": 0.001, "length": 0.02}),
            json!({}),
        ),
        (
            json!({"count": 80, "thickness": 0.001, "length": 0.02}),
            json!({}),
        ),
        (eight(), json!({"refine": 0.0})),
        (eight(), json!({"wall_thickness": 0.01})),
        (
            eight(),
            json!({"air_box": {"upstream": 0.02, "downstream": 0.16, "side": 0.08}}),
        ),
        (json!([{"angle": 0.0, "thickness": 0.001}]), json!({})),
    ] {
        assert!(pipe(fins.clone(), more.clone()).is_err(), "{fins} {more}");
    }
}

#[test]
fn the_case_names_regions_pairs_and_what_is_left_open() {
    let file = pipe(eight(), json!({})).unwrap();
    let k = topology_skeleton(&file, "mesh/foehncraft.vtkhdf").unwrap();
    assert!(k.needs_role.is_empty());
    let open = |name: &str| &k.patches.iter().find(|p| p.name == name).unwrap().todo;
    // the water has no inlet: its pair drives it; the air's does not
    assert_eq!(*open("water_z0"), ["mass_flow", "bulk_temperature"]);
    assert!(
        open("air_z0").is_empty() && open("metal_z0").is_empty() && open("water_z1").is_empty()
    );
    assert_eq!(*open("air_inlet"), ["normal_velocity", "temperature"]);
    for line in [
        "[regions.metal]\nkind = \"solid\"\nzones = [\"metal\"]\nmaterial = \"aluminium\"",
        "[materials.\"aluminium\"]\nkind = \"solid\"\n# TODO density",
        "[fluid]\nmaterial = \"air\"",
        "[boundary.water_z0.energy]\nperiodic = \"heat-flux\"\n# TODO bulk_temperature",
        "[boundary.air_side_y0]\ntype = \"symmetry\"",
        "partner = \"air_z1\"\ntranslation = [0.000000e0, 0.000000e0, 6.000000e-2]",
    ] {
        assert!(k.text.contains(line), "{line}\n---\n{}", k.text);
    }
}
