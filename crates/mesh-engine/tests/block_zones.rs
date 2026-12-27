//! Zones of block topologies (MD-01, MD-07, MD-08, MD-14): what each
//! domain is, the contacts between them and how they reach the solver mesh.

use std::f64::consts::PI;
use std::ffi::OsStr;

use mesh_engine::MeshDirectory;
use mesh_engine::block::{self, TopologyFile, VolumeAlgorithm};
use mesh_engine::block_edit::{Edit, apply};
use serde_json::{Value, json};

const LENGTH: f64 = 0.03;
const RADII: [f64; 4] = [0.004, 0.008, 0.010, 0.014];
/// A folder of the test, removed at its end.
struct Scratch(std::path::PathBuf);

impl Scratch {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("kofl-zones-{}-{tag}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Cells round a quarter.
const QUARTER: usize = 6;

/// Three tubes in each other along z: water, metal and air, four blocks
/// round each, millimetre-thin water cells at the metal.
fn tubes(zones: Value) -> TopologyFile {
    let id = |ring: usize, q: usize, k: usize| ring + 4 * (q % 4 + 4 * k);
    let at = |r: f64, a: f64, z: f64| json!([r * a.cos(), r * a.sin(), z]);
    let (mut vertices, mut edges, mut blocks) = (Vec::new(), Vec::new(), Vec::new());
    let (mut ends, mut inside, mut outside) = (Vec::new(), Vec::new(), Vec::new());
    for z in [0.0, LENGTH] {
        for q in 0..4 {
            vertices.extend(RADII.map(|r| at(r, q as f64 * PI / 2.0, z)));
        }
    }
    for k in 0..2 {
        for q in 0..4 {
            for (ring, r) in RADII.into_iter().enumerate() {
                let middle = at(r, (q as f64 + 0.5) * PI / 2.0, k as f64 * LENGTH);
                edges.push(json!({"vertices": [id(ring, q, k), id(ring, q + 1, k)],
                    "curve": {"kind": "arc", "through": middle}, "distribution": {"law": "uniform"}}));
            }
            edges.push(
                json!({"vertices": [id(0, q, k), id(1, q, k)], "curve": {"kind": "line"},
                    "distribution": {"law": "geometric", "last": 2e-4}}),
            );
        }
    }
    for (ring, domain) in ["water", "metal", "air"].into_iter().enumerate() {
        for q in 0..4 {
            let v = |i: usize, j: usize, k: usize| id(ring + i, q + j, k);
            blocks.push(json!({"domain": domain, "cells": [5, QUARTER, 3], "vertices":
                [v(0, 0, 0), v(1, 0, 0), v(1, 1, 0), v(0, 1, 0), v(0, 0, 1), v(1, 0, 1), v(1, 1, 1), v(0, 1, 1)]}));
            for k in 0..2 {
                ends.push([v(0, 0, k), v(1, 0, k), v(1, 1, k), v(0, 1, k)]);
            }
        }
    }
    for q in 0..4 {
        let side = |r| [id(r, q, 0), id(r, q + 1, 0), id(r, q + 1, 1), id(r, q, 1)];
        inside.push(side(0));
        outside.push(side(3));
    }
    let mut file = json!({"format": "koflcraft.block-topology", "format_version": "1.2",
        "vertices": vertices, "edges": edges, "blocks": blocks, "zones": zones,
        "patches": [{"name": "ends", "role": "symmetry", "faces": ends},
                    {"name": "inside", "role": "symmetry", "faces": inside},
                    {"name": "outside", "role": "symmetry", "faces": outside}]});
    if file["zones"].as_array().is_some_and(Vec::is_empty) {
        file["format_version"] = json!("1.0");
        file.as_object_mut().unwrap().remove("zones");
    }
    serde_json::from_value(file).unwrap()
}

fn materials() -> Value {
    json!([{"name": "water", "kind": "fluid", "material": "water"},
           {"name": "metal", "kind": "solid", "material": "aluminium"},
           {"name": "air", "kind": "fluid"}])
}

/// Invariant (MD-07, MD-14): the volume of every zone and the area of every
/// contact are those of the tubes with the circle's chords, whatever the
/// grid algorithm; the solver mesh and its evidence say what each zone is.
/// A contact face counted twice, given to the wrong pair or moved off its
/// radius shows here and in no check of the whole mesh.
#[test]
fn zones_and_contacts_have_the_sizes_of_the_part() {
    let root = Scratch::new("sizes");
    let dir = MeshDirectory::open(&root.0).unwrap();
    let file = tubes(materials());
    let n = (4 * QUARTER) as f64;
    let algorithms = json!([{"kind": "tfi"}, {"kind": "variational"}, {"kind": "elliptic", "wall_orthogonality": false}]);
    for (i, a) in algorithms.as_array().unwrap().iter().enumerate() {
        let algorithm: VolumeAlgorithm = serde_json::from_value(a.clone()).unwrap();
        let name = format!("out{i}");
        let report = block::generate(&file, &algorithm, &dir, OsStr::new(&name)).unwrap();
        let summary = &report["summary"];
        // the area of a regular polygon in the circle of radius r
        let polygon = |r: f64| 0.5 * n * r * r * (2.0 * PI / n).sin();
        for (z, name) in ["water", "metal", "air"].into_iter().enumerate() {
            let zone = &summary["zones"][z];
            let exact = LENGTH * (polygon(RADII[z + 1]) - polygon(RADII[z]));
            let volume = zone["volume"].as_f64().unwrap();
            assert_eq!(zone["name"], name);
            assert!(
                (volume / exact - 1.0).abs() < 1e-9,
                "{a} {name} {volume} {exact}"
            );
        }
        let kinds: Vec<_> = (0..3)
            .map(|z| summary["zones"][z]["kind"].clone())
            .collect();
        assert_eq!(kinds, ["fluid", "solid", "fluid"]);
        assert_eq!(summary["zones"][1]["material"], "aluminium");
        assert!(summary["zones"][2].get("material").is_none());
        let contacts = summary["contacts"].as_array().unwrap();
        assert_eq!(contacts.len(), 2);
        for (c, (pair, r)) in contacts
            .iter()
            .zip([(["water", "metal"], RADII[1]), (["metal", "air"], RADII[2])])
        {
            let exact = LENGTH * n * 2.0 * r * (PI / n).sin();
            assert_eq!(c["zones"], json!(pair));
            assert_eq!(c["faces"], 4 * QUARTER * 3);
            let area = c["area"].as_f64().unwrap();
            assert!(
                (area / exact - 1.0).abs() < 1e-9,
                "{a} {pair:?} {area} {exact}"
            );
        }
        assert_eq!(report["undeclared_fluid_contacts"], json!([]));
        let evidence: Value = serde_json::from_slice(
            &std::fs::read(root.0.join(&name).join("mesh-evidence.json")).unwrap(),
        )
        .unwrap();
        assert_eq!(evidence["summary"]["contacts"], summary["contacts"]);
        assert_eq!(evidence["summary"]["zones"], summary["zones"]);
        let vtu = std::fs::read_to_string(root.0.join(&name).join("foehncraft.vtu")).unwrap();
        assert!(vtu.contains("zone_kinds") && vtu.contains("zone_materials"));
    }
    // the variational grid takes the two contacts for walls of the fluids
    let (_, report) = block::grid(
        &file,
        &serde_json::from_value(algorithms[1].clone()).unwrap(),
    )
    .unwrap();
    assert_eq!(report["contacts"]["surfaces"], 2);
    assert_eq!(report["wall_lines"], 2 * 4 * QUARTER * 4);
    // nothing said about the zones: held all the same, no walls
    let (_, report) = block::grid(
        &tubes(json!([])),
        &serde_json::from_value(algorithms[1].clone()).unwrap(),
    )
    .unwrap();
    assert_eq!(report["contacts"]["surfaces"], 2);
    assert_eq!(report["wall_lines"], 0);
}

/// Invariant (MD-08): two fluid zones that touch are named with their area;
/// a leak through a missing tube wall is a valid mesh otherwise.
#[test]
fn touching_fluids_are_named() {
    let mut zones = materials();
    zones[1]["kind"] = json!("fluid");
    let file = tubes(zones);
    let (grid, _) = block::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
    assert_eq!(grid.contacts().domains, ["water", "metal", "air"]);
    let root = Scratch::new("leak");
    let dir = MeshDirectory::open(&root.0).unwrap();
    let report = block::generate(&file, &VolumeAlgorithm::Tfi, &dir, OsStr::new("leak")).unwrap();
    let leaks = report["undeclared_fluid_contacts"].as_array().unwrap();
    assert_eq!(leaks.len(), 2);
    assert_eq!(leaks[0]["zones"], json!(["water", "metal"]));
}

/// Invariant (MD-07, MD-15): `block.set_zone` tags a zone, moves blocks
/// into one and forgets a zone whose last block went; zones that name
/// nothing, name one domain twice or stand in an older version are refused.
#[test]
fn zones_are_set_and_checked() {
    let plain = tubes(json!([]));
    let set = |file: &TopologyFile, edit: Value| {
        apply(file, &serde_json::from_value::<Edit>(edit).unwrap())
    };
    let (tagged, change) = set(
        &plain,
        json!({"op": "set_zone", "name": "metal", "kind": "solid", "material": "aluminium"}),
    )
    .unwrap();
    assert_eq!(tagged.format_version, "1.2");
    assert_eq!(change.zones, ["metal"]);
    assert_eq!(tagged.solids(), ["metal"]);
    let checked = block::check(&tagged).unwrap();
    assert_eq!(checked["zones"][1]["material"], "aluminium");
    assert_eq!(checked["zones"][0]["kind"], Value::Null);
    // one block of the metal of its own, then all of them
    let (fin, _) = set(
        &tagged,
        json!({"op": "set_zone", "name": "fin", "kind": "solid", "blocks": [4]}),
    )
    .unwrap();
    assert_eq!(fin.solids(), ["metal", "fin"]);
    let (one, change) = set(
        &fin,
        json!({"op": "set_zone", "name": "fin", "blocks": [5, 6, 7]}),
    )
    .unwrap();
    assert_eq!(change.removed_zones, ["metal"]);
    assert_eq!(one.solids(), ["fin"]);
    for (edit, why) in [
        (
            json!({"op": "set_zone", "name": "oil", "kind": "fluid"}),
            "no block",
        ),
        (
            json!({"op": "set_zone", "name": "air", "material": "air"}),
            "kind",
        ),
        (
            json!({"op": "set_zone", "name": "air", "blocks": [99]}),
            "does not exist",
        ),
        (
            json!({"op": "set_zone", "name": "a b", "kind": "fluid", "blocks": [0]}),
            "letters",
        ),
    ] {
        let e = set(&plain, edit).unwrap_err();
        assert!(e.message.contains(why), "{}", e.message);
    }
    let mut old = tagged.clone();
    old.format_version = "1.1".into();
    assert!(block::check(&old).unwrap_err().message.contains("1.2"));
    let mut twice = tagged.clone();
    twice.zones.push(twice.zones[0].clone());
    assert!(block::check(&twice).unwrap_err().message.contains("twice"));
}
