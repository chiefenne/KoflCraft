//! Several regions in one mesh (MD-02, MD-07, MD-13, MD-14, MD-20):
//! a fluid and a solid, or two fluids with a solid wall between them,
//! meshed by `kofl mesh` with `domains` in the settings. The contact
//! surfaces go into the one tet scaffold, so the cells of both sides share
//! their faces and points there.

use std::f64::consts::{PI, TAU};
use std::process::Command;

use serde_json::{Value, json};

type Triangle = [[f64; 3]; 3];

fn stl(solids: &[(&str, Vec<Triangle>)]) -> String {
    let mut s = String::new();
    for (name, tris) in solids {
        s += &format!("solid {name}\n");
        for t in tris {
            s += "facet normal 0 0 0\n outer loop\n";
            for p in t {
                s += &format!("  vertex {:.9e} {:.9e} {:.9e}\n", p[0], p[1], p[2]);
            }
            s += " endloop\nendfacet\n";
        }
        s += &format!("endsolid {name}\n");
    }
    s
}

/// A box from `lo` to `hi`, outward, two triangles per side.
fn box_triangles(lo: [f64; 3], hi: [f64; 3]) -> Vec<Triangle> {
    let p = |i: usize| {
        [
            if i & 1 == 0 { lo[0] } else { hi[0] },
            if i & 2 == 0 { lo[1] } else { hi[1] },
            if i & 4 == 0 { lo[2] } else { hi[2] },
        ]
    };
    let quads = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    quads
        .iter()
        .flat_map(|q| [[p(q[0]), p(q[1]), p(q[2])], [p(q[0]), p(q[2]), p(q[3])]])
        .collect()
}

const RI: f64 = 0.015;
const RO: f64 = 0.02;
const HALF: f64 = 0.05;
const LEN: f64 = 0.2;

/// A straight tube (inner radius `RI`, outer `RO`) along z through a box:
/// water in the tube, air round it. The STL is the outer hull of all three
/// regions: the casing, and on each end the water port, the tube's end
/// ring and the air port, split along the two circles.
fn tube_in_a_box_stl() -> String {
    let n = 48;
    let circle = |r: f64, z: f64| -> Vec<[f64; 3]> {
        (0..n)
            .map(|k| {
                let a = TAU * k as f64 / n as f64;
                [r * a.cos(), r * a.sin(), z]
            })
            .collect()
    };
    // the square of the casing, with the same number of points as a circle
    let square = |z: f64| -> Vec<[f64; 3]> {
        (0..n)
            .map(|k| {
                let a = TAU * k as f64 / n as f64;
                let s = HALF / a.cos().abs().max(a.sin().abs());
                [s * a.cos(), s * a.sin(), z]
            })
            .collect()
    };
    let band = |a: &[[f64; 3]], b: &[[f64; 3]], flip: bool| -> Vec<Triangle> {
        (0..n)
            .flat_map(|k| {
                let k1 = (k + 1) % n;
                [[a[k], a[k1], b[k1]], [a[k], b[k1], b[k]]]
            })
            .map(|t| if flip { [t[0], t[2], t[1]] } else { t })
            .collect()
    };
    let disc = |z: f64, up: bool| -> Vec<Triangle> {
        let c = circle(RI, z);
        (0..n)
            .map(|k| {
                let t = [[0.0, 0.0, z], c[k], c[(k + 1) % n]];
                if up { t } else { [t[0], t[2], t[1]] }
            })
            .collect()
    };
    let mut casing = Vec::new();
    let steps = 8;
    for j in 0..steps {
        let (z0, z1) = (
            LEN * j as f64 / steps as f64,
            LEN * (j + 1) as f64 / steps as f64,
        );
        casing.extend(band(&square(z0), &square(z1), false));
    }
    let mut tube_ends = band(&circle(RI, 0.0), &circle(RO, 0.0), false);
    tube_ends.extend(band(&circle(RI, LEN), &circle(RO, LEN), true));
    stl(&[
        ("water_inlet", disc(0.0, false)),
        ("water_outlet", disc(LEN, true)),
        ("tube_end_wall", tube_ends),
        ("air_inlet", band(&circle(RO, 0.0), &square(0.0), false)),
        ("air_outlet", band(&circle(RO, LEN), &square(LEN), true)),
        ("casing_wall", casing),
    ])
}

fn mesh(name: &str, domains: Value, stl: String) -> (bool, Value, std::path::PathBuf) {
    mesh_settings(name, json!({"domains": domains}), stl)
}

fn mesh_settings(
    name: &str,
    mut settings: Value,
    stl: String,
) -> (bool, Value, std::path::PathBuf) {
    // the numbers of these models are metres
    settings["units"] = json!("m");
    let dir = std::env::temp_dir().join(format!("kofl-domains-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("model.stl"), stl).unwrap();
    std::fs::write(dir.join("settings.json"), settings.to_string()).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(&dir)
        .args(["mesh", "model.stl", "out", "--settings", "settings.json"])
        .output()
        .unwrap();
    let stdout = String::from_utf8(out.stdout).unwrap();
    let stderr = String::from_utf8(out.stderr).unwrap();
    let value = serde_json::from_str(&stdout)
        .or_else(|_| serde_json::from_str(&stderr))
        .unwrap_or_else(|_| json!({"stdout": stdout, "stderr": stderr}));
    (out.status.success(), value, dir)
}

fn read(path: std::path::PathBuf) -> Value {
    serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
}

/// Water in the box x < 1 and a steel block in x > 1.
fn two_boxes() -> (Value, String) {
    (
        json!({
            "regions": [
                {"name": "water", "kind": "fluid", "material": "water", "point": [0.5, 0.5, 0.5]},
                {"name": "block", "kind": "solid", "material": "steel", "point": [1.5, 0.5, 0.5]},
            ],
            "contacts": [{"shape": "plane", "polygon": [[1, -1, -1], [1, 2, -1], [1, 2, 2], [1, -1, 2]]}],
        }),
        stl(&[("walls", box_triangles([0.0; 3], [2.0, 1.0, 1.0]))]),
    )
}

/// The patch `name` of the hand-off summary.
fn patch<'a>(summary: &'a Value, name: &str) -> Option<&'a Value> {
    summary["patches"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == name)
}

/// Invariant (MD-02, MD-07, MD-14, MD-20): a fluid and a solid that touch
/// on a plane are meshed as two zones of one mesh. Each zone has the
/// volume of its region, kind and material tag are carried to the
/// hand-off, and the contact is welded: interior faces between the two
/// zones with the area of the contact, no interface patch left, no
/// inverted face. A change that loses a region, the weld or the tags
/// breaks it; no other test meshes a solid next to a fluid.
#[test]
fn a_fluid_and_a_solid_share_a_welded_contact() {
    let (domains, model) = two_boxes();
    let (ok, result, dir) = mesh("boxes", domains, model);
    assert!(ok, "{result:#}");
    let report = read(dir.join("out/report.json"));
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let s = &evidence["summary"];
    assert_eq!(s["inverted_faces"], 0, "{s}");
    assert_eq!(s["tangled_cells"], 0, "{s}");
    let zones = s["zones"].as_array().unwrap();
    assert_eq!(zones.len(), 2, "{s}");
    for (z, (name, kind, material)) in zones
        .iter()
        .zip([("water", "fluid", "water"), ("block", "solid", "steel")])
    {
        assert_eq!(z["name"], name);
        assert_eq!(z["kind"], kind);
        assert_eq!(z["material"], material);
        let v = z["volume"].as_f64().unwrap();
        assert!((v - 1.0).abs() < 1e-9, "{name}: {v}");
    }
    let contacts = s["contacts"].as_array().unwrap();
    assert_eq!(contacts.len(), 1, "{s}");
    assert_eq!(contacts[0]["zones"], json!(["water", "block"]));
    let area = contacts[0]["area"].as_f64().unwrap();
    assert!((area - 1.0).abs() < 1e-9, "{area}");
    assert!(
        s["patches"]
            .as_array()
            .unwrap()
            .iter()
            .all(|p| p["role"] != "interface"),
        "{s}"
    );
    let d = &report["domains"];
    assert_eq!(d["interface"], "internal");
    assert!(d["welded_points"].as_u64().unwrap() > 50, "{d}");
    assert!(
        d["contacts"][0]["relative_area_difference"]
            .as_f64()
            .unwrap()
            < 1e-9,
        "{d}"
    );
}

/// Invariant (MD-13): wall layers grow in the fluid only. The fluid's side
/// of the contact is a wall with layers, the solid's side and the walls of
/// the solid have none, so the prism cells of the mesh all lie in the
/// water (x < 1). A change that grows layers in the solid, or that leaves
/// the fluid's side of the contact without them, breaks it.
#[test]
fn layers_grow_on_the_fluid_side_only() {
    let (mut domains, model) = two_boxes();
    domains["interface"] = json!("patches");
    let (ok, result, dir) = mesh("layers", domains, model);
    assert!(ok, "{result:#}");
    let report = read(dir.join("out/report.json"));
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let layered = |name: &str| {
        report["patches"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == name)
            .map(|p| p["layered"] == true)
    };
    assert_eq!(layered("water_to_block"), Some(true), "{report:#}");
    assert_eq!(layered("block_to_water"), Some(false), "{report:#}");
    assert!(
        report["domains"]["solid_wall_triangles_without_layers"]
            .as_u64()
            .unwrap()
            > 0
    );
    // the two sides stay as two patches of the same area
    let s = &evidence["summary"];
    let area = |n: &str| {
        let p = patch(s, n).unwrap_or_else(|| panic!("no patch {n}: {s}"));
        assert_eq!(p["role"], "interface");
        p["area"].as_f64().unwrap()
    };
    let (a, b) = (area("water_to_block"), area("block_to_water"));
    assert!((a - 1.0).abs() < 1e-9 && (b - 1.0).abs() < 1e-9, "{a} {b}");
    assert!(s["contacts"].as_array().is_none_or(|c| c.is_empty()), "{s}");
    // prisms and polyhedra per zone: the solid has no prism layer cells
    let zones = report["domains"]["regions"].as_array().unwrap();
    let water = zones[0]["cells"].as_u64().unwrap();
    let block = zones[1]["cells"].as_u64().unwrap();
    assert!(
        water > 2 * block,
        "the water holds the layer cells: {water} against {block} in the block"
    );
}

/// Invariant (MD-06, MD-14): two fluids that touch (water and oil, no
/// solid between them) are two fluid zones with a welded contact whose
/// two sides moved as one while the wall layers of both grew, so they
/// still match point for point; the contact itself has no layers. A
/// change that lets the two sides drift apart, or treats a contact
/// between fluids as a wall, breaks it; the other tests have a solid on
/// every contact.
#[test]
fn two_fluids_share_a_contact_without_layers() {
    let (mut domains, model) = two_boxes();
    domains["regions"][1] =
        json!({"name": "oil", "kind": "fluid", "material": "oil", "point": [1.5, 0.5, 0.5]});
    let (ok, result, dir) = mesh("fluids", domains, model);
    assert!(ok, "{result:#}");
    let report = read(dir.join("out/report.json"));
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let s = &evidence["summary"];
    assert_eq!(s["inverted_faces"], 0, "{s}");
    assert_eq!(s["tangled_cells"], 0, "{s}");
    let zones = s["zones"].as_array().unwrap();
    assert_eq!(zones.len(), 2, "{s}");
    for (z, name) in zones.iter().zip(["water", "oil"]) {
        assert_eq!(z["name"], name);
        assert_eq!(z["kind"], "fluid");
        let v = z["volume"].as_f64().unwrap();
        assert!((v - 1.0).abs() < 1e-9, "{name}: {v}");
    }
    let contacts = s["contacts"].as_array().unwrap();
    assert_eq!(contacts.len(), 1, "{s}");
    let area = contacts[0]["area"].as_f64().unwrap();
    assert!((area - 1.0).abs() < 1e-9, "{area}");
    for p in report["patches"].as_array().unwrap() {
        if p["role"] == "interface" {
            assert_eq!(p["layered"], false, "{p}");
        }
    }
    assert_eq!(
        report["domains"]["solid_wall_triangles_without_layers"], 0,
        "{report:#}"
    );
}

/// Invariant (MD-07, MD-14): a model of solids only (steel beside copper,
/// heat conduction without a fluid) is meshed without any wall layer: two
/// solid zones of the right volume with a welded contact. A change that
/// needs a fluid in the model, or that takes the two coincident sides of
/// the contact for a collision, breaks it; every other test has a fluid.
#[test]
fn two_solids_share_a_contact() {
    let (mut domains, model) = two_boxes();
    domains["regions"][0] =
        json!({"name": "steel", "kind": "solid", "material": "steel", "point": [0.5, 0.5, 0.5]});
    domains["regions"][1] =
        json!({"name": "copper", "kind": "solid", "material": "copper", "point": [1.5, 0.5, 0.5]});
    let (ok, result, dir) = mesh("solids", domains, model);
    assert!(ok, "{result:#}");
    let report = read(dir.join("out/report.json"));
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let s = &evidence["summary"];
    assert_eq!(s["inverted_faces"], 0, "{s}");
    let zones = s["zones"].as_array().unwrap();
    assert_eq!(zones.len(), 2, "{s}");
    for (z, name) in zones.iter().zip(["steel", "copper"]) {
        assert_eq!(z["name"], name);
        assert_eq!(z["kind"], "solid");
        let v = z["volume"].as_f64().unwrap();
        assert!((v - 1.0).abs() < 1e-9, "{name}: {v}");
    }
    assert_eq!(s["contacts"].as_array().unwrap().len(), 1, "{s}");
    for p in report["patches"].as_array().unwrap() {
        assert_eq!(p["layered"], false, "{p}");
    }
}

/// Invariant (MD-14): three regions in a row (water, a steel wall, air)
/// with two flat contacts that do not touch are three zones with the
/// volumes of their slabs and two contacts of the box's section, and no
/// contact between water and air. A change that mixes up which contact
/// lies between which regions breaks it; the other box tests have one
/// contact. The planes at x = 0.7 and 1.4 are also the case whose wall
/// recovery did not end until 2026-12-23 (CORE-10).
#[test]
fn a_wall_between_two_fluids_in_a_row() {
    let plane = |x: f64| json!({"shape": "plane", "polygon": [[x, -1, -1], [x, 2, -1], [x, 2, 2], [x, -1, 2]]});
    let domains = json!({
        "regions": [
            {"name": "water", "kind": "fluid", "material": "water", "point": [0.3, 0.5, 0.5]},
            {"name": "wall", "kind": "solid", "material": "steel", "point": [1.0, 0.5, 0.5]},
            {"name": "air", "kind": "fluid", "material": "air", "point": [1.7, 0.5, 0.5]},
        ],
        "contacts": [plane(0.7), plane(1.4)],
    });
    let (_, model) = two_boxes();
    let (ok, result, dir) = mesh("row", domains, model);
    assert!(ok, "{result:#}");
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let s = &evidence["summary"];
    assert_eq!(s["inverted_faces"], 0, "{s}");
    assert_eq!(s["tangled_cells"], 0, "{s}");
    let zones = s["zones"].as_array().unwrap();
    assert_eq!(zones.len(), 3, "{s}");
    for (z, (name, want)) in zones
        .iter()
        .zip([("water", 0.7), ("wall", 0.7), ("air", 0.6)])
    {
        assert_eq!(z["name"], name);
        let v = z["volume"].as_f64().unwrap();
        assert!((v - want).abs() < 1e-9, "{name}: {v}");
    }
    let contacts = s["contacts"].as_array().unwrap();
    assert_eq!(contacts.len(), 2, "{s}");
    for (c, pair) in contacts.iter().zip([["water", "wall"], ["wall", "air"]]) {
        assert_eq!(c["zones"], json!(pair));
        let area = c["area"].as_f64().unwrap();
        assert!((area - 1.0).abs() < 1e-9, "{pair:?}: {area}");
    }
}

/// Invariant (MD-02, MD-13, MD-14): two fluids with a solid wall between
/// them (water in a tube, the tube wall, air round it) are three zones
/// with two welded curved contacts, water to tube and tube to air and none
/// between water and air; the zone volumes are those of the cylinders to
/// the faceting, and the layers of both fluids on the tube wall leave no
/// inverted face. A change that mixes up the regions at curved contacts,
/// lets a contact leak or breaks the layers at a welded contact breaks it;
/// the box test has no curved contact and no second fluid.
#[test]
fn a_tube_wall_between_water_and_air() {
    let domains = json!({
        "regions": [
            {"name": "water", "kind": "fluid", "material": "water", "point": [0.0, 0.0, 0.1]},
            {"name": "tube", "kind": "solid", "material": "copper", "point": [0.0175, 0.0, 0.1]},
            {"name": "air", "kind": "fluid", "material": "air", "point": [0.04, 0.04, 0.1]},
        ],
        "contacts": [
            {"shape": "revolved", "origin": [0, 0, 0], "axis": [0, 0, 1], "profile": [[RI, 0.0], [RI, LEN]]},
            {"shape": "revolved", "origin": [0, 0, 0], "axis": [0, 0, 1], "profile": [[RO, 0.0], [RO, LEN]]},
        ],
    });
    let (ok, result, dir) = mesh("tube", domains, tube_in_a_box_stl());
    assert!(ok, "{result:#}");
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let s = &evidence["summary"];
    assert_eq!(s["inverted_faces"], 0, "{s}");
    assert_eq!(s["tangled_cells"], 0, "{s}");
    let zones = s["zones"].as_array().unwrap();
    let exact = [
        ("water", "fluid", PI * RI * RI * LEN),
        ("tube", "solid", PI * (RO * RO - RI * RI) * LEN),
        ("air", "fluid", (4.0 * HALF * HALF - PI * RO * RO) * LEN),
    ];
    assert_eq!(zones.len(), 3, "{s}");
    for (z, (name, kind, want)) in zones.iter().zip(exact) {
        assert_eq!(z["name"], name);
        assert_eq!(z["kind"], kind);
        let v = z["volume"].as_f64().unwrap();
        assert!((v / want - 1.0).abs() < 0.02, "{name}: {v} vs {want}");
    }
    let sum: f64 = zones.iter().map(|z| z["volume"].as_f64().unwrap()).sum();
    let total = s["total_volume"].as_f64().unwrap();
    assert!((sum / total - 1.0).abs() < 1e-12);
    assert!((total / (4.0 * HALF * HALF * LEN) - 1.0).abs() < 1e-9);
    let contacts = s["contacts"].as_array().unwrap();
    assert_eq!(contacts.len(), 2, "{s}");
    for (c, (pair, r)) in contacts
        .iter()
        .zip([(["water", "tube"], RI), (["tube", "air"], RO)])
    {
        assert_eq!(c["zones"], json!(pair));
        let (area, want) = (c["area"].as_f64().unwrap(), TAU * r * LEN);
        assert!(
            (area / want - 1.0).abs() < 0.02,
            "{pair:?}: {area} vs {want}"
        );
    }
    assert!(patch(s, "tube_end_wall").is_some(), "{s}");
}

/// Invariant: two regions whose points lie in the same part of the model
/// (no contact between them) are refused with both names and the remedy,
/// not meshed as one zone. Dropping the flood's check breaks it.
#[test]
fn regions_must_be_separated_by_a_contact() {
    let (mut domains, model) = two_boxes();
    domains["regions"][1]["point"] = json!([0.8, 0.5, 0.5]);
    let (ok, result, dir) = mesh("unseparated", domains, model);
    let _ = std::fs::remove_dir_all(&dir);
    assert!(!ok);
    let message = result["error"]["message"].as_str().unwrap_or_default();
    assert!(
        message.contains("water") && message.contains("block") && message.contains("not separated"),
        "{result:#}"
    );
}

/// Invariant: a part of the model that the contacts close off and that no
/// region claims is refused with a point inside it, so that no cells are
/// left without a zone. Dropping that check breaks it.
#[test]
fn every_part_needs_a_region() {
    let (mut domains, model) = two_boxes();
    // a second plane at x = 1.5: the slab between the planes has no region
    domains["regions"][1]["point"] = json!([1.75, 0.5, 0.5]);
    domains["contacts"].as_array_mut().unwrap().push(
        json!({"shape": "plane", "polygon": [[1.5, -1, -1], [1.5, 2, -1], [1.5, 2, 2], [1.5, -1, 2]]}),
    );
    let (ok, result, dir) = mesh("unclaimed", domains, model);
    let _ = std::fs::remove_dir_all(&dir);
    assert!(!ok);
    let message = result["error"]["message"].as_str().unwrap_or_default();
    assert!(message.contains("has no region"), "{result:#}");
}

/// Invariant (MD-24, UX-01): swept prisms need the faces of a CAD body
/// (two opposite faces to sweep between), which an STL does not have: a
/// region of an STL that asks `thin_prisms` is refused with what to do,
/// not meshed with polyhedral cells in silence. Breaks when the check is
/// dropped: the settings are then accepted and the engineer finds no
/// swept cells in the mesh. The assembly tests ask it for STEP bodies
/// only.
#[test]
fn swept_prisms_for_a_region_of_an_stl_are_refused() {
    let (mut domains, model) = two_boxes();
    domains["regions"][1]["mesher"] = json!("thin_prisms");
    let (ok, result, dir) = mesh("sweptstl", domains, model);
    let _ = std::fs::remove_dir_all(&dir);
    assert!(!ok);
    let message = result["error"]["message"].as_str().unwrap_or_default();
    assert!(
        message.contains("domains.regions, block: thin_prisms needs the bodies of a STEP assembly")
            && message.contains("leave the mesher out"),
        "{result:#}"
    );
}

/// Invariant: `domains` with rotor `zones` in one build is refused by name
/// (the two are not combined yet), not meshed with one of them dropped.
#[test]
fn domains_and_zones_do_not_combine_yet() {
    let (domains, model) = two_boxes();
    let (ok, result, dir) = mesh_settings(
        "withzones",
        json!({
            "domains": domains,
            "zones": {"rotors": [{"name": "rotor", "origin": [0.5, 0.5, 0], "axis": [0, 0, 1],
                                  "profile": [[0.0, 0.2], [0.2, 0.2], [0.2, 0.6], [0.0, 0.6]]}]},
        }),
        model,
    );
    let _ = std::fs::remove_dir_all(&dir);
    assert!(!ok);
    let message = result["error"]["message"].as_str().unwrap_or_default();
    assert!(
        message.contains("domains") && message.contains("zones"),
        "{result:#}"
    );
}
