//! Rotor and stator cell zones in one mesh (MD-01, MD-02, MD-05, MD-14,
//! FC-12): a closed cylinder tank whose liquid level is split at the rotor
//! column, meshed by `kofl mesh` with `zones` in the settings.

use std::f64::consts::TAU;
use std::process::Command;

use serde_json::{Value, json};

const R: f64 = 0.125;
const H: f64 = 0.25;
const RC: f64 = 0.04;

/// A cylinder tank: `vessel_wall` (side and bottom), and the liquid level
/// as `surface_rotor_symmetry` (r < RC) and `surface_symmetry`.
fn tank_stl() -> String {
    let n = 96;
    let ring = |r: f64, z: f64| -> Vec<[f64; 3]> {
        (0..n)
            .map(|k| {
                let a = TAU * k as f64 / n as f64;
                [r * a.cos(), r * a.sin(), z]
            })
            .collect()
    };
    let mut solids: Vec<(&str, Vec<[[f64; 3]; 3]>)> = vec![
        ("vessel_wall", Vec::new()),
        ("surface_rotor_symmetry", Vec::new()),
        ("surface_symmetry", Vec::new()),
    ];
    let band = |out: &mut Vec<[[f64; 3]; 3]>, a: &[[f64; 3]], b: &[[f64; 3]], flip: bool| {
        for k in 0..n {
            let k1 = (k + 1) % n;
            let (t1, t2) = ([a[k], a[k1], b[k1]], [a[k], b[k1], b[k]]);
            for t in [t1, t2] {
                out.push(if flip { [t[0], t[2], t[1]] } else { t });
            }
        }
    };
    // side wall, outward
    for j in 0..12 {
        let (lo, hi) = (
            ring(R, H * j as f64 / 12.0),
            ring(R, H * (j + 1) as f64 / 12.0),
        );
        band(&mut solids[0].1, &lo, &hi, false);
    }
    // bottom (-z) and the level (+z), in rings
    let bottom: Vec<Vec<[f64; 3]>> = (1..=8).map(|i| ring(R * i as f64 / 8.0, 0.0)).collect();
    for k in 0..n {
        solids[0]
            .1
            .push([[0.0, 0.0, 0.0], bottom[0][(k + 1) % n], bottom[0][k]]);
    }
    for i in 0..7 {
        band(&mut solids[0].1, &bottom[i], &bottom[i + 1], false);
    }
    let inner: Vec<Vec<[f64; 3]>> = (1..=3).map(|i| ring(RC * i as f64 / 3.0, H)).collect();
    for k in 0..n {
        solids[1]
            .1
            .push([[0.0, 0.0, H], inner[0][k], inner[0][(k + 1) % n]]);
    }
    for i in 0..2 {
        band(&mut solids[1].1, &inner[i], &inner[i + 1], true);
    }
    let mut outer = vec![inner[2].clone()];
    outer.extend((1..=6).map(|i| ring(RC + (R - RC) * i as f64 / 6.0, H)));
    for i in 0..6 {
        band(&mut solids[2].1, &outer[i], &outer[i + 1], true);
    }
    let mut s = String::new();
    for (name, tris) in &solids {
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

/// The rotor: a disc-shaped zone with a column up to the liquid level.
fn profile() -> Value {
    json!([[0.0, 0.06], [0.07, 0.06], [0.07, 0.12], [RC, 0.12], [RC, H]])
}

fn mesh(name: &str, zones: Value) -> (bool, Value, std::path::PathBuf) {
    mesh_stl(name, zones, tank_stl())
}

fn mesh_stl(name: &str, zones: Value, stl: String) -> (bool, Value, std::path::PathBuf) {
    mesh_layers(name, zones, stl, None)
}

/// As `mesh_stl`, with the wall layers of the settings (`None`: the default).
fn mesh_layers(
    name: &str,
    zones: Value,
    stl: String,
    layers: Option<Value>,
) -> (bool, Value, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("kofl-zones-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("tank.stl"), stl).unwrap();
    let mut settings = json!({
        "units": "m",
        "zones": zones,
        "advanced": {"max_relative_geometry_error": 0.01},
    });
    if let Some(layers) = layers {
        settings["layers"] = layers;
    }
    std::fs::write(dir.join("settings.json"), settings.to_string()).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(&dir)
        .args(["mesh", "tank.stl", "out", "--settings", "settings.json"])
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

/// Invariant (MD-14): every cell is in exactly one of the zones `rotor`
/// and `stator`, the zone volumes add up to the fluid and the rotor holds
/// the volume of its profile (to the faceting of the interface), and with
/// `interface: internal` the interface is welded into interior faces: no
/// interface patch is left, the two sides matched face by face (equal
/// areas) and the hand-off has no inverted face. A change that loses the
/// weld, swaps the zones or drops cells breaks it; no other test meshes
/// zones.
#[test]
fn rotor_and_stator_zones_with_a_welded_interface() {
    let (ok, result, dir) = mesh(
        "internal",
        json!({"rotors": [{"name": "rotor", "origin": [0, 0, 0], "axis": [0, 0, 1], "profile": profile()}]}),
    );
    assert!(ok, "{result:#}");
    let report = read(dir.join("out/report.json"));
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let i = &report["zones"]["interface"];
    assert_eq!(i["mode"], "internal");
    assert!(
        i["relative_area_difference"].as_f64().unwrap() < 1e-9,
        "{i}"
    );
    assert!(i["welded_points"].as_u64().unwrap() > 100, "{i}");
    assert!(
        i["frame_flux"]["mean_ratio"].as_f64().unwrap() < 0.01,
        "{i}"
    );
    let s = &evidence["summary"];
    assert_eq!(s["inverted_faces"], 0, "{s}");
    assert_eq!(s["tangled_cells"], 0, "{s}");
    let zones = s["zones"].as_array().unwrap();
    assert_eq!(zones.len(), 2);
    assert_eq!(zones[0]["name"], "stator");
    assert_eq!(zones[1]["name"], "rotor");
    let rotor = zones[1]["volume"].as_f64().unwrap();
    let total = s["total_volume"].as_f64().unwrap();
    let pi = std::f64::consts::PI;
    let exact = pi * 0.07 * 0.07 * 0.06 + pi * RC * RC * (H - 0.12);
    assert!(
        (rotor / exact - 1.0).abs() < 0.03,
        "rotor {rotor} vs {exact}"
    );
    let sum: f64 = zones.iter().map(|z| z["volume"].as_f64().unwrap()).sum();
    assert!((sum / total - 1.0).abs() < 1e-12);
    assert!(
        s["patches"]
            .as_array()
            .unwrap()
            .iter()
            .all(|p| p["role"] != "interface"),
        "{s}"
    );
}

/// Invariant: with `interface: patches` the interface stays two coincident
/// patches of role `interface`, `rotor_to_stator` on the rotor cells and
/// `stator_to_rotor` on the stator cells, of equal area (a sliding mesh
/// imprints them). A change that welds them or names them otherwise breaks
/// it.
#[test]
fn sliding_interface_as_two_patches() {
    let (ok, result, dir) = mesh(
        "patches",
        json!({"rotors": [{"name": "rotor", "origin": [0, 0, 0], "axis": [0, 0, 1], "profile": profile()}],
               "interface": "patches"}),
    );
    assert!(ok, "{result:#}");
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let patches = evidence["summary"]["patches"].as_array().unwrap();
    let area = |n: &str| {
        let p = patches.iter().find(|p| p["name"] == n).unwrap();
        assert_eq!(p["role"], "interface");
        p["area"].as_f64().unwrap()
    };
    let (a, b) = (area("rotor_to_stator"), area("stator_to_rotor"));
    assert!((a / b - 1.0).abs() < 1e-9, "{a} {b}");
}

/// Invariant: a profile end off the axis that meets the boundary where the
/// STL has no patch edge is refused with the remedy (split the patch), not
/// meshed with a gap. Dropping the rim check breaks it.
#[test]
fn an_open_end_needs_a_patch_edge() {
    let (ok, result, dir) = mesh(
        "noedge",
        json!({"rotors": [{"name": "rotor", "origin": [0, 0, 0], "axis": [0, 0, 1],
                           "profile": [[0.0, 0.06], [0.07, 0.06], [0.07, 0.12], [0.03, 0.12], [0.03, H]]}]}),
    );
    let _ = std::fs::remove_dir_all(&dir);
    assert!(!ok);
    let message = result["error"]["message"].as_str().unwrap_or_default();
    assert!(message.contains("split the boundary patch"), "{result:#}");
}

/// Shaft radius, the shaft's lower end and the top of the rotor zone in the
/// tank with a shaft.
const RS: f64 = 0.01;
const ZS: f64 = 0.09;
const ZT: f64 = 0.12;

/// A cylinder tank with a shaft on the axis from z = ZS up through the
/// liquid level: `vessel_wall`, `shaft_wall` (its side up to ZT and its end),
/// `shaft_upper_wall` (its side above ZT) and the level `surface_symmetry`
/// (an annulus round the shaft).
fn shaft_tank_stl() -> String {
    let n = 96;
    let ring = |r: f64, z: f64| -> Vec<[f64; 3]> {
        (0..n)
            .map(|k| {
                let a = TAU * k as f64 / n as f64;
                [r * a.cos(), r * a.sin(), z]
            })
            .collect()
    };
    let band = |out: &mut Vec<[[f64; 3]; 3]>, a: &[[f64; 3]], b: &[[f64; 3]], flip: bool| {
        for k in 0..n {
            let k1 = (k + 1) % n;
            for t in [[a[k], a[k1], b[k1]], [a[k], b[k1], b[k]]] {
                out.push(if flip { [t[0], t[2], t[1]] } else { t });
            }
        }
    };
    let (mut vessel, mut shaft, mut upper, mut level) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for j in 0..12 {
        let (lo, hi) = (
            ring(R, H * j as f64 / 12.0),
            ring(R, H * (j + 1) as f64 / 12.0),
        );
        band(&mut vessel, &lo, &hi, false);
    }
    let bottom: Vec<Vec<[f64; 3]>> = (1..=8).map(|i| ring(R * i as f64 / 8.0, 0.0)).collect();
    for k in 0..n {
        vessel.push([[0.0, 0.0, 0.0], bottom[0][(k + 1) % n], bottom[0][k]]);
    }
    for i in 0..7 {
        band(&mut vessel, &bottom[i], &bottom[i + 1], false);
    }
    // the shaft's end faces +z (out of the fluid, into the shaft)
    let end = ring(RS, ZS);
    for k in 0..n {
        shaft.push([[0.0, 0.0, ZS], end[k], end[(k + 1) % n]]);
    }
    // its side faces the axis; the rings include z = ZT, the patch edge
    let zs: Vec<f64> = [ZS, 0.5 * (ZS + ZT), ZT]
        .into_iter()
        .chain((1..=8).map(|i| ZT + (H - ZT) * i as f64 / 8.0))
        .collect();
    for w in zs.windows(2) {
        let out = if w[1] <= ZT + 1e-12 {
            &mut shaft
        } else {
            &mut upper
        };
        band(out, &ring(RS, w[0]), &ring(RS, w[1]), true);
    }
    let rings: Vec<Vec<[f64; 3]>> = (0..=7)
        .map(|i| ring(RS + (R - RS) * i as f64 / 7.0, H))
        .collect();
    for i in 0..7 {
        band(&mut level, &rings[i], &rings[i + 1], true);
    }
    let mut s = String::new();
    for (name, tris) in [
        ("vessel_wall", &vessel),
        ("shaft_wall", &shaft),
        ("shaft_upper_wall", &upper),
        ("surface_symmetry", &level),
    ] {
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

/// Invariant: a rotor profile closed on the axis whose top is crossed by a
/// shaft is meshed with the interface stopped at the shaft, where the STL
/// splits the shaft wall (the profile end moves out to that patch edge):
/// two zones, a welded interface of equal sides, the rotor volume of the
/// profile less the shaft in it. Without the move the interface disc runs
/// through the solid shaft and the build fails; no other test has a wall
/// crossing the interface.
#[test]
fn a_shaft_through_the_top_of_the_rotor() {
    // layers thin enough for the 10 mm shaft: the default stack collides
    // with itself round it on some platforms
    let (ok, result, dir) = mesh_layers(
        "shaft",
        json!({"rotors": [{"name": "rotor", "origin": [0, 0, 0], "axis": [0, 0, 1],
                           "profile": [[0.0, 0.06], [0.07, 0.06], [0.07, ZT], [0.0, ZT]]}]}),
        shaft_tank_stl(),
        Some(json!({"count": 3, "first_height": 0.0002, "growth": 1.2})),
    );
    assert!(ok, "{result:#}");
    let report = read(dir.join("out/report.json"));
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let i = &report["zones"]["interface"];
    assert!(
        i["relative_area_difference"].as_f64().unwrap() < 1e-9,
        "{i}"
    );
    let s = &evidence["summary"];
    assert_eq!(s["inverted_faces"], 0, "{s}");
    assert_eq!(s["tangled_cells"], 0, "{s}");
    let zones = s["zones"].as_array().unwrap();
    let rotor = zones[1]["volume"].as_f64().unwrap();
    let pi = std::f64::consts::PI;
    let exact = pi * 0.07 * 0.07 * 0.06 - pi * RS * RS * (ZT - ZS);
    assert!(
        (rotor / exact - 1.0).abs() < 0.03,
        "rotor {rotor} vs {exact}"
    );
}
