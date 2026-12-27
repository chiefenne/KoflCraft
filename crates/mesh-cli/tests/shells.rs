//! Shells through `kofl mesh` (SHL-01, CORE-10): two plates across a box.

use std::process::Command;

use serde_json::{Value, json};

/// A box from the origin to (2, 1, 1) as one wall, two triangles a side.
fn box_stl() -> String {
    let hi = [2.0, 1.0, 1.0];
    let p = |i: usize| {
        [
            if i & 1 == 0 { 0.0 } else { hi[0] },
            if i & 2 == 0 { 0.0 } else { hi[1] },
            if i & 4 == 0 { 0.0 } else { hi[2] },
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
    let mut s = String::from("solid walls\n");
    for q in quads {
        for t in [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] {
            s += "facet normal 0 0 0\n outer loop\n";
            for v in t {
                let x = p(v);
                s += &format!("  vertex {:.9e} {:.9e} {:.9e}\n", x[0], x[1], x[2]);
            }
            s += " endloop\nendfacet\n";
        }
    }
    s + "endsolid walls\n"
}

/// Invariant (CORE-10): the wall recovery of the scaffold ends on flat
/// walls. Two plates across the box at x = 0.7 and x = 1.4 leave a few
/// wall edges that are not Delaunay in their plane; the halves of a split
/// edge are then not Delaunay either, and splitting alone went on until
/// the point budget (50,000 points, edges of 2e-6). The recovery now flips
/// such an edge in its plane once a point of its own is at a corner, and
/// the box meshes with a handful of recovery points. A change that takes
/// that flip away, or that lets it move the wall, breaks it: the volume is
/// the box to round-off. No other test has a flat wall whose recovery
/// splits edges that are not ties.
#[test]
fn two_plates_across_a_box() {
    let dir = std::env::temp_dir().join(format!("kofl-shells-box-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("box.stl"), box_stl()).unwrap();
    let plate = |x: f64| json!([[x, -1, -1], [x, 2, -1], [x, 2, 2], [x, -1, 2]]);
    let settings = json!({"units": "m", "shells": [
        {"name": "first", "polygon": plate(0.7)},
        {"name": "second", "polygon": plate(1.4)},
    ]});
    std::fs::write(dir.join("settings.json"), settings.to_string()).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(&dir)
        .args(["mesh", "box.stl", "out", "--settings", "settings.json"])
        .output()
        .unwrap();
    let text =
        String::from_utf8_lossy(&out.stdout).to_string() + &String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{text}");
    let evidence: Value =
        serde_json::from_slice(&std::fs::read(dir.join("out/mesh-evidence.json")).unwrap())
            .unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let s = &evidence["summary"];
    assert_eq!(s["inverted_faces"], 0, "{s}");
    assert_eq!(s["tangled_cells"], 0, "{s}");
    let volume = s["total_volume"].as_f64().unwrap();
    assert!((volume - 2.0).abs() < 1e-9, "{volume}");
    let area = |name: &str| {
        s["patches"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == name)
            .unwrap_or_else(|| panic!("no patch {name}: {s}"))["area"]
            .as_f64()
            .unwrap()
    };
    for name in ["first", "first_back", "second", "second_back"] {
        assert!((area(name) - 1.0).abs() < 1e-9, "{name}: {}", area(name));
    }
}
