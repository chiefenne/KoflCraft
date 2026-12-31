//! Layers along the flow at the inlets and outlets, set for each of them
//! (`layers.openings`).

use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::process::Command;

/// A bar of 6 x 1 x 1 along x, each side a solid of its own; the names of
/// the ends give their roles.
fn work(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("kofl-openings-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let p = |i: usize| {
        let of = |bit: usize| ((i >> bit) & 1) as f64;
        [6.0 * of(0), of(1), of(2)]
    };
    let mut s = String::new();
    for (name, [a, b, c, d]) in [
        ("inlet", [0, 4, 6, 2]),
        ("outlet", [1, 3, 7, 5]),
        ("wall_front", [0, 1, 5, 4]),
        ("wall_back", [2, 6, 7, 3]),
        ("wall_floor", [0, 2, 3, 1]),
        ("wall_roof", [4, 5, 7, 6]),
    ] {
        s += &format!("solid {name}\n");
        for t in [[a, b, c], [a, c, d]] {
            s += "facet normal 0 0 0\nouter loop\n";
            for i in t {
                let [x, y, z] = p(i);
                s += &format!("vertex {x} {y} {z}\n");
            }
            s += "endloop\nendfacet\n";
        }
        s += &format!("endsolid {name}\n");
    }
    std::fs::write(dir.join("bar.stl"), s).unwrap();
    dir
}

/// Mesh the bar with settings: the result, or the message of the refusal.
fn mesh(dir: &Path, name: &str, settings: Value) -> Result<Value, String> {
    let file = format!("{name}.json");
    std::fs::write(dir.join(&file), settings.to_string()).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(dir)
        .env_remove("KOFL_JOURNAL")
        .args(["mesh", "bar.stl", name, "--settings", &file])
        .output()
        .unwrap();
    if out.status.success() {
        Ok(serde_json::from_slice(&out.stdout).unwrap())
    } else {
        let e: Value = serde_json::from_slice(&out.stderr).unwrap();
        Err(e["error"]["message"].as_str().unwrap().to_string())
    }
}

fn slab<'a>(result: &'a Value, name: &str) -> &'a Value {
    let slabs = result["report"]["opening_slabs"]["slabs"]
        .as_array()
        .unwrap();
    slabs.iter().find(|s| s["name"] == name).unwrap()
}

/// Keep rule. Invariant: each opening gets the layers that are set for it,
/// a key left out is the one for all openings, the first layer lies at the
/// polyhedra and they grow towards the opening, and the settings.json of
/// the build makes the same mesh again. Breaks when an opening takes the
/// values of another one or the growth turns round.
#[test]
fn each_opening_gets_the_layers_set_for_it() {
    let dir = work("each");
    let r = mesh(
        &dir,
        "out",
        json!({"layers": {"openings": {"count": 2, "growth": 1.5, "patches": {
            "outlet": {"count": 3, "first_height": 0.1},
        }}}}),
    )
    .unwrap();
    let of = |s: &Value, key: &str| s[key].as_f64().unwrap();
    let outlet = slab(&r, "outlet");
    assert_eq!(outlet["layers"], 3);
    assert!((of(outlet, "first_height") - 0.1).abs() < 1e-12);
    assert!((of(outlet, "last_height") - 0.225).abs() < 1e-12);
    let inlet = slab(&r, "inlet");
    assert_eq!(inlet["layers"], 2);
    // "cell": the size of the cells at the opening
    assert_eq!(of(inlet, "first_height"), of(inlet, "opening_edge"));
    assert_eq!(of(inlet, "last_height"), 1.5 * of(inlet, "first_height"));

    let settings = std::fs::read(dir.join("out/settings.json")).unwrap();
    let again = mesh(&dir, "again", serde_json::from_slice(&settings).unwrap()).unwrap();
    let file = |d: &str| std::fs::read(dir.join(d).join("foehncraft.vtkhdf")).unwrap();
    assert!(file("out") == file("again"));
    assert_eq!(again["settings"]["blake3"], r["settings"]["blake3"]);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Keep rule. Invariant: layers that are asked for and have no room are
/// refused, never thinned or left out in silence, and the values the
/// message gives build. Breaks when a slab is dropped again as in settings
/// of version 2, or when the message promises what does not fit.
#[test]
fn layers_without_room_are_refused_with_values_that_fit() {
    let dir = work("room");
    let with =
        |count: usize| json!({"layers": {"openings": {"patches": {"inlet": {"count": count}}}}});
    let e = mesh(&dir, "many", with(12)).unwrap_err();
    assert!(e.contains("inlet has no room for 12 layers"), "{e}");
    let after = |key: &str| {
        let (_, rest) = e.split_once(key).unwrap();
        rest.split([',', ' ', ';']).next().unwrap().to_string()
    };
    let count: usize = after("what fits: count ").parse().unwrap();
    assert!((1..12).contains(&count), "{e}");
    let r = mesh(&dir, "fewer", with(count)).unwrap();
    assert_eq!(slab(&r, "inlet")["layers"], count);
    let first: f64 = after("or first_height ").parse().unwrap();
    let thin = json!({"layers": {"openings": {"patches": {
        "inlet": {"count": 12, "first_height": first}}}}});
    let r = mesh(&dir, "thinner", thin).unwrap();
    assert_eq!(slab(&r, "inlet")["layers"], 12);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Keep rule. Invariant: each cell at an opening continues as one column of
/// layer cells, not one per triangle of its cut. Breaks when the faces of a
/// cell are extruded one by one again (then 77 columns per square edge
/// length here, not 15; the bar's end is 1 x 1).
#[test]
fn each_cell_at_an_opening_continues_as_one_column() {
    let dir = work("columns");
    let r = mesh(
        &dir,
        "out",
        json!({"layers": {"openings": {"count": 2, "first_height": 0.1}}}),
    )
    .unwrap();
    for name in ["inlet", "outlet"] {
        let s = slab(&r, name);
        let of = |key: &str| s[key].as_f64().unwrap();
        assert_eq!(of("cells"), 2.0 * of("columns"));
        assert!(of("columns") * of("opening_edge").powi(2) < 25.0, "{s}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
