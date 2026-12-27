//! `kofl heal` and the check before `kofl mesh` (BS-35, HEAL-13 to
//! HEAL-15), on the made-up broken boxes. Keep rule (SW-18): the repairs
//! are tested in `mesh-features`; here the files around them are: patches
//! or roles lost by a repair, a broken surface meshed without a word, a
//! sound one changed, or a result that claims more than the written file
//! holds fails here and nowhere else.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::{Value, json};

fn kofl(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kofl"))
        .args(args)
        .env_remove("KOFL_JOURNAL")
        .output()
        .unwrap()
}

fn fixture(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../mesh-features/fixtures/heal")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

fn work(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("kofl-heal-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn ok(args: &[&str]) -> Value {
    let o = kofl(args);
    assert!(
        o.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    serde_json::from_slice(&o.stdout).unwrap()
}

fn error(args: &[&str]) -> Value {
    let o = kofl(args);
    assert!(!o.status.success(), "{args:?} went through");
    let text = String::from_utf8_lossy(&o.stderr);
    let line = text.lines().rfind(|l| l.starts_with('{')).unwrap();
    serde_json::from_str::<Value>(line).unwrap()["error"].clone()
}

fn codes(v: &Value) -> Vec<&str> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|k| k["code"].as_str().unwrap())
        .collect()
}

/// The STL of a unit box with named sides (inlet, outlet, wall), each of
/// its first `apart` triangles pushed off its neighbours by 1e-7.
fn named_box(apart: usize) -> String {
    let c = |i: usize| [(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64];
    let sides = [
        ("inlet", [[0, 4, 6], [0, 6, 2]]),
        ("outlet", [[1, 3, 7], [1, 7, 5]]),
        ("wall", [[0, 1, 5], [0, 5, 4]]),
        ("wall", [[2, 6, 7], [2, 7, 3]]),
        ("wall", [[0, 2, 3], [0, 3, 1]]),
        ("wall", [[4, 5, 7], [4, 7, 6]]),
    ];
    let mut out = String::new();
    let mut n = 0;
    for name in ["inlet", "outlet", "wall"] {
        out += &format!("solid {name}\n");
        for (_, tris) in sides.iter().filter(|s| s.0 == name) {
            for t in tris {
                out += "facet normal 0 0 0\nouter loop\n";
                for (k, &v) in t.iter().enumerate() {
                    let mut p = c(v);
                    if n < apart && k == 0 {
                        p[2] += 1e-7;
                    }
                    out += &format!("vertex {:?} {:?} {:?}\n", p[0], p[1], p[2]);
                }
                out += "endloop\nendfacet\n";
                n += 1;
            }
        }
        out += &format!("endsolid {name}\n");
    }
    out
}

#[test]
fn the_check_lists_everything_and_says_whether_the_mesher_takes_it() {
    let r = ok(&["heal", &fixture("box-with-fin.stl")]);
    assert_eq!(codes(&r["kinds"]), ["HEAL08", "HEAL09", "HEAL10"]);
    assert_eq!(r["mesher_takes_it"], false);
    let fin = &r["items"][2];
    assert_eq!(fin["repair"], json!({"repair": "remove_fin"}));
    assert_eq!(fin["choices"].as_array().unwrap().len(), 2);
    let sound = ok(&["heal", &fixture("box-with-almost-flat-top.stl")]);
    assert_eq!(sound["mesher_takes_it"], true);
    assert_eq!(sound["items"], json!([]));
}

#[test]
fn a_repair_writes_a_file_the_mesher_takes_and_keeps_the_patches() {
    let dir = work("repair");
    let at = |n: &str| dir.join(n).to_string_lossy().into_owned();
    std::fs::write(dir.join("box.stl"), named_box(3)).unwrap();
    assert_eq!(ok(&["heal", &at("box.stl")])["mesher_takes_it"], false);
    for out in ["healed.vtkhdf", "healed.stl"] {
        let r = ok(&["heal", &at("box.stl"), &at(out)]);
        assert_eq!(r["mesher_takes_it"], true, "{out}: {r}");
        assert_eq!(r["repairs"][0]["repair"]["repair"], "weld");
        assert_eq!(r["left"]["items"], json!([]));
        std::fs::write(
            dir.join("ask.json"),
            json!({"surface": at(out), "output": at(&format!("{out}.json"))}).to_string(),
        )
        .unwrap();
        let map = ok(&["call", "patch.init", "--input", &at("ask.json")]);
        assert_eq!(map["status"], "finished", "{map}");
        let map: Value =
            serde_json::from_slice(&std::fs::read(at(&format!("{out}.json"))).unwrap()).unwrap();
        let mut roles: Vec<_> = map["patches"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| (p["name"].as_str().unwrap(), p["role"].as_str().unwrap()))
            .collect();
        roles.sort_unstable();
        assert_eq!(
            roles,
            [("inlet", "inlet"), ("outlet", "outlet"), ("wall", "wall")]
        );
    }
    // the input is as it was, and an output is never overwritten
    assert_eq!(
        std::fs::read_to_string(dir.join("box.stl")).unwrap(),
        named_box(3)
    );
    assert_eq!(
        error(&["heal", &at("box.stl"), &at("healed.stl")])["code"],
        "io_error"
    );
    // a second repair goes on in the log of the first and does nothing new
    let again = ok(&["heal", &at("healed.vtkhdf"), &at("again.vtkhdf"), "--all"]);
    assert_eq!(again["repairs"], json!([]));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_flat_hole_becomes_an_opening_without_a_role() {
    let dir = work("opening");
    let at = |n: &str| dir.join(n).to_string_lossy().into_owned();
    let r = ok(&["heal", &fixture("box-with-hole.stl"), &at("safe.vtkhdf")]);
    assert_eq!(r["mesher_takes_it"], false, "a hole is not filled unasked");
    let r = ok(&[
        "heal",
        &fixture("box-with-hole.stl"),
        &at("all.stl"),
        "--all",
    ]);
    assert_eq!(r["mesher_takes_it"], true);
    let stl = std::fs::read_to_string(dir.join("all.stl")).unwrap();
    assert_eq!(stl.matches("solid opening\n").count(), 2); // and endsolid
    // the same hole filled as wall, by its number
    std::fs::write(
        dir.join("ask.json"),
        json!({"surface": fixture("box-with-hole.stl"), "output": at("wall.stl"), "items": [1],
               "repair": {"repair": "fill_hole", "fill": "smooth"}})
        .to_string(),
    )
    .unwrap();
    let r = ok(&["call", "heal.repair", "--input", &at("ask.json")]);
    assert_eq!(r["result"]["mesher_takes_it"], true, "{r}");
    assert!(
        !std::fs::read_to_string(dir.join("wall.stl"))
            .unwrap()
            .contains("opening")
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_mesher_heals_what_is_safe_and_lists_what_is_not() {
    let dir = work("mesh");
    let at = |n: &str| dir.join(n).to_string_lossy().into_owned();
    std::fs::write(dir.join("box.stl"), named_box(3)).unwrap();
    std::fs::write(dir.join("sound.stl"), named_box(0)).unwrap();
    let size = ["--max-size", "0.3"];
    let healed = ok(&["mesh", &at("box.stl"), &at("healed"), size[0], size[1]]);
    assert_eq!(healed["healed"]["repairs"][0]["repair"]["repair"], "weld");
    assert!(dir.join("healed/healed.vtkhdf").exists());
    let v = healed["report"]["volume"].as_f64().unwrap();
    assert!((v - 1.0).abs() < 1e-3, "{v}");
    // a sound surface is meshed as it is, without a word about repairs
    let sound = ok(&["mesh", &at("sound.stl"), &at("sound"), size[0], size[1]]);
    assert!(sound["healed"].is_null() && sound["surface_note"].is_null());
    assert!(!dir.join("sound/healed.vtkhdf").exists());

    // several faults at once: all of them in one answer, nothing written
    let e = error(&["mesh", &fixture("box-with-fin.stl"), &at("fin")]);
    assert_eq!(e["code"], "broken_surface");
    let message = e["message"].as_str().unwrap();
    for part in ["HEAL08", "HEAL09", "HEAL10", "--all"] {
        assert!(message.contains(part), "{message}");
    }
    assert!(!dir.join("fin").exists());
    // two shells are no broken surface --all could mend
    let e = error(&["mesh", &fixture("box-with-wrong-cavity.stl"), &at("cavity")]);
    assert!(
        e["message"].as_str().unwrap().contains("one closed shell"),
        "{e}"
    );
    std::fs::remove_dir_all(&dir).unwrap();
}
