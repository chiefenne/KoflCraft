//! The epoch planner (stage KE2b, `"case": "stl"` of `motion.build`): the
//! STL moved to an angle of the cycle, and the plan of the epochs. The
//! mesher is `kofl mesh` in the tool layer; here a stand-in gives the
//! generated cylinder of stage KE0 at the height the moved STL has, so
//! the plan runs in a second.

use std::cell::Cell;
use std::collections::BTreeMap;
use std::ffi::OsStr;
use std::fmt::Write as _;

use mesh_engine::motion::{self, EpochMesh, MotionConfig, StlMotion};
use mesh_engine::patches::{PatchDef, PatchMap, PatchRole};
use mesh_engine::{ErrorCode, MeshDirectory};
use serde_json::{Value, json};

type Files = BTreeMap<String, Vec<u8>>;

/// An ASCII STL of facets given as corners, with one patch per facet.
fn stl(facets: &[([[f64; 3]; 3], usize)], names: &[&str]) -> (Vec<u8>, PatchMap) {
    let mut text = String::from("solid test\n");
    for (t, _) in facets {
        text.push_str(" facet normal 0 0 0\n  outer loop\n");
        for p in t {
            let _ = writeln!(text, "   vertex {:?} {:?} {:?}", p[0], p[1], p[2]);
        }
        text.push_str("  endloop\n endfacet\n");
    }
    text.push_str("endsolid test\n");
    let bytes = text.into_bytes();
    let map = PatchMap {
        format: "koflcraft.patch-map".into(),
        format_version: "1.0".into(),
        source_sha256: mesh_engine::settings::source_digest(&bytes).unwrap(),
        facet_count: facets.len(),
        patches: names
            .iter()
            .map(|n| PatchDef {
                name: (*n).into(),
                role: PatchRole::Wall,
                source_name: None,
                periodic: None,
            })
            .collect(),
        facet_patch: facets.iter().map(|(_, p)| *p).collect(),
        resolution: None,
    };
    (bytes, map)
}

/// A prism along x from 0 to `height` over the polygon `ring` (y, z,
/// counter-clockwise seen from +x), the side walls cut at the heights
/// `cuts`: head (patch 0) at x = 0, liner (1), piston (2) at x = height.
fn prism(ring: &[[f64; 2]], height: f64, cuts: &[f64], top: f64) -> (Vec<u8>, PatchMap) {
    let n = ring.len();
    let mut levels = vec![0.0];
    levels.extend_from_slice(cuts);
    levels.push(height);
    let at = |k: usize, x: f64| {
        let s = if x == height { top } else { 1.0 };
        [x, ring[k % n][0] * s, ring[k % n][1] * s]
    };
    let mut facets = Vec::new();
    for k in 1..n - 1 {
        // head faces -x: wound clockwise seen from +x
        facets.push(([at(0, 0.0), at(k + 1, 0.0), at(k, 0.0)], 0));
        facets.push(([at(0, height), at(k, height), at(k + 1, height)], 2));
    }
    for w in levels.windows(2) {
        for k in 0..n {
            let (a, b, c, d) = (at(k, w[0]), at(k + 1, w[0]), at(k + 1, w[1]), at(k, w[1]));
            facets.push(([a, b, c], 1));
            facets.push(([a, c, d], 1));
        }
    }
    stl(&facets, &["head", "liner", "piston"])
}

fn square() -> Vec<[f64; 2]> {
    vec![[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]]
}

/// A piston that moves towards the head (along +x the law is negative).
fn piston_body(amplitude: f64) -> Value {
    json!({"name": "piston", "patches": ["piston"], "axis": [1, 0, 0],
           "motion": {"kind": "harmonic", "amplitude": amplitude}})
}

fn bodies(amplitude: f64) -> Vec<motion::Body> {
    let law: motion::MotionLaw =
        serde_json::from_value(json!({"kind": "harmonic", "amplitude": amplitude})).unwrap();
    vec![motion::Body {
        name: "piston".into(),
        patches: vec!["piston".into()],
        sliding_patches: vec![],
        axis: [-1.0, 0.0, 0.0],
        motion: law,
        check: motion::LawCheck {
            theta: vec![],
            s: vec![],
        },
    }]
}

/// The corners of an ASCII STL.
fn corners(stl: &[u8]) -> Vec<[f64; 3]> {
    std::str::from_utf8(stl)
        .unwrap()
        .lines()
        .filter_map(|l| l.trim().strip_prefix("vertex "))
        .map(|l| {
            let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
            [v[0], v[1], v[2]]
        })
        .collect()
}

/// The volume an ASCII STL bounds.
fn volume(stl: &[u8]) -> f64 {
    corners(stl)
        .chunks(3)
        .map(|t| {
            let (a, b, c) = (t[0], t[1], t[2]);
            (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum()
}

/// Keep rule (SW-18). Invariant (KE2b, the STL of an epoch): the STL
/// moves by the patch lists: a body's facets rigidly, a sliding wall
/// stretched along the axis between its held rims (a corner halfway up the
/// wall moves half as far), a fixed wall not at all; every corner reads
/// back to the number written. Moving the free corners of a sliding wall
/// with the body (or not at all), or writing rounded coordinates, breaks
/// it. No other test moves an STL.
#[test]
fn the_stl_moves_its_body_and_stretches_its_sliding_wall() {
    let (bytes, map) = prism(&square(), 1.0, &[0.5], 1.0);
    let m = StlMotion::new(
        &bytes,
        &map,
        &bodies(0.2),
        &["liner".into()],
        &["head".into()],
    )
    .unwrap();
    let (same, same_map) = m.write(&[0.0]);
    assert_eq!(corners(&same), corners(&bytes));
    assert_eq!(same_map.facet_patch, map.facet_patch);
    let (moved, moved_map) = m.write(&[0.2]);
    assert_ne!(moved_map.source_sha256, map.source_sha256);
    assert_eq!(
        moved_map.source_sha256,
        mesh_engine::settings::source_digest(&moved).unwrap()
    );
    // the piston moves along -x by 0.2, the cut at 0.5 by 0.1, the head stays
    let xs: Vec<f64> = corners(&moved).iter().map(|p| p[0]).collect();
    let mut levels: Vec<f64> = xs.clone();
    levels.sort_by(f64::total_cmp);
    levels.dedup();
    assert_eq!(levels, vec![0.0, 0.4, 0.8]);
    assert!((volume(&moved) - 0.8).abs() < 1e-14, "{}", volume(&moved));
    // across the axis nothing moves
    for (a, b) in corners(&moved).iter().zip(corners(&bytes)) {
        assert_eq!((a[1], a[2]), (b[1], b[2]));
    }
}

/// Keep rule (SW-18). Invariant (KE2b): a sliding wall whose facets do not
/// contain the axis cannot be stretched without leaving its surface, and
/// a patch in two lists or in none is a configuration error. Stretching a
/// slanted wall anyway (the domain then changes shape, and no two meshes
/// of the cycle would bound the same domain) breaks it.
#[test]
fn a_wall_that_would_leave_its_surface_is_refused() {
    // a frustum: the side walls lean, the axis leaves them
    let (bytes, map) = prism(&square(), 1.0, &[], 0.8);
    let error = StlMotion::new(
        &bytes,
        &map,
        &bodies(0.2),
        &["liner".into()],
        &["head".into()],
    )
    .unwrap_err();
    assert_eq!(error.code, ErrorCode::InvalidMotionConfig, "{error}");
    // the rim of the piston lies on the piston and on a wall that cannot slide
    assert!(
        error.message.starts_with("piston at (1.000000,")
            && error.message.contains("hold it apart"),
        "{error}"
    );
    let (bytes, map) = prism(&square(), 1.0, &[], 1.0);
    let error = StlMotion::new(
        &bytes,
        &map,
        &bodies(0.2),
        &["liner".into(), "head".into()],
        &["head".into()],
    )
    .unwrap_err();
    assert!(
        error.message.contains("more than one patch list"),
        "{error}"
    );
    let error = StlMotion::new(&bytes, &map, &bodies(0.2), &[], &["head".into()]).unwrap_err();
    assert!(error.message.contains("none of the patch lists"), "{error}");
}

/// The octagon of the KE0 cylinder's wall is not needed: the stand-in
/// mesher reads only the height of the moved STL.
fn octagon() -> Vec<[f64; 2]> {
    (0..8)
        .map(|k| {
            let a = std::f64::consts::TAU * k as f64 / 8.0;
            [0.043 * a.cos(), 0.043 * a.sin()]
        })
        .collect()
}

thread_local! {
    static BUILT: Cell<usize> = const { Cell::new(0) };
}

/// The KE0 cylinder whose clearance is `height`, as a mesh file.
fn cylinder(height: f64, radial: usize) -> Vec<u8> {
    let tag = BUILT.with(|b| {
        b.set(b.get() + 1);
        b.get()
    });
    let config: MotionConfig = serde_json::from_value(json!({
        "case": "cylinder_piston", "core_cells": 2, "radial_cells": radial, "axial_cells": 4,
        "compression_ratio": 1.0 + 0.086 / height}))
    .unwrap();
    let dir = std::env::temp_dir().join(format!(
        "kofl-plan-{}-{:?}-{tag}",
        std::process::id(),
        std::thread::current().id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();
    motion::build(&config, &d, OsStr::new("b")).unwrap();
    let bytes = std::fs::read(dir.join("b").join("epoch_000.vtkhdf")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    bytes
}

/// Plan `config` (an STL case over the octagon prism of height 0.0396)
/// with the stand-in mesher; `fail` says at which heights it cannot mesh.
fn plan(
    tag: &str,
    config: Value,
    fail: &dyn Fn(f64) -> bool,
) -> Result<(Value, Files), mesh_engine::EngineError> {
    let MotionConfig::Stl(case) = serde_json::from_value(config).unwrap() else {
        panic!("not an stl case");
    };
    let (bytes, map) = prism(&octagon(), 0.0396, &[], 1.0);
    let mut mesher = |m: EpochMesh<'_>| -> Result<(Vec<u8>, Value), String> {
        let height = corners(m.stl).iter().map(|p| p[0]).fold(0.0, f64::max);
        if fail(height) {
            return Err(format!("no mesh at height {height}"));
        }
        // every second mesh another cross-section: meshes that share no cell
        Ok((cylinder(height, 2 + m.index % 2), json!({"height": height})))
    };
    let dir = std::env::temp_dir().join(format!("kofl-plan-{}-{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();
    let mut so_far = Value::Null;
    let result = motion::build_stl(
        &case,
        &bytes,
        &map,
        &mut mesher,
        &d,
        OsStr::new("b"),
        &mut so_far,
    );
    let mut files = Files::new();
    if let Ok(entries) = std::fs::read_dir(dir.join("b")) {
        for entry in entries {
            let entry = entry.unwrap();
            files.insert(
                entry.file_name().into_string().unwrap(),
                std::fs::read(entry.path()).unwrap(),
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    result.map(|report| (report, files))
}

fn check(files: &Files) -> Value {
    motion::check(&mut |name| {
        files
            .get(name)
            .cloned()
            .ok_or_else(|| "no such file".to_string())
    })
    .unwrap()
}

/// The piston of the octagon from a clearance of 39.6 mm to 9.6 mm and
/// back, cells held to half their stored volume.
fn piston_case(placement: &str) -> Value {
    json!({"case": "stl", "geometry": "prism.stl", "bodies": [piston_body(0.03)],
           "sliding_patches": ["liner"], "limits": {"min_volume_ratio": 0.5},
           "plan": {"placement": placement, "step": 5}})
}

fn worst(closure: &Value) -> f64 {
    ["rows", "columns", "moments", "identity"]
        .iter()
        .map(|k| closure[k].as_f64().unwrap())
        .fold(0.0, f64::max)
}

/// Keep rule (SW-18). Invariant (KE2b, `placement` `start`): every epoch
/// starts with a mesh of the STL moved to its start and ends at the last
/// angle of the march where the mesh keeps its limits (the next one
/// breaks a limit), except the last, which ends at the end of the cycle;
/// the events close and the bundle replays; the index holds the plan, and
/// the same configuration with that plan builds the same epochs again.
/// Ending an epoch after a limit broke, a mesh at the wrong height (the
/// events then do not close), or losing the plan from the index breaks it.
#[test]
fn a_plan_ends_each_epoch_where_a_limit_breaks() {
    let (report, files) = plan("start", piston_case("start"), &|_| false).unwrap();
    let epochs = report["plan"]["epochs"].as_array().unwrap();
    assert!(epochs.len() >= 3, "{}", report["plan"]);
    let meshes = report["plan"]["meshes"].as_array().unwrap();
    for (k, e) in epochs.iter().enumerate() {
        assert_eq!(e["rest"], e["start"], "{e}");
        let used = meshes
            .iter()
            .find(|m| m["use"]["epoch"] == json!(k))
            .unwrap();
        let why = used["use"]["ended_by"].as_str().unwrap();
        if k + 1 < epochs.len() {
            assert!(why.starts_with("a limit breaks at theta ="), "{why}");
            assert!(why.contains("volume"), "{why}");
            assert_eq!(epochs[k + 1]["start"], e["end"]);
        } else {
            assert_eq!(why, "the end of the cycle");
            assert_eq!(e["end"], 360.0);
        }
    }
    for e in report["events"].as_array().unwrap() {
        assert!(worst(&e["closure"]) < 1e-11, "{e}");
    }
    assert_eq!(check(&files)["passed"], true);
    let index: Value = serde_json::from_slice(&files["motion.json"]).unwrap();
    let config = &index["generator"]["config"];
    assert_eq!(index["generator"]["case"], "stl");
    assert_eq!(config["fixed_patches"], json!(["head"]));
    let planned = config["plan"]["epochs"].as_array().unwrap();
    assert_eq!(planned.len(), epochs.len());

    // the plan in the index builds the same epochs again
    let (again, _) = plan("again", config.clone(), &|_| false).unwrap();
    assert_eq!(again["plan"]["epochs"], report["plan"]["epochs"]);
    assert_eq!(again["plan"]["meshes_built"], json!(epochs.len()));
}

/// Keep rule (SW-18). Invariant (KE2b, `placement` `both_ways`): a mesh
/// stored ahead of its epoch serves the angles before its rest too, so
/// the plan needs fewer epochs where a mesh lives longer to one side than
/// to the other (here: a cell may grow without end but shrink only to
/// half); every epoch still keeps its limits from its start less the
/// overlap to its end, and the bundle replays. Storing every mesh at its
/// start, or not certifying the angles before the rest, breaks it.
#[test]
fn a_mesh_stored_ahead_serves_both_ways() {
    let (start, _) = plan("both-a", piston_case("start"), &|_| false).unwrap();
    let (both, files) = plan("both-b", piston_case("both_ways"), &|_| false).unwrap();
    let n_start = start["plan"]["epochs"].as_array().unwrap().len();
    let epochs = both["plan"]["epochs"].as_array().unwrap();
    assert!(epochs.len() < n_start, "{} vs {n_start}", epochs.len());
    assert!(
        epochs
            .iter()
            .any(|e| e["rest"].as_f64() > e["start"].as_f64()),
        "{}",
        both["plan"]
    );
    assert_eq!(check(&files)["passed"], true);
}

/// Keep rule (SW-18). Invariant (KE2b): where the mesher cannot mesh the
/// STL at the start of an epoch, the planner ends the epoch before a step
/// earlier and meshes there; the failed attempt is in the plan. Giving up
/// at the first failure, or skipping the failed angle forward (past the
/// end of the old mesh's life), breaks it.
#[test]
fn an_angle_the_mesher_fails_at_moves_the_event_back() {
    let (clean, _) = plan("fail-a", piston_case("start"), &|_| false).unwrap();
    let first_end = clean["plan"]["epochs"][0]["end"].as_f64().unwrap();
    let law = |theta: f64| -0.015 * (1.0 - (theta.to_radians()).cos());
    let bad = 0.0396 + law(first_end);
    let (report, files) =
        plan("fail-b", piston_case("start"), &|h| (h - bad).abs() < 1e-9).unwrap();
    let meshes = report["plan"]["meshes"].as_array().unwrap();
    assert!(
        meshes.iter().any(|m| m.get("failed").is_some()),
        "{}",
        report["plan"]
    );
    let end = report["plan"]["epochs"][0]["end"].as_f64().unwrap();
    assert_eq!(end, first_end - 5.0);
    assert_eq!(check(&files)["passed"], true);
}
