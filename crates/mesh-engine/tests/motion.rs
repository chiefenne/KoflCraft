//! The motion bundle (requirements section 16a, `docs/motion-bundle.md`):
//! `motion::build` writes it, `motion::check` replays it from the files.

use std::collections::BTreeMap;
use std::ffi::OsStr;

use mesh_engine::motion::{self, MotionConfig, TransferOptions};
use mesh_engine::{ErrorCode, MeshDirectory, file_digest};
use mesh_io::motion::{Transfer, read_epoch, read_transfer, write_transfer};
use serde_json::{Value, json};

type Files = BTreeMap<String, Vec<u8>>;

/// Build `config` and return the report of the build and every file.
fn build(tag: &str, config: Value) -> (Value, Files) {
    let config: MotionConfig = serde_json::from_value(config).unwrap();
    let dir = std::env::temp_dir().join(format!("kofl-motion-{}-{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();
    let report = motion::build(&config, &d, OsStr::new("b")).unwrap();
    let mut files = Files::new();
    for entry in std::fs::read_dir(dir.join("b")).unwrap() {
        let entry = entry.unwrap();
        files.insert(
            entry.file_name().into_string().unwrap(),
            std::fs::read(entry.path()).unwrap(),
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
    (report, files)
}

fn check(files: &Files) -> Result<Value, mesh_engine::EngineError> {
    motion::check(&mut |name| {
        files
            .get(name)
            .cloned()
            .ok_or_else(|| "no such file".to_string())
    })
}

fn index(files: &Files) -> Value {
    serde_json::from_slice(&files["motion.json"]).unwrap()
}

fn set_index(files: &mut Files, index: &Value) {
    files.insert("motion.json".into(), serde_json::to_vec(index).unwrap());
}

fn cylinder_layers() -> Value {
    json!({"case": "cylinder_piston", "core_cells": 2, "radial_cells": 2,
           "layers": {"spacing": 0.006}})
}

fn valve_layers() -> Value {
    json!({"case": "valve_in_pipe", "core_cells": 2, "radial_cells": [1, 2, 1, 2],
           "port_cells": 3, "side_cells": 1, "below_cells": 4,
           "layers": {"spacing": 0.0015}})
}

/// Keep rule (SW-18). Invariant (MOT-01, MOT-04, MOT-11): a bundle of
/// either case, with one mesh or with layer events, replays from its files
/// with every check passed, and the replay computes the numbers the build
/// wrote. A weight that is not exact on a patch, a certificate row or an
/// expected volume computed on other geometry than the files hold, or a
/// file the index does not name, breaks it. No other test reads a bundle
/// back.
#[test]
fn bundles_replay_from_their_files() {
    let cases = [
        (
            "c1",
            json!({"case": "cylinder_piston", "core_cells": 2, "radial_cells": 2, "axial_cells": 3}),
            1,
        ),
        ("c2", cylinder_layers(), 0),
        (
            "v1",
            json!({"case": "valve_in_pipe", "core_cells": 2, "radial_cells": [1, 2, 1, 2],
                      "port_cells": 3, "gap_cells": 2, "side_cells": 1, "below_cells": 4}),
            1,
        ),
        ("v2", valve_layers(), 0),
    ];
    for (tag, config, single) in cases {
        let (built, files) = build(tag, config);
        let epochs = built["epochs"].as_array().unwrap().len();
        let events = built["events"].as_array().unwrap().len();
        if single == 1 {
            assert_eq!((epochs, events), (1, 0), "{tag}");
        } else {
            assert!(epochs > 2 && events == epochs, "{tag}: {epochs} {events}");
        }
        // the files: every epoch and transfer, the index and the evidence
        assert_eq!(files.len(), epochs + events + 2, "{tag}");
        let report = check(&files).unwrap();
        assert_eq!(report["passed"], true, "{tag}: {}", report["failures"]);
        assert_eq!(
            report["expected_volumes"]["largest_relative_difference"],
            0.0
        );
        for epoch in report["epochs"].as_array().unwrap() {
            let d = &epoch["certificate"]["largest_difference"];
            assert_eq!(d["domain_volume"], 0.0, "{tag}");
            assert_eq!(d["min_volume_ratio"], 0.0, "{tag}");
        }
        let index = index(&files);
        // the first mesh rests where the cycle starts, before its start it is certified too
        assert_eq!(index["epochs"][0]["valid_from"], -2.0);
        assert_eq!(index["epochs"][0]["rest"], 0.0);
        assert_eq!(
            index["bodies"][0]["check"]["theta"]
                .as_array()
                .unwrap()
                .len(),
            13
        );
    }
}

/// Keep rule (SW-18). Invariant (MOT-10): the domain volume of the
/// cylinder at any angle is the area of the polygon the grid puts in
/// place of the bore circle times the distance from the head to the
/// piston of the crank-slider, to round-off: the nodes follow the piston
/// exactly. A weight that is not linear along the axis, a node the snap
/// to the extrusion misses, or a wrong sign of the axis breaks it; the
/// replay test would not notice, since build and check share the rule.
#[test]
fn the_cylinder_volume_follows_the_crank() {
    let (_, files) = build(
        "volume",
        json!({"case": "cylinder_piston", "bore": 0.08, "stroke": 0.09, "rod": 0.15,
               "compression_ratio": 11.0, "core_cells": 3, "radial_cells": 2, "axial_cells": 4}),
    );
    let index = index(&files);
    let n = 12.0f64; // cells around: 4 core_cells
    let area = 0.5 * n * 0.04 * 0.04 * (std::f64::consts::TAU / n).sin();
    let (r, rod, clearance) = (0.045f64, 0.15f64, 0.09 / 10.0);
    let rows = &index["certificate"]["epochs"][0];
    let thetas = rows["theta"].as_array().unwrap();
    assert!(thetas.len() > 70);
    for (theta, volume) in thetas.iter().zip(rows["domain_volume"].as_array().unwrap()) {
        let phi = theta.as_f64().unwrap().to_radians();
        let down = r + rod - r * phi.cos() - (rod * rod - (r * phi.sin()).powi(2)).sqrt();
        let want = area * (clearance + down);
        let got = volume.as_f64().unwrap();
        assert!((got / want - 1.0).abs() < 1e-12, "{theta}: {got} {want}");
    }
    // the piston is nearest to the head at top dead centre: the clearance height
    let nearest = rows["min_clearance"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .fold(f64::INFINITY, f64::min);
    assert!((nearest - clearance).abs() < 1e-15, "{nearest}");
}

/// Keep rule (SW-18). Invariant (MOT-24): with a crankshaft and a pin
/// offset the cylinder's volume still follows the crank-slider in closed
/// form, the crank angle counts from true top dead centre (the smallest
/// volume is at 0, where the piston is the clearance height from the
/// head), and the compression ratio is that of the true travel, a little
/// more than the stroke. The index holds the input as written and the
/// law of the format: one offset, pin less crank, and the angle where the
/// crank is parallel to the axis. A clearance taken at the parallel crank
/// or from the stroke, or the offsets added, breaks it.
#[test]
fn the_cylinder_with_offsets_counts_from_true_top_dead_centre() {
    let (_, files) = build(
        "offsets",
        json!({"case": "cylinder_piston", "bore": 0.08, "stroke": 0.09, "rod": 0.15,
               "pin_offset": 0.004, "crank_offset": -0.009,
               "compression_ratio": 11.0, "core_cells": 3, "radial_cells": 2, "axial_cells": 4}),
    );
    let index = index(&files);
    let law = &index["bodies"][0]["motion"];
    assert_eq!(law["pin_offset"], 0.013);
    let shift = (0.013f64 / 0.195).asin();
    assert!(
        (law["tdc"].as_f64().unwrap() + shift.to_degrees()).abs() < 1e-12,
        "{law}"
    );
    let config = &index["generator"]["config"]["motion"];
    assert_eq!(
        (&config["crank_offset"], &config["tdc"]),
        (&json!(-0.009), &json!(0.0))
    );

    let n = 12.0f64;
    let area = 0.5 * n * 0.04 * 0.04 * (std::f64::consts::TAU / n).sin();
    let (r, rod, e) = (0.045f64, 0.15f64, 0.013f64);
    let top = ((rod + r).powi(2) - e * e).sqrt();
    let travel = top - ((rod - r).powi(2) - e * e).sqrt();
    let clearance = travel / 10.0;
    let rows = &index["certificate"]["epochs"][0];
    let mut smallest = (f64::INFINITY, f64::NAN);
    for (theta, volume) in rows["theta"]
        .as_array()
        .unwrap()
        .iter()
        .zip(rows["domain_volume"].as_array().unwrap())
    {
        let theta = theta.as_f64().unwrap();
        let phi = theta.to_radians() + shift;
        let pin = r * phi.cos() + (rod * rod - (r * phi.sin() - e).powi(2)).sqrt();
        let want = area * (clearance + top - pin);
        let got = volume.as_f64().unwrap();
        assert!((got / want - 1.0).abs() < 1e-12, "{theta}: {got} {want}");
        if got < smallest.0 {
            smallest = (got, theta);
        }
    }
    assert_eq!(smallest.1.rem_euclid(360.0), 0.0, "{smallest:?}");
    assert!((smallest.0 / (area * clearance) - 1.0).abs() < 1e-12);
    assert!(travel > 0.0903 && travel < 0.0904, "{travel}");
}

/// Keep rule (SW-18). Invariant (MOT-05, MOT-06): at every event the
/// transfer closes (each new cell is filled, each old cell is handed over
/// completely, the overlap centroids reproduce the old centroid), the
/// cells of zones whose layers did not change are identity cells, and the
/// last event leads back to the first mesh. A wrong overlap length, a
/// column paired with the wrong old cells or a block mapped with the
/// wrong offset breaks the closure; the layer rule keeps every mesh
/// within its growth, which a wrong event angle breaks.
#[test]
fn layer_events_close_and_keep_the_other_cells() {
    let (_, files) = build("events", valve_layers());
    let index = index(&files);
    let events = index["events"].as_array().unwrap();
    let epochs = index["epochs"].as_array().unwrap();
    // cells of a cross-section: disc 4 + 8, rings 16, 8, 16; the gap holds bands 1 to 3
    let gap_section = 16 + 8 + 16;
    let outside = 3 * 16 + 16 + 4 * (12 + 16 + 8 + 16);
    for (k, event) in events.iter().enumerate() {
        let to = (k + 1) % epochs.len();
        assert_eq!(event["from"], k);
        assert_eq!(event["to"], to);
        assert_eq!(event["theta"], epochs[k]["end"]);
        let closure = &event["closure"];
        for measure in ["rows", "columns", "moments", "identity"] {
            assert!(
                closure[measure].as_f64().unwrap() < 1e-12,
                "{k} {measure}: {closure}"
            );
        }
        let (old, new) = (
            epochs[k]["cells"].as_u64().unwrap(),
            epochs[to]["cells"].as_u64().unwrap(),
        );
        let (identity, rows) = (
            event["cells"]["identity"].as_u64().unwrap(),
            event["cells"]["rows"].as_u64().unwrap(),
        );
        assert_eq!(identity + rows, new);
        if old == new {
            // the same layers on both sides: nothing but identity cells
            assert_eq!(rows, 0);
        } else {
            assert_eq!(identity, outside);
            assert_eq!(rows % gap_section, 0);
        }
        let t = read_transfer(&files[event["transfer"].as_str().unwrap()]).unwrap();
        assert_eq!((t.from_epoch, t.to_epoch), (k, to));
        assert_eq!(t.from_cells as u64, old);
    }
    assert_eq!(events.last().unwrap()["theta"], 360.0);
    // The cylinder never sits at its fewest layers after the start, so the
    // layer rule alone bounds it: with growth 1.5 no cell is squeezed
    // below 1 / 1.5² of its stored volume (0.44; an event waits at most
    // one event step).
    let (built, _) = build("growth", cylinder_layers());
    let worst = built["certificate"]["worst"]["min_volume_ratio"]
        .as_f64()
        .unwrap();
    assert!(worst > 0.4, "{worst}");
}

/// Keep rule (SW-18). Invariant (MOT-11, AG-08): the check never reports
/// a changed bundle as good. A file that differs from its digest, a
/// missing file, an unknown version and a reserved field are errors of
/// reading (`invalid_motion_bundle`); a bundle whose numbers no longer fit
/// (a law, the patch lists, a limit, an expected volume, a transfer that
/// does not close) reads and fails with the failure named. Dropping one
/// of the checks of `motion::check` breaks its case here, and nothing
/// else feeds it a wrong bundle.
#[test]
fn a_changed_bundle_does_not_pass() {
    let (_, files) = build("changed", cylinder_layers());
    let unreadable = |files: &Files, what: &str| {
        let error = check(files).unwrap_err();
        assert_eq!(
            error.code,
            ErrorCode::InvalidMotionBundle,
            "{what}: {error}"
        );
        error.message
    };
    let fails = |files: &Files, word: &str| {
        let report = check(files).unwrap();
        assert_eq!(report["passed"], false, "{word}");
        let failures = report["failures"].to_string();
        assert!(failures.contains(word), "{word}: {failures}");
    };

    // reading
    let mut f = files.clone();
    let n = f["epoch_001.vtkhdf"].len();
    f.get_mut("epoch_001.vtkhdf").unwrap()[n / 2] ^= 1;
    assert!(unreadable(&f, "digest").contains("BLAKE3"));
    let mut f = files.clone();
    f.remove("transfer_000.h5");
    unreadable(&f, "missing file");
    for (what, change) in [
        ("version", json!({"format_version": "0.5"})),
        ("format", json!({"format": "koflcraft.mesh-evidence"})),
        ("knots", json!({"knots": []})),
        (
            "unit",
            json!({"parameter": {"name": "crank_angle", "unit": "rad", "period": 360.0}}),
        ),
    ] {
        let mut f = files.clone();
        let mut i = index(&f);
        for (key, value) in change.as_object().unwrap() {
            i[key] = value.clone();
        }
        set_index(&mut f, &i);
        unreadable(&f, what);
    }
    let mut f = files.clone();
    let mut i = index(&f);
    i["events"][0]["seals_closed"] = json!(["intake"]);
    set_index(&mut f, &i);
    assert!(unreadable(&f, "seals").contains("seals"));

    // replay
    let change = |edit: &dyn Fn(&mut Value), word: &str| {
        let mut f = files.clone();
        let mut i = index(&f);
        edit(&mut i);
        set_index(&mut f, &i);
        fails(&f, word);
    };
    // a 0.2 index is read, but its epoch files must say 0.2 as well
    change(
        &|i| i["format_version"] = json!("0.2"),
        "koflcraft_motion_format_version",
    );
    change(
        &|i| {
            let s = i["bodies"][0]["check"]["s"][4].as_f64().unwrap();
            i["bodies"][0]["check"]["s"][4] = json!(s * (1.0 + 1e-9));
        },
        "law of piston",
    );
    change(
        &|i| {
            i["sliding_patches"] = json!([]);
            i["fixed_patches"] = json!(["head", "liner"]);
        },
        "patch liner",
    );
    change(
        &|i| i["fixed_patches"] = json!([]),
        "none of the patch lists",
    );
    change(
        &|i| i["epochs"][1]["valid_from"] = json!(-400.0),
        "more than one period",
    );
    change(
        &|i| i["certificate"]["limits"]["max_aspect_ratio"] = json!(1.5),
        "max_aspect_ratio",
    );
    change(
        &|i| {
            let v = i["certificate"]["epochs"][1]["min_volume_ratio"][2]
                .as_f64()
                .unwrap();
            i["certificate"]["epochs"][1]["min_volume_ratio"][2] = json!(v + 1e-6);
        },
        "min_volume_ratio",
    );
    change(
        &|i| {
            let v = i["expected"]["domain_volume"]["value"][6].as_f64().unwrap();
            i["expected"]["domain_volume"]["value"][6] = json!(v * (1.0 + 1e-9));
        },
        "domain volume of epoch 1",
    );
    change(&|i| i["epochs"][1]["start"] = json!(17.0), "epoch 1 starts");
    change(
        &|i| {
            i["events"].as_array_mut().unwrap().pop();
        },
        "events for",
    );

    // a transfer that hands over a little too much of one cell
    let mut f = files.clone();
    let mut t = read_transfer(&f["transfer_001.h5"]).unwrap();
    t.volumes[3] *= 1.0 + 1e-6;
    let mut bytes = Vec::new();
    write_transfer(&t, &mut bytes).unwrap();
    let mut i = index(&f);
    let entry = i["files"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|e| e["path"] == "transfer_001.h5")
        .unwrap();
    entry["blake3"] = json!(file_digest(&bytes));
    f.insert("transfer_001.h5".into(), bytes);
    set_index(&mut f, &i);
    fails(&f, "does not close");
}

/// Keep rule (SW-18). Invariant (MOT-09, AG-08): a configuration that
/// cannot give a valid bundle is refused with `invalid_motion_config` and
/// nothing is written: a body that reaches a wall, a mesh that breaks a
/// limit during the cycle (with the hint to use `layers`), counts and
/// layers given together. Dropping the certificate check of the build or
/// a check of the configuration breaks it.
#[test]
fn impossible_configurations_are_refused() {
    let dir = std::env::temp_dir().join(format!("kofl-motion-{}-refused", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();
    let cases = [
        (
            json!({"case": "cylinder_piston", "motion": {"kind": "harmonic", "amplitude": -0.03}}),
            "reaches a wall",
        ),
        (
            json!({"case": "cylinder_piston", "core_cells": 2, "radial_cells": 1, "axial_cells": 1,
                "limits": {"max_aspect_ratio": 3.0}}),
            "give `layers`",
        ),
        (
            json!({"case": "cylinder_piston", "axial_cells": 4, "layers": {"spacing": 0.004}}),
            "not both",
        ),
        (
            json!({"case": "cylinder_piston", "compression_ratio": 1.0}),
            "compression_ratio",
        ),
        (
            json!({"case": "cylinder_piston", "period": 300.0}),
            "multiple of 360",
        ),
        (
            json!({"case": "valve_in_pipe", "valve_radius": 0.03}),
            "radii must rise",
        ),
        (
            json!({"case": "valve_in_pipe", "lift_min": 0.0}),
            "lift_min",
        ),
        (
            json!({"case": "valve_in_pipe", "motion": {"kind": "table", "interpolation": "linear",
                "theta": [0.0, 180.0], "s": [0.002, 0.07]}}),
            "reaches a wall",
        ),
        (
            json!({"case": "valve_in_pipe", "closed": {"from": 30.0, "to": 30.0}}),
            "two different angles",
        ),
        (
            json!({"case": "valve_in_pipe", "closed": {"from": 340.0, "to": 360.0}}),
            "two different angles",
        ),
        (
            json!({"case": "valve_in_pipe", "closed": {"from": 340.0, "to": 20.0},
                "motion": {"kind": "harmonic", "amplitude": -0.004, "phase": 0.0}}),
            "must rest while it is closed",
        ),
    ];
    for (config, word) in cases {
        let config: MotionConfig = serde_json::from_value(config).unwrap();
        let error = motion::build(&config, &d, OsStr::new("b")).unwrap_err();
        assert_eq!(
            error.code,
            ErrorCode::InvalidMotionConfig,
            "{word}: {error}"
        );
        assert!(error.message.contains(word), "{word}: {error}");
        assert!(motion::cell_count(&config).is_err() || word == "give `layers`");
        assert!(
            !dir.join("b").exists(),
            "{word}: a refused build left files"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The valve with layers, closed from 330 to 30 degrees.
fn valve_closing() -> Value {
    let mut config = valve_layers();
    config["closed"] = json!({"from": 330.0, "to": 30.0});
    config
}

/// Keep rule (SW-18). Invariant (MOT-25): a valve with `closed` is two
/// separate regions from the angle where it closes to the angle where it
/// opens, and one region else; the event at each of the two angles hands
/// every cell over as it is, so no gas moves; the law rests at the
/// smallest lift in between; and the bundle replays from its files, with
/// layer overlaps, with polyhedral ones and with another cross-section in
/// every second mesh. An event at the wrong angle, a cut that misses a face
/// of the gap or a closed range that does not run over the end of the
/// period breaks it. No other test builds a seal.
#[test]
fn a_valve_closes_and_parts_the_pipe() {
    let alternate = json!({"radial_cells": [1, 3, 2, 2]});
    let configs = [
        ("closing", valve_closing(), true),
        (
            "closing-poly",
            with(valve_closing(), "transfer", json!("polyhedral")),
            true,
        ),
        (
            "closing-other",
            with(valve_closing(), "alternate", alternate),
            false,
        ),
    ];
    for (tag, config, same_cells) in configs {
        let (_, files) = build(tag, config);
        let report = check(&files).unwrap();
        assert_eq!(report["passed"], true, "{tag}: {}", report["failures"]);
        let index = index(&files);
        assert_eq!(index["format_version"], "0.4");
        assert_eq!(
            index["seals"],
            json!([{"name": "seat", "body": "valve", "patches": ["seat_port", "seat_pipe"]}])
        );
        let epochs = index["epochs"].as_array().unwrap();
        for e in epochs {
            let (start, end) = (e["start"].as_f64().unwrap(), e["end"].as_f64().unwrap());
            let closed = end <= 30.0 || start >= 330.0;
            assert!(
                closed || (start >= 30.0 && end <= 330.0),
                "{tag}: {start} {end}"
            );
            assert_eq!(e.get("closed_seals").is_some(), closed, "{tag}: {start}");
            let mesh = read_epoch(&files[e["mesh"].as_str().unwrap()])
                .unwrap()
                .mesh;
            let patch = |name: &str| mesh.patches.iter().position(|p| p.name == name);
            assert_eq!(patch("seat_port").is_some(), closed, "{tag}");
            if let (Some(a), Some(b)) = (patch("seat_port"), patch("seat_pipe")) {
                // every face of the gap around the port, on both sides
                assert_eq!(mesh.patch_faces(a).len() % 8, 0);
                assert!(!mesh.patch_faces(a).is_empty());
                assert_eq!(mesh.patch_faces(a).len(), mesh.patch_faces(b).len());
            }
        }
        let events = index["events"].as_array().unwrap();
        let at = |theta: f64| events.iter().find(|e| e["theta"] == theta).unwrap();
        let pair = json!([["port", "pipe"]]);
        let (open, close) = (at(30.0), at(330.0));
        assert_eq!(
            (&open["seals_opened"], &open["regions_joined"]),
            (&json!(["seat"]), &pair)
        );
        assert_eq!(
            (&close["seals_closed"], &close["regions_split"]),
            (&json!(["seat"]), &pair)
        );
        for e in events {
            let changes = e["theta"] == 30.0 || e["theta"] == 330.0;
            assert_eq!(
                e["seals_opened"] != json!([]) || e["seals_closed"] != json!([]),
                changes
            );
            if changes && same_cells {
                assert_eq!(e["cells"]["rows"], 0, "{tag}: {e}");
            }
        }
        // the law of the closed part is flat to the last bit
        let law = &index["bodies"][0];
        assert_eq!(law["motion"]["interpolation"], "monotone_cubic");
        assert_eq!(law["check"]["s"][0], 0.001);
    }
}

/// Keep rule (SW-18). Invariant (MOT-25, AG-08): seals and regions that do
/// not fit their epochs, or that stand under a format version without them,
/// are errors of reading; regions that the meshes do not part as an event
/// says fail the check. Without these checks a solver would take a wall for
/// a gap. Nothing else feeds the check a wrong seal.
#[test]
fn seals_that_do_not_fit_are_refused() {
    let (_, files) = build("seals-changed", valve_closing());
    let changed = |f: &dyn Fn(&mut Value)| {
        let mut files = files.clone();
        let mut i = index(&files);
        f(&mut i);
        set_index(&mut files, &i);
        files
    };
    let last = index(&files)["events"].as_array().unwrap().len() - 2;
    type Change<'a> = &'a dyn Fn(&mut Value);
    let unreadable: [(Change, &str); 8] = [
        (
            &|i| i["format_version"] = json!("0.3"),
            "belong to format 0.4",
        ),
        (
            &|i| i["epochs"][0]["closed_seals"] = json!([]),
            "closed_seals",
        ),
        (
            &|i| i["epochs"][0]["closed_seals"] = json!(["exhaust"]),
            "it is no seal",
        ),
        (
            &|i| i["events"][last]["seals_closed"] = json!([]),
            "closes []",
        ),
        (
            &|i| i["events"][last]["regions_split"] = json!([["port", "sump"]]),
            "sump",
        ),
        (
            &|i| i["seals"][0]["patches"][0] = json!("seat"),
            "in another list",
        ),
        (&|i| i["seals"][0]["body"] = json!("piston"), "no body"),
        (
            &|i| i["regions"][0]["patch"] = json!("seat_port"),
            "none of the four",
        ),
    ];
    for (f, word) in unreadable {
        let error = check(&changed(f)).unwrap_err();
        assert_eq!(
            error.code,
            ErrorCode::InvalidMotionBundle,
            "{word}: {error}"
        );
        assert!(error.message.contains(word), "{word}: {error}");
    }
    let failing: [(Change, &str); 2] = [
        (
            &|i| i["seals"][0]["patches"][1] = json!("seat_cylinder"),
            "has no patch seat_cylinder",
        ),
        (
            &|i| i["regions"][1]["patch"] = json!("port_wall"),
            "not one region on one side",
        ),
    ];
    for (f, word) in failing {
        let report = check(&changed(f)).unwrap();
        assert_eq!(report["passed"], false, "{word}");
        assert!(
            report["failures"].to_string().contains(word),
            "{word}: {}",
            report["failures"]
        );
    }
}

/// Keep rule (SW-18). Invariant (MOT-09, AG-15): the estimate of a build
/// is the sum of the cells of its epochs. A plan that the estimate and
/// the build make differently breaks it.
#[test]
fn the_estimate_counts_every_epoch() {
    let config: MotionConfig = serde_json::from_value(valve_layers()).unwrap();
    let (built, _) = build("estimate", valve_layers());
    let cells: u64 = built["epochs"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e["cells"].as_u64().unwrap())
        .sum();
    assert_eq!(motion::cell_count(&config).unwrap() as u64, cells);
    assert_eq!(built["cells"], cells);
}

/// `config` with one more key.
fn with(mut config: Value, key: &str, value: Value) -> Value {
    config[key] = value;
    config
}

/// The largest of the four closure measures of an event or a report.
fn worst_closure(closure: &Value) -> f64 {
    ["rows", "columns", "moments", "identity"]
        .iter()
        .map(|m| closure[*m].as_f64().unwrap())
        .fold(0.0, f64::max)
}

/// Keep rule (SW-18). Invariant (MOT-14, MOT-16): the general overlap of
/// polyhedra finds what the layer rule knows in closed form. Both cases
/// are built twice, with `transfer` = `layers` and `polyhedral`: the same
/// meshes, the same identity cells, the same rows, and every exact layer
/// overlap again with its volume and centroid; a pair the layer rule does
/// not have is a sliver between two planes that differ in the last bit.
/// The bundle replays. A wrong side of a clipped vertex, a cell split
/// along other triangles than its volume, or an identity cell taken for
/// one that only looks alike breaks it; the closure alone would not see
/// two wrong overlaps that cancel.
#[test]
fn polyhedral_events_find_the_exact_layer_overlaps() {
    for (tag, config) in [("pc", cylinder_layers()), ("pv", valve_layers())] {
        let (_, exact) = build(&format!("{tag}-l"), config.clone());
        let (built, general) = build(
            &format!("{tag}-p"),
            with(config, "transfer", json!("polyhedral")),
        );
        let report = check(&general).unwrap();
        assert_eq!(report["passed"], true, "{tag}: {}", report["failures"]);
        let (a, b) = (index(&exact), index(&general));
        assert_eq!(a["epochs"], b["epochs"], "{tag}");
        assert_eq!(b["generator"]["config"]["transfer"], "polyhedral");
        assert!(a["generator"]["config"].get("transfer").is_none());
        let events = b["events"].as_array().unwrap();
        assert!(events.len() > 2, "{tag}");
        let (mut volume_miss, mut centroid_miss, mut sliver) = (0.0f64, 0.0f64, 0.0f64);
        for (k, event) in events.iter().enumerate() {
            assert_eq!(event["kind"], "polyhedral");
            assert_eq!(a["events"][k]["kind"], "layers");
            assert!(
                worst_closure(&event["closure"]) < 1e-11,
                "{tag} {k}: {event}"
            );
            let name = event["transfer"].as_str().unwrap();
            let (l, p) = (
                read_transfer(&exact[name]).unwrap(),
                read_transfer(&general[name]).unwrap(),
            );
            assert_eq!(l.identity, p.identity, "{tag} {k}");
            assert_eq!(l.rows, p.rows, "{tag} {k}");
            for r in 0..l.rows.len() {
                let size: f64 = l.row(r).map(|pair| pair.1).sum();
                let mut found = 0;
                for (i, volume, centroid) in p.row(r) {
                    match l.row(r).find(|pair| pair.0 == i) {
                        Some((_, want, at)) => {
                            found += 1;
                            volume_miss = volume_miss.max((volume - want).abs() / size);
                            centroid_miss =
                                centroid_miss.max((centroid - at).length() / size.cbrt());
                        }
                        None => sliver = sliver.max(volume / size),
                    }
                }
                assert_eq!(found, l.row(r).count(), "{tag} {k}: row {r}");
            }
        }
        assert!(volume_miss < 1e-11, "{tag}: {volume_miss}");
        assert!(centroid_miss < 1e-9, "{tag}: {centroid_miss}");
        assert!(sliver < 1e-11, "{tag}: {sliver}");
        // the result says what the clipping did
        let method = &built["events"][0]["method"];
        assert!(method["tetrahedron_pairs_clipped"].as_u64().unwrap() > 0);
    }
}

/// Keep rule (SW-18). Invariant (MOT-16): with `alternate` every second
/// mesh has another cross-section between the same walls, so an event
/// hands over between two meshes that share no cell: no identity cells,
/// more pairs than rows, the closure of the certificate, and a bundle
/// that replays. The period ends on the mesh it started with, which is
/// all identity cells. `alternate` without `layers` or without a value is
/// refused. A wall polygon that changes with the cross-section, or the
/// alternate stack given to the wrong epochs, breaks it; the layer test
/// above never has two cross-sections.
#[test]
fn meshes_with_other_cross_sections_hand_over() {
    let cases = [
        (
            "ac",
            with(
                cylinder_layers(),
                "alternate",
                json!({"radial_cells": 3, "core_fraction": 0.45}),
            ),
        ),
        (
            "av",
            with(
                valve_layers(),
                "alternate",
                json!({"radial_cells": [2, 1, 2, 3], "core_fraction": 0.5}),
            ),
        ),
    ];
    for (tag, config) in cases {
        let (_, files) = build(tag, config);
        let report = check(&files).unwrap();
        assert_eq!(report["passed"], true, "{tag}: {}", report["failures"]);
        let index = index(&files);
        assert_eq!(index["generator"]["config"]["transfer"], "polyhedral");
        let epochs = index["epochs"].as_array().unwrap().len();
        let events = index["events"].as_array().unwrap();
        assert!(events.len() > 2, "{tag}");
        let mut worst = 0.0f64;
        for (k, event) in events.iter().enumerate() {
            let to = (k + 1) % epochs;
            assert_eq!(event["kind"], "polyhedral");
            worst = worst.max(worst_closure(&event["closure"]));
            let cells = &event["cells"];
            let (identity, rows, pairs) = (
                cells["identity"].as_u64().unwrap(),
                cells["rows"].as_u64().unwrap(),
                cells["pairs"].as_u64().unwrap(),
            );
            if k % 2 != to % 2 {
                assert_eq!(identity, 0, "{tag} {k}");
                assert!(2 * pairs > 3 * rows, "{tag} {k}: {cells}");
            } else {
                assert_eq!((rows, pairs), (0, 0), "{tag} {k}");
            }
        }
        assert!(worst < 1e-11, "{tag}: {worst}");
    }

    let dir = std::env::temp_dir().join(format!("kofl-motion-{}-alternate", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();
    let refused = [
        (
            json!({"case": "cylinder_piston", "axial_cells": 4, "alternate": {"radial_cells": 3}}),
            "alternate needs layers",
        ),
        (
            with(cylinder_layers(), "alternate", json!({})),
            "radial_cells or core_fraction",
        ),
    ];
    for (config, word) in refused {
        let config: MotionConfig = serde_json::from_value(config).unwrap();
        let error = motion::build(&config, &d, OsStr::new("b")).unwrap_err();
        assert_eq!(error.code, ErrorCode::InvalidMotionConfig, "{error}");
        assert!(error.message.contains(word), "{word}: {error}");
        assert!(!dir.join("b").exists());
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep rule (SW-18). Invariant (MOT-15, MOT-17, AG-08, AG-15):
/// `motion::transfer` writes the operator between two mesh files of one
/// domain with its report, and the operator back holds the same overlaps
/// bit for bit; a mesh against itself is all identity cells; the estimate
/// is the cell count of the new mesh. Two meshes of different domains (a
/// cylinder with another clearance) are refused with
/// `motion_transfer_open` and nothing is written, and a file that is no
/// mesh is an argument error. Without the refusal an operator that loses
/// volume would be handed to a solver as a good one; the bundle tests
/// never see two domains.
#[test]
fn two_mesh_files_hand_over_and_back() {
    let mesh = |tag: &str, radial: usize, axial: usize, fraction: f64, ratio: f64| -> Vec<u8> {
        let (_, files) = build(
            tag,
            json!({"case": "cylinder_piston", "core_cells": 2, "radial_cells": radial,
                   "axial_cells": axial, "core_fraction": fraction, "compression_ratio": ratio}),
        );
        files["epoch_000.vtkhdf"].clone()
    };
    let old = mesh("m-old", 2, 3, 0.6, 10.0);
    let new = mesh("m-new", 3, 4, 0.45, 10.0);
    let dir = std::env::temp_dir().join(format!("kofl-motion-{}-transfer", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();

    let options: TransferOptions = serde_json::from_value(json!({"back": true})).unwrap();
    let report = motion::transfer(&old, &new, &options, &d, OsStr::new("t")).unwrap();
    let cells = motion::transfer_cells(&new, None).unwrap();
    assert_eq!(report["new"]["cells"], cells);
    assert_eq!(report["kind"], "polyhedral");
    assert_eq!(report["old"]["blake3"], file_digest(&old));
    assert!(worst_closure(&report["closure"]) < 1e-11, "{report}");
    assert!(
        worst_closure(&report["back"]["closure"]) < 1e-11,
        "{report}"
    );
    assert!(report["closure"]["domain_volume"].as_f64().unwrap() < 1e-12);
    let t = read_transfer(&std::fs::read(dir.join("t/transfer.h5")).unwrap()).unwrap();
    let back = read_transfer(&std::fs::read(dir.join("t/transfer_back.h5")).unwrap()).unwrap();
    assert_eq!((t.to_cells(), back.from_cells), (cells, cells));
    assert_eq!(back.to_cells(), t.from_cells);
    assert_eq!(t.identity.iter().flatten().count(), 0);
    let pairs = |t: &Transfer, swap: bool| -> Vec<(usize, usize, u64, [u64; 3])> {
        let mut all = Vec::new();
        for (r, &j) in t.rows.iter().enumerate() {
            for (i, volume, c) in t.row(r) {
                let (old, new) = if swap { (j, i) } else { (i, j) };
                all.push((
                    old,
                    new,
                    volume.to_bits(),
                    [c.x, c.y, c.z].map(f64::to_bits),
                ));
            }
        }
        all.sort_unstable();
        all
    };
    assert_eq!(pairs(&t, false), pairs(&back, true));
    let written: Value =
        serde_json::from_slice(&std::fs::read(dir.join("t/transfer.json")).unwrap()).unwrap();
    assert_eq!(written["closure"], report["closure"]);
    assert_eq!(written["format"], "koflcraft.motion-transfer-report");

    let same = motion::transfer(
        &old,
        &old,
        &TransferOptions::default(),
        &d,
        OsStr::new("same"),
    )
    .unwrap();
    assert_eq!(same["cells"]["rows"], 0);
    assert_eq!(same["cells"]["identity"], same["old"]["cells"]);
    assert!(!dir.join("same/transfer_back.h5").exists());

    let longer = mesh("m-long", 3, 4, 0.45, 8.0);
    let error = motion::transfer(
        &old,
        &longer,
        &TransferOptions::default(),
        &d,
        OsStr::new("no"),
    )
    .unwrap_err();
    assert_eq!(error.code, ErrorCode::MotionTransferOpen, "{error}");
    assert!(error.message.contains("same domain"), "{error}");
    assert!(!dir.join("no").exists(), "a refused transfer left files");

    let error = motion::transfer(
        b"no mesh",
        &new,
        &TransferOptions::default(),
        &d,
        OsStr::new("no"),
    )
    .unwrap_err();
    assert_eq!(error.code, ErrorCode::InvalidArguments, "{error}");
    assert!(error.message.starts_with("the old mesh"), "{error}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep rule (SW-18). Invariant (MOT-11, MOT-16): `motion::check` refuses
/// an event whose kind it does not know (`invalid_motion_bundle`), since a
/// later kind may promise something the four measures do not check. Taking
/// `kind` as free text breaks it.
#[test]
fn an_unknown_event_kind_is_refused() {
    let (_, mut files) = build("kind", cylinder_layers());
    let mut changed = index(&files);
    changed["events"][0]["kind"] = json!("moving_least_squares");
    set_index(&mut files, &changed);
    let error = check(&files).unwrap_err();
    assert_eq!(error.code, ErrorCode::InvalidMotionBundle);
    assert!(error.message.contains("kind"), "{error}");
}

/// The first mesh of a KE0 cylinder (head at x = 0, piston at the
/// clearance of `ratio`), as a mesh file for the mesh case.
fn cylinder_file(tag: &str, radial: usize, ratio: f64) -> Vec<u8> {
    let (_, files) = build(
        tag,
        json!({"case": "cylinder_piston", "core_cells": 2, "radial_cells": radial,
               "axial_cells": 4, "compression_ratio": ratio}),
    );
    files["epoch_000.vtkhdf"].clone()
}

/// Build a mesh case from mesh files and return the report and every file.
fn build_mesh(
    tag: &str,
    config: Value,
    meshes: &[Vec<u8>],
) -> Result<(Value, Files), mesh_engine::EngineError> {
    let MotionConfig::Mesh(case) = serde_json::from_value(config).unwrap() else {
        panic!("not a mesh case");
    };
    let dir = std::env::temp_dir().join(format!("kofl-motion-{}-{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();
    let result = motion::build_mesh(&case, meshes, &d, OsStr::new("b"));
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

fn piston(axis: f64, amplitude: f64) -> Value {
    json!({"name": "piston", "patches": ["piston"], "axis": [axis, 0, 0],
           "motion": {"kind": "harmonic", "amplitude": amplitude}})
}

/// Keep rule (SW-18). Invariant (MOT-18, MOT-19, MOT-20): `motion.build`
/// with `"case": "mesh"` gives the nodes of a mesh file the weights of the
/// default method, writes a bundle that replays from its files with every
/// check passed (the weights exact on every held patch, the certificate
/// computed again), and fills in the fixed patches (every patch no list
/// names). A weight that is not exact on a held patch, a certificate on
/// other nodes than the file holds, or a missing default breaks it. The
/// KE0 bundle tests do not build from a mesh file.
#[test]
fn a_mesh_file_moves_by_its_weights_and_replays() {
    let mesh = cylinder_file("mesh-one", 2, 10.0);
    let config = json!({"case": "mesh", "meshes": [{"mesh": "c.vtkhdf", "rest": 0}],
                        "bodies": [piston(-1.0, 0.004)], "sliding_patches": ["liner"]});
    let (report, files) = build_mesh("mesh-one-b", config, &[mesh]).unwrap();
    assert_eq!(report["case"], "mesh");
    assert_eq!(report["weights"]["method"], "rbf");
    assert_eq!(report["events"].as_array().unwrap().len(), 0);
    let replay = check(&files).unwrap();
    assert_eq!(replay["passed"], true, "{replay}");
    let index = index(&files);
    assert_eq!(index["fixed_patches"], json!(["head"]));
    assert_eq!(index["generator"]["case"], "mesh");
    assert_eq!(index["epochs"][0]["weights"]["piston"], "weight_piston");
    // the piston leaves the head: the domain grows by the bore area times the stroke
    let volumes = index["expected"]["domain_volume"]["value"]
        .as_array()
        .unwrap();
    let (first, largest) = (
        volumes[0].as_f64().unwrap(),
        volumes.iter().filter_map(Value::as_f64).fold(0.0, f64::max),
    );
    assert!(largest > first, "{volumes:?}");
}

/// Keep rule (SW-18). Invariant (MOT-19): a sliding wall that a body
/// does not reach stays for that body. In a valve in a pipe the pipe wall
/// touches neither the valve head nor the stem, so the valve gives its
/// nodes the weight 0 exactly, while the stem it carries slides (weights
/// between 0 and 1). Taking the pipe wall free for the valve breaks it:
/// its nodes then slide by what the volume gives them, and next to a wall
/// at rest they slide out over its edge (a liner by a valve in the engine
/// cycle of KE2b: the hand-over did not close). The replay accepts any
/// weight on a sliding node, so only the weights tell.
#[test]
fn a_sliding_wall_the_body_does_not_reach_stays_for_it() {
    let (_, built) = build(
        "valve-file",
        json!({"case": "valve_in_pipe", "core_cells": 2, "radial_cells": [1, 2, 1, 2],
               "port_cells": 3, "side_cells": 1, "below_cells": 4}),
    );
    let config = json!({"case": "mesh", "meshes": [{"mesh": "v.vtkhdf", "rest": 0}],
        "bodies": [{"name": "valve", "patches": ["valve_head"], "sliding_patches": ["valve_stem"],
                    "axis": [1, 0, 0], "motion": {"kind": "harmonic", "amplitude": 0.0005}}],
        "sliding_patches": ["pipe_wall"]});
    let (_, files) =
        build_mesh("valve-file-b", config, &[built["epoch_000.vtkhdf"].clone()]).unwrap();
    let epoch = mesh_io::motion::read_mesh(&files["epoch_000.vtkhdf"]).unwrap();
    let weight = &epoch.point_fields["weight_valve"];
    let mesh = &epoch.mesh;
    let nodes = |name: &str| -> Vec<usize> {
        let p = mesh.patches.iter().position(|q| q.name == name).unwrap();
        mesh.patch_faces(p)
            .flat_map(|f| mesh.face(f).to_vec())
            .collect()
    };
    let wall = nodes("pipe_wall");
    assert!(!wall.is_empty());
    for v in wall {
        assert_eq!(weight[v], 0.0, "pipe wall node {v}");
    }
    let stem = nodes("valve_stem");
    assert!(
        stem.iter().any(|&v| weight[v] > 0.0 && weight[v] < 1.0),
        "the stem slides"
    );
}

/// Keep rule (SW-18). Invariant (MOT-18): two mesh files of a mesh case,
/// stored at two angles where the bodies stand where the files have them,
/// hand over at both events of the cycle by polyhedral overlaps that close
/// to round-off, and the bundle replays. Taking the wrong rest angle for
/// the second mesh (so the two meshes do not fill one domain at the
/// event), or the transfer of the wrong pair of meshes, breaks it. The
/// one-mesh test has no event.
#[test]
fn two_mesh_files_at_two_angles_hand_over() {
    let near = cylinder_file("mesh-near", 2, 10.0);
    let far = cylinder_file("mesh-far", 3, 8.0);
    // the clearance grows from stroke / 9 to stroke / 7: the piston at 180 degrees
    let amplitude = 0.086 / 7.0 - 0.086 / 9.0;
    let config = json!({"case": "mesh",
        "meshes": [{"mesh": "near.vtkhdf", "rest": 0}, {"mesh": "far.vtkhdf", "rest": 180}],
        "bodies": [piston(-1.0, amplitude)], "sliding_patches": ["liner"]});
    let (report, files) =
        build_mesh("mesh-two-b", config.clone(), &[near.clone(), far.clone()]).unwrap();
    let events = report["events"].as_array().unwrap();
    assert_eq!(events.len(), 2);
    for e in events {
        assert!(worst_closure(&e["closure"]) < 1e-11, "{e}");
    }
    let replay = check(&files).unwrap();
    assert_eq!(replay["passed"], true, "{replay}");

    let mut wrong = config;
    wrong["meshes"][1]["rest"] = json!(90.0);
    let error = build_mesh("mesh-two-c", wrong, &[near, far]).unwrap_err();
    assert!(error.message.contains("does not close"), "{error}");
}

/// Keep rule (SW-18). Invariant (MOT-20): a motion that takes a mesh past
/// its limits is refused with the epoch, the mesh and the angle named, and
/// writes nothing. Certifying only the stored mesh breaks it.
#[test]
fn a_mesh_moved_too_far_is_refused() {
    let mesh = cylinder_file("mesh-far-out", 2, 10.0);
    // the piston moves towards the head by more than the clearance
    let config = json!({"case": "mesh", "meshes": [{"mesh": "c.vtkhdf", "rest": 0}],
                        "bodies": [piston(1.0, 0.012)], "sliding_patches": ["liner"]});
    let error = build_mesh("mesh-out-b", config, &[mesh]).unwrap_err();
    assert_eq!(error.code, ErrorCode::InvalidMotionConfig, "{error}");
    assert!(
        error.message.contains("epoch 0 (c.vtkhdf") && error.message.contains("theta ="),
        "{error}"
    );
}

/// Keep rule (SW-18). Invariant (MOT-20): limits stricter than the stored
/// mesh are raised to it (non-orthogonality to its worst value at rest
/// plus 2 degrees, aspect ratio times 1.25), the report keeps the asked
/// ones apart, and the mesh is certified against the raised ones. Holding
/// a mesh to limits its own stored state breaks, or losing the asked
/// limits from the report, breaks it.
#[test]
fn limits_below_the_stored_mesh_are_raised_to_it() {
    let mesh = cylinder_file("mesh-raise", 2, 10.0);
    let config = json!({"case": "mesh", "meshes": [{"mesh": "c.vtkhdf", "rest": 0}],
                        "bodies": [piston(-1.0, 0.0005)], "sliding_patches": ["liner"],
                        "limits": {"max_non_orthogonality_deg": 0.5, "max_aspect_ratio": 1.0}});
    let (report, _) = build_mesh("mesh-raise-b", config, &[mesh]).unwrap();
    let certificate = &report["certificate"];
    assert_eq!(certificate["asked"]["max_non_orthogonality_deg"], 0.5);
    let raised = certificate["limits"]["max_non_orthogonality_deg"]
        .as_f64()
        .unwrap();
    let aspect = certificate["limits"]["max_aspect_ratio"].as_f64().unwrap();
    assert!(raised > 2.5 && raised < 90.0, "{certificate}");
    assert!(aspect > 1.25, "{certificate}");
    let worst = certificate["worst_faces"][0]["max_non_orthogonality_deg"]
        .as_f64()
        .unwrap();
    assert!(worst <= raised, "{certificate}");
}

/// A 2D SU2 file of the quarter annulus 1 ≤ r ≤ 2, 0 ≤ φ ≤ π/2 with
/// `n` × `m` quadrilaterals (`n` around, `m` across) whose arcs are cut
/// with `n` chords.
fn annulus_su2(n: usize, m: usize) -> Vec<u8> {
    let mut s = String::from("NDIME= 2\n");
    s += &format!("NELEM= {}\n", n * m);
    let node = |i: usize, j: usize| j * (n + 1) + i;
    for j in 0..m {
        for i in 0..n {
            s += &format!(
                "9 {} {} {} {} {}\n",
                node(i, j),
                node(i + 1, j),
                node(i + 1, j + 1),
                node(i, j + 1),
                j * n + i
            );
        }
    }
    s += &format!("NPOIN= {}\n", (m + 1) * (n + 1));
    for j in 0..=m {
        let r = 1.0 + j as f64 / m as f64;
        for i in 0..=n {
            let phi = std::f64::consts::FRAC_PI_2 * i as f64 / n as f64;
            s += &format!("{:.17e} {:.17e}\n", r * phi.cos(), r * phi.sin());
        }
    }
    s += "NMARK= 4\n";
    for (tag, j) in [("inner", 0), ("outer", m)] {
        s += &format!("MARKER_TAG= {tag}\nMARKER_ELEMS= {n}\n");
        for i in 0..n {
            s += &format!("3 {} {}\n", node(i, j), node(i + 1, j));
        }
    }
    for (tag, i) in [("start", 0), ("end", n)] {
        s += &format!("MARKER_TAG= {tag}\nMARKER_ELEMS= {m}\n");
        for j in 0..m {
            s += &format!("3 {} {}\n", node(i, j), node(i, j + 1));
        }
    }
    s.into_bytes()
}

/// Invariant (MOT-15 with SU2 input): two SU2 meshes of one polygonal
/// domain hand over and close to round-off, and two whose curved walls
/// are cut with other chords are refused at the default limit and written
/// with a larger `closure`, which the report then shows. A reader that
/// numbered the cells otherwise than the file, or an extrusion of another
/// thickness than asked, breaks the first part (the volumes no longer
/// close); no other test reads SU2 into the overlap operator.
#[test]
fn two_su2_meshes_hand_over_and_report_a_partial_cover() {
    let dir = std::env::temp_dir().join(format!("kofl-motion-{}-su2", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();
    // one polygonal domain: the same 4 chords, 2 and 3 cells across
    let options: TransferOptions =
        serde_json::from_value(json!({"thickness": 0.1, "back": true})).unwrap();
    let (a, b) = (annulus_su2(4, 2), annulus_su2(4, 3));
    let report = motion::transfer(&a, &b, &options, &d, OsStr::new("same")).unwrap();
    assert_eq!(report["new"]["cells"], 12);
    assert!(worst_closure(&report["closure"]) < 1e-12, "{report}");
    assert!(
        worst_closure(&report["back"]["closure"]) < 1e-12,
        "{report}"
    );
    let t = read_transfer(&std::fs::read(dir.join("same/transfer.h5")).unwrap()).unwrap();
    // the volume of the extruded polygon: 4 trapezoids of the angle π/8
    // between r = 1 and 2, 0.1 thick
    let polygon = 0.1 * 4.0 * 0.5 * (2.0f64 * 2.0 - 1.0) * std::f64::consts::FRAC_PI_8.sin();
    let total: f64 = t.volumes.iter().sum();
    assert!(
        (total - polygon).abs() < 1e-12 * polygon,
        "{total} {polygon}"
    );
    // 4 against 8 chords: the arcs differ, the cells along them are
    // covered only in part
    let (coarse, fine) = (annulus_su2(4, 2), annulus_su2(8, 2));
    let strict: TransferOptions = serde_json::from_value(json!({"thickness": 0.1})).unwrap();
    let e = motion::transfer(&coarse, &fine, &strict, &d, OsStr::new("strict")).unwrap_err();
    assert_eq!(e.code, ErrorCode::MotionTransferOpen, "{e:?}");
    assert!(!dir.join("strict").exists());
    let loose: TransferOptions =
        serde_json::from_value(json!({"thickness": 0.1, "closure": 0.2})).unwrap();
    let report = motion::transfer(&coarse, &fine, &loose, &d, OsStr::new("loose")).unwrap();
    let rows = report["closure"]["rows"].as_f64().unwrap();
    assert!(rows > 1e-3 && rows < 0.2, "{report}");
    // a 2D file without a thickness is refused
    let none: TransferOptions = serde_json::from_value(json!({})).unwrap();
    assert!(motion::transfer(&coarse, &fine, &none, &d, OsStr::new("none")).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}
