//! Prepare for meshing (FE-01 to FE-09): feature lines in the surface
//! file, on the T-junction half model MurmelCraft wrote.

use mesh_engine::features::{self, Selection, SetClass};

const FILE: &[u8] = include_bytes!("../../../test-fixtures/tjunction/tjunction.vtkhdf");

fn summary(file: &features::PreparedSurface) -> serde_json::Value {
    features::listing(file).unwrap()["summary"].clone()
}

/// Keep rule (FE-03, FE-07, FE-08). Invariant: the steps of "prepare for
/// meshing" keep their word through the file. Detection stores 12
/// unmarked lines; the proposal keeps all 12 (11 borders between patches
/// and the junction curve); the junction curve relaxed by hand stays
/// relaxed through a new proposal, a new detection with other angles and
/// a write and read of the file, and goes back to keep with `auto`; a
/// border between patches cannot be given up; what `kofl mesh` takes from
/// the file is exactly the kept lines' segments. Breaks when hand marks
/// are lost on the way (edges, not line numbers, carry them), when the
/// file drops a class or origin, or when a border can be relaxed.
#[test]
fn marks_by_hand_survive_every_step_and_the_file() {
    let mut file = features::open(FILE, None).unwrap();
    assert!(features::stored_marks(FILE).unwrap().is_none());
    let options = features::settings_of(&file).unwrap().detect;
    features::detect(&mut file, options).unwrap();
    assert_eq!(summary(&file)["unmarked"]["lines"], 12);
    assert!(
        features::propose(&mut file, None, None).is_err(),
        "no cell size yet"
    );
    features::propose(&mut file, Some(0.12), None).unwrap();
    assert_eq!(summary(&file)["keep"]["lines"], 12);
    let listing = features::listing(&file).unwrap();
    let lines = listing["lines"].as_array().unwrap();
    let sharp: Vec<usize> = lines
        .iter()
        .filter(|l| l["reason_code"] == 3)
        .map(|l| l["line"].as_u64().unwrap() as usize)
        .collect();
    assert_eq!(sharp.len(), 1, "{listing}");
    let border = lines.iter().position(|l| l["reason_code"] == 2).unwrap();
    let pick = |lines: Vec<usize>| Selection {
        lines,
        inside: None,
        reason: None,
    };
    assert!(features::set(&mut file, &pick(vec![border]), SetClass::Relax).is_err());
    assert!(features::set(&mut file, &pick(vec![99]), SetClass::Relax).is_err());
    features::set(&mut file, &pick(sharp), SetClass::Relax).unwrap();
    let relaxed = |file: &features::PreparedSurface| {
        let s = summary(file);
        (
            s["keep"]["lines"].as_u64().unwrap(),
            s["relax"]["lines"].as_u64().unwrap(),
            s["set_by_hand"].as_u64().unwrap(),
        )
    };
    assert_eq!(relaxed(&file), (11, 1, 1));
    // a new proposal with another cell size, a new detection, the file
    features::propose(&mut file, Some(0.05), None).unwrap();
    assert_eq!(relaxed(&file), (11, 1, 1));
    let mut options = features::settings_of(&file).unwrap().detect;
    options.strong_deg = 50.0;
    features::detect(&mut file, options).unwrap();
    features::propose(&mut file, None, None).unwrap();
    assert_eq!(relaxed(&file), (11, 1, 1));
    let bytes = features::to_bytes(&file).unwrap();
    let again = features::open(&bytes, None).unwrap();
    assert_eq!(again.format_version, "1.1");
    assert_eq!(again.features, file.features);
    assert_eq!(features::settings_of(&again).unwrap().cell_size, Some(0.05));
    // what the mesher takes: the kept lines only
    let marks = features::stored_marks(&bytes).unwrap().unwrap();
    assert_eq!((marks.lines, marks.kept_lines), (12, 11));
    let stored = again.features.as_ref().unwrap();
    let kept_segments: usize = stored
        .lines
        .iter()
        .zip(&stored.class)
        .filter(|(_, c)| **c == 1)
        .map(|(l, _)| l.len() - 1)
        .sum();
    assert_eq!(marks.kept.len(), kept_segments);
    // back to automatic: the proposal keeps the curve again
    let by_hand = Selection {
        lines: Vec::new(),
        inside: None,
        reason: Some(20),
    };
    let mut file = again;
    features::set(&mut file, &by_hand, SetClass::Auto).unwrap();
    assert_eq!(relaxed(&file), (12, 0, 0));
}

/// Keep rule (FE-06). Invariant: with cells of 0.12 and a smallest cell
/// of 0.1 the pipes (0.235 across at the thinnest place found) are a
/// thin gap that stops the mesh, three cells of 0.1 do not fit; a person
/// may let the mesh go over it, that choice is stored, survives a new
/// proposal and reaches the mesher as a place; `auto` hands it back.
/// Breaks when an action by hand is overwritten by the next proposal or
/// lost in the file.
#[test]
fn a_small_feature_let_go_by_hand_stays_let_go() {
    let mut file = features::open(FILE, None).unwrap();
    features::propose(&mut file, Some(0.12), Some(0.1)).unwrap();
    let small = features::small_of(&file).unwrap();
    assert_eq!(small.len(), 1);
    assert_eq!(small[0].feature.action, features::SmallAction::Stop);
    assert_eq!(summary(&file)["stop_the_mesh"], 1);
    assert!(features::set_small(&mut file, &[7], true).is_err());
    features::set_small(&mut file, &[0], true).unwrap();
    features::propose(&mut file, None, None).unwrap();
    let small = features::small_of(&file).unwrap();
    assert!(small[0].by_hand);
    assert_eq!(small[0].feature.action, features::SmallAction::Relax);
    let bytes = features::to_bytes(&file).unwrap();
    let marks = features::stored_marks(&bytes).unwrap().unwrap();
    assert_eq!(marks.relaxed_small, vec![small[0].feature.location]);
    features::set_small(&mut file, &[0], false).unwrap();
    let small = features::small_of(&file).unwrap();
    assert!(!small[0].by_hand);
    assert_eq!(small[0].feature.action, features::SmallAction::Stop);
}

/// A bar along z with a 0.57 wide chamfer along one edge, as an ASCII STL.
fn chamfered_bar() -> Vec<u8> {
    let section = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 9.6],
        [9.6, 10.0],
        [0.0, 10.0],
    ];
    let length = 30.0;
    let mut triangles: Vec<[[f64; 3]; 3]> = Vec::new();
    for i in 0..5 {
        let (p, q) = (section[i], section[(i + 1) % 5]);
        let (p0, q0) = ([p[0], p[1], 0.0], [q[0], q[1], 0.0]);
        let (p1, q1) = ([p[0], p[1], length], [q[0], q[1], length]);
        triangles.push([p0, q0, q1]);
        triangles.push([p0, q1, p1]);
    }
    for i in 1..4 {
        let (o, p, q) = (section[0], section[i], section[i + 1]);
        triangles.push([[o[0], o[1], 0.0], [q[0], q[1], 0.0], [p[0], p[1], 0.0]]);
        triangles.push([
            [o[0], o[1], length],
            [p[0], p[1], length],
            [q[0], q[1], length],
        ]);
    }
    let mut text = String::from("solid bar\n");
    for t in triangles {
        text.push_str("facet normal 0 0 0\nouter loop\n");
        for v in t {
            text.push_str(&format!("vertex {} {} {}\n", v[0], v[1], v[2]));
        }
        text.push_str("endloop\nendfacet\n");
    }
    text.push_str("endsolid bar\n");
    text.into_bytes()
}

/// Keep rule (FE-06, card "Resolve the rings"). Invariant: a narrow strip
/// between two sharp lines that the smallest cell can resolve keeps both
/// lines, is stored as a narrow face to resolve at its width, and
/// `kofl mesh` reads it from the file as the segments of those kept
/// lines with that width (it sizes the wall and limits the layers with
/// them). When the smallest cell is wider than the strip, one line is
/// given up and nothing is handed to the mesher. Breaks when the tools
/// do not ask the crate to resolve rings, or the file loses the action.
#[test]
fn a_narrow_ring_is_resolved_and_reaches_the_mesher_through_the_file() {
    let width = 0.4 * 2f64.sqrt();
    let prepared = |min_size: f64| {
        let mut file = features::open(&chamfered_bar(), None).unwrap();
        let options = features::settings_of(&file).unwrap().detect;
        features::detect(&mut file, options).unwrap();
        features::propose(&mut file, Some(2.5), Some(min_size)).unwrap();
        let narrow: Vec<serde_json::Value> = features::listing(&file).unwrap()["small_features"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|f| f["kind"] == "narrow face")
            .cloned()
            .collect();
        let marks = features::stored_marks(&features::to_bytes(&file).unwrap())
            .unwrap()
            .unwrap();
        (narrow, marks)
    };
    let (narrow, marks) = prepared(0.3);
    assert_eq!(narrow.len(), 1, "{narrow:?}");
    let size = narrow[0]["action"]["resolve"].as_f64().unwrap();
    assert!((size - width).abs() < 0.05, "{size}");
    assert!(!marks.rings.is_empty());
    let mut along = 0.0;
    for ([a, b], w) in &marks.rings {
        assert!((w - width).abs() < 0.05);
        assert!(marks.kept.contains(&[*a, *b]));
        along += (b[2] - a[2]).abs();
    }
    // both long lines of the chamfer, 30 each
    assert!((along - 60.0).abs() < 1e-6, "{along}");
    let (narrow, marks) = prepared(1.0);
    assert_eq!(narrow.len(), 1);
    assert_eq!(narrow[0]["action"], "relax");
    assert!(marks.rings.is_empty());
}

/// Fluid: a box 10 x 10 x 10 with a blind slot 0.6 x 6 x 2 on its top, as
/// ASCII STL.
fn slotted_box() -> Vec<u8> {
    let xs = [0.0, 2.0, 4.0, 4.6, 6.0, 8.0, 10.0];
    let ys = [0.0, 2.0, 4.0, 6.0, 8.0, 10.0];
    let zs = [0.0, 2.0, 4.0, 6.0, 8.0, 10.0];
    let (slot_x, slot_y, slot_z) = ([4.0, 4.6], [2.0, 4.0, 6.0, 8.0], [10.0, 11.0, 12.0]);
    let mut triangles: Vec<[[f64; 3]; 3]> = Vec::new();
    let mut grid = |at: &dyn Fn(f64, f64) -> [f64; 3], us: &[f64], vs: &[f64], hole: bool| {
        for i in 0..us.len() - 1 {
            for j in 0..vs.len() - 1 {
                let (u0, u1, v0, v1) = (us[i], us[i + 1], vs[j], vs[j + 1]);
                let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
                if hole && (4.0..4.6).contains(&um) && (2.0..8.0).contains(&vm) {
                    continue;
                }
                triangles.push([at(u0, v0), at(u1, v0), at(u1, v1)]);
                triangles.push([at(u0, v0), at(u1, v1), at(u0, v1)]);
            }
        }
    };
    grid(&|u, v| [v, u, 0.0], &ys, &xs, false);
    grid(&|u, v| [u, v, 10.0], &xs, &ys, true);
    grid(&|u, v| [u, 0.0, v], &xs, &zs, false);
    grid(&|u, v| [v, 10.0, u], &zs, &xs, false);
    grid(&|u, v| [0.0, v, u], &zs, &ys, false);
    grid(&|u, v| [10.0, u, v], &ys, &zs, false);
    grid(&|u, v| [u, v, 12.0], &slot_x, &slot_y, false);
    grid(&|u, v| [4.0, v, u], &slot_z, &slot_y, false);
    grid(&|u, v| [4.6, u, v], &slot_y, &slot_z, false);
    grid(&|u, v| [u, 2.0, v], &slot_x, &slot_z, false);
    grid(&|u, v| [v, 8.0, u], &slot_z, &slot_x, false);
    let mut text = String::from("solid slotted\n");
    for t in triangles {
        text.push_str("facet normal 0 0 0\nouter loop\n");
        for v in t {
            text.push_str(&format!("vertex {} {} {}\n", v[0], v[1], v[2]));
        }
        text.push_str("endloop\nendfacet\n");
    }
    text.push_str("endsolid slotted\n");
    text.into_bytes()
}

/// Keep rule (FE-06, card "Cap the dead-end gaps", 2026-12-11).
/// Invariant: a blind slot narrower than one cell is listed with the
/// action `cap`, the file hands it to the mesher as a gap to cap, and the
/// mesher's surface is then the box alone, closed, every facet keeping the
/// patch of the wall it comes from, and the cap's rim is a kept line
/// (card "Cap the pocket deeper"). Breaks when the tools stop marking
/// dead-end gaps, the file loses the action, or the cap leaves the surface
/// open; the crate's own tests do not see the file or the patches.
#[test]
fn a_blind_slot_is_capped_on_its_way_through_the_file() {
    let mut file = features::open(&slotted_box(), None).unwrap();
    let options = features::settings_of(&file).unwrap().detect;
    features::detect(&mut file, options).unwrap();
    features::propose(&mut file, Some(2.0), Some(0.1)).unwrap();
    let gaps: Vec<serde_json::Value> = features::listing(&file).unwrap()["small_features"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|f| f["kind"] == "thin gap")
        .cloned()
        .collect();
    assert_eq!(gaps.len(), 1, "{gaps:?}");
    assert_eq!(gaps[0]["action"], "cap");
    let marks = features::stored_marks(&features::to_bytes(&file).unwrap())
        .unwrap()
        .unwrap();
    assert_eq!(marks.caps.len(), 1);
    assert!((marks.caps[0].1 - 0.6).abs() < 1e-9);

    let surface = mesh_geometry::import_closed_stl(&slotted_box(), Default::default()).unwrap();
    let patches = vec![7; surface.facets().len()];
    let capped = features::cap_gaps(&surface, &patches, &marks.caps).unwrap();
    let (surface, patches, report) = (&capped.surface, &capped.patches, &capped.report);
    assert!(
        (surface.volume() - 1000.0).abs() < 1e-9,
        "{}",
        surface.volume()
    );
    assert_eq!(patches.len(), surface.facets().len());
    assert!(patches.iter().all(|&p| p == 7));
    assert_eq!(report.len(), 1);
    assert!((report[0]["cap_area"].as_f64().unwrap() - 3.6).abs() < 1e-9);
    // the rim of the cap (0.6 by 6 at the mouth) is handed on as a kept
    // line, so the wall keeps the corner where the cap meets it
    let rim: f64 = capped
        .rims
        .iter()
        .map(|[a, b]| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt())
        .sum();
    assert!((rim - 2.0 * (6.0 + 0.6)).abs() < 1e-9, "{rim}");
}
