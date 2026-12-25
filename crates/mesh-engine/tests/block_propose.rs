//! Automatic rough blocking (`block.propose`, BS-22 to BS-31) on scripted
//! ducts: the hand-blocked ducts of the block benchmark are the bar.

#[path = "../../../test-fixtures/ducts.rs"]
mod ducts;

use std::collections::BTreeMap;

use mesh_algorithms::block::{grade, quality3d};
use mesh_core::geometry::Vec3;
use mesh_engine::ErrorCode;
use mesh_engine::block::{self, TemplateConfig, TopologyFile};
use mesh_engine::block_propose::{
    HandAxis, LAYOUT_MARGIN, ProposeOptions, Proposed, confirm, digits3, picture, propose,
};
use mesh_engine::settings::default_block_algorithm;
use serde_json::Value;

/// With `KOFL_PROPOSE_OUT` set to a folder: the files of a proposal, to
/// look at (the report, the topology, the picture, and the fixture's STL
/// with its patch map as `kofl mesh` reads them).
fn dump(name: &str, stl: &[u8], p: &Proposed) {
    if let Ok(dir) = std::env::var("KOFL_PROPOSE_OUT") {
        let write = |file: String, bytes: &[u8]| std::fs::write(file, bytes).unwrap();
        write(
            format!("{dir}/{name}-proposal.json"),
            serde_json::to_string_pretty(&p.report).unwrap().as_bytes(),
        );
        if let Some(t) = &p.topology {
            write(
                format!("{dir}/{name}-topology.json"),
                serde_json::to_string_pretty(t).unwrap().as_bytes(),
            );
        }
        write(
            format!("{dir}/{name}.svg"),
            picture(p, name, &[]).as_bytes(),
        );
        write(format!("{dir}/{name}.stl"), stl);
        write(
            format!("{dir}/{name}.patches.json"),
            serde_json::to_string_pretty(&p.patch_map)
                .unwrap()
                .as_bytes(),
        );
    }
}

fn run_with(name: &str, d: &ducts::Duct, opts: &ProposeOptions) -> Proposed {
    let (stl, map) = ducts::files(d);
    let map: Value = serde_json::from_str(&map).unwrap();
    let p = propose(&stl, &map, opts, &BTreeMap::new()).unwrap();
    dump(name, &stl, &p);
    p
}

fn run(name: &str, d: &ducts::Duct) -> Proposed {
    run_with(name, d, &ProposeOptions::default())
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

/// Smallest scaled Jacobian and largest non-orthogonality of a topology's
/// default grid (the variational smoother), as the gate measures them:
/// the angle over the inner and the boundary faces.
fn quality(file: &TopologyFile) -> (f64, f64) {
    let (g, _) = block::grid(file, &default_block_algorithm()).unwrap();
    let (q, _) = quality3d::measure(&g);
    assert_eq!(q.folded_corners, 0);
    (q.min_scaled_jacobian, q.max_deg.max(q.max_boundary_deg))
}

/// The one region of a proposal that is one sweep, checked as complete.
fn one_sweep(p: &Proposed) -> &Value {
    let r = &p.report;
    assert_eq!(r["format"], "koflcraft.block-proposal");
    assert_eq!(r["complete"], true, "{}", r["regions"]);
    assert_eq!(r["regions"].as_array().unwrap().len(), 1);
    assert_eq!(r["blocked"]["volume_share"], 1.0);
    let region = &r["regions"][0];
    assert_eq!(region["route"], "sweep_blocks", "{region}");
    region
}

/// The centres of the sections the blocks of a one-sweep proposal start
/// and end at: the mean of each station's vertices.
fn block_stations(file: &TopologyFile, per_station: usize) -> Vec<Vec3> {
    file.vertices
        .chunks(per_station)
        .map(|c| {
            c.iter()
                .fold(Vec3::ZERO, |s, p| s + Vec3::new(p[0], p[1], p[2]))
                / c.len() as f64
        })
        .collect()
}

// Invariant: a straight round pipe is proposed as the five blocks of the
// pipe template, named after the input's patches, with its wall on the STL,
// and its trial grid is as good as the template's at the same counts. A
// proposal that cut a straight pipe into more blocks, lost the patch roles
// or put block corners off the wall surface breaks it; the unit tests of
// the carry have no STL, no patches and no gate.
#[test]
fn pipe_is_proposed_as_the_pipe_template() {
    let d = ducts::revolved(
        &[(0.0, 0.5), (1.0, 0.5), (2.0, 0.5), (3.0, 0.5), (4.0, 0.5)],
        64,
    );
    let p = run("pipe", &d);
    let region = one_sweep(&p);
    assert_eq!(region["layout"], "ogrid");
    assert_eq!(
        region["alternatives"],
        serde_json::json!(["ogrid", "cross_field"])
    );
    assert_eq!(region["segments"].as_array().unwrap().len(), 1);
    assert_eq!(region["ends"][0]["patch"], "inlet");
    assert_eq!(region["ends"][1]["patch"], "outlet");
    let gate = &region["gate"];
    assert_eq!(gate["verdict"], "good", "{gate}");
    assert_eq!(gate["folded_corners"], 0);
    // the trial grid has 16 cells around: the volume of the 16-gon's prism
    let dv = num(&gate["relative_volume_difference"]);
    assert!((-0.03..=0.0).contains(&dv), "volume off by {dv}");
    let t = p.topology.as_ref().unwrap();
    assert_eq!(t.blocks.len(), 5);
    assert_eq!(t.blocks[0].cells, [4, 4, 20]);
    assert_eq!(t.blocks[1].cells, [4, 2, 20]);
    let roles: Vec<(String, String)> = t
        .patches
        .iter()
        .map(|p| {
            (
                p.name.clone(),
                serde_json::to_value(p.role)
                    .unwrap()
                    .as_str()
                    .unwrap()
                    .to_string(),
            )
        })
        .collect();
    assert_eq!(
        roles,
        [("inlet", "inlet"), ("outlet", "outlet"), ("walls", "wall")]
            .map(|(a, b)| (a.to_string(), b.to_string()))
    );
    // the wall is one STL surface with the input's wall patch, already read
    assert_eq!(t.surfaces.len(), 1);
    assert_eq!(t.surfaces[0].faces.len(), 4);
    assert_eq!(
        serde_json::to_value(&t.surfaces[0].shape).unwrap(),
        serde_json::json!({"kind": "stl", "file": "surface.stl",
            "patch_map": "patches.json", "patches": ["walls"]})
    );
    block::check(t).unwrap();
    assert_eq!(p.patch_map.format, "koflcraft.patch-map");
    assert_eq!(p.patch_map.facet_count, d.triangles.len());
    // written and read back with the two files it names, it is the same
    // topology with the same wall facets
    let (stl, _) = ducts::files(&d);
    let files: BTreeMap<String, Vec<u8>> = [
        ("surface.stl".to_string(), stl),
        (
            "patches.json".to_string(),
            serde_json::to_vec(&p.patch_map).unwrap(),
        ),
    ]
    .into();
    let mut back: TopologyFile = serde_json::from_str(&serde_json::to_string(t).unwrap()).unwrap();
    assert!(
        block::check(&back).is_err(),
        "the wall facets are not read yet"
    );
    block::load_meshes(&mut back, &files).unwrap();
    assert_eq!(&back, t);
    assert_eq!(back.meshes, t.meshes);
    block::check(&back).unwrap();
    // the bar: the pipe template at the same counts
    let hand = block::template(&TemplateConfig::PipeOgrid {
        radius: 0.5,
        length: 4.0,
        core_fraction: Some(0.5),
        core_cells: 4,
        radial_cells: 2,
        axial_cells: 20,
        wall_spacing: None,
    })
    .unwrap();
    let (hand_sj, hand_deg) = quality(&hand);
    let (sj, deg) = (
        num(&gate["min_scaled_jacobian"]),
        num(&gate["max_non_orthogonality_deg"]),
    );
    eprintln!("pipe: proposal sj {sj:.3} {deg:.1} deg, template sj {hand_sj:.3} {hand_deg:.1} deg");
    assert!(sj > hand_sj - 0.02 && deg < hand_deg + 2.0);
}

// Invariant (BS-30, maintainer card of 2026-12-14): a proposal is not a
// blocking until the engineer confirms it. Its topology says "proposal,
// not confirmed" and names its picture and report, the state survives the
// file, `confirm` sets it once and only on a proposal, and the picture
// shows the block edges with a line per region. A proposal written
// without the state would be gridded by `kofl mesh` unseen; the CLI test
// reads the state but not the rules of `confirm`.
#[test]
fn a_proposal_waits_for_the_confirm() {
    let d = ducts::revolved(&[(0.0, 0.5), (2.0, 0.5), (4.0, 0.5)], 64);
    let p = run("pipe-confirm", &d);
    let t = p.topology.as_ref().unwrap();
    let state = t.proposal.as_ref().expect("the proposal state");
    assert!(!state.confirmed && state.complete);
    assert_eq!(
        (state.picture.as_str(), state.report.as_str()),
        ("blocks.svg", "proposal.json")
    );
    let text = serde_json::to_string(t).unwrap();
    let back: TopologyFile = serde_json::from_str(&text).unwrap();
    assert_eq!(back.proposal, t.proposal);
    // confirmed once, and only a proposal
    let confirmed = confirm(t, false).unwrap();
    assert!(confirmed.proposal.as_ref().unwrap().confirmed);
    assert_eq!(confirmed.blocks, t.blocks);
    let again = confirm(&confirmed, false).unwrap_err();
    assert!(again.message.contains("confirmed already"), "{again:?}");
    let template = block::template(&TemplateConfig::PipeOgrid {
        radius: 0.5,
        length: 4.0,
        core_fraction: Some(0.5),
        core_cells: 4,
        radial_cells: 2,
        axial_cells: 20,
        wall_spacing: None,
    })
    .unwrap();
    assert!(template.proposal.is_none());
    let not_one = confirm(&template, false).unwrap_err();
    assert!(not_one.message.contains("not a proposal"), "{not_one:?}");
    // the picture: the part, the 12 block edges of each of the 5 blocks
    // once (8 along the pipe, 8 + 8 on each end, 4 + 4 spokes: 32), drawn
    // in four views, and the region's line
    let svg = picture(&p, "pipe", &["a note".to_string()]);
    assert!(svg.starts_with("<svg") && svg.contains("data:image/png;base64,"));
    assert!(svg.matches("<polyline").count() >= 4 * 32, "edges drawn");
    assert!(svg.contains("stroke-dasharray"), "hidden edges are dashed");
    assert!(
        svg.contains("0: 5 blocks, layout ogrid (pipe, 100 % of the volume), quality 0.8"),
        "the line of the region"
    );
    assert!(svg.contains("a note"));
    assert!(svg.len() < 1_000_000, "{} bytes", svg.len());
}

// Invariant: a reducer breaks where its cone starts and where it ends, so
// the cone is a segment of its own between two straight ones. A carry
// that judged the section's change from too few samples, or lost the break
// at a change, gives one block over pipe, cone and pipe (its edges would
// cut the kinks of the wall); no other case has a section that changes
// along a straight path without sharp corners.
#[test]
fn reducer_breaks_at_the_cone() {
    let p = run("reducer", &ducts::reducer());
    let region = one_sweep(&p);
    let segments = region["segments"].as_array().unwrap();
    let changing: Vec<bool> = segments.iter().map(|s| s["changing"] == true).collect();
    assert_eq!(changing, [false, true, false], "{segments:?}");
    assert_eq!(region["gate"]["verdict"], "good", "{}", region["gate"]);
    let t = p.topology.as_ref().unwrap();
    assert_eq!(t.blocks.len(), 15);
    let x: Vec<f64> = block_stations(t, 8).iter().map(|c| c.x).collect();
    for (got, want) in x.iter().zip([0.0, 3.0, 4.0, 7.0]) {
        assert!((got - want).abs() < 0.12, "block stations at {x:?}");
    }
}

// Invariant: the square to round transition is proposed with the 20
// blocks of its hand blocking (an O-grid whose ring corners sit on the
// square's corners, the transition cut in two), and its trial grid passes
// the gate as good. A catalogue that took the one-block layout for a
// section that is square at one end only, or ring corners that leave the
// sharp corners, breaks it; the fill tests mesh this duct but build no
// blocks.
#[test]
fn square_to_round_has_the_blocks_of_the_hand_blocking() {
    let p = run("square_to_round", &ducts::square_to_round());
    let region = one_sweep(&p);
    assert_eq!(region["layout"], "ogrid");
    assert_eq!(region["section"]["transition"], true);
    // no layout from the cross field: the field of the square end is not
    // that of the round end, and the report says so
    assert_eq!(region["alternatives"], serde_json::json!(["ogrid"]));
    assert!(
        region["no_cross_field_layout"]
            .as_str()
            .unwrap()
            .contains("one kind of section")
    );
    let gate = &region["gate"];
    assert_eq!(gate["verdict"], "good", "{gate}");
    let t = p.topology.as_ref().unwrap();
    let dir = format!(
        "{}/../../test-fixtures/block-bench",
        env!("CARGO_MANIFEST_DIR")
    );
    let hand: TopologyFile =
        serde_json::from_slice(&std::fs::read(format!("{dir}/square_to_round.json")).unwrap())
            .unwrap();
    assert_eq!(t.blocks.len(), hand.blocks.len());
    // the first station's ring corners are the square's corners
    for (v, c) in t.vertices.iter().enumerate().take(4) {
        assert!(
            c[0].abs() < 1e-5 && (c[1].abs() - 0.5).abs() < 1e-5 && (c[2].abs() - 0.5).abs() < 1e-5,
            "ring corner {v} at {c:?}"
        );
    }
}

// Invariant: a bent round pipe breaks at the two ends of its bend and the
// bend is cut into pieces of 30°, the blocks of the elbow template, and
// the trial grid is as good as the template's. Stations' normals in place
// of the path (the level sets tilt most of a diameter before a bend) move
// the first break upstream; no other case has a curved path with a real
// potential field.
#[test]
fn bent_pipe_breaks_at_the_bend_and_every_thirty_degrees() {
    let p = run("bent_pipe", &ducts::bent_pipe());
    let region = one_sweep(&p);
    let segments = region["segments"].as_array().unwrap();
    let bent: Vec<bool> = segments.iter().map(|s| s["bent"] == true).collect();
    assert_eq!(bent, [false, true, true, true, false], "{segments:?}");
    for s in &segments[1..4] {
        let turn = num(&s["turn_deg"]);
        // a station is 3.7° of this bend
        assert!(
            (turn - 30.0).abs() < 4.0,
            "a piece turns {turn}: {segments:?}"
        );
    }
    let gate = &region["gate"];
    assert_eq!(gate["verdict"], "good", "{gate}");
    let t = p.topology.as_ref().unwrap();
    assert_eq!(t.blocks.len(), 25);
    let c = block_stations(t, 8);
    // the bend runs from (2, 0, 0) to (3.5, 1.5, 0)
    for (got, want) in [
        (c[1], Vec3::new(2.0, 0.0, 0.0)),
        (c[4], Vec3::new(3.5, 1.5, 0.0)),
    ] {
        assert!(
            (got - want).length() < 0.12,
            "break at {got:?}, bend end at {want:?}"
        );
    }
    let hand = block::template(&TemplateConfig::Elbow {
        radius: 0.5,
        bend_radius: 1.5,
        angle: 90.0,
        inlet_length: 2.0,
        outlet_length: 2.0,
        core_fraction: Some(0.5),
        core_cells: 4,
        radial_cells: 2,
        axial_cells: 32,
        wall_spacing: None,
    })
    .unwrap();
    assert_eq!(t.blocks.len(), hand.blocks.len());
    let (hand_sj, hand_deg) = quality(&hand);
    let (sj, deg) = (
        num(&gate["min_scaled_jacobian"]),
        num(&gate["max_non_orthogonality_deg"]),
    );
    eprintln!(
        "bent pipe: proposal sj {sj:.3} {deg:.1} deg, template sj {hand_sj:.3} {hand_deg:.1} deg"
    );
    assert!(sj > hand_sj - 0.02 && deg < hand_deg + 2.0);
}

fn elbow() -> (Vec<u8>, Value) {
    let dir = format!("{}/../../test-fixtures/elbow", env!("CARGO_MANIFEST_DIR"));
    let stl = std::fs::read(format!("{dir}/elbow.stl")).unwrap();
    let map =
        serde_json::from_slice(&std::fs::read(format!("{dir}/patches.json")).unwrap()).unwrap();
    (stl, map)
}

// Invariant: a square duct with a mitre bend is one block per leg, broken
// at the mitre plane, with the O-grid as the named alternative; one call
// switches the region to it, and a layout or region the proposal does not
// have is refused with the names it has. Its patches come from a port
// file, written out as a patch map. A proposal without the break at the
// pinned mitre station lays one block around the corner (folded); the
// choice and the port file have no other test.
#[test]
fn mitred_square_elbow_is_one_block_per_leg_with_an_alternative() {
    let (stl, map) = elbow();
    let opts = ProposeOptions::default();
    let p = propose(&stl, &map, &opts, &BTreeMap::new()).unwrap();
    dump("elbow", &stl, &p);
    let region = one_sweep(&p);
    assert_eq!(region["layout"], "h_block");
    assert_eq!(
        region["alternatives"],
        serde_json::json!(["h_block", "ogrid"])
    );
    assert_eq!(region["section"]["sharp_corners"], 4);
    assert_eq!(region["segments"].as_array().unwrap().len(), 2, "{region}");
    assert_ne!(
        region["gate"]["verdict"], "next_route",
        "{}",
        region["gate"]
    );
    assert_eq!(p.topology.as_ref().unwrap().blocks.len(), 2);
    // the port file as a patch map: 44 facets, the two ports by their ranges
    let m = &p.patch_map;
    assert_eq!(m.facet_count, 44);
    let names: Vec<&str> = m.patches.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(names, ["walls", "inlet", "outlet"]);
    assert_eq!(m.facet_patch.iter().filter(|&&p| p == 1).count(), 2);
    assert_eq!(m.facet_patch.iter().filter(|&&p| p == 2).count(), 2);
    // the alternative
    let choice: BTreeMap<usize, String> = [(0, "ogrid".to_string())].into();
    let o = propose(&stl, &map, &opts, &choice).unwrap();
    dump("elbow-ogrid", &stl, &o);
    assert_eq!(o.report["regions"][0]["layout"], "ogrid");
    assert_eq!(o.topology.as_ref().unwrap().blocks.len(), 10);
    // an O-grid in a square bent at a mitre is the poorer choice: kept and
    // flagged for the engineer (0.2 to 0.4), not dropped
    assert_eq!(o.report["regions"][0]["gate"]["verdict"], "flagged");
    assert_eq!(o.report["gate"]["flagged"], 1);
    assert_eq!(o.report["complete"], true);
    // what the proposal does not have
    let choice: BTreeMap<usize, String> = [(0, "butterfly".to_string())].into();
    let e = propose(&stl, &map, &opts, &choice).err().unwrap();
    assert_eq!(e.code, ErrorCode::InvalidArguments);
    assert!(e.message.contains("h_block, ogrid"), "{}", e.message);
    let choice: BTreeMap<usize, String> = [(3, "ogrid".to_string())].into();
    let e = propose(&stl, &map, &opts, &choice).err().unwrap();
    assert_eq!(e.code, ErrorCode::InvalidArguments);
    assert!(e.message.contains("regions 0 to 0"), "{}", e.message);
}

// Invariant (LIC-10): the tee the command line tests read from
// `test-fixtures/tee` is the scripted tee, facet for facet, with the patch
// map the proposal writes for it. A fixture edited by hand, or a changed
// script, would leave the two tests on different parts.
#[test]
fn tee_fixture_is_the_scripted_tee() {
    let dir = format!("{}/../../test-fixtures/tee", env!("CARGO_MANIFEST_DIR"));
    let (stl, map) = ducts::files(&ducts::tee());
    assert_eq!(std::fs::read(format!("{dir}/tee.stl")).unwrap(), stl);
    let map: Value = serde_json::from_str(&map).unwrap();
    let file: Value =
        serde_json::from_slice(&std::fs::read(format!("{dir}/tee.patches.json")).unwrap()).unwrap();
    assert_eq!(file["format"], "koflcraft.patch-map");
    assert_eq!(file["facet_patch"], map["facet_patch"]);
    assert_eq!(file["facet_count"], 100);
    let names = |m: &Value| -> Vec<(String, String)> {
        m["patches"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| {
                (
                    p["name"].as_str().unwrap().to_string(),
                    p["role"].as_str().unwrap().to_string(),
                )
            })
            .collect()
    };
    assert_eq!(names(&file), names(&map));
}

// Invariant: nothing is called blocked that is not (AG-08). A T-junction's
// three arms are blocked up to their cuts, the cuts are interface patches,
// the junction is listed as not blocked with its reason, and the proposal
// says it is not complete. A report that summed the arms into a complete
// proposal breaks it; every other case here is one sweep.
#[test]
fn tee_blocks_its_arms_and_says_what_is_left() {
    let p = run("tee", &ducts::tee());
    let r = &p.report;
    assert_eq!(r["complete"], false);
    let regions = r["regions"].as_array().unwrap();
    let blocked: Vec<&Value> = regions
        .iter()
        .filter(|g| g["route"] == "sweep_blocks")
        .collect();
    let left: Vec<&Value> = regions
        .iter()
        .filter(|g| g["route"] == "not_blocked")
        .collect();
    assert_eq!((blocked.len(), left.len()), (3, 1), "{regions:?}");
    assert_eq!(left[0]["kind"], "junction");
    assert!(
        left[0]["reason"].as_str().unwrap().contains("junction"),
        "{}",
        left[0]
    );
    assert_eq!(r["blocked"]["regions"], 3);
    assert_eq!(r["gate"]["not_blocked"], 1);
    let share = num(&r["blocked"]["volume_share"]);
    assert!(share > 0.5 && share < 0.9, "blocked share {share}");
    let t = p.topology.as_ref().unwrap();
    assert_eq!(t.blocks.len(), 3);
    block::check(t).unwrap();
    let cuts: Vec<&str> = t
        .patches
        .iter()
        .filter(|p| serde_json::to_value(p.role).unwrap() == "interface")
        .map(|p| p.name.as_str())
        .collect();
    assert_eq!(cuts.len(), 3, "{cuts:?}");
    assert!(cuts.iter().all(|n| n.starts_with("cut_")), "{cuts:?}");
    // an incomplete proposal is not confirmed by the way: its grid would
    // be a mesh with a hole where the junction is
    let state = t.proposal.as_ref().unwrap();
    assert!(!state.complete && !state.confirmed);
    let refused = confirm(t, false).unwrap_err();
    assert!(
        refused.message.contains("only part of the domain")
            && refused.message.contains("proposal.json")
            && refused.message.contains("--mesher auto"),
        "{refused:?}"
    );
    assert!(
        confirm(t, true)
            .unwrap()
            .proposal
            .is_some_and(|s| s.confirmed && !s.complete)
    );
    let svg = picture(&p, "tee", &[]);
    assert!(
        svg.contains("not blocked (junction, ") && svg.contains("a junction has no block route"),
        "the junction's line says why"
    );
    // an arm is blocked up to its cut, short of the junction: its line and
    // its colour say so, and the arms' blocked shares add up to the report's
    assert!(
        svg.contains("% of the volume blocked, of "),
        "an arm's line"
    );
    assert!(svg.contains("the stretch between its last block and the junction"));
    let reached = p.reached.iter().filter(|&&r| r).count();
    assert!(
        reached > 0 && reached < p.reached.len(),
        "{reached} of {} triangles reached",
        p.reached.len()
    );
    let sum: f64 = blocked.iter().map(|g| num(&g["blocked_share"])).sum();
    assert!((sum - share).abs() < 1e-3, "{sum} against {share}");
    // each arm: one port, one cut
    for g in blocked {
        let kinds: Vec<&str> = g["ends"]
            .as_array()
            .unwrap()
            .iter()
            .map(|e| e["kind"].as_str().unwrap())
            .collect();
        assert!(kinds.contains(&"port") && kinds.contains(&"cut"), "{g}");
    }
}

/// The numbers the gate measured for the layout `name` of a region.
fn tried<'a>(region: &'a Value, name: &str) -> &'a Value {
    region["tried"]
        .as_array()
        .unwrap()
        .iter()
        .find(|t| t["layout"] == name)
        .unwrap_or_else(|| panic!("no layout {name} in {}", region["tried"]))
}

// Invariant: a duct whose section the template catalogue has no layout for
// (two sharp corners, three, six with a re-entrant one) is blocked with
// the layout of its cross field: four blocks around the two singular
// points of a half round, three around the one of a quarter round, three
// blocks cut by the two lines from the re-entrant corner of an L, all good
// at the gate, the wall on the STL. The round ones reach 0.85 because the
// lines of the field are carried as the curves they are; with their
// chords the half round reaches 0.77. A skeleton
// that still refuses such sections, or a proposal that lists them as "not
// blocked", breaks it; before this the report said "the pipe has no sweep
// stations".
#[test]
fn sections_without_a_template_get_the_layout_of_their_cross_field() {
    for (name, d, corners, blocks, least) in [
        ("half_round", ducts::half_round(), 2, 4, 0.8),
        ("quarter_round", ducts::quarter_round(), 3, 3, 0.8),
        ("l_duct", ducts::l_duct(), 6, 3, 0.99),
    ] {
        let p = run(name, &d);
        let region = one_sweep(&p);
        assert_eq!(region["layout"], "cross_field", "{name}");
        assert_eq!(region["alternatives"], serde_json::json!(["cross_field"]));
        assert_eq!(region["section"]["sharp_corners"], corners);
        assert_eq!(region["segments"].as_array().unwrap().len(), 1);
        let gate = &region["gate"];
        assert_eq!(gate["verdict"], "good", "{name}: {gate}");
        assert!(num(&gate["min_scaled_jacobian"]) > least, "{name}: {gate}");
        // the trial grid fills the duct but for the chords of its 16 cells
        let dv = num(&gate["relative_volume_difference"]);
        assert!((-0.03..=1e-9).contains(&dv), "{name}: volume off by {dv}");
        let t = p.topology.as_ref().unwrap();
        assert_eq!(t.blocks.len(), blocks, "{name}");
        block::check(t).unwrap();
        // gridded like any confirmed topology, it has the gate's quality
        let (q, _) = quality(&confirm(t, false).unwrap());
        assert!(
            (q - num(&gate["min_scaled_jacobian"])).abs() < 1e-6,
            "{name}"
        );
    }
}

// Invariant: the cross-field layout is carried through a bend like the
// catalogue's: the blocks break at the bend's ends and every 30°, and the
// singular points keep their place in the turning section, so the bent
// duct is as good as the straight one. Inner vertices placed in space
// instead of in the section would leave the wall in the bend and the gate
// would fold; the straight ducts above cannot show it.
#[test]
fn bent_half_round_duct_keeps_its_layout_through_the_bend() {
    let p = run("bent_half_round", &ducts::bent_half_round());
    let region = one_sweep(&p);
    assert_eq!(region["layout"], "cross_field");
    // two legs and three pieces of 30°, four blocks each
    assert_eq!(region["segments"].as_array().unwrap().len(), 5);
    assert_eq!(p.topology.as_ref().unwrap().blocks.len(), 20);
    let gate = &region["gate"];
    assert_eq!(gate["verdict"], "good", "{gate}");
    assert_eq!(gate["folded_corners"], 0);
    let straight = run("half_round", &ducts::half_round());
    let bar = num(&one_sweep(&straight)["gate"]["min_scaled_jacobian"]);
    assert!(num(&gate["min_scaled_jacobian"]) > bar - 0.02, "{gate}");
}

// Invariant: every layout of a region is measured on the trial grid and
// the best one is recommended, the catalogue's first: a round pipe keeps
// the O-grid of the pipe template (the cross field's O-grid is measured
// and is better by 0.04 only, inside the margin), a slot gets the layout
// of its cross field, whose core is stretched where the template's square
// core leaves cells at 45°, and the picture gives the number of the other
// layout. A fixed order (template first whenever it passes) recommends
// the poor O-grid for the slot; the best number alone, without the
// margin, takes the pipe off the blocking of its hand template for a gain
// no engineer would see. A layout chosen by name is taken as chosen and
// nothing else is tried.
#[test]
fn the_best_layout_is_recommended_and_the_template_wins_a_near_tie() {
    let pipe = ducts::revolved(
        &[(0.0, 0.5), (1.0, 0.5), (2.0, 0.5), (3.0, 0.5), (4.0, 0.5)],
        64,
    );
    let p = run("pipe", &pipe);
    let region = one_sweep(&p);
    assert_eq!(region["layout"], "ogrid");
    let (template, field) = (
        num(&tried(region, "ogrid")["min_scaled_jacobian"]),
        num(&tried(region, "cross_field")["min_scaled_jacobian"]),
    );
    // the cross field's layout measures a little better here, but within
    // the margin: the template, the blocking of the hand-blocked pipe,
    // keeps its place
    assert!(
        template > 0.8 && field > template && field < template + LAYOUT_MARGIN,
        "{template} {field}"
    );

    let slot = ducts::slot();
    let p = run("slot", &slot);
    let region = one_sweep(&p);
    assert_eq!(
        region["alternatives"],
        serde_json::json!(["ogrid", "cross_field"])
    );
    assert_eq!(region["layout"], "cross_field");
    let (template, field) = (
        num(&tried(region, "ogrid")["min_scaled_jacobian"]),
        num(&tried(region, "cross_field")["min_scaled_jacobian"]),
    );
    assert!(field > 0.7 && template < 0.55, "{template} {field}");
    assert_eq!(region["gate"]["min_scaled_jacobian"], field);
    assert_eq!(p.topology.as_ref().unwrap().blocks.len(), 5);
    let svg = picture(&p, "slot", &[]);
    assert!(
        svg.contains(&format!("other layouts: ogrid ({template:.2})")),
        "the picture says what the other layout reached"
    );
    // chosen by name: the template, and nothing else is tried
    let (stl, map) = ducts::files(&slot);
    let map: Value = serde_json::from_str(&map).unwrap();
    let choice: BTreeMap<usize, String> = [(0, "ogrid".to_string())].into();
    let p = propose(&stl, &map, &ProposeOptions::default(), &choice).unwrap();
    let region = one_sweep(&p);
    assert_eq!(region["layout"], "ogrid");
    assert_eq!(region["tried"].as_array().unwrap().len(), 1);
}

// Invariant: with a wall spacing asked for, the trial grid of a region has
// it on every wall, and the proposal says what it reached
// (`gate.wall_spacing`). Under the arc of a half round and along the flat
// sides of a slot the blocks of the cross-field layout are up to 2.8 times
// as thick between their edges as at them; the grid generator sets the
// wall cell of every grid line that leaves the wall to its edges' one, so
// the wall cells there are as tall as asked. Spacing set on the block edges
// alone (the grids before December 2026) made them up to twice as tall
// (0.0098 for 0.005 under the arc, 0.0089 median along the slot). The L
// duct's lines run from wall to wall with the two-sided law, which makes
// its end cells as asked (its end slopes made them 0.0056 median, 0.0063
// largest, before that law was corrected); the interpolated grid has them
// all at 0.0050 and the variational smoother lifts a few by up to 10 %
// (largest 0.0055, measured). The picture says it when a wall
// cell is more than 1.5 times as tall as asked. No other test asks a
// proposal for a wall spacing; the grid test of every grid line has one
// block and no proposal.
#[test]
fn the_wall_spacing_a_region_reached_is_reported() {
    let first = 0.005;
    let opts = ProposeOptions {
        first_height: Some(first),
        ..ProposeOptions::default()
    };
    // duct, then the bounds of the median and the largest wall cell
    for (name, d, median_in, largest_below) in [
        ("half_round", ducts::half_round(), (0.95, 1.05), 1.1),
        ("slot", ducts::slot(), (0.95, 1.05), 1.1),
        ("l_duct", ducts::l_duct(), (0.95, 1.05), 1.15),
    ] {
        let p = run_with(&format!("{name}-layers"), &d, &opts);
        let region = one_sweep(&p);
        assert_eq!(region["layout"], "cross_field", "{name}");
        assert_eq!(region["gate"]["verdict"], "good", "{name}");
        let spacing = &region["gate"]["wall_spacing"];
        assert_eq!(num(&spacing["asked"]), first);
        let (median, largest) = (num(&spacing["median"]), num(&spacing["largest"]));
        assert!(
            median > median_in.0 * first && median < median_in.1 * first,
            "{name}: {median}"
        );
        assert!(largest < largest_below * first, "{name}: {largest}");
        let svg = picture(&p, name, &[]);
        assert!(!svg.contains("wall cells up to"), "{name}");
        if name == "half_round" {
            // a wall cell more than 1.5 times as tall as asked is named in
            // the picture
            let mut tall = p;
            let largest = 1.62 * first;
            tall.report["regions"][0]["gate"]["wall_spacing"]["largest"] = largest.into();
            let svg = picture(&tall, name, &[]);
            // the legend's lines wrap: the words of the picture in a row
            let words: Vec<&str> = svg
                .split(['<', '>'])
                .skip(2)
                .step_by(2)
                .flat_map(str::split_whitespace)
                .collect();
            assert!(
                words.join(" ").contains(&format!(
                    "wall cells up to {} tall ({} asked)",
                    digits3(largest),
                    digits3(first)
                )),
                "the picture says how tall the tallest wall cell is"
            );
            assert_eq!(digits3(first), "0.005");
        }
    }
    // nothing asked, nothing reported
    let p = run("half_round", &ducts::half_round());
    assert!(one_sweep(&p)["gate"]["wall_spacing"].is_null());
}

// Invariant: a coil without openings is proposed as one pipe that closes
// on itself: its scaffold is cut open at one section, the stations run
// once round the loop, and the blocks of the last segment end on the
// vertices of the first, so the wall is the only boundary and no face is
// left open inside; the quality is the pipe template's. The coil does not
// lie in a plane, so a frame carried round it comes back turned, and the
// turn has to be taken back along the loop for the O-grid to meet itself.
// A proposal that refused a part without an inlet, left two sets of
// vertices at the cut (a slit across the tube) or closed the O-grid with
// a twist breaks it; the unit tests of the cut and of the carry have no
// scaffold and no round section on a loop out of its plane.
#[test]
fn closed_coil_is_blocked_as_a_pipe_that_closes_on_itself() {
    let p = run("coil", &ducts::coil());
    let region = one_sweep(&p);
    // the section the scaffold was cut open at: the tube's 32-sided
    // section, once
    let section = 0.5 * 32.0 * 0.25 * (std::f64::consts::TAU / 32.0).sin();
    let cut = &p.report["closed_loop"];
    assert!(
        (num(&cut["section_area"]) - section).abs() < 0.01 * section,
        "{cut}"
    );
    assert_eq!(region["closed"], true);
    assert_eq!(region["ends"].as_array().unwrap().len(), 0);
    assert!(num(&region["loop_turn_deg"]).abs() > 5.0, "{region}");
    assert_eq!(region["layout"], "ogrid");
    // five blocks and eight vertices per segment, none for an end
    let segments = region["segments"].as_array().unwrap().len();
    assert!(segments >= 12, "{segments}");
    let file = p.topology.as_ref().unwrap();
    assert_eq!(file.blocks.len(), 5 * segments);
    assert_eq!(file.vertices.len(), 8 * segments);
    let names: Vec<&str> = file.patches.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(names, ["walls"]);
    // as good as the pipe template, and the grid fills the coil: every
    // boundary face is a wall face
    let (q, deg) = quality(file);
    assert!(q > 0.78 && deg < 12.0, "{q} {deg}");
    assert_eq!(region["gate"]["verdict"], "good");
    assert!(
        num(&region["gate"]["relative_volume_difference"]).abs() < 0.03,
        "{}",
        region["gate"]
    );
    let (g, _) = block::grid(file, &default_block_algorithm()).unwrap();
    let wall = file.patches.iter().position(|p| p.name == "walls").unwrap();
    assert!(g.boundary.iter().all(|b| b.1 == wall));
    // the layout of the cross field closes too
    let field = tried(region, "cross_field");
    assert!(num(&field["min_scaled_jacobian"]) > 0.78, "{field}");
    // the picture says what the region is
    let svg = picture(&p, "coil", &[]);
    let words: Vec<&str> = svg.split_whitespace().collect();
    assert!(
        words.join(" ").contains("pipe that closes on itself"),
        "the picture does not name the closed pipe"
    );
}

// Invariant: a part without openings that is no closed tube is refused
// at once with what to do, before any scaffold is built: a pipe whose
// caps are walls has no loop. A proposal that tried to cut it open would
// spend the scaffold's time to say "not a closed tube", and one that took
// it as a closed domain would hand back regions with no flow through
// them.
#[test]
fn a_part_without_openings_and_without_a_loop_is_refused_with_the_way_out() {
    let mut d = ducts::bent_pipe();
    d.roles.fill(0);
    let (stl, map) = ducts::files(&d);
    let map: Value = serde_json::from_str(&map).unwrap();
    let t = std::time::Instant::now();
    let e = match propose(&stl, &map, &ProposeOptions::default(), &BTreeMap::new()) {
        Ok(_) => panic!("a capped pipe without an inlet was proposed"),
        Err(e) => e,
    };
    assert_eq!(e.code, ErrorCode::InvalidPatchMap);
    assert!(
        e.message.contains("no loop") && e.message.contains("patch.set_role"),
        "{}",
        e.message
    );
    assert!(t.elapsed().as_secs_f64() < 1.0);
}

// Invariant: a pipe that turns back past its start (a hook of 270°) is
// blocked like any bent pipe, with the template's quality: the last
// station faces the way the pipe arrives there. Taking its direction from
// the way from the first station to the last (the bug this test came
// with) turns the last loop over, since that way points against the flow
// at the end of a hook. The bends of the other fixtures turn 90°.
#[test]
fn a_pipe_that_turns_back_keeps_its_last_station_the_right_way_round() {
    let p = run("hook", &ducts::hook_pipe());
    let region = one_sweep(&p);
    assert_eq!(region["closed"], false);
    assert_eq!(region["layout"], "ogrid");
    let turn: f64 = region["segments"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| num(&s["turn_deg"]))
        .sum();
    assert!((turn - 270.0).abs() < 6.0, "{turn}");
    let (q, deg) = quality(p.topology.as_ref().unwrap());
    assert!(q > 0.78 && deg < 12.0, "{q} {deg}");
    assert_eq!(region["gate"]["verdict"], "good");
}

// Invariant: a sector of a part of revolution between two symmetry planes
// (a bowl of 45°, its section with sharp corners, also with bumps on its
// wall that are no revolution) is blocked round its axis: the layout of
// its meridional section carried from one cut plane to the other, the
// blocks on the axis split so that none collapses, both cut faces on the
// symmetry patch, the trial grid good and as large as the part. A
// proposal that took the sector for a part without openings (refused: no
// loop), cut its stations off the axis or let a block collapse there
// breaks it; the unit tests of the stations see a cylinder and no gate.
#[test]
fn a_sector_of_a_bowl_is_blocked_round_its_axis() {
    for (name, wave) in [("bowl-sector", 0.0), ("bowl-sector-bumps", 0.25)] {
        let p = run(name, &ducts::bowl_sector(wave, 0.0));
        let r = &p.report;
        assert_eq!(r["complete"], true, "{}", r["regions"]);
        assert!((num(&r["sector"]["angle_deg"]) - 45.0).abs() < 1e-6);
        let axis = &r["sector"]["axis_direction"];
        assert!((num(&axis[2]).abs() - 1.0).abs() < 1e-9, "{axis}");
        let region = &r["regions"][0];
        assert_eq!(region["route"], "sector_blocks", "{region}");
        assert_eq!(region["section"]["on_axis"], true);
        assert_eq!(region["section"]["corners"], 6);
        assert_eq!(region["layout"], "cross_field");
        for end in region["ends"].as_array().unwrap() {
            assert_eq!(end["patch"], "symmetry", "{end}");
        }
        assert_eq!(region["gate"]["verdict"], "good", "{}", region["gate"]);
        assert!(
            num(&region["gate"]["relative_volume_difference"]).abs() < 0.01,
            "{}",
            region["gate"]
        );
        let file = p.topology.as_ref().unwrap();
        assert_eq!(file.blocks.len(), 8);
        let names: Vec<&str> = file.patches.iter().map(|p| p.name.as_str()).collect();
        assert_eq!(names, ["symmetry", "walls"]);
        // the section reaches the axis at its two ends, and its layout
        // has one vertex more on it; nothing else lies on the axis
        let on_axis = file
            .vertices
            .iter()
            .filter(|v| v[0].hypot(v[1]) < 1e-9)
            .count();
        assert_eq!(on_axis, 3);
        let (q, _) = quality(file);
        assert!(q > 0.5, "{name}: {q}");
        // the picture says what the region is
        let svg = picture(&p, name, &[]);
        let words: Vec<&str> = svg.split_whitespace().collect();
        assert!(
            words.join(" ").contains("sector blocked round its axis"),
            "the picture does not name the sector"
        );
    }
}

// Invariant (BC-03, BS-26): the patches KoflCraft proposes for a bare
// sector are the ones its blocking needs. With the head made a wall, the
// bowl sector is blocked exactly as with the map written by hand (the
// same blocks, the same quality), and each cut face ends on its own
// symmetry patch. A proposal of patches that left one cut face in the
// walls or gave the cut faces another role leaves the blocking without
// its sector (refused: a part without openings and no loop); the tests of
// the patch proposal block nothing, and the sector tests read a map
// written by hand.
#[test]
fn the_patches_proposed_for_a_bare_sector_block_it() {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::bowl_sector(0.0, 0.0);
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    assert_eq!(patches.needs_role, ["zmax"]);
    let (map, _) = set_role(&patches.map, "zmax", PatchRole::Wall).unwrap();
    let map = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &map, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    assert_eq!(p.report["complete"], true, "{}", p.report["regions"]);
    let region = &p.report["regions"][0];
    assert_eq!(region["route"], "sector_blocks", "{region}");
    let ends: Vec<&str> = region["ends"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e["patch"].as_str().unwrap())
        .collect();
    assert_eq!(ends, ["symmetry_1", "symmetry_2"]);
    let by_hand = run("bowl-sector", &d);
    let hand = &by_hand.report["regions"][0];
    assert_eq!(
        p.topology.as_ref().unwrap().blocks.len(),
        by_hand.topology.as_ref().unwrap().blocks.len()
    );
    assert_eq!(
        region["gate"]["min_scaled_jacobian"],
        hand["gate"]["min_scaled_jacobian"]
    );
    assert_eq!(
        p.report["sector"]["angle_deg"],
        by_hand.report["sector"]["angle_deg"]
    );
}

// Invariant (BS-31): the gate's non-orthogonality covers the boundary
// faces too, each measured from its cell's volume centroid to its own
// area centroid along its normal, as FoehnCraft's reader measures it, and
// the gate gives the boundary's share apart. The sharp bowl sector at the
// default level has its worst angle at a boundary face: 33.2° there, 17.1°
// between two cells (FoehnCraft reads 33.16° on the same grid). A gate
// that reported the inner faces alone passes it at 17° where the solver
// reads 33°; the unit test of the measure sees no gate, and no other test
// reads the boundary figure.
#[test]
fn the_gate_measures_the_angle_at_boundary_faces_too() {
    let p = run("bowl-sector-angles", &ducts::bowl_sector(0.0, 0.0));
    let gate = &p.report["regions"][0]["gate"];
    let all = num(&gate["max_non_orthogonality_deg"]);
    let boundary = num(&gate["max_boundary_non_orthogonality_deg"]);
    let (g, _) = block::grid(p.topology.as_ref().unwrap(), &default_block_algorithm()).unwrap();
    let (q, _) = quality3d::measure(&g);
    assert!(boundary > 25.0 && q.max_deg < 20.0, "{gate} {q:?}");
    assert_eq!(all, boundary, "{gate}");
}

// Invariant (BS-24): a sector of a ring, a part of revolution that does
// not reach its axis, is blocked round the axis like a sector that does:
// its sections are closed loops, a square one is one block in its section
// (two segments to a quarter turn), and a round one, which has no
// corners, gets the O-grid of a round pipe (five blocks in its section)
// with the quality of the pipe template. Half a ring is the half model of
// the ring: its two cut faces lie in one plane on either side of the axis,
// which is read from the walls. A quarter of 24 facets has every fourth of
// its 17 stations on a facet line, half a ring of 48 every one: there a
// closed loop starts at a point that rounding picks, and corners counted
// from the loop's first point refused both ("does not have the corners of
// the first one in their order"); a round ring had no layout. The other
// sectors of these tests reach the axis, where every section starts.
#[test]
fn a_sector_of_a_ring_is_blocked_round_its_axis() {
    use std::f64::consts::{FRAC_PI_2, PI};
    for (name, d, half, layout, blocks, least) in [
        (
            "ring-quarter-square",
            ducts::ring_sector(&ducts::square_ring_section(), FRAC_PI_2, 24),
            false,
            "h_block",
            2,
            0.95,
        ),
        (
            "ring-half-square",
            ducts::ring_sector(&ducts::square_ring_section(), PI, 48),
            true,
            "h_block",
            4,
            0.95,
        ),
        (
            "ring-quarter-round",
            ducts::ring_sector(&ducts::round_ring_section(), FRAC_PI_2, 24),
            false,
            "ogrid",
            10,
            0.78,
        ),
        (
            "ring-half-round",
            ducts::ring_sector(&ducts::round_ring_section(), PI, 48),
            true,
            "ogrid",
            20,
            0.78,
        ),
    ] {
        let p = run(name, &d);
        let r = &p.report;
        assert_eq!(r["complete"], true, "{name}: {}", r["regions"]);
        assert_eq!(r["sector"]["half_model"], half, "{name}: {}", r["sector"]);
        let turn = if half { 180.0 } else { 90.0 };
        assert!((num(&r["sector"]["angle_deg"]) - turn).abs() < 1e-6);
        let region = &r["regions"][0];
        assert_eq!(region["route"], "sector_blocks", "{name}: {region}");
        assert_eq!(region["section"]["on_axis"], false);
        assert_eq!(region["section"]["corners"], 4);
        assert_eq!(region["layout"], layout, "{name}");
        for end in region["ends"].as_array().unwrap() {
            assert_eq!(end["patch"], "symmetry", "{end}");
        }
        let gate = &region["gate"];
        assert_eq!(gate["verdict"], "good", "{name}: {gate}");
        assert!(num(&gate["min_scaled_jacobian"]) > least, "{name}: {gate}");
        assert!(
            num(&gate["relative_volume_difference"]).abs() < 0.03,
            "{name}: {gate}"
        );
        let file = p.topology.as_ref().unwrap();
        assert_eq!(file.blocks.len(), blocks, "{name}");
    }
}

// Invariant (BS-24): a half model, a part of revolution cut by one
// symmetry plane through its axis, is blocked round that axis as a sector
// of half a turn: the axis is found from its walls (no second plane says
// where it is), the report names it and says the part is a half model,
// both halves of the cut face end on the symmetry patch, and the trial
// grid is good and as large as the part. So is the same bowl with eight
// bumps of 0.06 on its wall (89 % of the wall is round), and the bowl
// turned and moved off the frame, block for block. A proposal that asks
// for two cut planes refuses the part (no openings, no loop: the state
// before this test); a sector started on the other side of the axis runs
// out of the part and has no stations. The sector tests give two planes,
// and the unit tests of the axis block nothing.
#[test]
fn a_half_model_is_blocked_round_the_axis_its_walls_turn_about() {
    // a turn by 0.7 about (1, 2, 3) and a shift
    let k = Vec3::new(1.0, 2.0, 3.0) / 14.0f64.sqrt();
    let turn = |x: Vec3| {
        let (sin, cos) = 0.7f64.sin_cos();
        x * cos + k.cross(x) * sin + k * (k.dot(x) * (1.0 - cos))
    };
    let mut turned = ducts::bowl_half(0.0, 0.0);
    for v in &mut turned.vertices {
        *v = turn(*v) + Vec3::new(3.0, -2.0, 5.0);
    }
    let mut first: Option<(usize, f64)> = None;
    for (name, d, revolved, axis) in [
        (
            "bowl-half",
            ducts::bowl_half(0.0, 0.0),
            1.0,
            Vec3::new(0.0, 0.0, 1.0),
        ),
        (
            "bowl-half-turned",
            turned,
            1.0,
            turn(Vec3::new(0.0, 0.0, 1.0)),
        ),
        (
            "bowl-half-bumps",
            ducts::bowl_half(0.06, 0.0),
            0.893,
            Vec3::new(0.0, 0.0, 1.0),
        ),
    ] {
        let p = run(name, &d);
        let r = &p.report;
        assert_eq!(r["complete"], true, "{name}: {}", r["regions"]);
        let sector = &r["sector"];
        assert_eq!(sector["half_model"], true, "{sector}");
        assert!((num(&sector["angle_deg"]) - 180.0).abs() < 1e-6);
        assert!(
            (num(&sector["revolved"]) - revolved).abs() < 1e-3,
            "{sector}"
        );
        let found = Vec3::new(
            num(&sector["axis_direction"][0]),
            num(&sector["axis_direction"][1]),
            num(&sector["axis_direction"][2]),
        );
        assert!(found.cross(axis).length() < 2e-6, "{name}: {sector}");
        let region = &r["regions"][0];
        assert_eq!(region["route"], "sector_blocks", "{region}");
        assert_eq!(region["section"]["on_axis"], true);
        assert_eq!(region["layout"], "cross_field");
        let ends = region["ends"].as_array().unwrap();
        assert_eq!(ends.len(), 2);
        for end in ends {
            assert_eq!(end["patch"], "symmetry", "{end}");
        }
        assert_eq!(region["gate"]["verdict"], "good", "{}", region["gate"]);
        assert!(
            num(&region["gate"]["relative_volume_difference"]).abs() < 0.01,
            "{}",
            region["gate"]
        );
        // two pairs of segments of 45° round the axis, eight blocks each
        let file = p.topology.as_ref().unwrap();
        assert_eq!(file.blocks.len(), 16);
        let (q, _) = quality(file);
        assert!(q > 0.7, "{name}: {q}");
        // the bowl off the frame is the same blocking
        match (name, first) {
            ("bowl-half", _) => first = Some((file.vertices.len(), q)),
            ("bowl-half-turned", Some((vertices, straight))) => {
                assert_eq!(file.vertices.len(), vertices);
                assert!((q - straight).abs() < 1e-3, "{q} {straight}");
            }
            _ => {}
        }
        let svg = picture(&p, name, &[]);
        let words: Vec<&str> = svg.split_whitespace().collect();
        assert!(
            words
                .join(" ")
                .contains("half model blocked round its axis"),
            "the picture does not name the half model"
        );
    }
}

// Invariant (BS-24, AG-08): a part with one symmetry plane that is no
// half model is refused as any part without openings, and the refusal
// says which sign of a half model it lacks and what a sector needs: the
// bowl with bumps of 0.25 (23 % of its walls turn about the line, 50 %
// are needed), a third of the bowl with one of its two cut faces left a
// wall (the face lies on one side of the axis), an eighth of it left so
// (the second cut face is so large beside the 45° of wall that the line
// is not the axis: a share, and the sentence on the two cut faces of a
// sector that every such refusal ends with), a box with one side a
// symmetry plane (its walls turn about no line). Without the share the
// bowl is taken for a half model though a quarter of its walls say where
// its axis is; without the reach of the cut face the third is taken for
// one and fails at its first station outside the part ("the half-plane
// misses the wall", which names no cause); without the text the engineer
// reads "no inlet and no outlet" on a part that has a symmetry plane and
// is not told what that plane would be for, or that the sector's other
// cut face lacks its role. The unit tests read the rule, not the text.
#[test]
fn a_part_with_one_symmetry_plane_that_is_no_half_model_is_told_why() {
    // a sector with the role symmetry on the cut face in y = 0 alone
    let one_face = |mut d: ducts::Duct| {
        for (t, role) in d.triangles.iter().zip(d.roles.iter_mut()) {
            let y = t.iter().map(|&v| d.vertices[v].y).sum::<f64>();
            if *role == 3 && y > 1e-6 {
                *role = 0;
            }
        }
        d
    };
    // the box [-1, 1] x [0, 1] x [-1, 1], its side y = 0 the symmetry plane
    let mut cube = ducts::Duct {
        vertices: (0..8)
            .map(|i| {
                Vec3::new(
                    if i & 1 == 0 { -1.0 } else { 1.0 },
                    if i & 2 == 0 { 0.0 } else { 1.0 },
                    if i & 4 == 0 { -1.0 } else { 1.0 },
                )
            })
            .collect(),
        ..Default::default()
    };
    for (q, role) in [
        ([0, 1, 5, 4], 3),
        ([2, 6, 7, 3], 0),
        ([0, 4, 6, 2], 0),
        ([1, 3, 7, 5], 0),
        ([0, 2, 3, 1], 0),
        ([4, 5, 7, 6], 0),
    ] {
        cube.triangles
            .extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]]);
        cube.roles.extend([role, role]);
    }
    for (name, d, why) in [
        (
            "deep bumps",
            ducts::bowl_half(0.25, 0.0),
            "23 % of them are a surface of revolution about the best such line, and 50 % are needed. When the part is a half model all the same (bumps, pockets), name its axis in the settings: mesher.axis {\"point\": [0, 0, -0.66",
        ),
        (
            "one cut face of a third",
            one_face(ducts::bowl_third()),
            "the symmetry face lies on one side of that line only",
        ),
        (
            "one cut face of an eighth",
            one_face(ducts::bowl_sector(0.0, 0.0)),
            "% of them are a surface of revolution about the best such line",
        ),
        ("box", cube, "here they turn about no such line"),
    ] {
        let (stl, map) = ducts::files(&d);
        let map: Value = serde_json::from_str(&map).unwrap();
        let e = match propose(&stl, &map, &ProposeOptions::default(), &BTreeMap::new()) {
            Ok(p) => panic!("{name}: proposed, {}", p.report["regions"]),
            Err(e) => e,
        };
        assert_eq!(e.code, ErrorCode::InvalidPatchMap, "{name}");
        assert!(
            name == "one cut face of a third"
                || e.message
                    .contains("name its axis in the settings: mesher.axis"),
            "{name}: {}",
            e.message
        );
        assert!(
            e.message.contains("no inlet and no outlet")
                && e.message.contains("as a half model")
                && e.message.contains(why)
                && e.message
                    .contains("needs the role symmetry on both of its cut faces"),
            "{name}: {}",
            e.message
        );
    }
}

// Invariant (BS-24, BS-30): the axis of a half model named in the
// settings (`mesher.axis`) is the axis it is blocked round, whatever share
// of its walls turns about it: the half bowls with eight bumps of 0.25 and
// of 0.4 (23 % of their walls turn about the best line; refused without
// the setting, test above) are blocked as the plain half bowl is, the
// report and the picture say that the axis came from the settings, and
// the report gives the best line of the walls beside it. The plain half
// bowl about the line its walls give, named from another of its points
// and the other way round, is the same blocking (its corners within 1e-5
// of 9). A named axis that is wrong leaves the region not blocked, and its
// reason says that the axis came from the settings and gives the line of
// the walls. An axis that cannot be one is refused with the reason: a
// line out of the cut plane (by how much, and what is taken as rounding),
// a line beside the cut face, a part with two cut planes (a sector, whose
// axis is the line its planes meet in) and a part with an inlet and an
// outlet. Without the setting the bumpy bowls stay refused; an axis taken
// on a part with two planes would turn the sector about another line than
// its planes say, and one ignored on a pipe would leave the engineer
// believing it was used. The tests above find the axis from the walls.
#[test]
fn a_half_model_is_blocked_round_the_axis_the_settings_name() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let hand = |point: Vec3, direction: Vec3| ProposeOptions {
        axis: Some(HandAxis { point, direction }),
        ..ProposeOptions::default()
    };
    let found = run("bowl-half-found", &ducts::bowl_half(0.0, 0.0));
    assert_eq!(found.report["sector"]["axis_from"], "walls");
    let found_file = found.topology.as_ref().unwrap();
    for (name, opts) in [
        ("bowl-half-named", hand(Vec3::ZERO, z)),
        (
            "bowl-half-named-down",
            hand(Vec3::new(0.0, 0.0, 7.0), z * -3.0),
        ),
    ] {
        let p = run_with(name, &ducts::bowl_half(0.0, 0.0), &opts);
        assert_eq!(p.report["sector"]["axis_from"], "settings", "{name}");
        assert_eq!(
            p.report["sector"]["axis_point"],
            found.report["sector"]["axis_point"]
        );
        assert_eq!(
            p.report["sector"]["axis_direction"],
            found.report["sector"]["axis_direction"]
        );
        // the same blocks; their corners to the tolerance of the cross
        // field's solve (the two lines differ in the last digits)
        let file = p.topology.as_ref().unwrap();
        assert_eq!(file.blocks, found_file.blocks, "{name}");
        for (a, b) in file.vertices.iter().zip(&found_file.vertices) {
            let off = (0..3).map(|i| (a[i] - b[i]).abs()).fold(0.0, f64::max);
            assert!(off < 1e-5, "{name}: {a:?} {b:?}");
        }
    }
    for wave in [0.25, 0.4] {
        let name = format!("bowl-half-bumps-{wave}-named");
        let p = run_with(&name, &ducts::bowl_half(wave, 0.0), &hand(Vec3::ZERO, z));
        let r = &p.report;
        assert_eq!(r["complete"], true, "{name}: {}", r["regions"]);
        let sector = &r["sector"];
        assert_eq!(sector["half_model"], true, "{sector}");
        assert_eq!(sector["axis_from"], "settings", "{sector}");
        // the share of all the wall, the head and the floor counted
        assert!(num(&sector["revolved"]) < 0.75, "{sector}");
        let region = &r["regions"][0];
        assert_eq!(region["axis"]["from"], "settings", "{region}");
        assert_eq!(region["gate"]["verdict"], "good", "{}", region["gate"]);
        assert!(
            num(&region["gate"]["relative_volume_difference"]).abs() < 0.01,
            "{}",
            region["gate"]
        );
        let file = p.topology.as_ref().unwrap();
        assert_eq!(file.blocks.len(), 16);
        let (q, _) = quality(file);
        assert!(q > 0.7, "{name}: {q}");
        let svg = picture(&p, &name, &[]);
        let words: Vec<&str> = svg.split_whitespace().collect();
        assert!(
            words
                .join(" ")
                .contains("half model blocked round the axis the settings name"),
            "the picture does not say where the axis came from"
        );
        // the best line from the walls beside the named one: the same line,
        // about which too little turns for the walls to say it alone
        let walls = &sector["walls_axis"];
        assert!(num(&walls["turned"]) < 0.5, "{walls}");
        assert_eq!(walls["direction"], serde_json::json!([0.0, 0.0, 1.0]));
    }
    // a named axis that is wrong: the region is not blocked, and its reason
    // says the axis came from the settings and gives the line of the walls
    // (here turned by 10° in the plane, about which the section has seven
    // corners and no layout)
    let (s, c) = 10.0f64.to_radians().sin_cos();
    let p = run_with(
        "bowl-half-tilted",
        &ducts::bowl_half(0.0, 0.0),
        &hand(Vec3::ZERO, Vec3::new(s, 0.0, c)),
    );
    assert_eq!(p.report["complete"], false);
    let reason = p.report["regions"][0]["reason"].as_str().unwrap();
    assert!(
        reason.contains("The axis is the one the settings name (mesher.axis)")
            && reason.contains(
                "the best line the walls give is {\"point\": [0, 0, -0.68981], \"direction\": [0, 0, 1]} (100 %"
            ),
        "{reason}"
    );
    let (s, c) = 5.0f64.to_radians().sin_cos();
    for (name, d, opts, why) in [
        (
            "out of the plane",
            ducts::bowl_half(0.25, 0.0),
            hand(Vec3::ZERO, Vec3::new(0.0, s, c)),
            "the direction given leaves that plane by 5.0° and the point by 0.000 (up to 1° and 0.092",
        ),
        (
            "beside the cut face",
            ducts::bowl_half(0.25, 0.0),
            hand(Vec3::new(3.5, 0.0, 0.0), z),
            "lies on one side of the line given only",
        ),
        (
            "a sector",
            ducts::bowl_third(),
            hand(Vec3::ZERO, z),
            "this part has two symmetry planes, and the axis of a sector between two planes is the line they meet in",
        ),
        (
            "a pipe",
            ducts::bent_pipe(),
            hand(Vec3::ZERO, z),
            "this part has an inlet or an outlet",
        ),
    ] {
        let (stl, map) = ducts::files(&d);
        let map: Value = serde_json::from_str(&map).unwrap();
        let e = match propose(&stl, &map, &opts, &BTreeMap::new()) {
            Ok(p) => panic!("{name}: proposed, {}", p.report["regions"]),
            Err(e) => e,
        };
        assert_eq!(e.code, ErrorCode::InvalidArguments, "{name}");
        assert!(
            e.message.contains("mesher.axis") && e.message.contains(why),
            "{name}: {}",
            e.message
        );
    }
}

// Invariant (BS-24): a half model whose wall is curved where it meets
// the axis is blocked round it: half a dome of depth 1 under a flat head
// of radius 2 and half a ball of radius 2 under one, each 48 facets
// round. The blocks at the axis put their corners on the curved wall, as
// every other block does. They lay on a chord of the wall, 8.7e-4 and
// 5.2e-4 under its curved (Phong) surface, where block.check allows
// 4.6e-4 and 4.9e-4, and no dome under a flat head was blocked. The other
// half models meet the axis with flat walls, a head and a cone, where a
// chord is on the wall; the unit test of the kite has an exact ball.
#[test]
fn a_half_dome_under_a_flat_head_is_blocked_round_its_axis() {
    for (name, depth) in [("half-dome", 1.0), ("half-ball", 2.0)] {
        let p = run(name, &ducts::dome_half(depth));
        let r = &p.report;
        assert_eq!(r["complete"], true, "{name}: {}", r["regions"]);
        assert_eq!(r["sector"]["half_model"], true, "{name}");
        let region = &r["regions"][0];
        assert_eq!(region["route"], "sector_blocks", "{name}: {region}");
        let gate = &region["gate"];
        assert_eq!(gate["verdict"], "good", "{name}: {gate}");
        assert!(num(&gate["min_scaled_jacobian"]) > 0.75, "{name}: {gate}");
        assert!(
            num(&gate["relative_volume_difference"]).abs() < 0.03,
            "{name}: {gate}"
        );
        assert_eq!(p.topology.as_ref().unwrap().blocks.len(), 16, "{name}");
    }
}

// Invariant (BS-07, BS-22): a block corner on a sharp rim of the wall
// lies on the wall on either side of the rim, wherever the stations fall
// between its facet lines. Half the chamber with a bowl, with 45, 47, 49
// and 63 facets round: the stations every 45° fall between facet lines,
// where the flat head and the crown end on chords of the rim and the
// liner bulges past them. The proposal puts a corner on the one or the
// other, and block.check measured it from the side of the nearest flat
// triangle, a tie at the rim: corners 2.2e-3 and 1.7e-3 off where 9.2e-4
// is allowed, and no layout passed. With 31, 48 and 50 facets the ties
// fell the right way; the other half-model tests have 48.
#[test]
fn a_half_bowl_is_blocked_whatever_number_of_facets_its_rims_have() {
    for steps in [45, 47, 49, 63] {
        let name = format!("bowl-half-{steps}");
        let p = run(&name, &ducts::bowl_half_facets(steps));
        let r = &p.report;
        assert_eq!(r["complete"], true, "{name}: {}", r["regions"]);
        let gate = &r["regions"][0]["gate"];
        assert_eq!(gate["verdict"], "good", "{name}: {gate}");
        assert!(num(&gate["min_scaled_jacobian"]) > 0.75, "{name}: {gate}");
        assert_eq!(p.topology.as_ref().unwrap().blocks.len(), 16, "{name}");
    }
}

// Invariant (BS-24): a whole part of revolution, without openings and
// without symmetry faces, is blocked round the axis its walls turn about,
// through a whole turn that closes on itself: the bowl, a tank whose
// walls meet the axis curved at both ends, a dome under a flat head, and
// the bowl whose flat head is tessellated without a vertex where the axis
// meets it (a fan from one point of its inner ring, as CAD programs do),
// so that the axis passes through the middle of a facet. Each is one
// region with no ends, the blocks go once round (the volume of the trial
// grid within 3 % of the part's; the tank's coarse cells on its two balls
// lose 12 %, as for its half), and the report says it is a whole part
// with the axis from the walls. Such a part was refused as a part without
// openings and without a loop; a section that stopped short of the axis
// in a facet, or a sweep that did not close, breaks it. The half-model
// tests have a cut face; the unit tests of the fit block nothing.
#[test]
fn a_whole_part_of_revolution_is_blocked_round_the_axis_its_walls_turn_about() {
    for (name, d, blocks) in [
        ("bowl-whole", ducts::bowl_whole(0.0, 0.0), 32),
        (
            "tank-whole",
            ducts::revolved_whole(&ducts::tank_section(), 96),
            44,
        ),
        (
            "dome-whole",
            ducts::revolved_whole(&ducts::dome_section(1.0), 96),
            32,
        ),
        ("bowl-whole-fan-head", ducts::bowl_whole_fan_head(), 32),
    ] {
        let p = run(name, &d);
        let r = &p.report;
        assert_eq!(r["complete"], true, "{name}: {}", r["regions"]);
        let sector = &r["sector"];
        assert_eq!(sector["whole_part"], true, "{name}");
        assert_eq!(sector["half_model"], false, "{name}");
        assert_eq!(sector["angle_deg"], 360.0, "{name}");
        assert_eq!(sector["axis_from"], "walls", "{name}");
        assert_eq!(
            sector["axis_direction"],
            serde_json::json!([0.0, 0.0, 1.0]),
            "{name}"
        );
        let region = &r["regions"][0];
        assert_eq!(region["route"], "sector_blocks", "{name}: {region}");
        assert_eq!(region["closed"], true, "{name}");
        assert_eq!(region["ends"], serde_json::json!([]), "{name}");
        let gate = &region["gate"];
        assert_eq!(gate["verdict"], "good", "{name}: {gate}");
        assert!(num(&gate["min_scaled_jacobian"]) > 0.7, "{name}: {gate}");
        if name != "tank-whole" {
            assert!(
                num(&gate["relative_volume_difference"]).abs() < 0.03,
                "{name}: {gate}"
            );
        }
        assert_eq!(p.topology.as_ref().unwrap().blocks.len(), blocks, "{name}");
        let svg = picture(&p, name, &[]);
        let words: Vec<&str> = svg.split_whitespace().collect();
        assert!(
            words
                .join(" ")
                .contains("part of revolution blocked round its axis"),
            "{name}: the picture does not say what the part is"
        );
    }
}

// Invariant (BS-24, BS-25): a part of revolution with sudden steps is
// blocked round its axis: a pipe that steps out into a chamber and back
// into a pipe, whole. The meridional section has a re-entrant corner at
// each step, and a line of the cross field leaves each along the pipe's
// wall. With the two pipes alike the two lines run into each other head
// on; with the outlet pipe 0.05 narrower they pass a third of a mesh
// size apart. Each line now ends at the corner it reaches, and the two
// lines between the same corners are one: the chamber's core is one patch
// across. Before, the head-on lines ran on along the wall past the corner
// and the sweep found an edge open inside the section; side by side they
// left a patch with three corners. Half of the chamber, cut through its
// axis, is blocked the same way. The unit test of the layout runs the
// same sections without the sweep round the axis; no other part of
// revolution has two steps.
#[test]
fn a_stepped_chamber_is_blocked_round_its_axis() {
    for (name, d, whole, blocks) in [
        (
            "stepped",
            ducts::revolved_whole(&ducts::stepped_section(1.0), 96),
            true,
            44,
        ),
        (
            "stepped-narrower-outlet",
            ducts::revolved_whole(&ducts::stepped_section(0.95), 96),
            true,
            44,
        ),
        (
            "stepped-half",
            ducts::revolved_half(&ducts::stepped_section(1.0)),
            false,
            22,
        ),
    ] {
        let p = run(name, &d);
        let r = &p.report;
        assert_eq!(r["complete"], true, "{name}: {}", r["regions"]);
        assert_eq!(r["sector"]["whole_part"], whole, "{name}");
        assert_eq!(r["sector"]["half_model"], !whole, "{name}");
        let region = &r["regions"][0];
        assert_eq!(region["route"], "sector_blocks", "{name}: {region}");
        assert_eq!(region["layout"], "cross_field", "{name}");
        assert_eq!(region["section"]["corners"], 8, "{name}: {region}");
        let gate = &region["gate"];
        assert_eq!(gate["verdict"], "good", "{name}: {gate}");
        assert!(num(&gate["min_scaled_jacobian"]) > 0.7, "{name}: {gate}");
        assert_eq!(p.topology.as_ref().unwrap().blocks.len(), blocks, "{name}");
    }
}

/// The area of the grid's boundary faces of each patch, by name.
fn patch_areas(file: &TopologyFile) -> BTreeMap<String, f64> {
    let (g, _) = block::grid(file, &default_block_algorithm()).unwrap();
    let mut out = BTreeMap::new();
    for (quad, patch, _) in &g.boundary {
        let [a, b, c, d] = quad.map(|i| g.points[i]);
        *out.entry(file.patches[*patch].name.clone()).or_insert(0.0) +=
            0.5 * (c - a).cross(d - b).length();
    }
    out
}

// Invariant (BS-25, BS-31): where the pipe after a stepped chamber is
// narrower than the pipe before it, the line along the first pipe's wall
// and the line along the second's are one line of the section's layout,
// which runs from the first step's corner to the second's, so the ring at
// the pipes' radius narrows along the chamber. With the outlet pipe 0.4
// against 0.5 the joined grid keeps the angles of a chamber between alike
// pipes (8.7°, its skewness 0.21). Breaking change: the line kept at the
// narrower pipe's radius across the chamber, rising to the step's corner
// only in its first cells, where the cells on either side taper opposite
// ways along 0.4 of length and 0.1 across (40° and skewness 0.65, as a
// solver reads them). The other stepped chambers have pipes alike.
#[test]
fn a_ring_runs_from_step_to_step_where_the_outlet_pipe_is_narrower() {
    let name = "stepped-chamber-narrower-outlet";
    let p = run(name, &ducts::stepped_chamber_to(false, 36, 0.4));
    let s = &p.report["revolved_stretch"];
    assert_eq!(
        p.report["complete"], true,
        "{name}: {}",
        p.report["regions"]
    );
    assert_eq!(s["ends"][1]["join"], "conformal", "{name}: {s}");
    let gate = &s["joined_gate"];
    assert_eq!(gate["verdict"], "good", "{name}: {gate}");
    assert!(
        num(&gate["max_non_orthogonality_deg"]) < 12.0,
        "{name}: {gate}"
    );
    assert!(num(&gate["max_skewness"]) < 0.3, "{name}: {gate}");
}

// Invariant (BS-24, BS-25): a part with openings whose walls turn about an
// axis over a stretch with steps, a stepped chamber between two bends, is
// blocked complete: the stretch is cut off at the rings where the bends
// begin and blocked round its axis as one region, each bend beyond by its
// pipe; the bend's region at a cut takes the layout of the stretch's faces
// there, so the two sides are welded into one grid: no patch is left on a
// cut, and every block face in a cut plane is the face of two blocks; the
// stretch's cells along the axis grow from the pipe's at each cut, and its
// cells across the axis from the cells nearer the axis (the chamber's outer
// ring, one cell across, beside the thinner cells of the pipe's radius).
// Where the stretch reaches an opening square to the axis at the end of
// the part, that opening is its end. Breaking change: the stretch route
// taken out (main blocks 17 to 25 % of these parts: the chamber is a box
// and a remainder of the flow potential), the block corners on a rim left
// on the flat cap (off the curved wall by more than block.check allows),
// the pieces beyond not blocked, the bend's own layout kept at a cut (two
// interface patches, 60 cells against 48), the weld left out or the counts
// of a sheet through a cut left apart (block.check refuses the faces),
// the grading along the axis left out or fed the wrong cells beside a cut
// (the stretch's first cells 9 to 10 times the pipe's), the grading
// across the axis left out or its result not kept (a radial jump of 8 in
// the chamber), or the picture without the words for the stretch. No other
// test has a part with openings and a revolved stretch.
#[test]
fn a_stepped_chamber_between_bends_is_cut_off_and_blocked_round_its_axis() {
    // facets round that put block corners between facet corners, where a
    // corner on the flat cap is off the curved wall
    for (name, low_bend, sides) in [
        ("stepped-chamber-two-bends", true, 28),
        ("stepped-chamber-one-bend", false, 36),
    ] {
        let p = run(name, &ducts::stepped_chamber(low_bend, sides));
        let r = &p.report;
        assert_eq!(r["complete"], true, "{name}: {}", r["regions"]);
        let s = &r["revolved_stretch"];
        assert_eq!(s["blocked"], true, "{name}: {s}");
        assert_eq!(s["ends"][0]["cut"], low_bend, "{name}: {s}");
        assert_eq!(s["ends"][1]["cut"], true, "{name}: {s}");
        for (end, x) in [(0, 0.0), (1, 7.0)] {
            let point = &s["ends"][end]["point"];
            assert!((num(&point[0]) - x).abs() < 1e-6, "{name}: {s}");
            assert!(num(&point[1]).abs() < 1e-6 && num(&point[2]).abs() < 1e-6);
        }
        let regions = r["regions"].as_array().unwrap();
        assert_eq!(regions.len(), if low_bend { 3 } else { 2 }, "{name}");
        let stretch = &regions[0];
        assert_eq!(stretch["kind"], "revolved_stretch", "{name}");
        assert_eq!(stretch["route"], "sector_blocks", "{name}: {stretch}");
        // the picture says it in words
        assert!(
            picture(&p, name, &[]).contains("stretch along the axis cut off and blocked round it"),
            "{name}"
        );
        assert_eq!(stretch["gate"]["verdict"], "good", "{name}: {stretch}");
        assert!(num(&stretch["gate"]["min_scaled_jacobian"]) > 0.7, "{name}");
        // each cut joined: the bend beyond took the layout of the
        // stretch's faces there, and the two ends name each other
        let cuts: Vec<(usize, f64)> = if low_bend {
            vec![(0, 0.0), (1, 7.0)]
        } else {
            vec![(1, 7.0)]
        };
        // the part's own end is no cut and has no join
        if !low_bend {
            assert!(s["ends"][0].get("join").is_none(), "{name}: {s}");
        }
        for &(end, _) in &cuts {
            assert_eq!(s["ends"][end]["join"], "conformal", "{name}: {s}");
            let other = num(&stretch["ends"][end]["region"]) as usize;
            assert_eq!(stretch["ends"][end]["kind"], "joined", "{name}: {stretch}");
            assert!(stretch["ends"][end].get("patch").is_none(), "{name}");
            let bend = &regions[other];
            assert_eq!(bend["layout"], "joined", "{name}: {bend}");
            let back = bend["ends"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|e| e["kind"] == "joined" && e["region"] == 0)
                .count();
            assert_eq!(back, 1, "{name}: {bend}");
        }
        for bend in &regions[1..] {
            assert_eq!(bend["route"], "sweep_blocks", "{name}: {bend}");
            assert_eq!(bend["gate"]["verdict"], "good", "{name}: {bend}");
        }
        // one grid: no patch on a cut, and each block face in a cut plane
        // is the face of two blocks (twelve faces: the kites and the ring)
        let topology = &r["topology"];
        let names: Vec<&str> = topology["patches"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| p["name"].as_str().unwrap())
            .collect();
        assert_eq!(names.len(), 3, "{name}: {names:?}");
        for want in ["walls", "inlet", "outlet"] {
            assert!(names.contains(&want), "{name}: {names:?}");
        }
        let file = p.topology.as_ref().unwrap();
        for &(_, x) in &cuts {
            let mut faces: BTreeMap<[usize; 4], usize> = BTreeMap::new();
            for b in &file.blocks {
                for f in [
                    [0, 1, 2, 3],
                    [4, 5, 6, 7],
                    [0, 1, 5, 4],
                    [1, 2, 6, 5],
                    [2, 3, 7, 6],
                    [3, 0, 4, 7],
                ] {
                    let mut face = f.map(|i| b.vertices[i]);
                    if face.iter().all(|&v| (file.vertices[v][0] - x).abs() < 1e-6) {
                        face.sort_unstable();
                        *faces.entry(face).or_default() += 1;
                    }
                }
            }
            assert_eq!(faces.len(), 12, "{name}: x = {x}");
            assert!(faces.values().all(|&c| c == 2), "{name}: {faces:?}");
        }
        // the joined grid passed the gate as one
        assert_eq!(s["joined_gate"]["verdict"], "good", "{name}: {s}");
        assert!(quality(file).0 > 0.7, "{name}");
        // the stretch's cells along the axis were graded to the pipe's at
        // each cut: the first cells on its side of a cut are about as long
        // as the pipe's (they were 9 to 10 times as long); its cells across
        // the axis were graded from the cells nearer it: the chamber's
        // outer ring took more cells, and the gate's largest jump between
        // two cells is no longer the ring's (11.5 at the cuts before the
        // grading along the axis, 8.0 to 8.2 across the chamber before the
        // grading across it, 1.7 now)
        let along = &s["along_axis"];
        assert_eq!(
            along["beside_cuts"].as_array().map(Vec::len),
            Some(cuts.len()),
            "{name}: {along}"
        );
        assert!(num(&along["raised"]) >= 1.0, "{name}: {along}");
        let across = &s["across_axis"];
        assert!(num(&across["sheets"]) >= 1.0, "{name}: {across}");
        assert!(num(&across["raised"]) >= 1.0, "{name}: {across}");
        assert!(num(&s["joined_gate"]["max_growth"]) < 2.5, "{name}: {s}");
        let t = file.topology().unwrap();
        let range = |g: &Value| {
            let first = num(&g["blocks"]["first"]) as usize;
            first..first + num(&g["blocks"]["count"]) as usize
        };
        for &(end, x) in &cuts {
            let at: Vec<usize> = (0..file.vertices.len())
                .filter(|&v| (file.vertices[v][0] - x).abs() < 1e-6)
                .collect();
            let bend = &regions[num(&stretch["ends"][end]["region"]) as usize];
            let mean = |range| {
                let c = grade::cells_beside(&t, range, &at, Vec3::ZERO, Vec3::new(1.0, 0.0, 0.0))
                    .unwrap();
                c.iter().sum::<f64>() / c.len() as f64
            };
            let (own, pipe) = (mean(range(stretch)), mean(range(bend)));
            assert!(
                own / pipe < 1.6 && pipe / own < 1.6,
                "{name} x = {x}: {own} {pipe}"
            );
        }
        // the regions share out the whole part, and the pieces beyond were
        // scaffolded at the size of the whole part
        let shares: f64 = regions.iter().map(|g| num(&g["volume_share"])).sum();
        assert!((shares - 1.0).abs() < 0.01, "{name}: {shares}");
        let size = (num(&r["volume"]) / (0.118 * 150_000.0)).cbrt();
        assert!(
            (num(&r["settings"]["scaffold_size"]) / size - 1.0).abs() < 1e-4,
            "{name}: {}",
            r["settings"]
        );
        let walls = topology["patches"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == "walls")
            .map(|p| p["block_faces"].as_u64());
        assert_eq!(
            topology["wall_surface"]["block_faces"].as_u64(),
            walls.flatten(),
            "{name}: {topology}"
        );
    }
}

// Invariant (BS-24): a cut whose pipe beyond does not take the layout of
// the stretch's faces (the engineer chose another one for its region)
// stays an interface: two patches of the role `interface`, off the wall
// surface, both covering the disc of the pipe with as many cells round,
// and the report says why the cut was not joined. Breaking change: the
// join forced over the engineer's choice, the cut faces left on the wall
// surface or without a patch (a hole in the grid's boundary), the count
// round the axis left to the cell size (8 cells round the cut against 16
// on the pipe: an 8 % gap), or no reason given. The test above has every
// cut joined.
#[test]
fn a_cut_stays_an_interface_where_the_pipe_beyond_takes_another_layout() {
    let name = "stepped-chamber-one-bend-ogrid";
    let (stl, map) = ducts::files(&ducts::stepped_chamber(false, 36));
    let map: Value = serde_json::from_str(&map).unwrap();
    let choice: BTreeMap<usize, String> = [(1, "ogrid".to_string())].into();
    let p = propose(&stl, &map, &ProposeOptions::default(), &choice).unwrap();
    dump(name, &stl, &p);
    let r = &p.report;
    assert_eq!(r["complete"], true, "{}", r["regions"]);
    let s = &r["revolved_stretch"];
    assert_eq!(s["ends"][1]["join"], "interface", "{s}");
    let why = s["ends"][1]["join_reason"].as_str().unwrap();
    assert!(why.contains("ogrid was chosen"), "{why}");
    let bend = &r["regions"][1];
    assert_eq!(bend["layout"], "ogrid", "{bend}");
    assert_eq!(bend["alternatives"][0], "joined", "{bend}");
    let cut = bend["ends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["kind"] == "cut")
        .unwrap();
    let sides = [
        "cut_0_end".to_string(),
        cut["patch"].as_str().unwrap().to_string(),
    ];
    let topology = &r["topology"];
    for side in &sides {
        let patch = topology["patches"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == side.as_str())
            .unwrap();
        assert_eq!(patch["role"], "interface", "{topology}");
    }
    // off the wall surface: its faces are those of the walls alone
    let walls = topology["patches"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == "walls")
        .map(|p| p["block_faces"].as_u64());
    assert_eq!(
        topology["wall_surface"]["block_faces"].as_u64(),
        walls.flatten(),
        "{topology}"
    );
    // both sides cover the disc of the pipe's radius 0.5
    let areas = patch_areas(p.topology.as_ref().unwrap());
    let disc = std::f64::consts::PI * 0.25;
    let cut: Vec<f64> = sides.iter().map(|k| areas[k]).collect();
    for a in &cut {
        assert!((a / disc - 1.0).abs() < 0.03, "{areas:?}");
    }
    assert!(cut[0].max(cut[1]) / cut[0].min(cut[1]) < 1.02, "{areas:?}");
}

// Invariant (BS-24): the axis of a whole part can be named by hand
// (mesher.axis), for a part whose walls do not say it: a ball turns about
// every line through its centre, and eight deep bumps round the bowl leave
// a quarter of its wall turning about its axis. Both are refused without
// the setting, with the way out (the setting, and the walls' best line
// when there is one), and blocked round the line named. The line the
// walls give, named, blocks the bowl exactly as found; a pocket on one
// side pulls the line the walls give off the axis, so the bowl is not
// blocked, and the reason names that line and the setting (not so for a
// part all of whose walls turn about the line, a disc with a knife edge,
// which fails for its section); a part with a handle (a coil) keeps its
// route of a closed tube and refuses the setting. A route that took a ball's arbitrary line, refused a named
// axis on a whole part, or left the engineer without the setting breaks
// it. The half-model tests name an axis in a cut plane.
#[test]
fn a_whole_part_is_blocked_round_the_axis_the_settings_name() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let hand = |point: Vec3| ProposeOptions {
        axis: Some(HandAxis {
            point,
            direction: z,
        }),
        ..ProposeOptions::default()
    };
    let ball = ducts::revolved_whole(&ducts::ball_section(), 48);
    let refused = |d: &ducts::Duct| {
        let (stl, map) = ducts::files(d);
        let map: Value = serde_json::from_str(&map).unwrap();
        match propose(&stl, &map, &ProposeOptions::default(), &BTreeMap::new()) {
            Ok(p) => panic!("proposed: {}", p.report["regions"]),
            Err(e) => e,
        }
    };
    for (name, d, why) in [
        ("ball", &ball, "here they turn about no single line"),
        (
            "deep bumps",
            &ducts::bowl_whole(0.25, 0.0),
            "here 23 % of them are a surface of revolution about the best line, and 50 % are needed. When the part is one all the same (bumps, pockets, a ball), name its axis in the settings: mesher.axis {\"point\": [0, 0, -0.5857], \"direction\": [0, 0, 1]}",
        ),
    ] {
        let e = refused(d);
        assert_eq!(e.code, ErrorCode::InvalidPatchMap, "{name}");
        assert!(e.message.contains(why), "{name}: {}", e.message);
        let p = run_with(name, d, &hand(Vec3::ZERO));
        let r = &p.report;
        assert_eq!(r["complete"], true, "{name}: {}", r["regions"]);
        assert_eq!(r["sector"]["whole_part"], true, "{name}");
        assert_eq!(r["sector"]["axis_from"], "settings", "{name}");
        assert_eq!(r["regions"][0]["gate"]["verdict"], "good", "{name}");
        let svg = picture(&p, name, &[]);
        let words: Vec<&str> = svg.split_whitespace().collect();
        assert!(
            words
                .join(" ")
                .contains("part of revolution blocked round the axis the settings name"),
            "{name}: the picture does not say where the axis came from"
        );
    }
    // the bowl's own axis, named from another point on it and the other
    // way along it: as found
    let found = run("bowl-whole-found", &ducts::bowl_whole(0.0, 0.0));
    let named = run_with(
        "bowl-whole-named",
        &ducts::bowl_whole(0.0, 0.0),
        &ProposeOptions {
            axis: Some(HandAxis {
                point: Vec3::new(0.0, 0.0, 5.0),
                direction: z * -3.0,
            }),
            ..ProposeOptions::default()
        },
    );
    assert_eq!(
        named.report["sector"]["axis_direction"],
        found.report["sector"]["axis_direction"]
    );
    assert_eq!(
        named.report["sector"]["axis_point"],
        found.report["sector"]["axis_point"]
    );
    assert_eq!(
        named.report["regions"][0]["gate"]["min_scaled_jacobian"],
        found.report["regions"][0]["gate"]["min_scaled_jacobian"]
    );
    // a pocket on one side: the walls' line is 0.02 off, the head's
    // middle off the wall
    let p = run("bowl-whole-pocket", &ducts::bowl_whole_pocket(0.3));
    assert_eq!(p.report["complete"], false);
    let reason = p.report["regions"][0]["reason"].as_str().unwrap();
    assert!(
        reason.contains(
            "The axis is the line the walls turn about, {\"point\": [-0.0213, 0, -0.5953]"
        ) && reason.contains("Name the axis in the settings when it is known: mesher.axis"),
        "{reason}"
    );
    let p = run_with(
        "bowl-whole-pocket-named",
        &ducts::bowl_whole_pocket(0.3),
        &hand(Vec3::ZERO),
    );
    assert_eq!(p.report["complete"], true, "{}", p.report["regions"]);
    // a disc with a knife edge, round about its axis: not blocked for its
    // section, and the axis is not to blame
    let p = run(
        "knife-disc-whole",
        &ducts::revolved_whole(&ducts::knife_rim_section(), 96),
    );
    assert_eq!(p.report["complete"], false);
    let reason = p.report["regions"][0]["reason"].as_str().unwrap();
    assert!(
        reason.contains("knife edge") && !reason.contains("mesher.axis"),
        "{reason}"
    );
    // a coil: a closed tube, no axis to name
    let (stl, map) = ducts::files(&ducts::coil());
    let map: Value = serde_json::from_str(&map).unwrap();
    let e = match propose(&stl, &map, &hand(Vec3::ZERO), &BTreeMap::new()) {
        Ok(_) => panic!("a coil took an axis"),
        Err(e) => e,
    };
    assert_eq!(e.code, ErrorCode::InvalidArguments);
    assert!(
        e.message
            .contains("this part has a handle (a ring, a coil) and is blocked as a closed tube"),
        "{}",
        e.message
    );
}

// Invariant (BC-03, BS-24): the patches KoflCraft proposes for a bare
// whole part of revolution are the ones its blocking needs: no cut face,
// and the flat head, a round plane face like a pipe's end, an opening
// without a role for the engineer to give one. Made a wall, the whole bowl
// is blocked exactly as with the map written by hand. A proposal of
// patches that took part of the round wall for a cut face, or a blocking
// that read the head differently, breaks the chain an engineer runs
// (patch.propose, one role, kofl mesh); the tests above read a map written
// by hand, the tests of the patch proposal block nothing.
#[test]
fn the_patches_proposed_for_a_bare_whole_part_block_it() {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::bowl_whole(0.0, 0.0);
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    assert_eq!(patches.needs_role, ["opening_1"]);
    assert!(patches.sector.is_none());
    let (map, _) = set_role(&patches.map, "opening_1", PatchRole::Wall).unwrap();
    let map = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &map, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    assert_eq!(p.report["complete"], true, "{}", p.report["regions"]);
    assert_eq!(p.report["sector"]["whole_part"], true);
    let by_hand = run("bowl-whole", &d);
    assert_eq!(
        p.topology.as_ref().unwrap().blocks.len(),
        by_hand.topology.as_ref().unwrap().blocks.len()
    );
    assert_eq!(
        p.report["regions"][0]["gate"]["min_scaled_jacobian"],
        by_hand.report["regions"][0]["gate"]["min_scaled_jacobian"]
    );
}

// Invariant (BC-03, BS-26): the patches KoflCraft proposes for a bare
// half model are the ones its blocking needs. With the head made a wall,
// the half bowl is blocked exactly as with the map written by hand, and
// the axis the patch proposal reports is the one the blocking turns
// about. A proposal of patches that left the cut face a box side without
// a role, or found another axis than the blocking, breaks the chain an
// engineer runs (patch.propose, one role, kofl mesh); the test above
// reads a map written by hand, the tests of the patch proposal block
// nothing.
#[test]
fn the_patches_proposed_for_a_bare_half_model_block_it() {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::bowl_half(0.0, 0.0);
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    assert_eq!(patches.needs_role, ["zmax"]);
    let cuts = patches.sector.as_ref().expect("a half model");
    let (map, _) = set_role(&patches.map, "zmax", PatchRole::Wall).unwrap();
    let map = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &map, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    assert_eq!(p.report["complete"], true, "{}", p.report["regions"]);
    let region = &p.report["regions"][0];
    assert_eq!(region["route"], "sector_blocks", "{region}");
    let ends: Vec<&str> = region["ends"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e["patch"].as_str().unwrap())
        .collect();
    assert_eq!(ends, ["symmetry", "symmetry"]);
    let sector = &p.report["sector"];
    assert_eq!(sector["half_model"], true);
    for k in 0..3 {
        assert!((num(&sector["axis_direction"][k]) - cuts.axis[k]).abs() < 1e-6);
        assert!((num(&sector["axis_point"][k]) - cuts.axis_point[k]).abs() < 1e-6);
    }
    let by_hand = run("bowl-half", &d);
    assert_eq!(
        p.topology.as_ref().unwrap().blocks.len(),
        by_hand.topology.as_ref().unwrap().blocks.len()
    );
    assert_eq!(
        region["gate"]["min_scaled_jacobian"],
        by_hand.report["regions"][0]["gate"]["min_scaled_jacobian"]
    );
}

// Invariant: the gate measures the skewness of the trial grid as a solver
// does (between the centroids of volumes and faces), and the picture says
// so when a face is above 0.9, the level at which FoehnCraft's reader
// warns; below it the picture is silent. With a wall spacing of 0.01 the
// sharp bowl has thin cells all along its wall and none skewed by more
// than 0.5 (0.22; 0.68 when the blocks at the axis were split at half
// their sides and two wide cells crossed the thin layers there). A gate
// without the number, or a picture that kept quiet about it, leaves the
// engineer to find the solver's warning after the grid is made; no other
// test reads the number of a sharp section or the picture's note.
#[test]
fn the_picture_says_when_a_solver_would_warn_about_skewed_cells() {
    let opts = ProposeOptions {
        first_height: Some(0.01),
        max_growth: 1.2,
        ..ProposeOptions::default()
    };
    let name = "bowl-sector-layers";
    let p = run_with(name, &ducts::bowl_sector(0.0, 0.0), &opts);
    let gate = &p.report["regions"][0]["gate"];
    assert_eq!(gate["verdict"], "good", "{gate}");
    assert!(num(&gate["max_skewness"]) < 0.5, "{gate}");
    assert!(num(&gate["max_growth"]) < 2.5, "{gate}");
    // the legend's lines wrap: the words of the picture in a row
    let words = |p: &Proposed| -> String {
        let svg = picture(p, name, &[]);
        let words: Vec<&str> = svg
            .split(['<', '>'])
            .skip(2)
            .step_by(2)
            .flat_map(str::split_whitespace)
            .collect();
        words.join(" ")
    };
    assert!(!words(&p).contains("skewness"), "a note without a reason");
    let mut skewed = p;
    skewed.report["regions"][0]["gate"]["max_skewness"] = 1.172.into();
    assert!(
        words(&skewed)
            .contains("quality 0.61 (good), skewness up to 1.17 (a solver warns above 0.9)"),
        "the picture says how skewed the most skewed face is"
    );
}

// Invariant: a sector whose meridional section rounds off at a fillet is
// blocked: the rounded corner is one anchor, a corner of the layout on the
// fillet itself, and with no wall spacing asked the plain layout of the
// cross field is recommended, the wall ring named as the alternative. With
// a wall spacing asked, the plain layout's block corner on the fillet has
// wall cells there as tall as the cells along the wall (22 times the
// spacing, measured), the ring's are within twice the spacing; the ring is
// recommended though its scaled Jacobian is lower (card of 2026-12-14:
// the smaller tallest wall cell wins when they are more than twice
// apart). Before rounded corners the fillet had no layout and the region
// was not blocked; a gate that ranked by the scaled Jacobian alone would
// recommend the plain layout here. The sharp bowl above has no rounding;
// the unit tests carry the ring without a gate.
//
// The ring's cells are thin layers, and the wall spacing is carried across
// the section to the axis: the gate reports the largest skewness as a
// solver measures it and the largest growth, and the ring's grid has no
// face skewed by more than 0.5 (0.33) and no cell more than 4 times its
// neighbour (2.9). With the ring's inner side drawn straight past the
// fillet, even cells on the lines that leave the ring's corner at the lip,
// and the blocks at the axis split at half their sides, the numbers were
// 0.91 and 8.8, and FoehnCraft's reader marked cells as skewed; the unit
// tests check each of the three in the layout, none the smoothed grid.
#[test]
fn a_sector_with_a_rounded_section_is_blocked_inside_a_ring_when_the_wall_spacing_asks_for_it() {
    let d = ducts::bowl_sector(0.0, 0.2);
    let p = run("bowl-sector-round", &d);
    let region = &p.report["regions"][0];
    assert_eq!(p.report["complete"], true, "{region}");
    assert_eq!(region["route"], "sector_blocks", "{region}");
    assert_eq!(region["section"]["corners"], 6);
    assert_eq!(region["layout"], "cross_field");
    assert_eq!(
        region["alternatives"],
        serde_json::json!(["cross_field", "cross_field_ring"])
    );
    assert_eq!(region["gate"]["verdict"], "good", "{}", region["gate"]);
    assert!(num(&region["gate"]["relative_volume_difference"]).abs() < 0.03);
    let first = 0.01;
    let opts = ProposeOptions {
        first_height: Some(first),
        ..ProposeOptions::default()
    };
    let p = run_with("bowl-sector-round-layers", &d, &opts);
    let region = &p.report["regions"][0];
    assert_eq!(region["layout"], "cross_field_ring", "{region}");
    assert_eq!(region["gate"]["verdict"], "good", "{}", region["gate"]);
    let tried = region["tried"].as_array().unwrap();
    let of = |name: &str| tried.iter().find(|t| t["layout"] == name).unwrap();
    let (plain, ring) = (of("cross_field"), of("cross_field_ring"));
    assert!(
        num(&plain["wall_spacing"]["largest"]) > 10.0 * first,
        "{plain}"
    );
    assert!(
        num(&ring["wall_spacing"]["largest"]) < 2.5 * first,
        "{ring}"
    );
    assert!(
        num(&ring["wall_spacing"]["median"]) < 1.05 * first,
        "{ring}"
    );
    assert!(num(&plain["min_scaled_jacobian"]) > num(&ring["min_scaled_jacobian"]));
    assert!(num(&ring["max_skewness"]) < 0.5, "{ring}");
    assert!(num(&ring["max_growth"]) < 4.0, "{ring}");
    let (q, _) = quality(p.topology.as_ref().unwrap());
    assert!(q > 0.4, "{q}");
}

// Invariant: a sector whose meridional section has no layout is not
// blocked and says why in the words of the section: here a disc whose rim
// is a knife edge, one corner that turns by nearly half a turn at one
// point, where a block corner stands for a quarter turn, so the catalogue
// has no layout for its three corners and the cross field gives none. A
// report that said "no layout passed the gate" with no layout tried
// breaks it, and so does one that blocked the section with a layout that
// does not fit it; the bowls above have one, and so has the rim below,
// which is a half round.
#[test]
fn a_sector_whose_section_has_no_layout_says_why_it_is_not_blocked() {
    let p = run("knife-rim", &ducts::knife_rim_sector());
    let r = &p.report;
    assert_eq!(r["complete"], false);
    // nothing to grid, and the picture still shows the part
    assert!(p.topology.is_none() && r["topology"].is_null());
    assert!(picture(&p, "rim", &[]).contains("<svg"));
    let region = &r["regions"][0];
    assert_eq!(region["route"], "not_blocked");
    let reason = region["reason"].as_str().unwrap();
    assert!(
        reason.contains("meridional section")
            && reason.contains("cross field gives none")
            && reason.contains("a knife edge"),
        "{reason}"
    );
}

// Invariant: a rounding of a section that turns by more than one corner
// does is blocked with the corners its cross field asks for. The rim of a
// thin disc is a half round: two corners on it, one on either side of its
// tip, make the section the four-cornered one it is (one block, split at
// the axis), and the disc is blocked with a good grid; with a wall spacing
// asked, the ring along the wall keeps the spacing round the rim (the
// tallest wall cell within 1.5 times the spacing; the one block alone has
// wall cells 39 times as tall where its corners sit on the half round) and
// is recommended. Before, the half round was one corner and the disc was
// not blocked ("a rounded corner of the section turns too little or too
// far to be laid out sharp"). The unit test of the stations sees the two
// corners, not the gate; the bowls above have roundings of a quarter turn.
#[test]
fn a_disc_with_a_half_round_rim_is_blocked() {
    let d = ducts::half_round_rim_sector();
    let p = run("half-round-rim", &d);
    let region = &p.report["regions"][0];
    assert_eq!(p.report["complete"], true, "{region}");
    assert_eq!(region["route"], "sector_blocks", "{region}");
    assert_eq!(region["section"]["corners"], 4);
    assert_eq!(region["layout"], "h_block");
    assert_eq!(region["gate"]["verdict"], "good", "{}", region["gate"]);
    // the disc is 0.2 thick: one cell across it at this level
    assert!(num(&region["gate"]["relative_volume_difference"]).abs() < 0.06);
    let (q, _) = quality(p.topology.as_ref().unwrap());
    assert!(q > 0.6, "{q}");
    let first = 0.01;
    let opts = ProposeOptions {
        first_height: Some(first),
        ..ProposeOptions::default()
    };
    let p = run_with("half-round-rim-layers", &d, &opts);
    let region = &p.report["regions"][0];
    assert_eq!(region["layout"], "cross_field_ring", "{region}");
    assert_eq!(region["gate"]["verdict"], "good", "{}", region["gate"]);
    assert!(num(&region["gate"]["relative_volume_difference"]).abs() < 0.01);
    let tried = region["tried"].as_array().unwrap();
    let of = |name: &str| tried.iter().find(|t| t["layout"] == name).unwrap();
    let (plain, ring) = (of("h_block"), of("cross_field_ring"));
    assert!(
        num(&plain["wall_spacing"]["largest"]) > 10.0 * first,
        "{plain}"
    );
    assert!(
        num(&ring["wall_spacing"]["largest"]) < 1.5 * first,
        "{ring}"
    );
    let (q, _) = quality(p.topology.as_ref().unwrap());
    assert!(q > 0.6, "{q}");
}

// Invariant: a section whose roundings are not corners by a quarter turn
// within a short stretch is blocked all the same. The re-entrant bowl has
// a sharp rim with a small rounding right beside it, a rounded re-entrant
// lip and a wide torus: six corners (the rim and its rounding one each,
// the torus by the section's cross field), three blocks in the section,
// and inside the ring along the wall the trial grid passes the gate with
// a good grid, no fold, and the wall spacing kept round every rounding
// (tallest wall cell within twice the spacing). Before, the rim stood for
// its rounding and the torus was no corner: four corners, and every
// layout failed the gate (`h_block` not right-handed, `cross_field` and
// its ring folded under the smoother). The unit test of the stations
// checks the corners and the blocks, not the smoothed grid. The ring is
// chosen in the call: the plain layout is measured by the bowls above.
// The ring is 0.09 thick here, under two cells of the wall spacing 0.05
// grown as allowed, and its cells keep the spacing all the same: half the
// wall cells are within a fifth of it (0.045), no cell is more than
// eleven times its neighbour (9) and no face is skewed above 0.6 (0.42),
// with a grid of 0.51. With the cells across the ring counted on the
// longer mitre at the rim the wall cells were 0.031; with end cells
// longer than an edge's even cell the skewness was 1.0; before both rules
// the grid had 0.47 and a cell 15 times its neighbour. The unit tests of
// those rules read the laws of the edges, not the grid the gate measures.
#[test]
fn a_re_entrant_bowl_with_three_kinds_of_rounding_is_blocked_inside_a_ring() {
    let d = ducts::reentrant_bowl_sector();
    let first = 0.05;
    let opts = ProposeOptions {
        first_height: Some(first),
        max_growth: 1.3,
        ..ProposeOptions::default()
    };
    let (stl, map) = ducts::files(&d);
    let map: Value = serde_json::from_str(&map).unwrap();
    let choice = BTreeMap::from([(0, "cross_field_ring".to_string())]);
    let p = propose(&stl, &map, &opts, &choice).unwrap();
    dump("reentrant-bowl-ring", &stl, &p);
    let region = &p.report["regions"][0];
    assert_eq!(p.report["complete"], true, "{region}");
    assert_eq!(region["route"], "sector_blocks", "{region}");
    assert_eq!(region["section"]["corners"], 6);
    assert_eq!(
        region["alternatives"],
        serde_json::json!(["cross_field", "cross_field_ring"])
    );
    assert_eq!(region["layout"], "cross_field_ring");
    assert_eq!(region["blocks"]["count"], 22);
    let gate = &region["gate"];
    assert_eq!(gate["verdict"], "good", "{gate}");
    assert_eq!(gate["folded_corners"], 0, "{gate}");
    assert!(num(&gate["relative_volume_difference"]).abs() < 0.02);
    assert!(
        num(&gate["wall_spacing"]["largest"]) < 2.0 * first,
        "{gate}"
    );
    assert!(num(&gate["wall_spacing"]["median"]) > 0.8 * first, "{gate}");
    assert!(num(&gate["max_growth"]) < 11.0, "{gate}");
    assert!(num(&gate["max_skewness"]) < 0.6, "{gate}");
    let (q, _) = quality(p.topology.as_ref().unwrap());
    assert!(q > 0.49, "{q}");
}

// Invariant: the gate's smoother leaves a good coarse grid good where a
// rounding of the section lies right beside a sharp edge. At the default
// level the re-entrant bowl has cells 0.76 long: the grid turns by more
// than 30° at the rim (a crease of the wall) and at the rounding 0.3
// beside it (no crease). Both layouts pass the gate, the plain one with
// 0.63, as its grid has before the smoother, and the ring with 0.53; the
// plain one is recommended. Before, the smoother took the rounding's row
// of nodes for a row on the rim's crease and put it there: the blocks
// between the two rows closed, the gate measured 0.03 and 0.01, and the
// bowl was not blocked without a wall spacing. The unit test of the
// attachment checks which row holds the curve on a channel floor; only
// this test sees the gate's verdict on a proposed sector.
#[test]
fn a_re_entrant_bowl_is_blocked_at_the_default_level() {
    let d = ducts::reentrant_bowl_sector();
    let p = run("reentrant-bowl-default", &d);
    let region = &p.report["regions"][0];
    assert_eq!(p.report["complete"], true, "{region}");
    assert_eq!(region["route"], "sector_blocks", "{region}");
    assert_eq!(region["layout"], "cross_field");
    assert_eq!(region["blocks"]["count"], 8);
    let gate = &region["gate"];
    assert_eq!(gate["verdict"], "good", "{gate}");
    assert_eq!(gate["folded_corners"], 0, "{gate}");
    assert!(num(&gate["min_scaled_jacobian"]) > 0.6, "{gate}");
    let tried = region["tried"].as_array().unwrap();
    let ring = tried
        .iter()
        .find(|t| t["layout"] == "cross_field_ring")
        .unwrap();
    assert_eq!(ring["verdict"], "good", "{ring}");
    assert!(num(&ring["min_scaled_jacobian"]) > 0.5, "{ring}");
    let (q, _) = quality(p.topology.as_ref().unwrap());
    assert!(q > 0.6, "{q}");
}

// Invariant (BS-32, BS-24, BS-26, BC-04): the made-up vaned wheel
// passage, from the bare surface with only its inlet and outlet named by
// the engineer, is blocked whole as a stack from hub to shroud, its cut
// faces a periodic pair. The patch proposal pairs the two cut faces (they
// do not meet, the vane joins hub and shroud between them) with the turn
// of 45° about the z axis. The block proposal reads the passage from that
// pair and its walls (the hub and the shroud along the first cut face, the
// vane the wall clear of both cut faces), stacks 16 blocks (a ring round
// the vane and ten H blocks) and passes the gate as good, both cut faces
// kept as the pair. Breaks if the passage is not read (the wall split at
// its sharp edges, the chains along the cut face), if the block vertices
// are left on the stations instead of the wall (a ring corner at the hub
// is then 4.5e-4 off the wall as the grid reads it and block.check
// refuses the topology), or if the pair is lost. No other test proposes a
// part with a body inside a sector.
#[test]
fn a_vaned_wheel_passage_is_blocked_whole_as_a_stack_from_hub_to_shroud() {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::vaned_sector();
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    assert!(patches.sector.as_ref().is_some_and(|s| s.paired));
    assert_eq!(patches.needs_role, ["zmin", "zmax"]);
    let (map, _) = set_role(&patches.map, "zmin", PatchRole::Inlet).unwrap();
    let (map, _) = set_role(&map, "zmax", PatchRole::Outlet).unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &json, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    dump("vaned-wheel", &stl, &p);
    let r = &p.report;
    assert_eq!(r["complete"], true, "{}", r["blade_passage"]);
    // the passage as read: the turn of the pair, its first cut face, the
    // vane's facets (48 round, 10 steps from hub to shroud, 2 a quad)
    let passage = &r["passage"];
    assert_eq!(passage["pitch_deg"], 45.0);
    assert_eq!(
        passage["axis_direction"],
        serde_json::json!([0.0, 0.0, 1.0])
    );
    assert_eq!(
        passage["cut_faces"],
        serde_json::json!(["periodic_1", "periodic_2"])
    );
    assert_eq!(passage["vane_facets"], 960);
    let regions = r["regions"].as_array().unwrap();
    assert_eq!(regions.len(), 1);
    let g = &regions[0];
    assert_eq!(g["kind"], "blade_passage");
    assert_eq!(g["route"], "stack_blocks");
    assert_eq!(g["layout"], "ring_h");
    assert_eq!(g["blocks"]["count"], 16);
    assert_eq!(g["gate"]["verdict"], "good", "{}", g["gate"]);
    assert_eq!(g["gate"]["folded_corners"], 0);
    assert!(
        num(&g["gate"]["max_non_orthogonality_deg"]) < 30.0,
        "{}",
        g["gate"]
    );
    // the cut faces stay the pair, the walls, the inlet and the outlet
    // keep their patches
    let t = p.topology.as_ref().unwrap();
    assert_eq!(t.format_version, "1.1");
    for (name, role) in [
        ("walls", PatchRole::Wall),
        ("zmin", PatchRole::Inlet),
        ("zmax", PatchRole::Outlet),
        ("periodic_1", PatchRole::Periodic),
        ("periodic_2", PatchRole::Periodic),
    ] {
        let patch = t.patches.iter().find(|q| q.name == name).unwrap();
        assert_eq!(patch.role, Some(role), "{name}");
        assert_eq!(
            patch.periodic.is_some(),
            role == PatchRole::Periodic,
            "{name}"
        );
    }
}

// Invariant (BS-06, BS-24): a wall spacing asked of a blade passage
// (`layers.first_height`) reaches its stack: the made-up vaned passage
// with a first height of 0.03 is blocked whole and good, its gate reports
// the wall cells of the trial grid at the height asked on the vane, the
// hub and the shroud (median within 5 %, the tallest within 25 %), the
// ring round the vane has more than one cell across, and the span has
// more cells than the passage from cut face to cut face (its layers), where
// without a spacing it has as many. Breaks if the proposal does not hand
// the first height to the stack (the wall cells are then 0.08 high), or
// if the span falls back to the cell size from the vane's perimeter (6
// cells). The passages above are proposed without a wall spacing.
#[test]
fn a_blade_passage_gets_the_wall_spacing_asked_on_its_vane_hub_and_shroud() {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::vaned_sector();
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    let (map, _) = set_role(&patches.map, "zmin", PatchRole::Inlet).unwrap();
    let (map, _) = set_role(&map, "zmax", PatchRole::Outlet).unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let cells_of = |first_height: Option<f64>| {
        let opts = ProposeOptions {
            first_height,
            ..ProposeOptions::default()
        };
        let p = propose(&stl, &json, &opts, &BTreeMap::new()).unwrap();
        assert_eq!(p.report["complete"], true);
        let g = p.report["regions"][0].clone();
        assert_eq!(g["gate"]["verdict"], "good", "{}", g["gate"]);
        g
    };
    let plain = cells_of(None);
    assert_eq!(plain["cells"]["across_ring"], 1);
    assert_eq!(plain["cells"]["span"], plain["cells"]["cut_to_cut"]);
    assert_eq!(plain["cells"]["span"], 12);
    assert!(plain["gate"]["wall_spacing"].is_null());
    let asked = 0.03;
    let g = cells_of(Some(asked));
    let wall = &g["gate"]["wall_spacing"];
    assert_eq!(num(&wall["asked"]), asked);
    assert!((num(&wall["median"]) / asked - 1.0).abs() < 0.05, "{wall}");
    assert!(num(&wall["largest"]) < 1.25 * asked, "{wall}");
    let cells = &g["cells"];
    assert!(cells["across_ring"].as_u64().unwrap() > 1, "{cells}");
    assert!(
        cells["span"].as_u64().unwrap() > cells["cut_to_cut"].as_u64().unwrap(),
        "{cells}"
    );
}

// Invariant (BS-32, BS-24, BS-26): the made-up passage of a radial wheel,
// whose hub and shroud curve from along the axis to outward and whose
// outlet is the rim, from the bare surface with only its inlet and its
// outlet named, is blocked whole as the stack of 16 blocks and passes the
// gate as good; the rim keeps its patch as the outlet. The vane is thin
// (0.16 at its middle, 2.7 long), so the two blocks at its nose are 0.006
// wide, as short as the facets of the curved shroud are off its meridian
// (4e-4). Breaks if the block vertices on the walls are moved onto the
// wall and the points of the edges between them are not (those short
// edges then leave their ends toward the wall and block.check refuses
// the two nose blocks as not right-handed: the state before this test),
// or if the rim is not offered as an opening. The two passages above
// have straight meridians, whose stations lie on the walls' facets.
#[test]
fn a_radial_wheel_passage_with_a_curved_hub_and_shroud_is_blocked_whole() {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::radial_vaned_sector();
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    assert!(patches.sector.as_ref().is_some_and(|s| s.paired));
    assert_eq!(patches.needs_role, ["opening_1", "zmin"]);
    let (map, _) = set_role(&patches.map, "zmin", PatchRole::Inlet).unwrap();
    let (map, _) = set_role(&map, "opening_1", PatchRole::Outlet).unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &json, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    dump("radial-wheel", &stl, &p);
    let r = &p.report;
    assert_eq!(r["complete"], true, "{}", r["blade_passage"]);
    assert_eq!(r["passage"]["pitch_deg"], 45.0);
    let regions = r["regions"].as_array().unwrap();
    assert_eq!(regions.len(), 1);
    let g = &regions[0];
    assert_eq!(g["kind"], "blade_passage");
    assert_eq!(g["route"], "stack_blocks");
    assert_eq!(g["blocks"]["count"], 16);
    assert_eq!(g["gate"]["verdict"], "good", "{}", g["gate"]);
    assert_eq!(g["gate"]["folded_corners"], 0);
    assert!(
        num(&g["gate"]["min_scaled_jacobian"]) > 0.5,
        "{}",
        g["gate"]
    );
    assert!(
        num(&g["gate"]["max_non_orthogonality_deg"]) < 30.0,
        "{}",
        g["gate"]
    );
    let t = p.topology.as_ref().unwrap();
    for (name, role) in [
        ("walls", PatchRole::Wall),
        ("zmin", PatchRole::Inlet),
        ("opening_1", PatchRole::Outlet),
        ("periodic_1", PatchRole::Periodic),
        ("periodic_2", PatchRole::Periodic),
    ] {
        let patch = t.patches.iter().find(|q| q.name == name).unwrap();
        assert_eq!(patch.role, Some(role), "{name}");
    }
}

// Invariant (BS-32, BS-24, BS-26): the made-up passage of a radial wheel
// whose vane is swept back by 45° and whose cut faces are curved and
// follow the vane, from the bare surface with only its inlet and its
// outlet named, is blocked whole and passes the gate as good; the cut
// lines of every station are read from the first cut face, so the blocks
// lie between the curved faces, and the pair keeps its turn about the
// axis. Its sharp tail is swept back between them, so it gets the
// layout of a swept tail by itself, 21 blocks, whose cells do not
// lean with the sweep (scaled Jacobian 0.47, 37°; the ring and ten H
// blocks reach 0.43 and 54°), and the ring and ten H blocks are named as
// its other layout. Breaks if the passage keeps the ring and ten H
// blocks (the two bounds below), if the cut lines stay at the
// angle of the cut face's start (the vane, which wraps 48° across a
// pitch of 45°, then reaches a cut line: no layout), if the ring's
// corners are the section's nearest points (they step along the nose
// from station to station and the first grid is folded there: the gate
// then sends the passage on or takes two minutes), or if the patch
// proposal leaves the curved faces as walls. The passages above are cut
// along planes.
#[test]
fn a_passage_with_a_swept_back_vane_is_blocked_whole_between_its_curved_cut_faces() {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::swept_vaned_sector(45.0);
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    assert!(patches.sector.as_ref().is_some_and(|s| s.paired));
    assert_eq!(patches.needs_role, ["opening_1", "zmin"]);
    let (map, _) = set_role(&patches.map, "zmin", PatchRole::Inlet).unwrap();
    let (map, _) = set_role(&map, "opening_1", PatchRole::Outlet).unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &json, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    dump("swept-vane-wheel", &stl, &p);
    let r = &p.report;
    assert_eq!(r["complete"], true, "{}", r["blade_passage"]);
    assert_eq!(r["passage"]["pitch_deg"], 45.0);
    let regions = r["regions"].as_array().unwrap();
    assert_eq!(regions.len(), 1);
    let g = &regions[0];
    assert_eq!(g["kind"], "blade_passage");
    assert_eq!(g["route"], "stack_blocks");
    assert_eq!(g["layout"], "ring_h_swept_tail");
    assert_eq!(
        g["alternatives"],
        serde_json::json!(["ring_h", "ring_h_swept_tail"])
    );
    assert_eq!(g["blocks"]["count"], 21);
    assert_eq!(g["gate"]["verdict"], "good", "{}", g["gate"]);
    assert_eq!(g["gate"]["folded_corners"], 0);
    // the cells behind the tail stand square on the cut faces
    assert!(
        num(&g["gate"]["min_scaled_jacobian"]) > 0.45,
        "{}",
        g["gate"]
    );
    assert!(
        num(&g["gate"]["max_non_orthogonality_deg"]) < 45.0,
        "{}",
        g["gate"]
    );
    // the first grid is sound: the smoother has nothing to untangle
    assert!(
        num(&g["gate"]["smoother_iterations"]) < 3000.0,
        "{}",
        g["gate"]
    );
    let t = p.topology.as_ref().unwrap();
    for (name, role) in [
        ("walls", PatchRole::Wall),
        ("zmin", PatchRole::Inlet),
        ("opening_1", PatchRole::Outlet),
        ("periodic_1", PatchRole::Periodic),
        ("periodic_2", PatchRole::Periodic),
    ] {
        let patch = t.patches.iter().find(|q| q.name == name).unwrap();
        assert_eq!(patch.role, Some(role), "{name}");
        assert_eq!(
            patch.periodic.is_some(),
            role == PatchRole::Periodic,
            "{name}"
        );
    }
}

// Invariant (BS-24): every block of a stacked passage is a right-handed
// hexahedron, also the ring's thin block along the side of a vane swept
// back by 50°, which is bent round the axis with the vane through 55°
// on a hub that curves from along the axis to outward: `block.check`
// passes the proposal, with the layout of a swept tail the passage gets
// by itself and with the ring and ten H blocks chosen by name (BS-25:
// the engineer's choice is taken). Breaks if each block is wound by the
// turn of its own four corners against the span (that block is then
// wound inside out and the passage is refused; at 45° the test above
// does not show it), or if a layout chosen by name is passed over. The
// gate is left out here: its smoother takes a minute and a half on this
// part with the ring and ten H blocks.
#[test]
fn the_blocks_of_a_passage_swept_back_by_50_degrees_are_right_handed() {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::swept_vaned_sector(50.0);
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    let (map, _) = set_role(&patches.map, "zmin", PatchRole::Inlet).unwrap();
    let (map, _) = set_role(&map, "opening_1", PatchRole::Outlet).unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let options = ProposeOptions {
        gate: false,
        ..ProposeOptions::default()
    };
    for (choice, layout, blocks) in [
        (BTreeMap::new(), "ring_h_swept_tail", 21),
        (BTreeMap::from([(0, "ring_h".to_string())]), "ring_h", 16),
    ] {
        let p = propose(&stl, &json, &options, &choice).unwrap();
        assert_eq!(p.report["complete"], true, "{}", p.report["blade_passage"]);
        assert_eq!(p.report["regions"][0]["layout"], layout);
        let t = p.topology.as_ref().unwrap();
        assert_eq!(t.blocks.len(), blocks, "{layout}");
        block::check(t).unwrap();
    }
}

// Invariant (BS-25): the layout of a swept tail chosen by name for a
// passage that cannot have it (the vane swept back by 10°: the lines
// from its twin feet find no room on the vane's far side) is refused
// with the reason and the layout the passage has; left alone the same
// passage keeps the ring and ten H blocks, its only layout. Breaks if a
// choice that does not fit is passed on as "not a blade passage" (the
// proposal then tries the sweep and the cross field and answers with
// their reasons, none of which names the choice); the tests above have
// the layout fit.
#[test]
fn a_swept_tail_layout_chosen_where_it_does_not_fit_is_refused_by_name() {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::swept_vaned_sector(10.0);
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    let (map, _) = set_role(&patches.map, "zmin", PatchRole::Inlet).unwrap();
    let (map, _) = set_role(&map, "opening_1", PatchRole::Outlet).unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let options = ProposeOptions {
        gate: false,
        ..ProposeOptions::default()
    };
    let choice = BTreeMap::from([(0, "ring_h_swept_tail".to_string())]);
    let Err(why) = propose(&stl, &json, &options, &choice) else {
        panic!("the layout of a swept tail was taken");
    };
    assert_eq!(why.code, ErrorCode::InvalidArguments);
    assert!(
        why.message
            .contains("region 0 cannot have the layout ring_h_swept_tail")
            && why.message.contains("its layout is ring_h"),
        "{}",
        why.message
    );
    let p = propose(&stl, &json, &options, &BTreeMap::new()).unwrap();
    let g = &p.report["regions"][0];
    assert_eq!(g["layout"], "ring_h");
    assert_eq!(g["alternatives"], serde_json::json!(["ring_h"]));
    assert_eq!(g["blocks"]["count"], 16);
}

// Invariant (BS-32, BS-25, BS-26): the made-up passage whose vane leaves
// the radius by 65° at its round nose and by 50° at its sharp tail,
// between cut faces that follow it and lose their lean ahead of the
// nose, from the bare surface with only its inlet and its outlet named,
// is blocked whole and passes the gate as good. It gets the layout of a
// swept nose by itself, 40 blocks: the nose's line stands square on
// both cut faces, and the cross line ahead of it lies where they lean
// less. The two plainer layouts are named as its others; with them the
// first grid is folded beside the nose and is not untangled in a
// minute. Breaks if the passage keeps the layout of a swept tail (the
// lines from the nose's ring then run to feet at the same m′ on both
// cut lines, nearly along the vane), if the cross line stands at the
// nose's foot, where the cut faces lean most (scaled Jacobian 0.10), if
// the centre point's line ends anywhere but where the first cut line
// turns (0.39, at the shroud). No other test part has a nose swept back
// by more than 45° with room ahead of it.
#[test]
fn a_passage_with_a_nose_swept_back_by_65_degrees_is_blocked_whole_with_the_layout_of_a_swept_nose()
{
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::swept_nose_sector(65.0, 50.0);
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    assert!(patches.sector.as_ref().is_some_and(|s| s.paired));
    assert_eq!(patches.needs_role, ["opening_1", "zmin"]);
    let (map, _) = set_role(&patches.map, "zmin", PatchRole::Inlet).unwrap();
    let (map, _) = set_role(&map, "opening_1", PatchRole::Outlet).unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &json, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    dump("swept-nose-wheel", &stl, &p);
    let r = &p.report;
    assert_eq!(r["complete"], true, "{}", r["blade_passage"]);
    assert_eq!(r["passage"]["pitch_deg"], 45.0);
    let g = &r["regions"][0];
    assert_eq!(g["kind"], "blade_passage");
    assert_eq!(g["layout"], "ring_h_swept_nose_tail");
    assert_eq!(
        g["alternatives"],
        serde_json::json!(["ring_h", "ring_h_swept_tail", "ring_h_swept_nose_tail"])
    );
    assert_eq!(g["blocks"]["count"], 40);
    assert_eq!(g["gate"]["verdict"], "good", "{}", g["gate"]);
    assert_eq!(g["gate"]["folded_corners"], 0);
    assert!(
        num(&g["gate"]["min_scaled_jacobian"]) > 0.43,
        "{}",
        g["gate"]
    );
    // the first grid is sound: the smoother has nothing to untangle
    assert!(
        num(&g["gate"]["smoother_iterations"]) < 2000.0,
        "{}",
        g["gate"]
    );
    let t = p.topology.as_ref().unwrap();
    for (name, role) in [
        ("walls", PatchRole::Wall),
        ("zmin", PatchRole::Inlet),
        ("opening_1", PatchRole::Outlet),
        ("periodic_1", PatchRole::Periodic),
        ("periodic_2", PatchRole::Periodic),
    ] {
        let patch = t.patches.iter().find(|q| q.name == name).unwrap();
        assert_eq!(patch.role, Some(role), "{name}");
    }
}

// Invariant (BS-25): where the nose is swept back by less than 40° (the
// same passage with 20° at the nose and 15° at the tail) the passage
// keeps the layout of a swept tail by itself, and the layout of a swept
// nose is one of its others: chosen by name it is taken, 40 right-handed
// blocks. A layout chosen by name that does not pass the gate (the ring
// and ten H blocks: the needle of a tail leaves their ring cells at 0.12)
// is refused with the layout's name and the gate's number. Breaks if the
// layout of a swept nose is taken wherever it fits (below 40° the tail's
// layout does as well or better with 21 blocks), or if a chosen layout
// that fails the gate is passed on as "not a blade passage" (the answer
// then is that region 0 is a junction without layouts, which names
// neither the layout nor the gate); in the tests above a chosen layout
// either fits and is not gated, or does not fit.
#[test]
fn a_nose_swept_by_less_than_40_degrees_keeps_the_tail_layout_and_a_chosen_layout_must_pass_the_gate()
 {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::swept_nose_sector(20.0, 15.0);
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    let (map, _) = set_role(&patches.map, "zmin", PatchRole::Inlet).unwrap();
    let (map, _) = set_role(&map, "opening_1", PatchRole::Outlet).unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let options = ProposeOptions {
        gate: false,
        ..ProposeOptions::default()
    };
    let nose = BTreeMap::from([(0, "ring_h_swept_nose_tail".to_string())]);
    for (choice, layout, blocks) in [
        (BTreeMap::new(), "ring_h_swept_tail", 21),
        (nose, "ring_h_swept_nose_tail", 40),
    ] {
        let p = propose(&stl, &json, &options, &choice).unwrap();
        let g = &p.report["regions"][0];
        assert_eq!(g["layout"], layout);
        assert_eq!(
            g["alternatives"],
            serde_json::json!(["ring_h", "ring_h_swept_tail", "ring_h_swept_nose_tail"])
        );
        let t = p.topology.as_ref().unwrap();
        assert_eq!(t.blocks.len(), blocks, "{layout}");
        block::check(t).unwrap();
    }
    let ring_h = BTreeMap::from([(0, "ring_h".to_string())]);
    let Err(why) = propose(&stl, &json, &ProposeOptions::default(), &ring_h) else {
        panic!("the ring and ten H blocks passed the gate");
    };
    assert_eq!(why.code, ErrorCode::InvalidArguments);
    assert!(
        why.message
            .contains("region 0 does not pass the gate with the layout ring_h: its least scaled Jacobian is 0.1"),
        "{}",
        why.message
    );
}

// Invariant (BS-32, BS-24, BS-26, plan step 3): the made-up wheel passage
// with a cambered, staggered vane (camber 40° at the mid radius, its nose
// 29° off the axis at the hub and 48° at the shroud), from the bare
// surface with only its inlet and outlet named, is blocked whole as the
// same stack of 16 blocks, turned with the vane's nose and tail, and
// passes the gate as good. The smoother moves the two cut faces as one:
// the second stays the first turned to round-off, so closing the pair
// after the smoother moves no node. Breaks if the two sides are smoothed
// apart and closed afterwards (the cells beside the second cut face are
// then bent: scaled Jacobian 0.12, 81°, the gate sends the passage on),
// or if a twin's directions are its lead's unturned (it leaves its cut
// plane and the closing moves it). The vane in line with the passage
// above is blocked either way; the smoother's own tests have no part.
#[test]
fn a_passage_with_a_cambered_staggered_vane_is_blocked_whole_its_cut_faces_moved_as_one() {
    use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
    let d = ducts::cambered_vaned_sector();
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    assert!(patches.sector.as_ref().is_some_and(|s| s.paired));
    assert_eq!(patches.needs_role, ["zmin", "zmax"]);
    let (map, _) = set_role(&patches.map, "zmin", PatchRole::Inlet).unwrap();
    let (map, _) = set_role(&map, "zmax", PatchRole::Outlet).unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &json, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    dump("cambered-vane-wheel", &stl, &p);
    let r = &p.report;
    assert_eq!(r["complete"], true, "{}", r["blade_passage"]);
    assert_eq!(r["passage"]["pitch_deg"], 45.0);
    let regions = r["regions"].as_array().unwrap();
    assert_eq!(regions.len(), 1);
    let g = &regions[0];
    assert_eq!(g["route"], "stack_blocks");
    assert_eq!(g["blocks"]["count"], 16);
    assert_eq!(g["gate"]["verdict"], "good", "{}", g["gate"]);
    assert!(
        num(&g["gate"]["min_scaled_jacobian"]) > 0.5,
        "{}",
        g["gate"]
    );
    // the cut faces moved as one
    let t = p.topology.as_ref().unwrap();
    let (_, smoother) = block::grid(t, &default_block_algorithm()).unwrap();
    let closed = &smoother["periodic"][0];
    assert_eq!(closed["patches"][0], "periodic_1", "{closed}");
    assert!(num(&closed["largest_move"]) < 1e-12, "{closed}");
    let twins = &smoother["periodic_nodes"];
    assert!(num(&twins["moved_with_their_twins"]) > 100.0, "{twins}");
    assert_eq!(twins["left_apart"], 0, "{twins}");
}

/// The half T of `test-fixtures/tjunction` (a main pipe of radius 0.5
/// along x from -3 to 3, a branch of radius 0.25 along y up to 2, cut at
/// z = 0) as an STL with its patch map; `whole` puts its mirror image in
/// place of the cut face.
fn round_tee(whole: bool) -> (Vec<u8>, Value) {
    let text = std::fs::read_to_string(format!(
        "{}/../../test-fixtures/tjunction/tjunction.stl",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let mut patches: Vec<Value> = Vec::new();
    let mut facet_patch: Vec<usize> = Vec::new();
    let mut facets: Vec<[[f64; 3]; 3]> = Vec::new();
    let mut corners: Vec<[f64; 3]> = Vec::new();
    for line in text.lines() {
        let words: Vec<&str> = line.split_whitespace().collect();
        match words[..] {
            ["solid", name] => {
                let role = match name {
                    "main_inlet" | "branch_inlet" => "inlet",
                    "walls" => "wall",
                    other => other,
                };
                patches.push(serde_json::json!({"name": name, "role": role}));
            }
            ["vertex", x, y, z] => {
                corners.push([x, y, z].map(|w| w.parse().unwrap()));
                if let [a, b, c] = corners[..] {
                    corners.clear();
                    let patch = patches.len() - 1;
                    if whole && patches[patch]["name"] == "symmetry" {
                        continue;
                    }
                    facets.push([a, b, c]);
                    facet_patch.push(patch);
                    if whole {
                        facets.push([a, c, b].map(|[x, y, z]| [x, y, -z]));
                        facet_patch.push(patch);
                    }
                }
            }
            _ => {}
        }
    }
    let mut stl = String::from("solid tee\n");
    for f in &facets {
        stl += "facet normal 0 0 0\nouter loop\n";
        for [x, y, z] in f {
            stl += &format!("vertex {x} {y} {z}\n");
        }
        stl += "endloop\nendfacet\n";
    }
    stl += "endsolid tee\n";
    (
        stl.into_bytes(),
        serde_json::json!({"patches": patches, "facet_patch": facet_patch}),
    )
}

// Invariant (BS-28): a T of two round pipes is blocked whole by its
// template, cut in half or not, every patch of the part on the blocks with
// its own area, the main pipe read from the openings alone. Breaks if a
// block of the template is turned inside out or left out, if the mirrored
// half is not welded in the plane, or if an end takes another's name.
#[test]
fn a_round_tee_is_blocked_whole_as_half_model_and_as_full_part() {
    use std::f64::consts::PI;
    for (whole, blocks) in [(false, 27), (true, 54)] {
        let (stl, map) = round_tee(whole);
        let opts = ProposeOptions {
            first_height: Some(0.04),
            max_growth: 1.3,
            ..ProposeOptions::default()
        };
        let p = propose(&stl, &map, &opts, &BTreeMap::new()).unwrap();
        dump(if whole { "round-tee" } else { "half-tee" }, &stl, &p);
        let r = &p.report;
        assert_eq!(r["complete"], true, "{}", r["regions"]);
        assert_eq!(r["regions"][0]["kind"], "tee");
        assert_eq!(r["tee"]["half_model"], !whole);
        assert_eq!(num(&r["tee"]["main_radius"]), 0.5);
        assert_eq!(num(&r["tee"]["branch_radius"]), 0.25);
        let g = &r["regions"][0]["gate"];
        assert_eq!(g["verdict"], "good", "{g}");
        // coarse chords inside a round pipe, no hole and no overlap
        let off = num(&g["relative_volume_difference"]);
        assert!((-0.04..0.0).contains(&off), "{off}");
        let t = p.topology.as_ref().unwrap();
        assert_eq!(t.blocks.len(), blocks);
        let areas = patch_areas(t);
        let share = if whole { 1.0 } else { 0.5 };
        for (name, exact) in [
            ("main_inlet", 0.25 * PI * share),
            ("outlet", 0.25 * PI * share),
            ("branch_inlet", 0.0625 * PI * share),
        ] {
            let a = areas[name];
            assert!((a / exact - 1.0).abs() < 0.04, "{name}: {a} for {exact}");
        }
        // the cut plane: 6 by 1, and the branch from the wall up to y = 2
        assert_eq!(areas.contains_key("symmetry"), !whole);
        if let Some(a) = areas.get("symmetry") {
            assert!((a / (6.0 + 0.5 * 1.5) - 1.0).abs() < 0.01, "{a}");
        }
        assert!(confirm(t, false).unwrap().proposal.unwrap().confirmed);
        assert!(picture(&p, "tee", &[]).contains("round T blocked by the junction template"));
    }
}
