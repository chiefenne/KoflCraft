//! Periodic pairs of block grids (BS-26, FC-13): the two sides of a pair
//! match node for node in the written mesh, and the gate measures their
//! faces as the inner faces of the whole part they are.

#[path = "../../../test-fixtures/ducts.rs"]
mod ducts;

use std::collections::BTreeMap;
use std::ffi::OsStr;

use mesh_algorithms::block::quality3d;
use mesh_core::geometry::Vec3;
use mesh_engine::MeshDirectory;
use mesh_engine::block::{
    self, CurveFile, DistributionFile, EdgeFile, TemplateConfig, TopologyFile, VolumeAlgorithm,
};
use mesh_engine::block_periodic;
use mesh_engine::block_propose::{ProposeOptions, propose};
use mesh_engine::patches::{PatchRole, PatchSurface, set_role};
use mesh_engine::settings::default_block_algorithm;
use mesh_io::handoff::{Motion, Pairing};
use serde_json::Value;

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

/// Make the patches `a` and `b` of a topology a periodic pair, `a` moved
/// onto `b` by `motion`.
fn pair(file: &mut TopologyFile, a: &str, b: &str, motion: Motion) {
    file.format_version = block::TOPOLOGY_PAIR_VERSION.into();
    for (name, partner, m) in [(a, b, motion), (b, a, motion.inverse())] {
        let p = file.patches.iter_mut().find(|p| p.name == name).unwrap();
        p.role = Some(PatchRole::Periodic);
        p.periodic = Some(Pairing {
            partner: partner.into(),
            motion: m,
        });
    }
}

/// Write the mesh of `file` and return the report.
fn generate(tag: &str, file: &TopologyFile, algorithm: &VolumeAlgorithm) -> Value {
    try_generate(tag, file, algorithm).unwrap()
}

fn try_generate(
    tag: &str,
    file: &TopologyFile,
    algorithm: &VolumeAlgorithm,
) -> Result<Value, mesh_engine::EngineError> {
    let dir = std::env::temp_dir().join(format!("kofl-periodic-{}-{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();
    let report = block::generate(file, algorithm, &d, OsStr::new("m"));
    let _ = std::fs::remove_dir_all(&dir);
    report
}

/// The bowl sector of the proposal tests with the rounding `round`,
/// blocked from the patches KoflCraft proposes (its cut faces
/// `symmetry_1` and `symmetry_2`), with the motion the patch map gives the
/// pair of its two cut planes.
fn bowl_sector(round: f64) -> (TopologyFile, Motion) {
    let d = ducts::bowl_sector(0.0, round);
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    let (map, _) = set_role(&patches.map, "zmax", PatchRole::Wall).unwrap();
    let (paired, _) = surface
        .set_periodic(&map, "symmetry_1", "symmetry_2", None)
        .unwrap();
    let motion = paired
        .patches
        .iter()
        .find(|p| p.name == "symmetry_1")
        .unwrap();
    let motion = motion.periodic.as_ref().unwrap().motion;
    let map = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &map, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    (p.topology.unwrap(), motion)
}

// Invariant (BS-26, FC-13): a sector whose two cut faces are a periodic
// pair (a turn of 45° about the bowl's axis) is gridded so that the
// second cut face is the first one turned, node for node: the smoother
// slides the two in their planes as one, the grid sets the second to the
// image of the first where the TFI left them apart, and the written mesh
// matches face for face within FoehnCraft's tolerance. The cut faces of the rounded bowl lie on other
// facets of the part than their images, up to 7e-5 away: the pair is
// still found block for block and closed. The measure then takes the cut
// faces as the inner faces of the whole bowl: the 33° FoehnCraft reads at
// the cut planes of a sector with mirror planes is gone. A grid that left
// the sides apart (no closing) is refused by the written mesh's check, a
// corner match as tight as the motion's check refuses the rounded bowl,
// and a measure that took the pair as boundary faces keeps the 33°; the
// patch map tests pair no block grid.
#[test]
fn a_sector_whose_cut_faces_are_a_pair_repeats_node_for_node() {
    for round in [0.0, 0.5] {
        sector_pair(round);
    }
}

fn sector_pair(round: f64) {
    let (mut file, motion) = bowl_sector(round);
    let Motion::Rotation { angle_deg, .. } = motion else {
        panic!("{motion:?}")
    };
    assert!((angle_deg.abs() - 45.0).abs() < 1e-6, "{motion:?}");
    let (mirror, _) = block::grid(&file, &default_block_algorithm()).unwrap();
    let (plain, _) = quality3d::measure(&mirror);
    pair(&mut file, "symmetry_1", "symmetry_2", motion);
    let (grid, smoother) = block::grid(&file, &default_block_algorithm()).unwrap();
    let closed = &smoother["periodic"][0];
    assert_eq!(closed["patches"][0], "symmetry_1", "{closed}");
    // the two sides moved as one; the grid closed what the TFI left apart
    // (the rounded bowl's cut faces lie on other facets than their images)
    let moved = num(&closed["largest_move"]);
    assert!(moved > 0.0 && moved < 1e-3, "{closed}");
    let report = generate("sector", &file, &default_block_algorithm());
    let written = &report["periodic"][0];
    assert!(num(&written["max_node_gap"]) < 1e-12, "{written}");
    assert!(num(&written["max_area_gap"]) < 1e-9, "{written}");
    assert!(num(&written["faces"]) > 0.0, "{written}");
    // the cut faces as inner faces
    let paired = block_periodic::nodes(&file, &grid).unwrap();
    assert_eq!(paired.len(), 1);
    let (q, _) = block_periodic::quality(&grid, &paired);
    let (unpaired, _) = quality3d::measure(&grid);
    // the cut planes slide as the mirror planes did: the same cells
    assert!(
        (unpaired.max_deg - plain.max_deg).abs() < 0.01
            && (unpaired.min_scaled_jacobian - plain.min_scaled_jacobian).abs() < 1e-3,
        "{unpaired:?} {plain:?}"
    );
    assert!(plain.max_boundary_deg > 25.0, "{plain:?}");
    assert!(unpaired.max_boundary_deg > 25.0, "{unpaired:?}");
    assert!(
        q.max_boundary_deg < 25.0 && q.max_deg < 25.0,
        "{q:?} {unpaired:?}"
    );
}

// Invariant (BS-26, FC-13): a patch map whose two cut faces are a
// periodic pair is proposed into blocks that keep the pair: both cut
// patches keep the role periodic, the partner and the map's motion, the
// topology has the version of a topology with pairs, and the gate
// measures the cut faces across the pair (under 25°, where it reads
// 33° with mirror planes, `the_gate_measures_the_angle_at_boundary_faces_too`).
// Breaks if: the proposal drops the pairing (the topology's check then
// refuses a periodic patch without a partner and the region goes to the
// next route), keeps the version 1.0 (refused), or the gate measures the
// pair as boundary faces. The tests above pair the blocks by hand.
#[test]
fn a_sector_proposed_from_a_paired_map_keeps_the_pair() {
    let d = ducts::bowl_sector(0.0, 0.0);
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    let (map, _) = set_role(&patches.map, "zmax", PatchRole::Wall).unwrap();
    let (map, _) = surface
        .set_periodic(&map, "symmetry_1", "symmetry_2", None)
        .unwrap();
    let motion = |name: &str| {
        let p = map.patches.iter().find(|p| p.name == name).unwrap();
        p.periodic.clone().unwrap()
    };
    let json = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &json, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    assert_eq!(p.report["complete"], true, "{}", p.report);
    let file = p.topology.unwrap();
    assert_eq!(file.format_version, block::TOPOLOGY_PAIR_VERSION);
    for name in ["symmetry_1", "symmetry_2"] {
        let patch = file.patches.iter().find(|q| q.name == name).unwrap();
        assert_eq!(patch.role, Some(PatchRole::Periodic));
        assert_eq!(patch.periodic.as_ref(), Some(&motion(name)), "{name}");
    }
    let gate = &p.report["regions"][0]["gate"];
    assert_eq!(gate["verdict"], "good", "{gate}");
    assert!(
        num(&gate["max_boundary_non_orthogonality_deg"]) < 25.0,
        "{gate}"
    );
    let report = generate("proposed", &file, &default_block_algorithm());
    assert!(
        num(&report["periodic"][0]["max_node_gap"]) < 1e-12,
        "{report}"
    );
}

/// The O-grid pipe template, its inlet and outlet a periodic pair.
fn pipe() -> (TopologyFile, Motion) {
    let file = block::template(&TemplateConfig::PipeOgrid {
        radius: 0.5,
        length: 1.0,
        core_fraction: None,
        core_cells: 4,
        radial_cells: 2,
        axial_cells: 3,
        wall_spacing: None,
    })
    .unwrap();
    let centre = |name: &str| {
        let p = file.patches.iter().find(|p| p.name == name).unwrap();
        let mut c = Vec3::ZERO;
        let mut n = 0.0;
        for f in &p.faces {
            for &v in f {
                let x = file.vertices[v];
                c = c + Vec3::new(x[0], x[1], x[2]);
                n += 1.0;
            }
        }
        c / n
    };
    let t = centre("outlet") - centre("inlet");
    (file, Motion::Translation([t.x, t.y, t.z]))
}

// Invariant (BS-26, FC-13): a translated pair, the inlet and outlet of a
// straight pipe, is written matching node for node with every volume
// algorithm, and the report says so; the hand-off of the role and the
// pair's check are the same for a translation as for a turn. Without the
// grid's closing the variational smoother leaves the two sides apart and
// the check refuses; the sector test grids with the default algorithm
// only.
#[test]
fn a_translated_pair_is_written_matching_with_every_volume_algorithm() {
    let (mut file, motion) = pipe();
    pair(&mut file, "inlet", "outlet", motion);
    for (tag, algorithm) in [
        ("tfi", VolumeAlgorithm::Tfi),
        ("variational", default_block_algorithm()),
    ] {
        let report = generate(tag, &file, &algorithm);
        let written = &report["periodic"][0];
        assert_eq!(written["patches"][0], "inlet", "{tag} {written}");
        assert!(num(&written["max_node_gap"]) < 1e-12, "{tag} {written}");
        let checks = report["checks"].as_array().unwrap();
        assert!(
            checks
                .iter()
                .any(|c| c.as_str().unwrap().contains("periodic pair")),
            "{tag} {checks:?}"
        );
    }
}

// Invariant (BC-04, BS-26): a pair the topology cannot keep is refused
// by the topology's check with what is wrong, before any grid: a motion
// that does not carry the first side onto the second, a motion back that
// does not bring it back, a motion without an axis, a partner that does
// not exist, the patch itself as partner, a partner that names a third
// patch, a pairing without the role periodic, a second side with a block
// face more, and a pair in a file of the version before pairs; and two
// sides whose edges grade differently are refused when they are gridded
// (the nodes do not repeat). Each guard taken out grids, writes a mesh
// whose pair FoehnCraft cannot match, or refuses with a message that says
// something else; no other test gives a wrong pair.
#[test]
fn a_pair_that_does_not_repeat_is_refused() {
    let (file, motion) = pipe();
    let Motion::Translation(t) = motion else {
        panic!()
    };
    let paired = || {
        let mut f = file.clone();
        pair(&mut f, "inlet", "outlet", motion);
        f
    };
    let patch = |f: &TopologyFile, name: &str| -> usize {
        f.patches.iter().position(|p| p.name == name).unwrap()
    };
    let refused = |f: &TopologyFile| block::check(f).unwrap_err().message;
    let refuses = |f: &TopologyFile, what: &str| {
        let e = refused(f);
        assert!(e.contains(what), "{what}: {e}");
    };

    let mut short = file.clone();
    pair(
        &mut short,
        "inlet",
        "outlet",
        Motion::Translation(t.map(|c| 0.9 * c)),
    );
    refuses(&short, "is no block face of outlet");

    let mut forth = paired();
    let o = patch(&forth, "outlet");
    forth.patches[o].periodic.as_mut().unwrap().motion = motion;
    refuses(&forth, "does not bring its corners back");

    let mut flat = file.clone();
    let no_axis = Motion::Rotation {
        point: [0.0; 3],
        axis: [0.0; 3],
        angle_deg: 30.0,
    };
    pair(&mut flat, "inlet", "outlet", no_axis);
    refuses(&flat, "needs finite numbers and a rotation an axis");

    let mut lost = paired();
    let i = patch(&lost, "inlet");
    lost.patches[i].periodic.as_mut().unwrap().partner = "nowhere".into();
    refuses(
        &lost,
        "names the periodic partner nowhere, which the topology does not have",
    );

    let mut own = paired();
    let i = patch(&own, "inlet");
    own.patches[i].periodic.as_mut().unwrap().partner = "inlet".into();
    refuses(&own, "cannot be its own periodic partner");

    // the outlet paired with the walls, which name it back
    let mut third = paired();
    let (o, w) = (patch(&third, "outlet"), patch(&third, "walls"));
    third.patches[o].periodic.as_mut().unwrap().partner = "walls".into();
    third.patches[w].role = Some(PatchRole::Periodic);
    third.patches[w].periodic = Some(Pairing {
        partner: "outlet".into(),
        motion: motion.inverse(),
    });
    refuses(
        &third,
        "names outlet as its periodic partner, but outlet is not periodic with it",
    );

    let mut role = paired();
    let i = patch(&role, "inlet");
    role.patches[i].role = Some(PatchRole::Inlet);
    refuses(&role, "has a periodic partner but not the role periodic");

    // a face of the walls handed to the outlet
    let mut more = paired();
    let (o, w) = (patch(&more, "outlet"), patch(&more, "walls"));
    let face = more.patches[w].faces.pop().unwrap();
    more.patches[o].faces.push(face);
    refuses(&more, "has 5 and 6 block faces");

    let mut old = paired();
    old.format_version = block::TOPOLOGY_PLAIN_VERSION.into();
    refuses(&old, "with periodic pairs has the version");

    // a radial edge of the inlet graded towards the wall, the outlet's
    // not: the same counts, nodes that do not repeat
    let mut graded = file.clone();
    pair(&mut graded, "inlet", "outlet", motion);
    let at = |w: usize| {
        let x = file.vertices[w];
        Vec3::new(x[0], x[1], x[2])
    };
    let axis = Vec3::new(t[0], t[1], t[2]);
    let axis = axis / axis.length();
    let inlet = &graded
        .patches
        .iter()
        .find(|p| p.name == "inlet")
        .unwrap()
        .faces;
    let centre =
        inlet.iter().flatten().fold(Vec3::ZERO, |c, &v| c + at(v)) / (4 * inlet.len()) as f64;
    let radius = |w: usize| {
        let d = at(w) - centre;
        (d - axis * d.dot(axis)).length()
    };
    let [u, v] = inlet
        .iter()
        .flat_map(|f| (0..4).map(move |i| [f[i], f[(i + 1) % 4]]))
        .find(|[u, v]| radius(*v) - radius(*u) > 0.05)
        .expect("a radial edge on the inlet");
    let law = DistributionFile::Geometric {
        first: None,
        last: Some(0.01),
    };
    match graded
        .edges
        .iter_mut()
        .find(|e| e.vertices == [u, v] || e.vertices == [v, u])
    {
        Some(e) => {
            e.vertices = [u, v];
            e.distribution = law;
        }
        None => graded.edges.push(EdgeFile {
            vertices: [u, v],
            curve: CurveFile::Line,
            distribution: law,
            way: None,
            must_pass: Vec::new(),
        }),
    }
    let e = block::grid(&graded, &VolumeAlgorithm::Tfi)
        .unwrap_err()
        .message;
    assert!(
        e.contains("do not repeat: no node of inlet turns onto"),
        "{e}"
    );
}

// Invariant (BC-04, BS-26): editing one patch of a pair never leaves the
// topology with half a pair. A rename keeps the pair (the partner names
// the new name), another role ends it (the partner is left unspecified
// and the change names it), and the role periodic without a partner is
// refused with where a pair is given. Without the rename's update the
// renamed topology is refused by its own check; without the ending the
// partner stays periodic alone. No other test edits a paired patch.
#[test]
fn an_edit_of_one_side_keeps_or_ends_the_pair() {
    use mesh_engine::block_edit::{Edit, apply};
    let (mut file, motion) = pipe();
    pair(&mut file, "inlet", "outlet", motion);
    let (renamed, _) = apply(
        &file,
        &Edit::SetPatch {
            name: "inlet".into(),
            rename: Some("upstream".into()),
            role: None,
        },
    )
    .unwrap();
    let outlet = renamed.patches.iter().find(|p| p.name == "outlet").unwrap();
    assert_eq!(outlet.periodic.as_ref().unwrap().partner, "upstream");
    block::grid(&renamed, &VolumeAlgorithm::Tfi).unwrap();

    let (ended, change) = apply(
        &file,
        &Edit::SetPatch {
            name: "outlet".into(),
            rename: None,
            role: Some(PatchRole::Outlet),
        },
    )
    .unwrap();
    assert_eq!(change.unpaired, ["inlet"]);
    let inlet = ended.patches.iter().find(|p| p.name == "inlet").unwrap();
    assert_eq!(
        (inlet.role, inlet.periodic.is_none()),
        (Some(PatchRole::Unspecified), true)
    );
    assert!(ended.patches.iter().all(|p| p.periodic.is_none()));

    let e = apply(
        &pipe().0,
        &Edit::SetPatch {
            name: "inlet".into(),
            rename: None,
            role: Some(PatchRole::Periodic),
        },
    )
    .unwrap_err();
    assert!(e.message.contains("does not pair patches"), "{}", e.message);
}

// Invariant (BS-26, FC-13): a half model, its cut face split into the two
// halves either side of the axis and paired by half a turn, is written
// matching node for node: the nodes on the axis belong to both sides, the
// smoother lets them drift along the cut plane, and the grid puts them
// back on the axis, where the turn leaves them. Without that the written
// mesh's check refuses the variational grid (a node on the axis turns
// onto a point beside it); the 45° sector's axis nodes lie on two planes,
// which hold them on the axis already.
#[test]
fn a_half_model_paired_by_half_a_turn_keeps_its_axis_nodes_on_the_axis() {
    let d = ducts::bowl_half(0.0, 0.0);
    let (stl, map) = ducts::files(&d);
    let map: Value = serde_json::from_str(&map).unwrap();
    let p = propose(&stl, &map, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    let mut file = p.topology.unwrap();
    let at = |f: &[usize; 4]| {
        let c = f.iter().fold(Vec3::ZERO, |c, &v| {
            let x = file.vertices[v];
            c + Vec3::new(x[0], x[1], 0.0)
        });
        c / 4.0
    };
    let cut = file
        .patches
        .iter()
        .position(|p| p.name == "symmetry")
        .unwrap();
    let faces = file.patches[cut].faces.clone();
    let side = at(&faces[0]);
    let (one, other): (Vec<_>, Vec<_>) = faces.iter().partition(|f| at(f).dot(side) > 0.0);
    assert!(!one.is_empty() && one.len() == other.len(), "{faces:?}");
    file.patches[cut].faces = one;
    let mut half = file.patches[cut].clone();
    half.name = "symmetry_back".into();
    half.faces = other;
    file.patches.push(half);
    let turn = Motion::Rotation {
        point: [0.0; 3],
        axis: [0.0, 0.0, 1.0],
        angle_deg: 180.0,
    };
    pair(&mut file, "symmetry", "symmetry_back", turn);
    let (_, smoother) = block::grid(&file, &default_block_algorithm()).unwrap();
    let closed = &smoother["periodic"][0];
    assert!(num(&closed["largest_move"]) < 1e-2, "{closed}");
    let report = generate("half", &file, &default_block_algorithm());
    assert!(
        num(&report["periodic"][0]["max_node_gap"]) < 1e-12,
        "{report}"
    );
    assert_eq!(report["smoothing"]["periodic"], smoother["periodic"]);
}

// Invariant (FC-13): the written mesh's check takes a pair as FoehnCraft
// does, the two faces facing each other through the domain. Half a turn
// about a line across the pipe's middle carries the inlet onto the
// outlet block for block and node for node (the O-grid is symmetric), but
// turns the inlet's outward normal onto the outlet's outward normal: the
// cells behind the two faces would lie on the same side. The mesh is
// refused. Without the area check it is written; the other tests pair
// faces that face each other.
#[test]
fn a_pair_whose_faces_do_not_face_each_other_is_refused() {
    let (mut file, motion) = pipe();
    let Motion::Translation(t) = motion else {
        panic!()
    };
    let inlet = file.patches.iter().find(|p| p.name == "inlet").unwrap();
    let corner = file.vertices[inlet.faces[0][0]];
    let middle = [0, 1, 2].map(|i| corner[i] * 0.0 + 0.5 * t[i]);
    let across = Motion::Rotation {
        point: middle,
        axis: [0.0, 0.0, 1.0],
        angle_deg: 180.0,
    };
    pair(&mut file, "inlet", "outlet", across);
    let e = try_generate("facing", &file, &VolumeAlgorithm::Tfi).unwrap_err();
    assert!(
        e.message.contains("do not face each other"),
        "{}",
        e.message
    );
}

/// Write the whole part of `file` (`output.full_part`) and return the
/// report.
fn try_full_part(
    tag: &str,
    file: &TopologyFile,
    gmsh: bool,
) -> Result<Value, mesh_engine::EngineError> {
    let dir = std::env::temp_dir().join(format!("kofl-full-{}-{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();
    let report = block::generate_with(
        file,
        &default_block_algorithm(),
        mesh_engine::handoff::HandoffFormat::Vtu,
        mesh_engine::duct::ExtraFiles {
            paraview: true,
            gmsh,
            ..Default::default()
        },
        true,
        &d,
        OsStr::new("m"),
    );
    let _ = std::fs::remove_dir_all(&dir);
    report
}

// Invariant (BS-26): a sector whose cut faces are a pair turned by 45° is
// written as the whole part, eight turned copies welded node for node at
// the cut faces: eight times the cells and the volume of the sector, the
// two cut patches gone (their faces are inner faces), no face turned
// inside out, the boundary closed. A sector paired by 120° (a third)
// makes three copies, and the passage of the vaned wheel, whose cut faces
// do not reach the axis, makes the wheel of eight. Breaks if: a copy is
// turned by the wrong angle or about another line (the welded faces do
// not meet and the copies do not join), the weld takes the first side
// of the same copy instead of the next (faces shared three ways), or the
// cut patches stay in the mesh. The sector tests above write one sector
// only.
#[test]
fn a_sector_copied_round_its_axis_makes_the_whole_part() {
    let (mut file, motion) = bowl_sector(0.0);
    pair(&mut file, "symmetry_1", "symmetry_2", motion);
    let sector = generate("sector-alone", &file, &default_block_algorithm());
    let report = try_full_part("eighth", &file, false).unwrap();
    let full = &report["full_part"];
    assert_eq!(full["copies"], 8, "{full}");
    let (cells, whole) = (&sector["summary"], &report["summary"]);
    assert_eq!(num(&whole["cells"]), 8.0 * num(&cells["cells"]));
    let volume = num(&whole["total_volume"]) / (8.0 * num(&cells["total_volume"]));
    assert!((volume - 1.0).abs() < 1e-9, "{volume}");
    assert_eq!(whole["inverted_faces"], 0, "{whole}");
    assert!(num(&whole["max_relative_closure"]) < 1e-12, "{whole}");
    let names: Vec<&str> = whole["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert!(!names.contains(&"symmetry_1") && !names.contains(&"symmetry_2"));
    assert_eq!(
        full["welded"],
        serde_json::json!(["symmetry_1", "symmetry_2"])
    );
    // a third of the bowl: three copies
    let d = ducts::bowl_third();
    let (stl, _) = ducts::files(&d);
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    let (map, _) = set_role(&patches.map, "zmax", PatchRole::Wall).unwrap();
    let (map, _) = surface
        .set_periodic(&map, "symmetry_1", "symmetry_2", None)
        .unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &json, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    let report = try_full_part("third", &p.topology.unwrap(), false).unwrap();
    assert_eq!(report["full_part"]["copies"], 3, "{}", report["full_part"]);
    assert_eq!(report["summary"]["inverted_faces"], 0);
    // the vaned wheel from one passage, its cut faces clear of the axis
    // and paired by the patch proposal: eight passages, closed
    let (stl, _) = ducts::files(&ducts::vaned_sector());
    let surface = PatchSurface::import(&stl, None).unwrap();
    let patches = surface.propose_patches(Default::default()).unwrap();
    let (map, _) = set_role(&patches.map, "zmin", PatchRole::Inlet).unwrap();
    let (map, _) = set_role(&map, "zmax", PatchRole::Outlet).unwrap();
    let json = serde_json::to_value(&map).unwrap();
    let p = propose(&stl, &json, &ProposeOptions::default(), &BTreeMap::new()).unwrap();
    let file = p.topology.unwrap();
    let passage = generate("passage-alone", &file, &default_block_algorithm());
    let report = try_full_part("wheel", &file, false).unwrap();
    assert_eq!(report["full_part"]["copies"], 8, "{}", report["full_part"]);
    let (cells, whole) = (&passage["summary"], &report["summary"]);
    assert_eq!(num(&whole["cells"]), 8.0 * num(&cells["cells"]));
    assert_eq!(whole["inverted_faces"], 0, "{whole}");
    assert!(num(&whole["max_relative_closure"]) < 1e-12, "{whole}");
    assert_eq!(
        report["full_part"]["welded"],
        serde_json::json!(["periodic_1", "periodic_2"])
    );
}

// Invariant (BS-26): the whole part is only made where it is one: from a
// sector with one turned pair whose turn divides the full turn, without
// mesh.msh (which holds one sector). A translated pair, a topology without
// a pair, a turn of 50° and a Gmsh file asked for are refused with the
// reason. Breaks if: one of these rules goes, and a mesh is written that
// is no whole part (a translation copied eight times, a part that
// overlaps itself or leaves a gap). The test above makes whole parts only.
#[test]
fn a_whole_part_that_cannot_be_made_is_refused() {
    let refused = |tag: &str, file: &TopologyFile, gmsh: bool, says: &str| {
        let e = try_full_part(tag, file, gmsh).unwrap_err();
        assert!(e.message.contains(says), "{tag}: {}", e.message);
    };
    let (mut pipe_file, motion) = pipe();
    refused(
        "no-pair",
        &pipe_file,
        false,
        "with one periodic pair; this topology has 0",
    );
    pair(&mut pipe_file, "inlet", "outlet", motion);
    refused("translated", &pipe_file, false, "repeats without end");
    let (mut file, motion) = bowl_sector(0.0);
    pair(&mut file, "symmetry_1", "symmetry_2", motion);
    refused("gmsh", &file, true, "mesh.msh holds one sector only");
    // a turn of 50° on the written sector's own pair nodes
    let (grid, _) = block::grid(&file, &default_block_algorithm()).unwrap();
    let mut paired = block_periodic::nodes(&file, &grid).unwrap();
    let Motion::Rotation { point, axis, .. } = paired[0].pair.motion else {
        panic!()
    };
    paired[0].pair.motion = Motion::Rotation {
        point,
        axis,
        angle_deg: 50.0,
    };
    let patches = file
        .patches
        .iter()
        .map(|p| mesh_io::handoff::Patch {
            name: p.name.clone(),
            source_name: None,
            role: p.role.unwrap_or(PatchRole::Unspecified),
        })
        .collect();
    let handoff = mesh_io::block::handoff(&grid, patches).unwrap();
    let e = block_periodic::full_part(&handoff, &paired).unwrap_err();
    assert!(
        e.message.contains("does not divide the full turn"),
        "{}",
        e.message
    );
}
