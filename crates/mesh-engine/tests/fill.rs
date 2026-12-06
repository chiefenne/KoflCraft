//! Sweep fill (`kofl mesh --mesher auto`) on the elbow (a square duct with a mitre
//! bend), the Manifold (two round pipes on a box) and a box with three round
//! pipes, alone and joined to the polyhedral mesh of the box.

#[path = "../../../test-fixtures/ducts.rs"]
mod ducts;

use mesh_core::geometry::Vec3;
use mesh_engine::duct::PatchMap;
use mesh_engine::fill::{FillOptions, fill, fill_with, incomplete};
use mesh_engine::settings::{self, MeshSettings};
use serde_json::{Value, json};

fn fixture(name: &str) -> (Vec<u8>, Value) {
    let dir = format!("{}/../../test-fixtures/{name}", env!("CARGO_MANIFEST_DIR"));
    let stl = std::fs::read(format!("{dir}/{name}.stl")).unwrap();
    let map: Value =
        serde_json::from_slice(&std::fs::read(format!("{dir}/patches.json")).unwrap()).unwrap();
    (stl, map)
}

fn run(name: &str, join: bool) -> (Value, mesh_io::handoff::HandoffMesh) {
    run_with(
        name,
        FillOptions {
            join,
            ..FillOptions::default()
        },
    )
}

fn run_with(name: &str, opts: FillOptions) -> (Value, mesh_io::handoff::HandoffMesh) {
    let (stl, map) = fixture(name);
    let join = opts.join;
    let f = fill(&stl, &map, opts).unwrap();
    if let Ok(dir) = std::env::var("KOFL_FILL_OUT") {
        std::fs::write(
            format!("{dir}/{name}-fill-{join}.json"),
            serde_json::to_string_pretty(&f.report).unwrap(),
        )
        .unwrap();
    }
    (f.report, f.mesh.expect("swept cells"))
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

/// Keep: the elbow is one sweep from port to port through the mitre, and
/// the station at the mitre is the mitre plane through both corner edges,
/// so the swept cells fill the duct to within 0.01 % and none is inverted.
/// Without the pinned, snapped station the wall faces cut the outer corner
/// (-0.5 % volume); with free Newton steps onto the level sets the nodes at
/// the outer corner jump and cells invert. The region tests never mesh.
#[test]
fn elbow_sweeps_through_the_mitre() {
    let (r, mesh) = run("elbow", true);
    let s = &r["sweeps"][0];
    assert_eq!(r["sweeps"].as_array().unwrap().len(), 1, "{}", r["sweeps"]);
    assert_eq!(r["not_swept"], Value::Array(vec![]));
    assert_eq!(s["ends"][0]["kind"], "port");
    assert_eq!(s["ends"][1]["kind"], "port");
    assert_eq!(s["section"]["corners"], 4, "{}", s["section"]);
    assert_eq!(s["feature_stations"], 1, "{s}");
    assert_eq!(s["missed_feature_edges"], 0);
    assert_eq!(s["unlifted_nodes"], 0);
    let dv = num(&s["relative_volume_difference"]).abs();
    assert!(dv < 1e-4, "volume off by {dv}");
    let v = &r["validity"];
    assert_eq!(v["inverted_faces"], 0);
    assert!(num(&v["min_volume"]) > 0.0);
    // the stations next to the mitre are blended planes on both sides
    assert!(num(&s["blended_stations"]) >= 4.0, "{s}");
    assert_eq!(s["unblended_mitre_sides"], 0, "{s}");
    assert!(num(&v["max_non_orthogonality_deg"]) < 52.0, "{v}");
    assert!(num(&v["min_scaled_jacobian"]) > 0.45, "{v}");
    assert!(
        s["section"]["kind"].as_str().unwrap().contains("H-grid"),
        "{}",
        s["section"]
    );
    assert_eq!(mesh.summary().inverted_faces, 0);
    assert!(num(&r["shares"]["swept_cells"]) > 0.99, "{}", r["shares"]);
}

/// Keep: the blended mitre stations (the classical structured mitre) beat
/// the level sets there (ALG-16). Without the blend the level sets crowd at
/// the inner corner: non-orthogonality 66° and min scaled Jacobian 0.26
/// against 59° and 0.37 with it. The test above only bounds the blended
/// mesh; this one fails when the blend stops helping or stops running.
#[test]
fn mitre_blend_beats_the_level_sets() {
    let opts = |mitre_blend| FillOptions {
        mitre_blend,
        ..FillOptions::default()
    };
    let (blend, _) = run_with("elbow", opts(true));
    let (level, _) = run_with("elbow", opts(false));
    assert_eq!(level["sweeps"][0]["blended_stations"], 0);
    let no = |r: &Value| num(&r["validity"]["max_non_orthogonality_deg"]);
    let sj = |r: &Value| num(&r["validity"]["min_scaled_jacobian"]);
    assert!(
        no(&blend) + 5.0 < no(&level),
        "{} vs {}",
        no(&blend),
        no(&level)
    );
    assert!(
        sj(&blend) > sj(&level) + 0.05,
        "{} vs {}",
        sj(&blend),
        sj(&level)
    );
    // the blend keeps the volume (the stations stay on the walls)
    let dv = |r: &Value| num(&r["sweeps"][0]["relative_volume_difference"]).abs();
    assert!(dv(&blend) < 1e-4, "{}", dv(&blend));
}

/// Keep: the H-grid of a rectangular section (the wall layers, then a
/// tensor core clustered to all four walls) beats its O-grid, whose columns
/// fan towards a smaller core and meet the corners at 45°: on the elbow the
/// worst non-orthogonality drops from 59.1° to 49.5° (now at the mitre;
/// 26.6° in the straight legs, at the corner cells of the layers) and the
/// smallest scaled Jacobian rises from 0.37 to 0.49. The elbow test above
/// only bounds the H-grid.
#[test]
fn h_grid_beats_the_o_grid() {
    let opts = |h_grid| FillOptions {
        h_grid,
        ..FillOptions::default()
    };
    let (h, _) = run_with("elbow", opts(true));
    let (o, _) = run_with("elbow", opts(false));
    let no = |r: &Value| num(&r["validity"]["max_non_orthogonality_deg"]);
    let sj = |r: &Value| num(&r["validity"]["min_scaled_jacobian"]);
    assert!(no(&h) + 5.0 < no(&o), "{} vs {}", no(&h), no(&o));
    assert!(sj(&h) > sj(&o) + 0.05, "{} vs {}", sj(&h), sj(&o));
    let dv = |r: &Value| num(&r["sweeps"][0]["relative_volume_difference"]).abs();
    assert!(dv(&h) < 1e-4, "{}", dv(&h));
}

/// Keep: the square T and the fork join to the box mesh at the default
/// five wall layers. Two fixes behind it each fail here first. (1) An
/// H-grid cut slides its wall nodes to where the core's lines, scaled out
/// by the polyhedral mesher's similarity, meet the wall, so the cap is
/// Delaunay; before, the scaled core leaned by up to the layer stack
/// against the rim at the corners (48 edges per cap off by up to 83°) and
/// the scaffold's boundary recovery split without end. (2) The wall layers
/// next to a cap take the cap's sideways shift, fading out over four layer
/// stacks; before, the rim of a square cap slid sideways while the wall
/// next to it only moved inward, thin tetrahedra turned over, the layers
/// yielded and a cap quad folded (a layer front collision with three to
/// five layers; two layers passed only by luck, not on CI).
#[test]
fn square_tee_and_fork_join() {
    for d in [ducts::tee(), ducts::fork()] {
        let (stl, map) = ducts::files(&d);
        let map: Value = serde_json::from_str(&map).unwrap();
        let f = fill(&stl, &map, FillOptions::default()).unwrap();
        let r = &f.report;
        let rem = &r["remainder"];
        assert!(rem.get("error").is_none(), "{rem}");
        assert_eq!(rem["surface"]["caps"], 3, "{rem}");
        let v = &r["validity"];
        assert_eq!(v["inverted_faces"], 0, "{v}");
        assert!(num(&v["max_relative_closure"]) < 1e-9, "{v}");
        let names: Vec<&str> = v["patches"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| p["name"].as_str().unwrap())
            .collect();
        assert_eq!(names, ["walls", "inlet", "outlet"], "the cuts are interior");
        assert!(
            num(&v["non_orthogonality_by_faces"]["at_the_cuts"]["max_deg"]) < 50.0,
            "{v}"
        );
    }
}

/// Keep: the fork of `square_tee_and_fork_join`, shifted by a few
/// centimetres, still joins. The shift changes only the last bits of the
/// scaffold, as another machine does (the test failed on macOS only, with
/// "inverted scaffold tetrahedron ... after wall offset"). At these three
/// shifts an interior scaffold node near a box edge next to a cap moved
/// with the full wall layers a few tetrahedra away while the layers next
/// to it had yielded, and turned a sliver over that no squeeze of the
/// walls repaired; such a node now takes a shorter share of its offset.
#[test]
fn shifted_fork_keeps_its_scaffold_valid() {
    for shift in [0.0548, 0.0959, 0.4507] {
        let mut d = ducts::fork();
        for v in &mut d.vertices {
            *v = *v + Vec3::new(shift, 0.7 * shift, 0.3 * shift);
        }
        let (stl, map) = ducts::files(&d);
        let map: Value = serde_json::from_str(&map).unwrap();
        let f = fill(&stl, &map, FillOptions::default()).unwrap();
        let rem = &f.report["remainder"];
        assert!(rem.get("error").is_none(), "shift {shift}: {rem}");
        let v = &f.report["validity"];
        assert_eq!(v["inverted_faces"], 0, "shift {shift}: {v}");
        assert!(num(&v["max_relative_closure"]) < 1e-9, "shift {shift}: {v}");
    }
}

/// Keep: a pipe between two boxes is swept from cut to cut and the two
/// boxes behind the cuts are meshed as two shells and joined. Two fixes
/// each fail here first: (1) every cut's band is marked before the sweep
/// side is flooded, else the flood from one end of the pipe runs through
/// it past its other cut and drops the whole STL (0 holes left); (2) each
/// closed shell behind the cuts gets its own polyhedral mesh (the mesher
/// takes one connected shell). The other joined fixtures have one shell
/// and sweeps with one cut each (`square_tubes_join_both_headers` runs
/// the same path on square tubes).
#[test]
fn pipe_between_two_boxes_joins_both() {
    let d = ducts::box_pipe_box();
    let (stl, map) = ducts::files(&d);
    let map: Value = serde_json::from_str(&map).unwrap();
    let f = fill(&stl, &map, FillOptions::default()).unwrap();
    let r = &f.report;
    let rem = &r["remainder"];
    assert!(rem.get("error").is_none(), "{rem}");
    let kinds: Vec<&Value> = r["regions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|g| &g["kind"])
        .collect();
    assert_eq!(
        rem["shells"], 2,
        "{rem}\nnot swept: {}\nregions: {kinds:?}\nsweeps: {}",
        r["not_swept"], r["sweeps"]
    );
    let cut_to_cut = r["sweeps"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|s| s["ends"][0]["kind"] == "cut" && s["ends"][1]["kind"] == "cut")
        .count();
    assert_eq!(cut_to_cut, 1, "{}", r["sweeps"]);
    let v = &r["validity"];
    assert_eq!(v["inverted_faces"], 0, "{v}");
    assert!(num(&v["max_relative_closure"]) < 1e-9, "{v}");
    let names: Vec<&str> = v["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert_eq!(names, ["walls", "inlet", "outlet"], "the cuts are interior");
}

/// Keep: three parallel square tubes between two headers are swept from
/// cut to cut and both headers behind the cuts are meshed and joined. The
/// strip at each square cut is zipped side by side, corner to corner: a
/// strip triangle across a duct edge cut the corner off, and on one
/// machine the layer front then collided at that corner.
#[test]
fn square_tubes_join_both_headers() {
    let d = ducts::header_tubes();
    let (stl, map) = ducts::files(&d);
    let map: Value = serde_json::from_str(&map).unwrap();
    let f = fill(&stl, &map, FillOptions::default()).unwrap();
    let r = &f.report;
    let rem = &r["remainder"];
    assert!(rem.get("error").is_none(), "{rem}\nsweeps: {}", r["sweeps"]);
    assert_eq!(rem["shells"], 2, "{rem}\nnot swept: {}", r["not_swept"]);
    let cut_to_cut = r["sweeps"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|s| s["ends"][0]["kind"] == "cut" && s["ends"][1]["kind"] == "cut")
        .count();
    assert_eq!(cut_to_cut, 3, "{}", r["sweeps"]);
    let v = &r["validity"];
    assert_eq!(v["inverted_faces"], 0, "{v}");
    assert!(num(&v["max_relative_closure"]) < 1e-9, "{v}");
    let names: Vec<&str> = v["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert_eq!(names, ["walls", "inlet", "outlet"], "the cuts are interior");
}

/// Keep: a chamber whose outlet tube passes through its end plate (the
/// tube's outer wall meets the plate in a concave 90° corner, as at the
/// tube plates of a heat exchanger's shell side) is joined with its five
/// wall layers. At that corner the top layer cell folded (2 cells with a
/// negative face pyramid that no split removed) and the box failed; the
/// layers now retract locally under such cells and the dual is built
/// again. The polyhedral duct tests have no concave corner round a tube.
#[test]
fn dip_tube_through_the_plate_joins() {
    let d = ducts::dip_tube();
    let (stl, map) = ducts::files(&d);
    let map: Value = serde_json::from_str(&map).unwrap();
    let f = fill(&stl, &map, FillOptions::default()).unwrap();
    let r = &f.report;
    let rem = &r["remainder"];
    assert!(rem.get("error").is_none(), "{rem}\nsweeps: {}", r["sweeps"]);
    assert_eq!(rem["shells"], 1, "{rem}");
    let v = &r["validity"];
    assert_eq!(v["inverted_faces"], 0, "{v}");
    assert!(num(&v["max_relative_closure"]) < 1e-9, "{v}");
    let names: Vec<&str> = v["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert_eq!(names, ["walls", "inlet", "outlet"], "the cuts are interior");
}

/// Keep: in the Manifold both pipes are swept from their port to a calm
/// cut in front of the box: the cut is planar (every node in its plane, a
/// flat level set) and square to the pipe; without the join the box is
/// left out and the cuts are patches. The cuts are the interfaces of the
/// conformal join; a looser calm test once put a cut 3° askew inside the
/// bend's exit. The region tests do not cut.
#[test]
fn manifold_pipes_end_in_calm_cuts() {
    let (r, mesh) = run("manifold", false);
    let sweeps = r["sweeps"].as_array().unwrap();
    assert_eq!(sweeps.len(), 2, "{}", r["sweeps"]);
    for s in sweeps {
        assert_eq!(s["section"]["corners"], 0, "round pipe: {}", s["section"]);
        let kinds: Vec<&str> = (0..2)
            .map(|e| s["ends"][e]["kind"].as_str().unwrap())
            .collect();
        assert!(
            kinds.contains(&"port") && kinds.contains(&"cut"),
            "{kinds:?}"
        );
        for e in 0..2 {
            let end = &s["ends"][e];
            assert_eq!(end["calm"], true, "{end}");
            assert!(num(&end["flatness"]) <= 1e-3, "{end}");
        }
        let dv = num(&s["relative_volume_difference"]).abs();
        assert!(dv < 5e-3, "volume off by {dv}");
        assert!(num(&s["min_scaled_jacobian"]) > 0.5, "{s}");
    }
    assert!(num(&r["shares"]["not_meshed"]) > 0.7, "{}", r["shares"]);
    let v = &r["validity"];
    assert_eq!(v["inverted_faces"], 0);
    assert!(num(&v["max_non_orthogonality_deg"]) < 40.0, "{v}");
    // the cut patches are planar (the join's interface)
    let names: Vec<String> = v["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["name"].as_str().unwrap().to_string())
        .collect();
    let cuts: Vec<&String> = names.iter().filter(|n| n.starts_with("cut_")).collect();
    assert_eq!(cuts.len(), 2, "{names:?}");
    for (pi, patch) in mesh.patches.iter().enumerate() {
        if !patch.name.starts_with("cut_") {
            continue;
        }
        let faces: Vec<&[usize]> = mesh.patch_faces(pi).map(|f| mesh.face(f)).collect();
        let mut n = Vec3::ZERO;
        let mut pts = Vec::new();
        for f in &faces {
            for k in 0..f.len() {
                n = n + mesh.points[f[k]].cross(mesh.points[f[(k + 1) % f.len()]]);
                pts.push(mesh.points[f[k]]);
            }
        }
        let area = 0.5 * n.length();
        let n = n / n.length();
        let c = pts.iter().fold(Vec3::ZERO, |s, &p| s + p) / pts.len() as f64;
        let off = pts
            .iter()
            .map(|&p| (p - c).dot(n).abs())
            .fold(0.0, f64::max);
        let diameter = 2.0 * (area / std::f64::consts::PI).sqrt();
        assert!(
            off <= 1e-9 * diameter,
            "{}: off its plane by {off}",
            patch.name
        );
    }
}

/// Keep: with the join the Manifold is one mesh: the box is polyhedra
/// (median dual with the sweeps' layer stack) and meets each pipe at its
/// cut in the same points, every hex face of a cut split into the
/// polyhedral cap faces it holds. The mesh is closed and valid as a whole
/// (each face shared by two cells with opposite orientation), keeps the
/// STL's volume and has no bad face at the cuts. Each of the three fixes
/// behind it fails here first: a band that takes the other pipe (more
/// holes than cuts), cap quads split about their centres (the scaffold's
/// boundary recovery splits without end) and a wall offset that only lets
/// a tetrahedron's own wall vertices yield (a tetrahedron at a box corner
/// turns over). The sweep test above runs without the join.
#[test]
fn manifold_box_joins_the_pipes() {
    let (r, mesh) = run("manifold", true);
    let rem = &r["remainder"];
    assert!(rem.get("error").is_none(), "{rem}");
    let v = &r["validity"];
    assert_eq!(v["inverted_faces"], 0, "{v}");
    assert!(num(&v["min_volume"]) > 0.0);
    assert!(num(&v["max_relative_closure"]) < 1e-9, "{v}");
    let names: Vec<&str> = v["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert_eq!(names, ["walls", "inlet", "outlet"], "the cuts are interior");
    let by = &v["non_orthogonality_by_faces"];
    assert!(num(&by["at_the_cuts"]["max_deg"]) < 60.0, "{by}");
    assert_eq!(by["at_the_cuts"]["over_70_deg"], 0, "{by}");
    assert!(num(&by["between_hexahedra"]["max_deg"]) < 40.0, "{by}");
    // the cuts weld exactly and the cap faces tile the hex faces
    let d = 50.0;
    assert!(num(&rem["max_weld_distance"]) < 1e-9 * d, "{rem}");
    assert!(num(&rem["max_relative_area_error"]) < 1e-9, "{rem}");
    assert!(num(&rem["cap_faces_joined"]) > 0.0);
    let shares = &r["shares"];
    assert!(num(&shares["polyhedral_cells"]) > 0.7, "{shares}");
    assert!(num(&shares["not_meshed"]) < 0.005, "{shares}");
    // the whole mesh keeps the STL's volume (faceting of the round pipes)
    let dv = num(&v["total_volume"]) / num(&r["scaffold"]["stl_volume"]) - 1.0;
    assert!(dv.abs() < 5e-3, "volume off by {dv}");
    assert_eq!(mesh.summary().inverted_faces, 0);
}

/// Keep: behind the cuts of the three-pipe box the region has three
/// openings, all cuts (every pipe is swept from its port). Two cuts share a
/// cap id of the polyhedral mesher, which gives each connected cap its own
/// similarity, and the join tells them apart by their planes; the mesh is
/// one, closed and valid, with no cut left as a patch. Before, the fill
/// refused past two openings; with one similarity per cap id the layer
/// stack of the shared caps ran towards their mean centre; and the +x cut,
/// a level set 0.003 across a ring of pipe nodes, gave a strip of needles
/// that the scaffold's boundary recovery split without end. The Manifold
/// test above has two openings.
#[test]
fn pipe_box_joins_three_openings() {
    let (stl, map) = ducts::files(&ducts::pipe_box());
    let map: Value = serde_json::from_str(&map).unwrap();
    let f = fill(&stl, &map, FillOptions::default()).unwrap();
    let r = &f.report;
    assert_eq!(r["sweeps"].as_array().unwrap().len(), 3, "{}", r["sweeps"]);
    assert_eq!(r["not_swept"], Value::Array(vec![]));
    let rem = &r["remainder"];
    assert!(rem.get("error").is_none(), "{rem}");
    assert_eq!(rem["surface"]["caps"], 3, "{rem}");
    assert!(num(&rem["max_weld_distance"]) < 1e-12, "{rem}");
    assert!(num(&rem["max_relative_area_error"]) < 1e-9, "{rem}");
    let v = &r["validity"];
    assert_eq!(v["inverted_faces"], 0, "{v}");
    assert!(num(&v["min_volume"]) > 0.0);
    assert!(num(&v["max_relative_closure"]) < 1e-9, "{v}");
    let names: Vec<&str> = v["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert_eq!(names, ["walls", "inlet", "outlet"], "the cuts are interior");
    let by = &v["non_orthogonality_by_faces"];
    assert!(num(&by["at_the_cuts"]["max_deg"]) < 60.0, "{by}");
    assert!(num(&r["shares"]["not_meshed"]) < 0.005, "{}", r["shares"]);
    assert_eq!(f.mesh.expect("cells").summary().inverted_faces, 0);
}

/// Keep: a square to round transition (`ducts::square_to_round`) is one
/// sweep, from either end: one O-grid whose ring corners sit on the
/// square's corners and are carried by the rotation-minimising frame where
/// the corners round off. Before, a sweep needed the same section type
/// throughout (four sharp corners or none) and the whole duct was left to
/// the polyhedral mesher. The round end's 32-gon keeps the volume within
/// 0.5 %.
#[test]
fn square_to_round_is_one_sweep() {
    for reversed in [false, true] {
        let mut d = ducts::square_to_round();
        if reversed {
            for r in d.roles.iter_mut() {
                *r = [0, 2, 1][*r];
            }
        }
        let (stl, map) = ducts::files(&d);
        let map: Value = serde_json::from_str(&map).unwrap();
        let r = fill(&stl, &map, FillOptions::default()).unwrap().report;
        assert_eq!(r["not_swept"], Value::Array(vec![]), "reversed {reversed}");
        let sweeps = r["sweeps"].as_array().unwrap();
        assert_eq!(sweeps.len(), 1, "{}", r["sweeps"]);
        let s = &sweeps[0];
        let sec = &s["section"];
        assert!(
            sec["kind"].as_str().unwrap().starts_with("transition"),
            "{sec}"
        );
        let sharp = num(&sec["sharp_stations"]);
        let all = num(&s["stations"]);
        assert!(sharp > 0.0 && sharp < all, "{sec}");
        assert_eq!(s["unlifted_nodes"], 0, "{s}");
        let dv = num(&s["relative_volume_difference"]).abs();
        assert!(dv < 5e-3, "volume off by {dv}");
        let v = &r["validity"];
        assert_eq!(v["inverted_faces"], 0, "{v}");
        assert!(
            num(&v["min_scaled_jacobian"]) > 0.5,
            "reversed {reversed}: {v}"
        );
        assert!(
            num(&v["max_non_orthogonality_deg"]) < 50.0,
            "reversed {reversed}: {v}"
        );
        assert!(num(&r["shares"]["swept_cells"]) > 0.99, "{}", r["shares"]);
    }
}

/// Keep (maintainer cards, 2026-11-30): with `mesher.default: auto` the
/// fill takes the one layer stack of the settings and its polyhedra behind
/// the cuts take the settings' sizes (smallest, largest, tolerance, rate)
/// as a polyhedral mesh does; only the cut faces keep the pipe spacing.
/// The result is a whole mesh of the domain ([`incomplete`] has no
/// reason), so `kofl mesh` hands it over instead of falling back. Before,
/// the box was sized by a fixed rule from the cut spacing and the size
/// keys were ignored.
#[test]
fn manifold_box_takes_the_sizes_of_the_settings() {
    let (stl, map) = fixture("manifold");
    let patches: PatchMap = serde_json::from_value(map.clone()).unwrap();
    let s: MeshSettings = serde_json::from_value(json!({"mesher": {"default": "auto"}})).unwrap();
    let r = settings::resolve(&stl, &patches, &s).unwrap();
    let opts = r.fill.expect("auto fills");
    assert_eq!(opts.cells_around, 16);
    let f = fill_with(
        &stl,
        &map,
        opts,
        r.partition.volume_scaffold.as_ref(),
        &r.regions,
    )
    .unwrap();
    assert_eq!(incomplete(&f), None, "{}", f.report["remainder"]);
    let b = &f.report["remainder"]["surface"]["build"];
    let w = &r.settings;
    assert_eq!(b["max_size"], json!(w.size.max.unwrap()), "{b}");
    assert_eq!(b["min_size"], json!(w.size.min.unwrap()), "{b}");
    assert_eq!(b["tolerance"], json!(w.advanced.tolerance.unwrap()), "{b}");
    assert_eq!(b["rate"], json!(w.advanced.rate.unwrap()), "{b}");
    for sweep in f.report["sweeps"].as_array().unwrap() {
        let h = sweep["layer_heights"].as_array().unwrap();
        assert_eq!(h.len(), w.layers.count.unwrap() + 1, "{sweep}");
        let first = num(&h[1]);
        assert!(
            (first / w.layers.first_height.unwrap() - 1.0).abs() < 1e-9,
            "{first}"
        );
    }
    // the sections keep to the polyhedral wall's deviation: 16 around
    // sag 0.48 mm on the 50 mm pipes and left 0.57 % of the domain
    // unmeshed (acceptance, 2026-12-06)
    let dev = w.advanced.max_wall_deviation.unwrap();
    for sweep in f.report["sweeps"].as_array().unwrap() {
        assert!(num(&sweep["max_wall_sag"]) <= dev, "{sweep}");
        assert_eq!(sweep["section"]["cells_around_requested"], 16, "{sweep}");
    }
    let shares = &f.report["shares"];
    assert!(num(&shares["not_meshed"]) < 5e-3, "{shares}");
    let v = &f.report["validity"];
    assert_eq!(v["inverted_faces"], 0, "{v}");
    assert!(num(&f.report["shares"]["polyhedral_cells"]) > 0.7);
}
