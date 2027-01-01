//! The one settings file of `kofl mesh` (`koflcraft.mesh-settings`): what
//! it resolves to and what it refuses.

use mesh_engine::duct::{self, PatchMap as DuctPatches, SetupOptions};
use mesh_engine::settings::{self, Level, MeshSettings};
use serde_json::{Value, json};

const STL: &[u8] = include_bytes!("../../../test-fixtures/elbow/elbow.stl");
const PATCHES: &[u8] = include_bytes!("../../../test-fixtures/elbow/patches.json");

fn patches() -> DuctPatches {
    serde_json::from_slice(PATCHES).unwrap()
}

fn settings(v: Value) -> MeshSettings {
    serde_json::from_value(v).unwrap()
}

fn partition(s: &MeshSettings) -> Value {
    serde_json::to_value(&settings::resolve(STL, &patches(), s).unwrap().partition).unwrap()
}

fn refused(v: Value) -> String {
    match settings::resolve(STL, &patches(), &settings(v)) {
        Ok(_) => panic!("accepted"),
        Err(e) => e.message,
    }
}

/// Keep rule (SW-18). Invariant: the settings written out next to a mesh
/// resolve to the same partition again, whatever was set, and an empty
/// file is the coarse level of the default setup (`duct::setup`). A key the resolver reads
/// but does not write out (or writes under another name) breaks the
/// rebuild; the CLI test checks one default run only.
#[test]
fn written_settings_resolve_to_the_same_partition() {
    let (setup, _) = duct::setup(
        STL,
        &patches(),
        SetupOptions {
            size_factor: Level::Coarse.factor(),
            ..SetupOptions::default()
        },
    )
    .unwrap();
    assert_eq!(
        partition(&MeshSettings::default()),
        serde_json::to_value(&setup).unwrap()
    );
    let full = settings(json!({
        "size": {"level": "medium", "min": 0.02, "max": 0.2,
                 "sources": [{"kind": "datum", "name": "bend", "shape": {"type": "point", "point": [1.0, 1.0, 0.5]}, "size": 0.05, "distance": 0.3}]},
        "layers": {"count": 4, "first_height": 0.002, "growth": 1.3, "none_on": [], "yield_on": []},
        "mesher": {"default": "polyhedral", "core": "hex_core"},
        "shells": [{"name": "plate", "polygon": [[0.2, 0.0, 0.0], [0.2, 1.0, 0.0], [0.2, 1.0, 1.0], [0.2, 0.0, 1.0]]}],
        "output": {"handoff": "vtu", "gmsh": true},
        "advanced": {"rate": 0.3, "feature_angle": 40.0, "lloyd_iterations": 5,
                     "feature_lines": true,
                     "hex_core": {"size_factor": 1.5}}
    }));
    let resolved = settings::resolve(STL, &patches(), &full).unwrap();
    let again = settings::resolve(STL, &patches(), &resolved.settings).unwrap();
    assert_eq!(
        serde_json::to_value(&again.partition).unwrap(),
        serde_json::to_value(&resolved.partition).unwrap()
    );
    assert_eq!(again.settings, resolved.settings);
    let p = serde_json::to_value(&resolved.partition).unwrap();
    let build = &p["volume_scaffold"]["build"];
    assert_eq!(build["min_size"], 0.02);
    assert_eq!(build["max_size"], 0.2);
    assert_eq!(build["rate"], 0.3);
    assert_eq!(build["feature_lines"], true);
    assert_eq!(
        serde_json::to_value(&resolved.settings).unwrap()["advanced"]["feature_lines"],
        true
    );
    assert_eq!(build["grading"]["sources"][0]["name"], "bend");
    assert_eq!(p["volume_scaffold"]["core"], "hex_core");
    assert_eq!(p["layers"], 4);
    assert_eq!(p["first_thickness"], 0.002);
    assert_eq!(p["shells"][0]["name"], "plate");
    assert_eq!(resolved.settings.size.level, Some(Level::Medium));
    assert_eq!(
        (resolved.extra.paraview, resolved.extra.gmsh),
        (false, true)
    );
    assert_eq!(resolved.size_basis["factor"], std::f64::consts::SQRT_2);
}

#[test]
fn settings_that_cannot_build_are_refused_with_their_key() {
    assert!(refused(json!({"format": "koflcraft.partition"})).contains("koflcraft.mesh-settings"));
    assert!(refused(json!({"format_version": 4})).contains("format_version"));
    assert!(refused(json!({"size": {"min": 0.5, "max": 0.1}})).contains("size.min"));
    assert!(refused(json!({"size": {"max": -1.0}})).contains("size.max"));
    assert!(refused(json!({"layers": {"count": 0}})).contains("none_on"));
    assert!(refused(json!({"layers": {"growth": 0.0}})).contains("layers.growth"));
    let twice = json!({"size": {"sources": [
        {"kind": "datum", "name": "a", "shape": {"type": "point", "point": [1.0, 1.0, 0.5]}, "size": 0.05, "distance": 0.3},
        {"kind": "datum", "name": "a", "shape": {"type": "point", "point": [1.0, 1.0, 0.5]}, "size": 0.05, "distance": 0.3}
    ]}});
    assert!(refused(twice).contains("two size sources"));
    // a region is a box, slab or cylinder; frames must exist and have axes
    let source = |extra: Value| {
        let mut v = json!({"kind": "region", "name": "r", "size": 0.05,
            "shape": {"type": "box", "min": [0.0, 0.0, 0.0], "max": [0.5, 0.5, 0.5]}});
        for (k, x) in extra.as_object().unwrap() {
            v[k] = x.clone();
        }
        v
    };
    let sphere =
        source(json!({"shape": {"type": "sphere", "centre": [0.5, 0.5, 0.5], "radius": 0.1}}));
    assert!(refused(json!({"size": {"sources": [sphere]}})).contains("box, slab or cylinder"));
    let nowhere = source(json!({"frame": "nowhere"}));
    assert!(refused(json!({"size": {"sources": [nowhere]}})).contains("unknown frame"));
    let tilted = json!({"size": {"sources": [source(json!({"frame": "f"}))],
        "frames": [{"name": "f", "origin": [0.0, 0.0, 0.0], "x_axis": [1.0, 1.0, 0.0], "y_axis": [2.0, 2.0, 0.0]}]}});
    assert!(refused(tilted).contains("nonparallel"));
    // unknown keys never pass silently
    assert!(serde_json::from_value::<MeshSettings>(json!({"layer": {"count": 3}})).is_err());
    assert!(
        serde_json::from_value::<MeshSettings>(json!({"mesher": {"default": "tetrahedral"}}))
            .is_err()
    );
    // the sizes of the removed convex STL mesher are not size sources
    let gap = json!({"size": {"sources": [{"kind": "gap", "name": "g", "cells_across": 3}]}});
    let e = serde_json::from_value::<MeshSettings>(gap).unwrap_err();
    assert!(
        e.to_string().contains("expected `datum` or `region`"),
        "{e}"
    );
}

/// Keep (maintainer cards, 2026-11-30): `mesher.default: auto` takes the
/// one layer stack of the settings and 16, 24 or 32 cells around a section
/// by level; its written settings name the sweep keys and resolve to the
/// same fill again. What the fill cannot take yet is refused with its key,
/// never ignored, and the sweep keys need auto.
#[test]
fn auto_takes_the_layer_stack_and_cells_around_by_level() {
    for (level, around) in [("coarse", 16), ("medium", 24), ("fine", 32)] {
        let s = settings(json!({"size": {"level": level}, "mesher": {"default": "auto"}}));
        let r = settings::resolve(STL, &patches(), &s).unwrap();
        let f = r.fill.expect("auto fills");
        assert_eq!(f.cells_around, around);
        assert_eq!(f.layers, r.partition.layers);
        assert_eq!(f.growth, r.partition.growth);
        assert_eq!(f.first_height, Some(r.partition.first_thickness));
        assert!(f.join);
        assert_eq!(r.settings.mesher.sweep.cells_around, Some(around));
        let again = settings::resolve(STL, &patches(), &r.settings).unwrap();
        assert_eq!(again.settings, r.settings);
        assert_eq!(again.fill, r.fill);
    }
    let s = settings(json!({"mesher": {"default": "auto",
        "sweep": {"cells_around": 20, "core_fraction": 0.4, "axial_size": 0.05}}}));
    let f = settings::resolve(STL, &patches(), &s)
        .unwrap()
        .fill
        .unwrap();
    assert_eq!(
        (f.cells_around, f.core_fraction, f.axial_size),
        (20, 0.4, Some(0.05))
    );
    // polyhedral writes no sweep keys
    let r = settings::resolve(STL, &patches(), &MeshSettings::default()).unwrap();
    assert!(r.fill.is_none());
    let written = serde_json::to_value(&r.settings).unwrap();
    assert!(written["mesher"].get("sweep").is_none(), "{written}");
    assert!(refused(json!({"mesher": {"sweep": {"cells_around": 16}}})).contains("mesher.sweep"));
    assert!(
        refused(json!({"mesher": {"regions": {"1": "polyhedral"}}})).contains("mesher.regions")
    );
    // the regions of a plan pass through, numbered as in the plan
    let s = settings(
        json!({"mesher": {"default": "auto", "regions": {"1": "polyhedral", "2": "sweep"}}}),
    );
    let r = settings::resolve(STL, &patches(), &s).unwrap();
    assert_eq!(r.regions.len(), 2);
    let written = serde_json::to_value(&r.settings).unwrap();
    assert_eq!(
        written["mesher"]["regions"],
        json!({"1": "polyhedral", "2": "sweep"})
    );
    assert!(
        serde_json::from_value::<MeshSettings>(json!({"mesher": {"regions": {"1": "hex"}}}))
            .is_err()
    );
    let auto = |extra: Value| {
        let mut v = json!({"mesher": {"default": "auto"}});
        for (k, x) in extra.as_object().unwrap() {
            if k == "mesher" {
                for (kk, xx) in x.as_object().unwrap() {
                    v["mesher"][kk] = xx.clone();
                }
            } else {
                v[k] = x.clone();
            }
        }
        refused(v)
    };
    assert!(auto(json!({"mesher": {"sweep": {"cells_around": 18}}})).contains("multiple of 4"));
    assert!(auto(json!({"mesher": {"sweep": {"core_fraction": 1.5}}})).contains("core_fraction"));
    assert!(auto(json!({"mesher": {"core": "voronoi"}})).contains("mesher.core"));
    assert!(auto(json!({"layers": {"none_on": ["walls"]}})).contains("layers.none_on"));
    let plate = json!([{"name": "plate", "polygon": [[0.2, 0.0, 0.0], [0.2, 1.0, 0.0], [0.2, 1.0, 1.0], [0.2, 0.0, 1.0]]}]);
    assert!(auto(json!({"shells": plate})).contains("shells"));
}

/// Keep (maintainer cards, 2026-11-30): a block topology keeps its cell
/// counts, spacings and patches; its settings take only `mesher.block`
/// (the variational smoother by default, card 2026-12-05) and `output`, refuse every key
/// of the surface meshers with the tool that sets it in the topology, and
/// the written settings resolve to themselves. A surface refuses the block
/// mesher.
#[test]
fn block_settings_keep_the_counts_in_the_topology() {
    use mesh_engine::block::VolumeAlgorithm;
    let r = settings::resolve_block(&MeshSettings::default(), None).unwrap();
    assert_eq!(
        r.algorithm,
        VolumeAlgorithm::Variational {
            wall_orthogonality: None,
            wall_sliding: None,
            volume_weight: None,
            wall_weight: None,
            max_iterations: None
        }
    );
    assert!(!r.extra.paraview && !r.extra.gmsh);
    let again = settings::resolve_block(&r.settings, None).unwrap();
    assert_eq!(again.settings, r.settings);
    let written = serde_json::to_value(&r.settings).unwrap();
    assert_eq!(written["mesher"]["default"], "block");
    assert!(written.get("size").is_none(), "{written}");
    let tfi = settings::resolve_block(
        &settings(json!({"mesher": {"block": {"kind": "tfi"}}})),
        None,
    )
    .unwrap();
    assert_eq!(tfi.algorithm, VolumeAlgorithm::Tfi);
    let block = |v: Value| match settings::resolve_block(&settings(v), None) {
        Ok(_) => panic!("accepted"),
        Err(e) => e.message,
    };
    for (v, key) in [
        (json!({"size": {"level": "fine"}}), "size"),
        (json!({"layers": {"count": 3}}), "layers"),
        (json!({"advanced": {"rate": 0.3}}), "advanced"),
        (json!({"mesher": {"core": "voronoi"}}), "mesher.core"),
        (
            json!({"mesher": {"regions": {"1": "sweep"}}}),
            "mesher.regions",
        ),
    ] {
        let message = block(v);
        assert!(message.starts_with(key), "{message}");
        assert!(message.contains("block.set_count"), "{message}");
    }
    assert!(block(json!({"mesher": {"default": "auto"}})).contains("mesher.default block"));
    assert!(block(json!({"format_version": 4})).contains("format_version"));
    assert!(refused(json!({"mesher": {"default": "block"}})).contains("block topology"));
    assert!(refused(json!({"mesher": {"block": {"kind": "tfi"}}})).contains("block topology"));
}

/// Keep (one meshing command, 2026-11-30): the settings fixtures of the
/// Manifold and the furnace resolve to the partitions their tests and the
/// regression ladder used with the old `generate-duct` (the regions of the
/// tetrahedral benchmarks aside). The one difference: `kofl mesh` always
/// sizes gaps and thin walls (`advanced.thickness`, smallest size half of
/// `size.min`), which the Manifold partition did not. A key the fixture
/// names but the resolver ignores, or a default that changes, breaks it.
#[test]
fn fixture_settings_resolve_to_the_fixture_partitions() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../test-fixtures");
    for (dir, stl, map) in [
        ("manifold", "manifold.stl", "patches.json"),
        ("furnace", "furnace.stl", "furnace.patches.json"),
    ] {
        let read = |f: &str| std::fs::read(root.join(dir).join(f)).unwrap();
        let map: DuctPatches = serde_json::from_slice(&read(map)).unwrap();
        let s: MeshSettings = serde_json::from_slice(&read("settings.json")).unwrap();
        let resolved = settings::resolve(&read(stl), &map, &s).unwrap();
        let got = serde_json::to_value(&resolved.partition).unwrap();
        // the partition with the defaults it left out written out
        let mut want: Value = serde_json::to_value(
            serde_json::from_slice::<mesh_engine::duct::Partition>(&read("partition.json"))
                .unwrap(),
        )
        .unwrap();
        if dir == "manifold" {
            want["volume_scaffold"]["build"]["thickness"] =
                json!({"across": 1.0, "min_size": 0.325, "wedge_angle": 45.0});
        }
        for (key, value) in want.as_object().unwrap() {
            assert_eq!(&got[key], value, "{dir}: {key}");
        }
    }
}

/// Keep rule (SW-18). Invariant: on a surface file with a symmetry plane
/// and three openings (the T-junction half model) the openings take no
/// wall layers and `layers.openings` sets their slabs; what it sets is
/// written out and resolves to the same partition again, `layers.none_on`
/// adds to the openings instead of replacing them, and the elbow (one
/// inlet, one outlet) gets no slabs. Breaks when the resolver drops the
/// openings from `no_layers` (the build then refuses the second inlet) or
/// forgets an opening key on the way out.
#[test]
fn openings_without_wall_layers_take_the_opening_layer_settings() {
    const FILE: &[u8] = include_bytes!("../../../test-fixtures/tjunction/tjunction.vtkhdf");
    let map = DuctPatches::Map(
        mesh_engine::surface::embedded_patch_map(FILE)
            .unwrap()
            .unwrap(),
    );
    let s = settings(
        json!({"format_version": 2, "layers": {"none_on": ["symmetry"],
        "openings": {"count": 2, "first_height": 0.05, "growth": 1.2}}}),
    );
    let r = settings::resolve(FILE, &map, &s).unwrap();
    let p = serde_json::to_value(&r.partition).unwrap();
    assert_eq!(
        p["no_layers"],
        json!(["main_inlet", "outlet", "branch_inlet", "symmetry"])
    );
    assert_eq!(
        p["opening_layers"],
        json!({"layers": 2, "thickness": 0.05, "growth": 1.2, "max_thickness_ratio": 2.0})
    );
    let again = settings::resolve(FILE, &map, &r.settings).unwrap();
    assert_eq!(serde_json::to_value(&again.partition).unwrap(), p);
    let off = settings(json!({"layers": {"openings": {"count": 0}}}));
    let p = serde_json::to_value(&settings::resolve(FILE, &map, &off).unwrap().partition).unwrap();
    assert_eq!(p["opening_layers"]["layers"], 0);
    assert!(partition(&MeshSettings::default())["opening_layers"].is_null());
    assert!(
        refused(json!({"layers": {"openings": {"growth": 0.0}}}))
            .contains("layers.openings.growth")
    );
}

/// Keep rule. Invariant: the layers at the openings are a default, so a
/// setting they cannot be built with yet goes first and the build says so;
/// asked for by name they are refused before the build, with the way out.
/// Breaks when a default stops a build again (`mesher.core hex_core` failed
/// on every part with several openings until `layers.openings.count` was 0)
/// or a value that was asked for is dropped in silence.
#[test]
fn default_opening_layers_give_way_and_asked_ones_are_refused() {
    const FILE: &[u8] = include_bytes!("../../../test-fixtures/tjunction/tjunction.vtkhdf");
    let map = DuctPatches::Map(
        mesh_engine::surface::embedded_patch_map(FILE)
            .unwrap()
            .unwrap(),
    );
    let resolve = |v: Value| settings::resolve(FILE, &map, &settings(v));
    let plate = json!([{"name": "plate",
        "polygon": [[-0.1, 0.0, 0.1], [0.1, 0.0, 0.1], [0.0, 0.0, 0.2]]}]);
    for (key, with) in [
        ("hex_core", json!({"mesher": {"core": "hex_core"}})),
        ("hex_cut", json!({"mesher": {"core": "hex_cut"}})),
        ("shells", json!({"shells": plate})),
    ] {
        let r = resolve(with.clone()).unwrap();
        let p = serde_json::to_value(&r.partition).unwrap();
        assert!(p["opening_layers"].is_null(), "{key}");
        assert!(r.notes.len() == 1 && r.notes[0].contains(key));
        let mut asked = with;
        asked["layers"] = json!({"openings": {"growth": 1.1}});
        let e = resolve(asked).err().unwrap().to_string();
        assert!(e.contains("layers.openings") && e.contains(key), "{e}");
    }
    assert!(resolve(json!({})).unwrap().notes.is_empty());
    let e = resolve(json!({"mesher": {"core": "voronoi"}}))
        .err()
        .unwrap()
        .to_string();
    assert!(e.contains("symmetry") && e.contains("hex_core"), "{e}");
    let e = resolve(json!({"layers": {"yield_on": ["outlet"]}}))
        .err()
        .unwrap()
        .to_string();
    assert!(e.contains("opening outlet"), "{e}");
}

/// Keep rule. Invariant: one run names every value that does not fit, not
/// the first one only.
#[test]
fn every_problem_of_the_settings_is_told_at_once() {
    let e = refused(json!({"size": {"min": 5.0, "max": 2.0},
        "layers": {"growth": 0.0, "openings": {"count": 60, "first_height": -1.0}}}));
    for key in [
        "size.min",
        "layers.growth",
        "layers.openings.count",
        "layers.openings.first_height",
    ] {
        assert!(e.contains(key), "{key}: {e}");
    }
}

/// Keep rule. Invariant: settings of version 2 keep the partition they had
/// (first layer at the opening, growth 1) and say so; the same keys in
/// version 3 start at the polyhedra with growth 1.2, with values of their
/// own for an opening. Breaks when an old file makes another mesh, or a
/// name that is no opening is passed over.
#[test]
fn opening_layers_follow_the_version_of_the_settings() {
    const FILE: &[u8] = include_bytes!("../../../test-fixtures/tjunction/tjunction.vtkhdf");
    let map = DuctPatches::Map(
        mesh_engine::surface::embedded_patch_map(FILE)
            .unwrap()
            .unwrap(),
    );
    let resolve = |v: Value| settings::resolve(FILE, &map, &settings(v));
    let layers = |v: Value| {
        let r = resolve(v).unwrap();
        (
            serde_json::to_value(&r.partition.opening_layers).unwrap(),
            r.notes,
            r.settings,
        )
    };
    let (old, notes, written) = layers(json!({"format_version": 2}));
    assert_eq!(
        old,
        json!({"layers": 3, "growth": 1.0, "max_thickness_ratio": 2.0})
    );
    assert!(notes[0].contains("format_version 3"), "{notes:?}");
    assert_eq!(written.format_version, Some(2));

    let (new, notes, written) = layers(json!({}));
    assert_eq!(
        new,
        json!({"layers": 3, "growth": 1.2, "max_thickness_ratio": 2.0, "from_core": true})
    );
    assert!(notes.is_empty());
    assert_eq!(written.format_version, Some(3));

    let (own, _, _) = layers(json!({"layers": {"openings": {
        "first_height": "cell", "patches": {"outlet": {"count": 5, "first_height": 0.02}}}}}));
    assert_eq!(own["asked"]["thickness"], true);
    assert!(own["thickness"].is_null());
    assert_eq!(
        own["patches"]["outlet"],
        json!({"layers": 5, "thickness": 0.02, "growth": 1.2,
            "asked": {"layers": true, "thickness": true, "growth": false}})
    );

    let refused = |v: Value| resolve(v).err().unwrap().to_string();
    let e = refused(json!({"layers": {"openings": {"patches": {"outlat": {}, "walls": {}}}}}));
    assert!(e.contains("outlat") && e.contains("names walls") && e.contains("branch_inlet"));
    let e = refused(json!({"format_version": 2,
        "layers": {"openings": {"patches": {"outlet": {"count": 5}}}}}));
    assert!(e.contains("format_version"), "{e}");
}
