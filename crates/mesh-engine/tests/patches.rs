//! Boundary patches defined after import (BC-01, BC-02, BC-04, BC-06).

use mesh_engine::duct::{self, ExtraFiles, PatchMap as DuctPatches, SetupOptions};
use mesh_engine::handoff::{FOEHNCRAFT_VTU, HandoffFormat, MESH_EVIDENCE};
use mesh_engine::patches::{
    Contain, Motion, PatchMap, PatchRole, PatchSurface, Selection, Target, merge, rename, set_role,
};
use mesh_engine::{ErrorCode, MeshDirectory};

#[path = "../../../test-fixtures/ducts.rs"]
mod ducts;

const UNIT_BOX: &[u8] = include_bytes!("../../../test-fixtures/unit-box.stl");
const SKEWED_BOX: &[u8] = include_bytes!("../../../test-fixtures/skewed-box.stl");
const MANIFOLD: &[u8] = include_bytes!("../../../test-fixtures/manifold/manifold.stl");
const MANIFOLD_PORTS: &str = include_str!("../../../test-fixtures/manifold/patches.json");

fn target(name: &str) -> Target {
    Target {
        name: name.into(),
        role: None,
        within: None,
    }
}

fn names(map: &PatchMap) -> Vec<&str> {
    map.patches.iter().map(|p| p.name.as_str()).collect()
}

fn facets_of(map: &PatchMap, name: &str) -> Vec<usize> {
    let id = map.patches.iter().position(|p| p.name == name).unwrap();
    (0..map.facet_patch.len())
        .filter(|&f| map.facet_patch[f] == id)
        .collect()
}

/// Keep rule (SW-18). Invariant: the map starts from the STL solids with
/// hand-off names, the source names kept and roles from the names, and the
/// summary reports exact areas, normals, regions and neighbours of the
/// unit box. A change to the name conversion, the role rule, the normal or
/// the adjacency breaks it; the export tests see only the final names.
#[test]
fn solid_names_start_the_map_with_exact_evidence() {
    let s = PatchSurface::import(UNIT_BOX, None).unwrap();
    let map = s.initial_map();
    assert_eq!(
        names(&map),
        [
            "west_inlet",
            "east_outlet",
            "south_wall",
            "north_wall",
            "floor",
            "ceiling"
        ]
    );
    assert_eq!(map.patches[0].source_name.as_deref(), Some("west inlet"));
    assert_eq!(map.patches[4].source_name, None);
    let roles: Vec<_> = map.patches.iter().map(|p| p.role).collect();
    use PatchRole::*;
    assert_eq!(roles, [Inlet, Outlet, Wall, Wall, Unspecified, Unspecified]);
    let summary = s.summary(&map).unwrap();
    assert!(summary.every_facet_in_one_patch);
    assert_eq!(summary.area, 6.0);
    let west = &summary.patches[0];
    assert_eq!((west.facets, west.area, west.regions), (2, 1.0, 1));
    assert_eq!(west.normal, Some([-1.0, 0.0, 0.0]));
    assert_eq!(west.max_normal_deviation_deg, 0.0);
    assert_eq!(west.bounds, Some([[0.0, 0.0, 0.0], [0.0, 1.0, 1.0]]));
    assert_eq!(west.neighbours.len(), 4);
    assert!(!west.neighbours.contains(&"east_outlet".to_string()));
    assert_eq!(west.foehncraft_type, Some("velocity-inlet"));
}

/// Keep rule (SW-18). Invariant: region growing from a point on each port
/// of the Manifold surface (90,894 facets, sharp rims, rounded pipes)
/// returns exactly the cap facets recorded by hand in the fixture's patch
/// map, and the plane selection of the inlet plane returns the same set.
/// A wrong neighbour across an edge, a wrong angle test or a nearest-facet
/// error changes the sets; no other test has an independent reference.
#[test]
fn region_growing_and_planes_recover_the_manifold_ports() {
    let ports: serde_json::Value = serde_json::from_str(MANIFOLD_PORTS).unwrap();
    let s = PatchSurface::import(MANIFOLD, None).unwrap();
    let start = s.initial_map();
    let range = |i: usize| -> Vec<usize> {
        let r = &ports["ports"][i]["facet_range"];
        (r[0].as_u64().unwrap() as usize..r[1].as_u64().unwrap() as usize).collect()
    };
    let grow = |point: [f64; 3]| Selection::Grow {
        seed_facet: None,
        seed_point: Some(point),
        feature_angle_deg: 30.0,
    };
    let (map, change) = s
        .select(&start, &grow([0.0, 0.0, 0.0]), &target("inlet"))
        .unwrap();
    assert_eq!(facets_of(&map, "inlet"), range(0));
    assert_eq!(change.facets_changed, 510);
    let (map, _) = s
        .select(&map, &grow([-120.0, 360.0, 40.0]), &target("outlet"))
        .unwrap();
    assert_eq!(facets_of(&map, "outlet"), range(1));
    let (map, _) = rename(&map, "surface", "walls").unwrap();
    assert_eq!(names(&map), ["walls", "inlet", "outlet"]);
    // a rename keeps the role; the role is set on its own (BC-04)
    assert_eq!(map.patches[0].role, PatchRole::Unspecified);
    let (map, _) = set_role(&map, "walls", PatchRole::Wall).unwrap();
    let roles: Vec<_> = map.patches.iter().map(|p| p.role).collect();
    assert_eq!(
        roles,
        [PatchRole::Wall, PatchRole::Inlet, PatchRole::Outlet]
    );
    let summary = s.summary(&map).unwrap();
    let inlet = &summary.patches[1];
    let area = ports["ports"][0]["area"].as_f64().unwrap();
    assert!((inlet.area / area - 1.0).abs() < 1e-12, "{}", inlet.area);
    assert_eq!(inlet.normal, Some([0.0, -1.0, 0.0]));
    assert_eq!(inlet.neighbours, ["walls"]);

    let plane = Selection::Plane {
        point: [0.0, 0.0, 0.0],
        normal: [0.0, 1.0, 0.0],
        tolerance: None,
    };
    let (by_plane, _) = s.select(&start, &plane, &target("inlet")).unwrap();
    assert_eq!(facets_of(&by_plane, "inlet"), range(0));
}

/// Keep rule (SW-18). Invariant: box, normal, `within`, merge, split and
/// role edits move exactly the facets they name, drop emptied patches,
/// keep the order and give every facet one patch. A change to the box
/// containment, the `within` mask, the renumbering or the split naming
/// breaks it.
#[test]
fn selections_merge_and_split_on_the_skewed_box() {
    let s = PatchSurface::import(SKEWED_BOX, None).unwrap();
    let start = s.initial_map();
    let walls: Vec<String> = ["south_wall", "north_wall", "floor", "ceiling"]
        .map(String::from)
        .into();
    let (map, change) = merge(&start, &walls, "walls", Some(PatchRole::Wall)).unwrap();
    assert_eq!(names(&map), ["west_inlet", "east_outlet", "walls"]);
    assert_eq!(change.removed, walls);
    assert_eq!(facets_of(&map, "walls").len(), 8);

    // everything into one patch, then split back at the box edges
    let all: Vec<String> = names(&map).into_iter().map(String::from).collect();
    let (one, _) = merge(&map, &all, "all", None).unwrap();
    assert_eq!(s.summary(&one).unwrap().patches[0].regions, 1);
    let e = s.split(&one, "all", None, None).unwrap_err();
    assert_eq!(e.code, ErrorCode::EmptySelection);
    let (six, change) = s.split(&one, "all", Some(10.0), None).unwrap();
    assert_eq!(
        names(&six),
        ["all_1", "all_2", "all_3", "all_4", "all_5", "all_6"]
    );
    assert_eq!(change.facets_changed, 10);
    for p in s.summary(&six).unwrap().patches {
        assert_eq!(
            (p.facets, p.regions, p.max_normal_deviation_deg),
            (2, 1, 0.0)
        );
    }

    // the facets facing roughly +y, but only out of the walls
    let normal = Selection::Normal {
        direction: [0.0, 1.0, 0.0],
        max_angle_deg: 60.0,
    };
    let within = Target {
        name: "top".into(),
        role: Some(PatchRole::Symmetry),
        within: Some(vec!["walls".into()]),
    };
    let (top, _) = s.select(&map, &normal, &within).unwrap();
    let summary = s.summary(&top).unwrap();
    let t = summary.patches.iter().find(|p| p.name == "top").unwrap();
    assert_eq!((t.facets, t.role), (2, PatchRole::Symmetry));

    // a box around the whole surface by centroid takes everything
    let b = s.surface_bounds();
    let all_box = Selection::Box {
        min: b[0],
        max: b[1],
        contain: Contain::AllCorners,
    };
    let (boxed, change) = s.select(&map, &all_box, &target("walls")).unwrap();
    assert_eq!(names(&boxed), ["walls"]);
    assert_eq!(change.removed, ["west_inlet", "east_outlet"]);
    assert_eq!(change.facets_changed, 4);

    let (role, _) = set_role(&map, "east_outlet", PatchRole::Wall).unwrap();
    assert_eq!(role.patches[1].role, PatchRole::Wall);
}

/// Keep rule (SW-18). Invariant: a map is refused unless it belongs to the
/// STL and gives every facet exactly one patch with a valid, unique name
/// (BC-06), and an operation that selects or changes nothing writes no
/// map. Loosening any check in `PatchSurface::check` breaks it.
#[test]
fn invalid_maps_and_empty_operations_are_diagnosed() {
    let s = PatchSurface::import(UNIT_BOX, None).unwrap();
    let good = s.initial_map();
    let code = |edit: &dyn Fn(&mut PatchMap)| {
        let mut m = good.clone();
        edit(&mut m);
        s.check(&m).unwrap_err().code
    };
    assert_eq!(
        code(&|m| m.source_sha256 = "0".repeat(64)),
        ErrorCode::InvalidPatchMap
    );
    assert_eq!(code(&|m| m.facet_count = 11), ErrorCode::InvalidPatchMap);
    assert_eq!(
        code(&|m| m.facet_patch.truncate(11)),
        ErrorCode::InvalidPatchMap
    );
    assert_eq!(code(&|m| m.facet_patch[0] = 6), ErrorCode::InvalidPatchMap);
    assert_eq!(
        code(&|m| m.facet_patch[..2].fill(1)),
        ErrorCode::InvalidPatchMap
    );
    assert_eq!(
        code(&|m| m.patches[1].name = "west_inlet".into()),
        ErrorCode::InvalidPatchMap
    );
    assert_eq!(
        code(&|m| m.patches[1].name = "east outlet".into()),
        ErrorCode::InvalidPatchName
    );
    assert_eq!(
        code(&|m| m.format_version = "2.0".into()),
        ErrorCode::InvalidPatchMap
    );
    let other = PatchSurface::import(SKEWED_BOX, None).unwrap();
    assert_eq!(
        other.check(&good).unwrap_err().code,
        ErrorCode::InvalidPatchMap
    );

    let nowhere = Selection::Plane {
        point: [0.5, 0.5, 0.5],
        normal: [1.0, 0.0, 0.0],
        tolerance: None,
    };
    let e = s.select(&good, &nowhere, &target("mid")).unwrap_err();
    assert_eq!(e.code, ErrorCode::EmptySelection);
    let west = Selection::Normal {
        direction: [-1.0, 0.0, 0.0],
        max_angle_deg: 1.0,
    };
    let e = s.select(&good, &west, &target("west_inlet")).unwrap_err();
    assert_eq!(e.code, ErrorCode::EmptySelection);
    let e = s.select(&good, &west, &target("bad name")).unwrap_err();
    assert_eq!(e.code, ErrorCode::InvalidPatchName);
    let mut within = target("x");
    within.within = Some(vec!["nope".into()]);
    assert_eq!(
        s.select(&good, &west, &within).unwrap_err().code,
        ErrorCode::UnknownPatch
    );
    assert_eq!(
        rename(&good, "floor", "ceiling").unwrap_err().code,
        ErrorCode::InvalidPatchName
    );
    assert_eq!(
        rename(&good, "roof", "top").unwrap_err().code,
        ErrorCode::UnknownPatch
    );
    let zero = Selection::Normal {
        direction: [0.0, 0.0, 0.0],
        max_angle_deg: 1.0,
    };
    assert_eq!(
        s.select(&good, &zero, &target("x")).unwrap_err().code,
        ErrorCode::InvalidArguments
    );
    assert_eq!(
        set_role(&good, "floor", PatchRole::Unspecified)
            .unwrap_err()
            .code,
        ErrorCode::EmptySelection
    );
}

/// Keep rule (SW-18). Invariant: a mesh built with a patch map carries the
/// map's names in the MSH 4.1 physical groups and the FoehnCraft VTU, and
/// the map's roles in the VTU and the evidence. A change that drops the
/// roles or renames patches on the way breaks it; the FoehnCraft round trip
/// only compares KoflCraft with itself.
#[test]
fn patch_map_names_and_roles_reach_every_export() {
    let s = PatchSurface::import(UNIT_BOX, None).unwrap();
    let start = s.initial_map();
    let (map, _) = s
        .select(
            &start,
            &Selection::Plane {
                point: [0.0, 0.0, 0.0],
                normal: [1.0, 0.0, 0.0],
                tolerance: None,
            },
            &target("inflow"),
        )
        .unwrap();
    let (map, _) = set_role(&map, "inflow", PatchRole::Inlet).unwrap();
    let rest: Vec<String> = ["south_wall", "north_wall", "floor", "ceiling"]
        .map(String::from)
        .into();
    let (map, _) = merge(&map, &rest, "walls", Some(PatchRole::Wall)).unwrap();
    assert_eq!(names(&map), ["east_outlet", "walls", "inflow"]);

    let ducts: DuctPatches = serde_json::from_value(serde_json::to_value(&map).unwrap()).unwrap();
    let (plan, _) = duct::setup(UNIT_BOX, &ducts, SetupOptions::default()).unwrap();
    let dir = std::env::temp_dir().join(format!("kofl-patch-exports-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let d = MeshDirectory::open(&dir).unwrap();
    duct::generate_with(
        UNIT_BOX,
        &ducts,
        &plan,
        &d,
        std::ffi::OsStr::new("m"),
        HandoffFormat::Vtu,
        ExtraFiles {
            paraview: false,
            gmsh: true,
            ..Default::default()
        },
    )
    .unwrap();
    let read = |name: &str| std::fs::read_to_string(dir.join("m").join(name)).unwrap();
    let mut expected: Vec<&str> = names(&map);
    expected.sort_unstable();

    let msh = read("mesh.msh");
    let section = msh.split("$PhysicalNames\n").nth(1).unwrap();
    let section = section.split("$EndPhysicalNames").next().unwrap();
    let mut groups: Vec<&str> = section
        .lines()
        .skip(1)
        .filter(|l| l.starts_with("2 "))
        .map(|l| l.split('"').nth(1).unwrap())
        .collect();
    groups.sort_unstable();
    assert_eq!(groups, expected);

    let vtu = read(FOEHNCRAFT_VTU);
    let strings = |name: &str| -> Vec<String> {
        let body = vtu.split(&format!("Name=\"{name}\"")).nth(1).unwrap();
        let body = body.split('>').nth(1).unwrap().split('<').next().unwrap();
        let bytes: Vec<u8> = body
            .split_whitespace()
            .map(|b| b.parse().unwrap())
            .collect();
        bytes
            .split(|&b| b == 0)
            .filter(|s| !s.is_empty())
            .map(|s| String::from_utf8(s.to_vec()).unwrap())
            .map(|s| s.split_once('=').unwrap().1.to_string())
            .collect()
    };
    let (vtu_names, vtu_roles) = (strings("boundary_names"), strings("boundary_roles"));
    let mut sorted = vtu_names.clone();
    sorted.sort_unstable();
    assert_eq!(sorted, expected);
    for (name, role) in [
        ("east_outlet", "outlet"),
        ("walls", "wall"),
        ("inflow", "inlet"),
    ] {
        let i = vtu_names.iter().position(|n| n == name).unwrap();
        assert_eq!(vtu_roles[i], role, "{name}");
    }

    let evidence: serde_json::Value = serde_json::from_str(&read(MESH_EVIDENCE)).unwrap();
    let inflow = evidence["patches"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == "inflow")
        .unwrap();
    assert_eq!(inflow["role"], "inlet");
    assert!(
        !evidence["limitations"]
            .to_string()
            .contains("no boundary-condition role")
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// The 45° bowl sector of the fixtures with its cut planes as two patches,
/// `cut_0` (the plane y = 0) and `cut_45`, and the rest `walls`.
fn bowl_sector_cuts() -> (PatchSurface, PatchMap) {
    let (stl, _) = ducts::files(&ducts::bowl_sector(0.0, 0.0));
    let s = PatchSurface::import(&stl, None).unwrap();
    let start = s.initial_map();
    let (map, _) = rename(&start, "duct", "walls").unwrap();
    let (map, _) = set_role(&map, "walls", PatchRole::Wall).unwrap();
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let mut map = map;
    for (name, normal) in [("cut_0", [0.0, 1.0, 0.0]), ("cut_45", [-h, h, 0.0])] {
        let plane = Selection::Plane {
            point: [0.0, 0.0, 0.0],
            normal,
            tolerance: None,
        };
        let mut to = target(name);
        to.role = Some(PatchRole::Symmetry);
        map = s.select(&map, &plane, &to).unwrap().0;
    }
    (s, map)
}

/// Keep rule (SW-18). Invariant (BC-04): two cut planes of a sector are
/// made a periodic pair with the turn found from the planes: about the
/// line they meet in (the sector's axis, z through the origin) by the
/// sector's angle, right-handed about the axis it names, the partner given
/// the turn back; two parallel planes facing apart (the floor and the
/// ceiling of the unit box) get the translation between them. The map
/// takes version 1.1, keeps the pair through JSON and a rename, and a
/// patch that leaves the pair leaves its partner with the role
/// unspecified. Breaking change: the angle's sign or the axis flipped
/// alone (the turn carries the cut the wrong way: refused by the pair
/// check), the point of the axis off the line the planes meet in, a
/// rename that forgets the partner, the motion written on both sides of
/// the pair (FoehnCraft refuses it), or a partner left periodic without
/// one, a patch paired anew, merged away or given another role by a
/// selection that leaves its old partner paired with it. No other test
/// pairs patches.
#[test]
fn two_cut_planes_become_a_periodic_pair_with_the_motion_between_them() {
    let (s, map) = bowl_sector_cuts();
    let (paired, change) = s.set_periodic(&map, "cut_0", "cut_45", None).unwrap();
    assert!(change.unpaired.is_empty());
    assert_eq!(paired.format_version, "1.1");
    let a = &paired.patches.iter().find(|p| p.name == "cut_0").unwrap();
    let b = &paired.patches.iter().find(|p| p.name == "cut_45").unwrap();
    assert_eq!((a.role, b.role), (PatchRole::Periodic, PatchRole::Periodic));
    let (pa, pb) = (a.periodic.as_ref().unwrap(), b.periodic.as_ref().unwrap());
    assert_eq!(
        (pa.partner.as_str(), pb.partner.as_str()),
        ("cut_45", "cut_0")
    );
    let Motion::Rotation {
        point,
        axis,
        angle_deg,
    } = pa.motion
    else {
        panic!("{:?}", pa.motion);
    };
    assert!((angle_deg - 45.0).abs() < 1e-6, "{angle_deg}");
    assert!(
        (axis[2] - 1.0).abs() < 1e-9 && axis[0].abs() < 1e-9,
        "{axis:?}"
    );
    assert!(point[0].abs() < 1e-6 && point[1].abs() < 1e-6, "{point:?}");
    assert_eq!(pb.motion, pa.motion.inverse());
    // through JSON and the check of a loaded map
    let text = serde_json::to_string(&paired).unwrap();
    assert!(text.contains("\"rotation\""), "{text}");
    let back: PatchMap = serde_json::from_str(&text).unwrap();
    s.check(&back).unwrap();
    s.summary(&back).unwrap();
    // a rename keeps the pair
    let (renamed, _) = rename(&paired, "cut_45", "far_cut").unwrap();
    s.check(&renamed).unwrap();
    // leaving the pair: the partner's role is to be set again
    let (left, change) = set_role(&paired, "cut_0", PatchRole::Symmetry).unwrap();
    assert_eq!(change.unpaired, ["cut_45"]);
    let b = left.patches.iter().find(|p| p.name == "cut_45").unwrap();
    assert_eq!(
        (b.role, b.periodic.is_none()),
        (PatchRole::Unspecified, true)
    );
    assert_eq!(left.format_version, "1.0");
    s.check(&left).unwrap();
    // so does a patch that a merge takes in, and the merge cannot make a
    // patch periodic without its partner
    let cut_and_walls = ["walls".to_string(), "cut_0".to_string()];
    let (merged, change) = merge(&paired, &cut_and_walls, "walls", None).unwrap();
    assert_eq!(change.unpaired, ["cut_45"]);
    assert_eq!(merged.format_version, "1.0");
    s.check(&merged).unwrap();
    let e = merge(&paired, &cut_and_walls, "walls", Some(PatchRole::Periodic)).unwrap_err();
    assert!(e.message.contains("needs its partner"), "{}", e.message);
    let (alone, change) = merge(&paired, &["cut_0".to_string()], "first_cut", None).unwrap();
    assert_eq!(change.unpaired, ["first_cut", "cut_45"]);
    s.check(&alone).unwrap();
    // and a selection that gives a paired patch another role
    let plane = Selection::Plane {
        point: [0.0, 0.0, 0.0],
        normal: [0.0, 1.0, 0.0],
        tolerance: None,
    };
    let mut to = target("cut_0");
    to.role = Some(PatchRole::Symmetry);
    let (mirror, change) = s.select(&paired, &plane, &to).unwrap();
    assert_eq!(change.unpaired, ["cut_45"]);
    assert_eq!(mirror.format_version, "1.0");
    let a = mirror.patches.iter().find(|p| p.name == "cut_0").unwrap();
    assert_eq!((a.role, a.periodic.is_none()), (PatchRole::Symmetry, true));
    s.check(&mirror).unwrap();
    to.role = Some(PatchRole::Periodic);
    let e = s.select(&map, &plane, &to).unwrap_err();
    assert!(e.message.contains("needs its partner"), "{}", e.message);
    // the case skeleton gives the turn with FoehnCraft's keys, to the
    // last digit, on the first side only
    let skeleton = s
        .bc_skeleton(&paired, "mesh.vtkhdf", mesh_engine::Units::Metres)
        .unwrap();
    assert!(
        skeleton.text.contains(
            "[boundary.cut_0]\ntype = \"periodic\"\npartner = \"cut_45\"\nrotation_origin = ["
        ),
        "{}",
        skeleton.text
    );
    let table: toml::Value = toml::from_str(&skeleton.text).unwrap();
    let cut_0 = &table["boundary"]["cut_0"];
    let angle = cut_0["rotation_angle"].as_float().unwrap();
    assert!((angle - 45.0).abs() < 1e-9, "{angle}");
    let Motion::Rotation {
        point,
        axis,
        angle_deg,
    } = paired
        .patches
        .iter()
        .find(|p| p.name == "cut_0")
        .unwrap()
        .periodic
        .as_ref()
        .unwrap()
        .motion
    else {
        panic!()
    };
    assert_eq!(angle, angle_deg);
    // every digit, as a TOML float (not 45.000000 rounded to six places)
    let line = format!("rotation_angle = {angle_deg:?}\n");
    assert!(skeleton.text.contains(&line), "{}", skeleton.text);
    for (key, v) in [("rotation_origin", point), ("rotation_axis", axis)] {
        let read: Vec<f64> = cut_0[key]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_float().unwrap())
            .collect();
        assert_eq!(read, v, "{key}");
    }
    let cut = skeleton.patches.iter().find(|p| p.name == "cut_0").unwrap();
    assert!(cut.todo.is_empty(), "{:?}", cut.todo);
    // FoehnCraft takes the motion of a pair from one side only
    assert!(
        skeleton.text.contains("[boundary.cut_45]\ntype = \"periodic\"\npartner = \"cut_0\"\n# the motion of the pair is given on cut_0\n"),
        "{}",
        skeleton.text
    );
    let far = skeleton
        .patches
        .iter()
        .find(|p| p.name == "cut_45")
        .unwrap();
    assert!(far.todo.is_empty(), "{:?}", far.todo);

    let s = PatchSurface::import(UNIT_BOX, None).unwrap();
    let (box_pair, _) = s
        .set_periodic(&s.initial_map(), "floor", "ceiling", None)
        .unwrap();
    let floor = box_pair.patches.iter().find(|p| p.name == "floor").unwrap();
    let Motion::Translation(t) = floor.periodic.as_ref().unwrap().motion else {
        panic!("{:?}", floor.periodic);
    };
    assert!(
        (t[0].abs() + t[1].abs() + (t[2] - 1.0).abs()) < 1e-9,
        "{t:?}"
    );
    // the floor paired with the west side instead: a quarter turn about
    // the edge they share, and the ceiling leaves the pair it was in
    let (moved, change) = s
        .set_periodic(&box_pair, "floor", "west_inlet", None)
        .unwrap();
    assert_eq!(change.unpaired, ["ceiling"]);
    let ceiling = moved.patches.iter().find(|p| p.name == "ceiling").unwrap();
    assert_eq!(
        (ceiling.role, ceiling.periodic.is_none()),
        (PatchRole::Unspecified, true)
    );
    let floor = moved.patches.iter().find(|p| p.name == "floor").unwrap();
    let Motion::Rotation { angle_deg, .. } = floor.periodic.as_ref().unwrap().motion else {
        panic!("{:?}", floor.periodic);
    };
    assert!((angle_deg - 90.0).abs() < 1e-6, "{angle_deg}");
}

/// Keep rule (SW-18). Invariant (BC-04, AG-08): a pair whose sides do not
/// repeat under the motion is refused with what is off, and so is a map
/// that says periodic without a partner, names a partner that does not
/// name it back, or carries a pair under version 1.0; a motion is found
/// only between two planes. Breaking change: any of the four checks of
/// the pair taken out, or the map check skipping the pairs. Only this
/// test hands in pairs that are wrong.
#[test]
fn a_periodic_pair_that_does_not_repeat_is_refused() {
    let (s, map) = bowl_sector_cuts();
    let wrong = Motion::Rotation {
        point: [0.0, 0.0, 0.0],
        axis: [0.0, 0.0, 1.0],
        angle_deg: 40.0,
    };
    let e = s
        .set_periodic(&map, "cut_0", "cut_45", Some(wrong))
        .unwrap_err();
    assert!(e.message.contains("does not repeat"), "{}", e.message);
    assert!(e.message.contains("its centroid"), "{}", e.message);
    let e = s.set_periodic(&map, "cut_0", "walls", None).unwrap_err();
    assert!(e.message.contains("not both planes"), "{}", e.message);
    let e = s.set_periodic(&map, "cut_0", "cut_0", None).unwrap_err();
    assert!(e.message.contains("own periodic partner"), "{}", e.message);
    let (good, _) = s.set_periodic(&map, "cut_0", "cut_45", None).unwrap();
    let id = good
        .patches
        .iter()
        .position(|p| p.name == "cut_45")
        .unwrap();
    // the partner's motion is not the motion back
    let mut same_way = good.clone();
    let there = good.patches[id].periodic.as_ref().unwrap().motion.inverse();
    same_way.patches[id].periodic.as_mut().unwrap().motion = there;
    let e = s.check(&same_way).unwrap_err();
    assert!(e.message.contains("the motion back"), "{}", e.message);
    // the floor turned onto the ceiling about a line between them: the
    // centroid lands, but the floor then faces the way the ceiling does
    let b = PatchSurface::import(UNIT_BOX, None).unwrap();
    let half_turn = Motion::Rotation {
        point: [0.5, 0.5, 0.5],
        axis: [0.0, 1.0, 0.0],
        angle_deg: 180.0,
    };
    let e = b
        .set_periodic(&b.initial_map(), "floor", "ceiling", Some(half_turn))
        .unwrap_err();
    assert!(e.message.contains("its area vector"), "{}", e.message);
    // the floor names the ceiling, which repeats on the floor by the
    // floor's motion but is paired with the west side
    let (up, _) = b
        .set_periodic(&b.initial_map(), "floor", "ceiling", None)
        .unwrap();
    let (mut three, _) = b.set_periodic(&up, "ceiling", "west_inlet", None).unwrap();
    let floor = three
        .patches
        .iter()
        .position(|p| p.name == "floor")
        .unwrap();
    three.patches[floor] = up.patches[floor].clone();
    let e = b.check(&three).unwrap_err();
    assert!(
        e.message.contains(
            "floor names ceiling as its periodic partner, but ceiling does not name it back"
        ),
        "{}",
        e.message
    );
    // the partner does not name it back
    let mut one_sided = good.clone();
    let id = one_sided
        .patches
        .iter()
        .position(|p| p.name == "cut_45")
        .unwrap();
    one_sided.patches[id].periodic.as_mut().unwrap().partner = "walls".into();
    let e = s.check(&one_sided).unwrap_err();
    assert_eq!(e.code, ErrorCode::InvalidPatchMap);
    assert!(e.message.contains("does not name it back"), "{}", e.message);
    // a patch that names itself, a pairing under another role, a motion
    // without an axis
    let mut own = good.clone();
    for p in own.patches.iter_mut().filter(|p| p.periodic.is_some()) {
        p.periodic.as_mut().unwrap().partner = p.name.clone();
    }
    let e = s.check(&own).unwrap_err();
    assert!(e.message.contains("own periodic partner"), "{}", e.message);
    let mut wall = good.clone();
    wall.patches[id].role = PatchRole::Symmetry;
    let e = s.check(&wall).unwrap_err();
    assert!(e.message.contains("but the role symmetry"), "{}", e.message);
    let mut no_axis = good.clone();
    no_axis.patches[id].periodic.as_mut().unwrap().motion = Motion::Rotation {
        point: [0.0; 3],
        axis: [0.0; 3],
        angle_deg: 45.0,
    };
    let e = s.check(&no_axis).unwrap_err();
    assert!(e.message.contains("an axis"), "{}", e.message);
    // periodic without a partner, and a pair under version 1.0
    let mut bare = map.clone();
    bare.patches[id].role = PatchRole::Periodic;
    let e = s.check(&bare).unwrap_err();
    assert!(e.message.contains("no partner"), "{}", e.message);
    let mut old = good.clone();
    old.format_version = "1.0".into();
    let e = s.check(&old).unwrap_err();
    assert!(e.message.contains("1.1"), "{}", e.message);
    // the role periodic is set with its partner only
    let e = set_role(&map, "cut_0", PatchRole::Periodic).unwrap_err();
    assert!(e.message.contains("partner"), "{}", e.message);
}

/// A unit box whose floor and ceiling are each two planes that meet in a
/// ridge along y at x = 0.5, the floor's `floor` above z = 0 and the
/// ceiling's `roof` above z = 1 (0 keeps it flat). Solids `floor`,
/// `ceiling` and `sides`.
fn ridged_box(floor: f64, roof: f64) -> Vec<u8> {
    let p = |x: f64, y: f64, z: f64| [x, y, z];
    let (a, b, c, d) = (p(0., 0., 0.), p(1., 0., 0.), p(1., 1., 0.), p(0., 1., 0.));
    let (e, f, g, h) = (p(0., 0., 1.), p(1., 0., 1.), p(1., 1., 1.), p(0., 1., 1.));
    let (r0, r1) = (p(0.5, 0., floor), p(0.5, 1., floor));
    let (s0, s1) = (p(0.5, 0., 1. + roof), p(0.5, 1., 1. + roof));
    let solids = [
        (
            "floor",
            vec![[a, r1, r0], [a, d, r1], [b, r0, r1], [b, r1, c]],
        ),
        (
            "ceiling",
            vec![[e, s0, s1], [e, s1, h], [f, g, s1], [f, s1, s0]],
        ),
        (
            "sides",
            vec![
                [a, e, h],
                [a, h, d],
                [b, c, g],
                [b, g, f],
                [r0, b, f],
                [r0, f, s0],
                [r0, s0, e],
                [r0, e, a],
                [r1, g, c],
                [r1, s1, g],
                [r1, h, s1],
                [r1, d, h],
            ],
        ),
    ];
    let mut s = String::new();
    for (name, triangles) in solids {
        s.push_str(&format!("solid {name}\n"));
        for t in triangles {
            s.push_str("facet normal 0 0 0\nouter loop\n");
            for v in t {
                s.push_str(&format!("vertex {} {} {}\n", v[0], v[1], v[2]));
            }
            s.push_str("endloop\nendfacet\n");
        }
        s.push_str(&format!("endsolid {name}\n"));
    }
    s.into_bytes()
}

/// Keep rule (SW-18). Invariant (BC-04): the two sides of a pair have the
/// same area, which the centroid and the area vector alone do not tell
/// when a side is not flat: a translation carries the floor of a roofed
/// box onto the roof's centroid, and the floor's area vector turned round
/// is the roof's (both project to the unit square), but the roof is 12 %
/// larger. The motion of a side that is not flat is not found and must be
/// given. Breaking change: the area check taken out. Every other pair of
/// the tests has two flat sides, on which the area vector check holds the
/// areas equal too.
#[test]
fn a_flat_face_and_a_roof_over_it_are_no_periodic_pair() {
    let s = PatchSurface::import(&ridged_box(0.0, 0.25), None).unwrap();
    let map = s.initial_map();
    let e = s.set_periodic(&map, "floor", "ceiling", None).unwrap_err();
    assert!(e.message.contains("not both planes"), "{}", e.message);
    let lift = Motion::Translation([0.0, 0.0, 1.125]);
    let e = s
        .set_periodic(&map, "floor", "ceiling", Some(lift))
        .unwrap_err();
    assert!(e.message.contains("its area is"), "{}", e.message);
}

/// Keep rule (SW-18). Invariant (BC-04): a split of a periodic patch ends
/// its pair: the pieces and the partner get the role unspecified and the
/// result names them, and the map leaves version 1.1. A box whose floor
/// and ceiling are alike ridges, each two planes, pairs them by the
/// translation (0, 0, 1), given, and the floor splits at its ridge.
/// Breaking change: the pieces kept periodic without a partner, or the
/// partner left naming a patch that is gone (the map check then refuses
/// the split). No other test splits a paired patch: no other fixture has
/// a periodic patch of two regions.
#[test]
fn a_split_ends_the_pair_of_the_patch_it_splits() {
    let s = PatchSurface::import(&ridged_box(0.25, 0.25), None).unwrap();
    let up = Motion::Translation([0.0, 0.0, 1.0]);
    let (paired, _) = s
        .set_periodic(&s.initial_map(), "floor", "ceiling", Some(up))
        .unwrap();
    let (split, change) = s.split(&paired, "floor", Some(30.0), None).unwrap();
    assert_eq!(change.unpaired, ["floor_1", "floor_2", "ceiling"]);
    assert_eq!(split.format_version, "1.0");
    s.check(&split).unwrap();
    for name in ["floor_1", "floor_2", "ceiling"] {
        let p = split.patches.iter().find(|p| p.name == name).unwrap();
        assert_eq!(
            (p.role, p.periodic.is_none()),
            (PatchRole::Unspecified, true),
            "{name}"
        );
    }
}
