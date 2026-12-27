//! Patch proposals on bare closed STL shells (BC-03).

use mesh_core::geometry::Vec3;
use mesh_engine::patches::{PatchRole, PatchSurface};
use mesh_engine::proposals::{Kind, ProposalOptions, Suggestion};

#[path = "../../../test-fixtures/ducts.rs"]
mod ducts;
#[path = "../../../test-fixtures/shapes.rs"]
mod shapes;

const ELBOW: &[u8] = include_bytes!("../../../test-fixtures/elbow/elbow.stl");
const JACKET: &[u8] = include_bytes!("../../../test-fixtures/cooling-jacket/cooling-jacket.stl");
const MANIFOLD: &[u8] = include_bytes!("../../../test-fixtures/manifold/manifold.stl");
const MANIFOLD_PORTS: &str = include_str!("../../../test-fixtures/manifold/patches.json");
const UNIT_BOX: &[u8] = include_bytes!("../../../test-fixtures/unit-box.stl");

fn names(p: &mesh_engine::proposals::Proposal) -> Vec<(&str, PatchRole)> {
    p.map
        .patches
        .iter()
        .map(|d| (d.name.as_str(), d.role))
        .collect()
}

/// Keep rule (SW-18). Invariant: a closed round pipe (CAD strip
/// tessellation, 64 sides) is two openings and one cylindrical wall whose
/// fitted axis, radius and length are the analytic ones; a wrong Gauss-map
/// axis or normal-line point moves them.
#[test]
fn a_round_pipe_is_two_openings_and_a_cylinder() {
    let stl = shapes::ascii_stl(&shapes::strip_cylinder(1.0, -2.0, 0.5, 4.0, 64));
    let s = PatchSurface::import(&stl, None).unwrap();
    let p = s.propose_patches(ProposalOptions::default()).unwrap();
    assert_eq!(
        names(&p),
        [
            ("opening_1", PatchRole::Unspecified),
            ("opening_2", PatchRole::Unspecified),
            ("walls", PatchRole::Wall)
        ]
    );
    assert_eq!(p.needs_role, ["opening_1", "opening_2"]);
    let wall = p.regions.iter().find(|r| r.patch == "walls").unwrap();
    assert_eq!(wall.kind, Kind::Cylinder);
    assert!((wall.axis.unwrap()[2].abs() - 1.0).abs() < 1e-9);
    let c = wall.axis_point.unwrap();
    assert!((c[0] - 1.0).abs() < 1e-9 && (c[1] + 2.0).abs() < 1e-9 && (c[2] - 2.0).abs() < 1e-9);
    // corners lie on the radius; facet centroids would sit inside it
    assert!((wall.radius.unwrap() - 0.5).abs() < 1e-9, "{wall:?}");
    assert!((wall.length.unwrap() - 4.0).abs() < 1e-9);
    for r in p
        .regions
        .iter()
        .filter(|r| r.suggestion == Suggestion::Opening)
    {
        assert_eq!(r.kind, Kind::Plane);
        assert!(r.opening_score.unwrap() > 0.99);
    }
}

/// Keep rule (SW-18). Invariant: a sphere is one spherical wall with the
/// analytic centre and radius (icosphere corners lie on the sphere); the
/// box is six box sides named by side, without a role.
#[test]
fn a_sphere_and_a_box() {
    let centre = Vec3::new(0.3, -0.2, 1.5);
    let stl = shapes::ascii_stl(&shapes::icosphere(centre, 2.0, 3));
    let s = PatchSurface::import(&stl, None).unwrap();
    let p = s.propose_patches(ProposalOptions::default()).unwrap();
    assert_eq!(names(&p), [("walls", PatchRole::Wall)]);
    let r = &p.regions[0];
    assert_eq!(r.kind, Kind::Sphere);
    assert!((r.radius.unwrap() - 2.0).abs() < 1e-9);
    let c = r.axis_point.unwrap();
    assert!((Vec3::new(c[0], c[1], c[2]) - centre).length() < 1e-9);

    let s = PatchSurface::import(UNIT_BOX, None).unwrap();
    let p = s.propose_patches(ProposalOptions::default()).unwrap();
    let got: Vec<&str> = p.map.patches.iter().map(|d| d.name.as_str()).collect();
    assert_eq!(got, ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]);
    assert!(p.regions.iter().all(|r| r.kind == Kind::Plane));
    assert_eq!(p.needs_role.len(), 6);
}

/// Keep rule (SW-18). Invariant: on the Manifold surface the two openings
/// are exactly the port caps recorded by hand (independent reference), the
/// four outer box faces are box sides and the rest is one wall patch.
#[test]
fn manifold_openings_are_the_hand_recorded_ports() {
    let s = PatchSurface::import(MANIFOLD, None).unwrap();
    let p = s.propose_patches(ProposalOptions::default()).unwrap();
    let ports: serde_json::Value = serde_json::from_str(MANIFOLD_PORTS).unwrap();
    let mut want: Vec<Vec<usize>> = (0..2)
        .map(|i| {
            let r = &ports["ports"][i]["facet_range"];
            (r[0].as_u64().unwrap() as usize..r[1].as_u64().unwrap() as usize).collect()
        })
        .collect();
    let mut got: Vec<Vec<usize>> = p
        .regions
        .iter()
        .filter(|r| r.suggestion == Suggestion::Opening)
        .map(|r| r.members.clone())
        .collect();
    want.sort();
    got.sort();
    assert_eq!(got, want);
    let n = names(&p);
    assert_eq!(n.len(), 7, "{n:?}");
    assert_eq!(n.iter().filter(|(_, r)| *r == PatchRole::Wall).count(), 1);
}

/// Keep rule (SW-18). Invariant: on the cooling jacket the two openings are
/// the two 96-gon pipe ends; the block faces (squares) are not openings,
/// and the inner and outer jacket walls fit cylinders of radius 60 and 66.
#[test]
fn jacket_openings_and_cylinders() {
    let s = PatchSurface::import(JACKET, None).unwrap();
    let p = s.propose_patches(ProposalOptions::default()).unwrap();
    let openings: Vec<_> = p
        .regions
        .iter()
        .filter(|r| r.suggestion == Suggestion::Opening)
        .collect();
    assert_eq!(openings.len(), 2);
    assert!(openings.iter().all(|r| r.facets == 96));
    let mut radii: Vec<f64> = p
        .regions
        .iter()
        .filter(|r| r.kind == Kind::Cylinder)
        .map(|r| r.radius.unwrap())
        .collect();
    radii.sort_by(f64::total_cmp);
    radii.dedup_by(|a, b| (*a - *b).abs() < 0.01);
    assert_eq!(radii.len(), 3, "{radii:?}");
    for (r, want) in radii.iter().zip([60.0, 64.0, 66.0]) {
        assert!((r - want).abs() < 0.01, "{radii:?}");
    }
    // separate patches when asked
    let p = s
        .propose_patches(ProposalOptions {
            merge_walls: false,
            ..Default::default()
        })
        .unwrap();
    assert!(p.map.patches.iter().any(|d| d.name == "cylinder_1"));
    assert_eq!(p.map.patches.len(), p.regions.len());
}

/// Keep rule (SW-18). Invariant: the `neighbours` of a region are the ids
/// of the regions across its rim, the `id` each region is listed with (its
/// lowest facet), so a reader finds a neighbour by its id. On a box every
/// side names its four adjoining sides and not the opposite one, and each
/// of them names it back; on a round pipe the wall names the two openings
/// and each opening the wall. They were positions in the list of regions
/// (0 to 5 on the box, whose ids are facet numbers up to 10), which name
/// another region or none. The other tests read patches and fits, not
/// neighbours.
#[test]
fn neighbours_are_the_ids_of_the_regions_across_the_rim() {
    let s = PatchSurface::import(UNIT_BOX, None).unwrap();
    let p = s.propose_patches(ProposalOptions::default()).unwrap();
    assert_eq!(p.regions.len(), 6);
    for r in &p.regions {
        assert_eq!(r.neighbours.len(), 4, "{r:?}");
        let n = r.normal.unwrap();
        for &id in &r.neighbours {
            let Some(other) = p.regions.iter().find(|o| o.id == id) else {
                panic!("region {} names a neighbour {id} that is no region", r.id);
            };
            // an adjoining side stands square to this one
            let m = other.normal.unwrap();
            let dot = n[0] * m[0] + n[1] * m[1] + n[2] * m[2];
            assert!(dot.abs() < 1e-9, "{r:?} {other:?}");
            assert!(other.neighbours.contains(&r.id), "{r:?} {other:?}");
        }
    }
    let stl = shapes::ascii_stl(&shapes::strip_cylinder(1.0, -2.0, 0.5, 4.0, 64));
    let s = PatchSurface::import(&stl, None).unwrap();
    let p = s.propose_patches(ProposalOptions::default()).unwrap();
    let wall = p.regions.iter().find(|r| r.patch == "walls").unwrap();
    let mut openings: Vec<usize> = p
        .regions
        .iter()
        .filter(|r| r.suggestion == Suggestion::Opening)
        .map(|r| {
            assert_eq!(r.neighbours, [wall.id], "{r:?}");
            r.id
        })
        .collect();
    openings.sort_unstable();
    assert_eq!(wall.neighbours, openings);
}

fn proposal_of(d: &ducts::Duct) -> mesh_engine::proposals::Proposal {
    let s = PatchSurface::import(&ducts::files(d).0, None).unwrap();
    s.propose_patches(ProposalOptions::default()).unwrap()
}

/// Keep rule (SW-18). Invariant (BC-03, BS-26): the two cut faces of a 45°
/// sector of a bowl are found as what they are, the one in a side of the
/// bounding box (y = 0) as well as the tilted one that is on no box side,
/// and proposed as two patches with the role symmetry, one per plane; the
/// report gives the axis they meet in, the angle and how many sectors make
/// the part. The head stays a box side without a role. A proposal that
/// knows box sides only puts the tilted face into `walls` (the state
/// before this test), one patch for both faces is a symmetry patch that is
/// not flat; no other test has a sector.
#[test]
fn the_cut_faces_of_a_sector_are_proposed_as_symmetry_planes() {
    let p = proposal_of(&ducts::bowl_sector(0.0, 0.0));
    assert_eq!(
        names(&p),
        [
            ("zmax", PatchRole::Unspecified),
            ("symmetry_1", PatchRole::Symmetry),
            ("symmetry_2", PatchRole::Symmetry),
            ("walls", PatchRole::Wall)
        ]
    );
    assert_eq!(p.needs_role, ["zmax"]);
    let sector = p.sector.as_ref().expect("a sector");
    assert!((sector.angle_deg - 45.0).abs() < 1e-9 && sector.count == 8);
    assert_eq!(sector.axis, [0.0, 0.0, 1.0]);
    assert_eq!(sector.axis_point[..2], [0.0, 0.0]);
    assert_eq!(sector.patches, ["symmetry_1", "symmetry_2"]);
    assert_eq!(sector.revolved, 1.0);
    // each patch is one plane: y = 0, and the plane at 45°
    let h = std::f64::consts::FRAC_1_SQRT_2;
    for (patch, normal) in [
        ("symmetry_1", [0.0, -1.0, 0.0]),
        ("symmetry_2", [-h, h, 0.0]),
    ] {
        let cuts: Vec<_> = p.regions.iter().filter(|r| r.patch == patch).collect();
        assert_eq!(cuts.len(), 1);
        assert_eq!(cuts[0].suggestion, Suggestion::SectorCut);
        let n = cuts[0].normal.unwrap();
        assert!((0..3).all(|k| (n[k] - normal[k]).abs() < 1e-9), "{n:?}");
    }
    // the bowl with eight bumps on its wall repeats round the axis without
    // being a body of revolution: still a sector, and the report says how
    // much of its wall is round
    let p = proposal_of(&ducts::bowl_sector(0.3, 0.0));
    let sector = p.sector.as_ref().expect("a sector");
    assert_eq!(sector.count, 8);
    assert!(
        sector.revolved > 0.5 && sector.revolved < 0.9,
        "{}",
        sector.revolved
    );
    // a quarter of a round duct: both cut faces are box sides, and they
    // are the symmetry planes; its two ends stay box sides without a role
    let p = proposal_of(&ducts::quarter_round());
    assert_eq!(
        names(&p),
        [
            ("xmin", PatchRole::Unspecified),
            ("xmax", PatchRole::Unspecified),
            ("symmetry_1", PatchRole::Symmetry),
            ("symmetry_2", PatchRole::Symmetry),
            ("walls", PatchRole::Wall)
        ]
    );
    let sector = p.sector.as_ref().expect("a sector");
    assert!((sector.angle_deg - 90.0).abs() < 1e-9 && sector.count == 4);
    assert!((sector.axis_point[1] + 0.4).abs() < 1e-9 && (sector.axis_point[2] + 0.4).abs() < 1e-9);
}

/// Keep rule (SW-18). Invariant (BC-03, BC-04, BS-32): the two cut faces
/// of one passage of a vaned wheel, which do not meet (the hub lies
/// between them), are found as cut faces because a wall inside the part,
/// the vane, touches neither and joins the hub and the shroud; they are
/// proposed as `periodic_1` and `periodic_2`, a periodic pair, the first
/// turned onto the second by 45° about the z axis, and the report says the
/// passage is one of eight. Only the inlet and the outlet are left for the
/// engineer. Breaks if faces that do not meet are left alone again (the
/// state before this test: one face a box side, the other in `walls`), if
/// the vane is not asked for (the square bend below then gets a pair), or
/// if the pair is proposed as two symmetry planes, which do not repeat a
/// passage with a vane in it. No other test has a sector whose cut faces
/// do not meet.
#[test]
fn the_cut_faces_of_a_vaned_wheel_passage_are_proposed_as_a_periodic_pair() {
    let p = proposal_of(&ducts::vaned_sector());
    assert_eq!(
        names(&p),
        [
            ("zmin", PatchRole::Unspecified),
            ("zmax", PatchRole::Unspecified),
            ("periodic_1", PatchRole::Periodic),
            ("periodic_2", PatchRole::Periodic),
            ("walls", PatchRole::Wall)
        ]
    );
    assert_eq!(p.needs_role, ["zmin", "zmax"]);
    let sector = p.sector.as_ref().expect("a passage");
    assert!(sector.paired);
    assert!((sector.angle_deg - 45.0).abs() < 1e-9 && sector.count == 8);
    assert_eq!(sector.axis, [0.0, 0.0, 1.0]);
    assert_eq!(sector.patches, ["periodic_1", "periodic_2"]);
    let first = &p.map.patches[2].periodic.as_ref().expect("the pair");
    assert_eq!(first.partner, "periodic_2");
    match first.motion {
        mesh_io::handoff::Motion::Rotation {
            point,
            axis,
            angle_deg,
        } => {
            assert!((angle_deg - 45.0).abs() < 1e-9, "{angle_deg}");
            assert!(axis[2] > 1.0 - 1e-12, "{axis:?}");
            assert!(point[0].hypot(point[1]) < 1e-9, "{point:?}");
        }
        ref m => panic!("not a turn: {m:?}"),
    }
    // a sector whose cut faces meet keeps its symmetry planes
    let p = proposal_of(&ducts::bowl_sector(0.0, 0.0));
    assert!(!p.sector.as_ref().unwrap().paired);
}

/// Keep rule (SW-18). Invariant (BC-03, BS-32): one passage of a radial
/// wheel, whose flow leaves outward through the rim (a piece of a cylinder
/// about the wheel's axis, no plane), gets that rim as an opening for the
/// engineer to name: `opening_1`, without a role, beside the inlet plane
/// `zmin`. The rim is told from the hub and the shroud, which also run
/// from one cut face to the other, by the vane: it stands on the hub and
/// the shroud and touches no opening. Breaks if a face that is no plane
/// stays a wall (the state before this test: the rim in `walls`, a
/// passage with an inlet and no outlet to name), or if every face from
/// cut to cut becomes an opening (the hub and the shroud then need a
/// role, here and on the axial passage, whose test above keeps its two
/// plane openings alone). No other test has an opening that is no plane.
#[test]
fn the_rim_of_a_radial_wheel_passage_is_proposed_as_an_opening() {
    let p = proposal_of(&ducts::radial_vaned_sector());
    assert_eq!(
        names(&p),
        [
            ("opening_1", PatchRole::Unspecified),
            ("zmin", PatchRole::Unspecified),
            ("periodic_1", PatchRole::Periodic),
            ("periodic_2", PatchRole::Periodic),
            ("walls", PatchRole::Wall)
        ]
    );
    assert_eq!(p.needs_role, ["opening_1", "zmin"]);
    assert!(p.sector.as_ref().expect("a passage").paired);
    // the opening is the rim: the cylinder of radius 4.5 about the z axis
    let rim: Vec<_> = p
        .regions
        .iter()
        .filter(|r| r.patch == "opening_1")
        .collect();
    assert_eq!(rim.len(), 1);
    assert_eq!(rim[0].kind, Kind::Cylinder);
    assert!((rim[0].radius.unwrap() - 4.5).abs() < 1e-9);
    assert_eq!(rim[0].suggestion, Suggestion::Opening);
}

/// Keep rule (SW-18). Invariant (BC-03, BC-04, BS-32): the two cut faces
/// of one passage of a wheel whose vane is swept back by 45°, curved
/// faces that follow the vane and are no planes, are proposed as
/// `periodic_1` and `periodic_2`, a periodic pair: the second is the
/// first turned by 45° about the wheel's axis, which is found to 1e-9
/// (the grid's two cut faces are closed onto each other by that turn),
/// and the rim stays the opening it is on the unswept wheel. Breaks if
/// only planes are paired (the state before this test: both faces in
/// `walls`, no passage), or if the axis is the one fitted to the walls'
/// facet normals and is not turned onto the faces themselves (5e-4 off).
/// The same part with its second cut face waved round the axis by up to
/// 0.05 rad (hub, shroud, rim and inlet stay the surfaces they are, the
/// first cut face stays where it is) has two curved faces of which
/// neither is the other turned: it gets no pair, which breaks if any two
/// faces that look away from each other with a vane between them count.
/// No other test has cut faces that are no planes.
#[test]
fn the_curved_cut_faces_of_a_swept_vane_passage_are_proposed_as_a_periodic_pair() {
    let d = ducts::swept_vaned_sector(45.0);
    let p = proposal_of(&d);
    assert_eq!(
        names(&p),
        [
            ("opening_1", PatchRole::Unspecified),
            ("zmin", PatchRole::Unspecified),
            ("periodic_1", PatchRole::Periodic),
            ("periodic_2", PatchRole::Periodic),
            ("walls", PatchRole::Wall)
        ]
    );
    assert_eq!(p.needs_role, ["opening_1", "zmin"]);
    let sector = p.sector.as_ref().expect("a passage");
    assert!(sector.paired);
    assert!((sector.angle_deg - 45.0).abs() < 1e-9 && sector.count == 8);
    assert_eq!(sector.patches, ["periodic_1", "periodic_2"]);
    // the cut faces are no planes
    for r in p.regions.iter().filter(|r| r.patch.starts_with("periodic")) {
        assert_ne!(r.kind, Kind::Plane, "{}", r.patch);
    }
    let first = &p.map.patches[2].periodic.as_ref().expect("the pair");
    assert_eq!(first.partner, "periodic_2");
    match first.motion {
        mesh_io::handoff::Motion::Rotation {
            point,
            axis,
            angle_deg,
        } => {
            assert!((angle_deg - 45.0).abs() < 1e-9, "{angle_deg}");
            assert!(axis[2] > 1.0 - 1e-12, "{axis:?}");
            assert!(axis[0].hypot(axis[1]) < 1e-9, "{axis:?}");
            assert!(point[0].hypot(point[1]) < 1e-9, "{point:?}");
        }
        ref m => panic!("not a turn: {m:?}"),
    }
    // waved, the second face is no turned copy of the first: every point
    // is turned about the axis by a wave along the radius, the more the
    // nearer it lies to the second cut face (its angle on the unswept
    // part, whose points come in the same order)
    let flat = ducts::swept_vaned_sector(0.0);
    let mut waved = d;
    for (q, f) in waved.vertices.iter_mut().zip(&flat.vertices) {
        let (r, at) = (f.x.hypot(f.y), f.y.atan2(f.x));
        let wave = (4.0 * std::f64::consts::TAU * (r - 1.0) / 3.5).sin();
        let by = 0.02 * wave * (at / std::f64::consts::FRAC_PI_4).powi(2);
        (q.x, q.y) = (
            by.cos() * q.x - by.sin() * q.y,
            by.sin() * q.x + by.cos() * q.y,
        );
    }
    let p = proposal_of(&waved);
    assert!(p.sector.is_none());
    assert!(
        names(&p)
            .iter()
            .all(|(_, role)| *role != PatchRole::Periodic)
    );
}

/// A square duct of side 1 with a 90° bend of radius 1.5 between two legs
/// of length 2, from the plane x = 0 to the plane y = 3.5.
fn square_bend() -> ducts::Duct {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let mut rings = Vec::new();
    for j in 0..4 {
        let x = 0.5 * j as f64;
        rings.push((Vec3::new(x, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), z));
    }
    for j in 0..30 {
        let phi = (3.0 * j as f64).to_radians();
        rings.push((
            Vec3::new(2.0 + 1.5 * phi.sin(), 1.5 - 1.5 * phi.cos(), 0.0),
            Vec3::new(-phi.sin(), phi.cos(), 0.0),
            z,
        ));
    }
    for j in 0..=4 {
        let y = 1.5 + 0.5 * j as f64;
        rings.push((Vec3::new(3.5, y, 0.0), Vec3::new(-1.0, 0.0, 0.0), z));
    }
    ducts::swept(
        &rings,
        &[(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)],
    )
}

/// A prism from z = 0 to 1 over a keyhole: the wedge of 45° at the origin
/// with legs of length 2, closed by a round head (the circle through the
/// ends of the legs about the point 3.5 out on the line half way between
/// them) that swells out past the planes of both legs.
fn keyhole() -> ducts::Duct {
    let half = 22.5f64.to_radians();
    let c = (3.5 * half.cos(), 3.5 * half.sin());
    let (a, b) = (
        (2.0, 0.0),
        (2.0 * (2.0 * half).cos(), 2.0 * (2.0 * half).sin()),
    );
    let rho = (a.0 - c.0).hypot(a.1 - c.1);
    let from = (a.1 - c.1).atan2(a.0 - c.0);
    let mut to = (b.1 - c.1).atan2(b.0 - c.0);
    while to <= from {
        to += std::f64::consts::TAU;
    }
    // the section about the head's centre, from where the caps are fanned
    let mut section = vec![(-c.0, -c.1)];
    section.extend((0..=48).map(|i| {
        let t = from + (to - from) * i as f64 / 48.0;
        (rho * t.cos(), rho * t.sin())
    }));
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    ducts::swept(
        &[
            (Vec3::new(c.0, c.1, 0.0), x, y),
            (Vec3::new(c.0, c.1, 1.0), x, y),
        ],
        &section,
    )
}

/// A prism over the triangle with its apex at the origin, one leg of
/// length `a` along +x and one of length `b` at `angle` (radians) from it,
/// from z = 0 to 1.
fn prism(angle: f64, a: f64, b: f64) -> shapes::Shape {
    let (p, q) = (
        Vec3::new(a, 0.0, 0.0),
        Vec3::new(b * angle.cos(), b * angle.sin(), 0.0),
    );
    let up = Vec3::new(0.0, 0.0, 1.0);
    let v = vec![Vec3::ZERO, p, q, up, p + up, q + up];
    let f = vec![
        [0, 1, 2],
        [3, 5, 4],
        [0, 1, 4],
        [0, 4, 3],
        [1, 2, 5],
        [1, 5, 4],
        [2, 0, 3],
        [2, 3, 5],
    ];
    shapes::outward((v, f))
}

/// Keep rule (SW-18). Invariant (BC-03): two plane faces are the cut faces
/// of a sector only when every sign of one is there. Each part here lacks
/// one, and keeps the patches it had: the two faces of a prism at 50° (not
/// a whole fraction of a turn), at 45° with legs of 1 and 2 (not alike),
/// the two legs of a keyhole at 45° (its round head swells out past their
/// planes: turned copies would overlap), the three faces of a prism at 60°
/// (three pairs, none the one), the two
/// ends of a square duct with a bend (alike, at 90°, the same four walls
/// end on both, but they do not meet), the two outer walls of a mitred
/// elbow (alike, at 90°, they meet, but each ends on its own pipe end),
/// the two round pipe ends of the cooling jacket, the faces of a box. The
/// same prism at 45° with equal legs is a sector. Dropping one of the
/// tests in `sector_cuts` gives a part here two symmetry planes that an
/// engineer has to find and undo; the sector test above has no part that
/// is not one.
#[test]
fn faces_that_only_look_like_cut_faces_are_left_alone() {
    let deg = f64::to_radians;
    let of = |stl: &[u8]| {
        PatchSurface::import(stl, None)
            .unwrap()
            .propose_patches(ProposalOptions::default())
            .unwrap()
    };
    let p = of(&shapes::ascii_stl(&prism(deg(45.0), 2.0, 2.0)));
    assert_eq!(p.sector.as_ref().map(|s| s.count), Some(8));
    for (name, stl) in [
        ("angle", shapes::ascii_stl(&prism(deg(50.0), 2.0, 2.0))),
        ("not alike", shapes::ascii_stl(&prism(deg(45.0), 1.0, 2.0))),
        ("sticks out", ducts::files(&keyhole()).0),
        (
            "three pairs",
            shapes::ascii_stl(&prism(deg(60.0), 2.0, 2.0)),
        ),
        ("no meeting", ducts::files(&square_bend()).0),
        ("own ends", ELBOW.to_vec()),
        ("pipe ends", JACKET.to_vec()),
        ("box", UNIT_BOX.to_vec()),
    ] {
        let p = of(&stl);
        assert!(p.sector.is_none(), "{name}: {:?}", p.sector);
        assert!(
            p.regions
                .iter()
                .all(|r| r.suggestion != Suggestion::SectorCut),
            "{name}"
        );
        assert!(
            p.map.patches.iter().all(|d| d.role != PatchRole::Symmetry),
            "{name}"
        );
    }
    // the ends of the square bend are the box sides they were
    let p = of(&ducts::files(&square_bend()).0);
    let got: Vec<&str> = p.map.patches.iter().map(|d| d.name.as_str()).collect();
    assert!(got.contains(&"xmin") && got.contains(&"ymax"), "{got:?}");
}

/// Keep rule (SW-18). Invariant (BC-03, BS-26): the cut face of a half
/// model, a part of revolution cut by one plane through its axis, is
/// found as what it is and proposed as the patch `symmetry` with the role
/// symmetry; the report gives the axis its walls turn about (no second
/// face says where it is), half a turn and two to the whole part. So is
/// the cut face of the bowl with bumps of 0.06 (its walls are round for
/// the most part) and of half a tank, whose wall has no edge: its cut face has
/// its whole rim on one wall and would be an opening otherwise. A
/// proposal that knows sectors only leaves the face a box side without a
/// role (the state before this test) or, for the tank, calls it an
/// opening; an axis fitted to the facets' centroids alone is 7e-5 off
/// the z axis. The sector test has parts with two cut faces.
#[test]
fn the_cut_face_of_a_half_model_is_proposed_as_a_symmetry_plane() {
    let p = proposal_of(&ducts::bowl_half(0.0, 0.0));
    assert_eq!(
        names(&p),
        [
            ("zmax", PatchRole::Unspecified),
            ("symmetry", PatchRole::Symmetry),
            ("walls", PatchRole::Wall)
        ]
    );
    assert_eq!(p.needs_role, ["zmax"]);
    let sector = p.sector.as_ref().expect("a half model");
    assert!((sector.angle_deg - 180.0).abs() < 1e-9 && sector.count == 2);
    assert_eq!(sector.axis, [0.0, 0.0, 1.0]);
    assert_eq!(sector.axis_point[..2], [0.0, 0.0]);
    assert_eq!(sector.patches, ["symmetry"]);
    assert_eq!(sector.revolved, 1.0);
    let cuts: Vec<_> = p.regions.iter().filter(|r| r.patch == "symmetry").collect();
    assert_eq!(cuts.len(), 1);
    assert_eq!(cuts[0].suggestion, Suggestion::SectorCut);
    let n = cuts[0].normal.unwrap();
    assert!(
        n[0].abs() < 1e-9 && (n[1] + 1.0).abs() < 1e-9 && n[2].abs() < 1e-9,
        "{n:?}"
    );
    // bumps of 0.06 on the bowl's wall: still a half model, and the
    // report says how much of its wall is round
    let p = proposal_of(&ducts::bowl_half(0.06, 0.0));
    let sector = p.sector.as_ref().expect("a half model");
    assert_eq!(sector.patches, ["symmetry"]);
    assert!(
        sector.revolved > 0.8 && sector.revolved < 0.95,
        "{}",
        sector.revolved
    );
    // half a tank: one smooth wall and the cut face
    let p = proposal_of(&ducts::revolved_half(&ducts::tank_section()));
    assert_eq!(
        names(&p),
        [
            ("symmetry", PatchRole::Symmetry),
            ("walls", PatchRole::Wall)
        ]
    );
    assert!(p.needs_role.is_empty());
    let sector = p.sector.as_ref().expect("a half model");
    assert_eq!(sector.axis, [0.0, 0.0, 1.0]);
    assert!(
        p.regions
            .iter()
            .all(|r| r.opening_score.is_none() || r.patch == "symmetry")
    );
}

/// Half of a ring with a square section of side 1 about the z axis, its
/// middle line of radius 2: the two ends lie in the plane y = 0, one on
/// either side of the axis.
fn half_ring() -> ducts::Duct {
    let rings: Vec<(Vec3, Vec3, Vec3)> = (0..=48)
        .map(|j| {
            let a = std::f64::consts::PI * j as f64 / 48.0;
            let out = Vec3::new(a.cos(), a.sin(), 0.0);
            (out * 2.0, Vec3::new(0.0, 0.0, 1.0), out)
        })
        .collect();
    ducts::swept(
        &rings,
        &[(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)],
    )
}

/// A round shaft of radius 1 along z with a flat: a whole cylinder from
/// z = 0 to 1 and its half y >= 0 from 1 to 2, 48 facets round the
/// circle. The flat lies in the plane y = 0 through the axis, on both
/// sides of it, and the lower part of the shaft is in front of it.
fn shaft_with_a_flat() -> ducts::Duct {
    let n = 48;
    let point = |j: usize, z: f64| {
        let a = std::f64::consts::TAU * j as f64 / n as f64;
        Vec3::new(a.cos(), a.sin(), z)
    };
    let mut d = ducts::Duct::default();
    // the circles at z = 0 and 1, the half circle at 2, the three centres
    d.vertices.extend((0..n).map(|j| point(j, 0.0)));
    d.vertices.extend((0..n).map(|j| point(j, 1.0)));
    d.vertices.extend((0..=n / 2).map(|j| point(j, 2.0)));
    d.vertices
        .extend((0..3).map(|k| Vec3::new(0.0, 0.0, k as f64)));
    let ring = |k: usize, j: usize| k * n + if k == 2 { j } else { j % n };
    let centre = |k: usize| 2 * n + n / 2 + 1 + k;
    for j in 0..n {
        // the bottom and the wall of the whole cylinder
        d.triangles.push([centre(0), ring(0, j + 1), ring(0, j)]);
        d.triangles
            .push([ring(0, j), ring(0, j + 1), ring(1, j + 1)]);
        d.triangles.push([ring(0, j), ring(1, j + 1), ring(1, j)]);
        if j < n / 2 {
            // the wall and the top of the half
            d.triangles
                .push([ring(1, j), ring(1, j + 1), ring(2, j + 1)]);
            d.triangles.push([ring(1, j), ring(2, j + 1), ring(2, j)]);
            d.triangles.push([centre(2), ring(2, j), ring(2, j + 1)]);
        } else {
            // the step beside the flat
            d.triangles.push([centre(1), ring(1, j), ring(1, j + 1)]);
        }
    }
    // the flat, in two squares that meet on the axis
    for [a, b, c, e] in [
        [ring(1, n / 2), centre(1), centre(2), ring(2, n / 2)],
        [centre(1), ring(1, 0), ring(2, 0), centre(2)],
    ] {
        d.triangles.extend([[a, b, c], [a, c, e]]);
    }
    d.roles = vec![0; d.triangles.len()];
    d
}

/// Keep rule (SW-18). Invariant (BC-03): a plane face is the cut face of
/// a half model only when every sign of one is there. Each part here
/// lacks one and keeps the patches it had: the bowl with bumps of 0.25
/// (a quarter of its walls turn about the line, half are needed), a dome
/// of depth 1.94 over a flat head of radius 2 (the cut face and the head
/// are both like a cut face, each for its own axis: two, none the one),
/// half a ring (two faces in the plane, each on one side of the axis: not
/// told from a pipe bent by half a turn), a round shaft with a flat
/// through its axis (the walls turn about the line in the flat and the
/// flat lies on both sides of it, but the shaft below is in front of it:
/// nothing is cut away there). The same dome of depth 2 is a quarter of
/// a ball and a sector of 90°, which step 4 finds. Without the share the
/// head of every half bowl is a second cut face and none is proposed
/// (the test above); without "exactly one" the dome gets the first of
/// its two faces as a symmetry plane and an axis that is one of two;
/// without "the whole part behind it" the flat of the shaft is a
/// symmetry plane. Each end of the half ring fails the reach of the cut
/// face, and "exactly one" as well: the reach alone is read by the
/// engine's tests. The test above has half models only, the sector's
/// look-alikes fail for other reasons.
#[test]
fn faces_that_only_look_like_the_cut_face_of_a_half_model_are_left_alone() {
    let p = proposal_of(&ducts::revolved_half(&ducts::dome_section(2.0)));
    assert_eq!(p.sector.as_ref().map(|s| s.count), Some(4));
    let p = proposal_of(&shaft_with_a_flat());
    assert!(p.sector.is_none(), "{:?}", p.sector);
    assert!(
        p.regions
            .iter()
            .all(|r| r.suggestion != Suggestion::SectorCut)
    );
    // the flat is found as a plane, and stays a wall
    assert!(p.regions.iter().any(|r| {
        r.normal
            .is_some_and(|n| (n[1] + 1.0).abs() < 1e-9 && r.suggestion == Suggestion::Wall)
    }));
    for (name, d) in [
        ("a quarter", ducts::bowl_half(0.25, 0.0)),
        (
            "two faces",
            ducts::revolved_half(&ducts::dome_section(1.94)),
        ),
        ("half ring", half_ring()),
    ] {
        let p = proposal_of(&d);
        assert!(p.sector.is_none(), "{name}: {:?}", p.sector);
        assert!(
            p.regions
                .iter()
                .all(|r| r.suggestion != Suggestion::SectorCut),
            "{name}"
        );
        assert!(
            p.map.patches.iter().all(|d| d.role != PatchRole::Symmetry),
            "{name}"
        );
        // the face in the plane y = 0 is the box side it was
        let got: Vec<&str> = p.map.patches.iter().map(|d| d.name.as_str()).collect();
        assert!(got.contains(&"ymin"), "{name}: {got:?}");
    }
}

/// Out-of-range options are refused.
#[test]
fn bad_options_are_refused() {
    let s = PatchSurface::import(UNIT_BOX, None).unwrap();
    for o in [
        ProposalOptions {
            feature_angle_deg: 0.0,
            ..Default::default()
        },
        ProposalOptions {
            plane_angle_deg: f64::NAN,
            ..Default::default()
        },
        ProposalOptions {
            fit_tolerance: 1.0,
            ..Default::default()
        },
    ] {
        assert!(s.propose_patches(o).is_err());
    }
}

/// Keep rule (SW-18). Invariant (BC-05): the skeleton is a TOML case that
/// names every patch with the FoehnCraft type of its role and holds no
/// physical value: inlet and outlet values are TODO comments, a patch
/// without a role is an empty table that FoehnCraft refuses, and the mesh
/// file is the one given.
#[test]
fn skeleton_names_types_and_leaves_values_to_foehncraft() {
    let stl = shapes::ascii_stl(&shapes::strip_cylinder(0.0, 0.0, 0.5, 4.0, 32));
    let s = PatchSurface::import(&stl, None).unwrap();
    let p = s.propose_patches(ProposalOptions::default()).unwrap();
    let (map, _) = mesh_engine::patches::set_role(&p.map, "opening_1", PatchRole::Inlet).unwrap();
    let k = s
        .bc_skeleton(&map, "foehncraft.vtu", mesh_engine::Units::Millimetres)
        .unwrap();
    assert_eq!(k.needs_role, ["opening_2"]);
    let case: toml::Table = toml::from_str(&k.text).unwrap();
    assert_eq!(case["case_format"].as_str(), Some("0.7"));
    assert_eq!(case["mesh"]["file"].as_str(), Some("foehncraft.vtu"));
    assert!(case.get("fluid").is_none(), "no physical value");
    let b = case["boundary"].as_table().unwrap();
    assert_eq!(b["opening_1"]["type"].as_str(), Some("velocity-inlet"));
    assert_eq!(b["opening_1"].as_table().unwrap().len(), 1);
    assert!(b["opening_2"].as_table().unwrap().is_empty());
    assert_eq!(b["walls"]["type"].as_str(), Some("wall"));
    assert!(k.text.contains("# TODO normal_velocity"));
    assert!(
        s.bc_skeleton(&map, "", mesh_engine::Units::Millimetres)
            .is_err()
    );
}
