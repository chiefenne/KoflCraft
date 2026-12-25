//! Bodies joined where they touch ([`mesh_step::assembly`], MD-10,
//! MD-21): blocks built here, whose contacts are known exactly, and the
//! heat exchanger of the fixtures.

use mesh_step::assembly::{Assembly, Side, Sides, assemble};
use mesh_step::resolution::{Preset, Resolution, model_size};
use mesh_step::solids::block;
use mesh_step::step::{StepBrep, read_step};
use mesh_step::tessellate::{Tessellation, tessellate};

fn empty() -> StepBrep {
    StepBrep {
        unit: "METRE".into(),
        to_metre: 1.0,
        ..StepBrep::default()
    }
}

fn joined(model: &StepBrep, preset: Preset) -> (Assembly, Tessellation, Sides) {
    let a = assemble(model);
    let o = Resolution::from(preset)
        .options(model_size(&a.brep))
        .unwrap();
    let mesh = tessellate(&a.brep, &[], &o);
    assert!(mesh.refused.is_empty(), "{:?}", mesh.refused);
    let sides = a.sides(&mesh);
    (a, mesh, sides)
}

fn area_of(sides: &Sides, a: &Assembly, x: &str, y: &str) -> f64 {
    let (x, y) = (a.brep.body(x).unwrap(), a.brep.body(y).unwrap());
    sides
        .contacts
        .iter()
        .find(|c| c.bodies == [x.min(y), x.max(y)])
        .map_or(0.0, |c| c.area)
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs()
}

/// Invariant (MD-10): two blocks whose faces overlap in part share the
/// overlap as one face with a block on each side, and nothing else: the
/// contact has the area of the overlap (0.5 × 0.5) to rounding, each block
/// keeps its volume, the larger face is left as an L-shaped rest and the
/// smaller as a rest of its own (13 faces from 12), and every triangle of
/// the contact is one triangle with the first block behind it and the
/// second in front. The edges of the two faces cross where neither has a
/// corner; a join that misses the crossings leaves the faces whole and
/// finds no contact, one that takes the sense of a face from its plane's
/// normal alone (both planes here point to +x) calls the blocks overlapping.
#[test]
fn two_blocks_that_overlap_in_part_share_one_face() {
    let mut model = empty();
    block(&mut model, "a", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    block(&mut model, "b", [1.0, 0.5, 0.25], [2.0, 1.5, 0.75]);
    let (a, _, sides) = joined(&model, Preset::Coarse);
    assert!(
        a.problems.is_empty() && sides.problems.is_empty(),
        "{:?} {:?}",
        a.problems,
        sides.problems
    );
    assert_eq!(a.brep.faces.len(), 13);
    assert_eq!(sides.contacts.len(), 1);
    assert!(close(area_of(&sides, &a, "a", "b"), 0.25, 1e-12));
    assert!(close(sides.body_volume[0], 1.0, 1e-12));
    assert!(close(sides.body_volume[1], 0.5, 1e-12));
    assert!(sides.spaces.is_empty());
    let shared: Vec<usize> = (0..a.brep.faces.len())
        .filter(|&f| a.front[f].is_some())
        .collect();
    assert_eq!(shared.len(), 1);
    assert_eq!(a.source[shared[0]].len(), 2);
    assert_eq!(sides.of_face[shared[0]], [Side::Body(0), Side::Body(1)]);
    // both bodies list the shared face
    assert!(a.brep.bodies.iter().all(|b| b.faces.contains(&shared[0])));
}

/// Invariant: a block that stands inside a face of a larger one cuts a
/// hole into that face: the contact is the small face (area 1), the large
/// face is left as a ring with two loops, and the volumes are kept. The
/// small face touches no edge of the large one, so its region hangs free
/// in the map: a walk round regions that follows edges only never reaches
/// it, and a cover found by asking points instead of crossing boundaries
/// needs the point inside the hole.
#[test]
fn a_block_standing_on_a_larger_one_cuts_a_hole() {
    let mut model = empty();
    block(&mut model, "base", [0.0, 0.0, 0.0], [3.0, 3.0, 1.0]);
    block(&mut model, "post", [1.0, 1.0, 1.0], [2.0, 2.0, 2.0]);
    let (a, _, sides) = joined(&model, Preset::Coarse);
    assert!(
        a.problems.is_empty() && sides.problems.is_empty(),
        "{:?} {:?}",
        a.problems,
        sides.problems
    );
    assert_eq!(a.brep.faces.len(), 12);
    assert!(close(area_of(&sides, &a, "base", "post"), 1.0, 1e-12));
    assert!(close(sides.body_volume[0], 9.0, 1e-12));
    assert!(close(sides.body_volume[1], 1.0, 1e-12));
    let ring = a.brep.faces.iter().filter(|f| f.loops.len() == 2).count();
    assert_eq!(ring, 1);
}

/// Invariant: where three blocks meet along a line (two side by side, one
/// lying on both), every pair shares its face (areas 1, 1, 1) and the
/// line is one edge of all three: 16 faces, no body open. The lower edge
/// between the two blocks lies inside the face of the third; a join that
/// cuts edges only at corners leaves that face whole and the two contacts
/// one.
#[test]
fn three_blocks_meet_along_a_line() {
    let mut model = empty();
    block(&mut model, "left", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    block(&mut model, "right", [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]);
    block(&mut model, "top", [0.0, 0.0, 1.0], [2.0, 1.0, 2.0]);
    let (a, _, sides) = joined(&model, Preset::Coarse);
    assert!(
        a.problems.is_empty() && sides.problems.is_empty(),
        "{:?} {:?}",
        a.problems,
        sides.problems
    );
    assert_eq!(a.brep.faces.len(), 16);
    for (x, y) in [("left", "right"), ("left", "top"), ("right", "top")] {
        assert!(close(area_of(&sides, &a, x, y), 1.0, 1e-12), "{x} {y}");
    }
    for (b, v) in [1.0, 1.0, 2.0].into_iter().enumerate() {
        assert!(close(sides.body_volume[b], v, 1e-12));
    }
}

/// Invariant (MD-06): the room that bodies close between them is found as
/// a space with its volume and the bodies round it: six plates round a
/// unit cube give one space of volume 1 with all six round it, and the
/// outside is not a space. A flood over triangle edges that takes the two
/// faces at an edge as neighbours without sorting them by angle joins the
/// room with a plate or with the outside (four faces meet at every edge
/// of the room).
#[test]
fn plates_round_a_room_close_a_space() {
    let mut model = empty();
    block(&mut model, "floor", [0.0, 0.0, 0.0], [3.0, 3.0, 1.0]);
    block(&mut model, "lid", [0.0, 0.0, 2.0], [3.0, 3.0, 3.0]);
    block(&mut model, "west", [0.0, 0.0, 1.0], [1.0, 3.0, 2.0]);
    block(&mut model, "east", [2.0, 0.0, 1.0], [3.0, 3.0, 2.0]);
    block(&mut model, "south", [1.0, 0.0, 1.0], [2.0, 1.0, 2.0]);
    block(&mut model, "north", [1.0, 2.0, 1.0], [2.0, 3.0, 2.0]);
    let (a, _, sides) = joined(&model, Preset::Coarse);
    assert!(
        a.problems.is_empty() && sides.problems.is_empty(),
        "{:?} {:?}",
        a.problems,
        sides.problems
    );
    assert_eq!(sides.spaces.len(), 1);
    let room = &sides.spaces[0];
    assert!(close(room.volume, 1.0, 1e-12), "{}", room.volume);
    assert_eq!(room.bodies, vec![0, 1, 2, 3, 4, 5]);
    assert!(room.caps.is_empty());
    assert_eq!(room.faces.len(), 6);
    let total: f64 = sides.body_volume.iter().sum();
    assert!(close(total, 26.0, 1e-12));
    // floor and lid touch all four walls, the walls each other at the ends
    assert_eq!(sides.contacts.len(), 12);
    assert!(close(area_of(&sides, &a, "floor", "west"), 3.0, 1e-12));
    assert!(close(area_of(&sides, &a, "south", "west"), 1.0, 1e-12));
}

/// Invariant (MD-06): a body that touches nothing is in the room it lies
/// in. Six plates close a room of 3 x 3 x 3 with a block of 1 in its
/// middle, and another block lies far outside: the room has the volume 26
/// and the block in it among its bodies, the faces of that block look at
/// the room, and the block outside looks at the surroundings. A search
/// that goes only from face to face over shared edges takes the room round
/// the floating block for the surroundings: the block is then cut out of
/// no space, and a mesh of the room runs through it.
#[test]
fn a_block_that_floats_in_a_room_is_in_its_space() {
    let mut model = empty();
    block(&mut model, "floor", [0.0, 0.0, 0.0], [5.0, 5.0, 1.0]);
    block(&mut model, "lid", [0.0, 0.0, 4.0], [5.0, 5.0, 5.0]);
    block(&mut model, "west", [0.0, 0.0, 1.0], [1.0, 5.0, 4.0]);
    block(&mut model, "east", [4.0, 0.0, 1.0], [5.0, 5.0, 4.0]);
    block(&mut model, "south", [1.0, 0.0, 1.0], [4.0, 1.0, 4.0]);
    block(&mut model, "north", [1.0, 4.0, 1.0], [4.0, 5.0, 4.0]);
    block(&mut model, "float", [2.0, 2.0, 2.0], [3.0, 3.0, 3.0]);
    block(&mut model, "far", [8.0, 2.0, 2.0], [9.0, 3.0, 3.0]);
    let (a, _, sides) = joined(&model, Preset::Coarse);
    assert!(
        a.problems.is_empty() && sides.problems.is_empty(),
        "{:?} {:?}",
        a.problems,
        sides.problems
    );
    assert_eq!(sides.spaces.len(), 1);
    let room = &sides.spaces[0];
    assert!(close(room.volume, 26.0, 1e-12), "{}", room.volume);
    assert_eq!(room.bodies, vec![0, 1, 2, 3, 4, 5, 6]);
    assert_eq!(room.faces.len(), 12);
    for (f, face) in a.brep.faces.iter().enumerate() {
        match face.body {
            6 => assert_eq!(sides.of_face[f], [Side::Body(6), Side::Space(0)]),
            7 => assert_eq!(sides.of_face[f], [Side::Body(7), Side::Outside]),
            _ => {}
        }
    }
}

/// Invariant (MD-10): bodies that run into each other are named and not
/// joined silently. Two blocks that overlap by half have four pairs of
/// faces on each other that look the same way; the report names both. A
/// join that takes any two faces on each other for a contact makes four
/// contacts of them.
#[test]
fn bodies_that_run_into_each_other_are_named() {
    let mut model = empty();
    block(&mut model, "one", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    block(&mut model, "two", [0.5, 0.0, 0.0], [1.5, 1.0, 1.0]);
    let a = assemble(&model);
    assert!(
        a.problems
            .iter()
            .any(|p| p.contains("one") && p.contains("two") && p.contains("run into")),
        "{:?}",
        a.problems
    );
}

fn fixture(path: &str) -> StepBrep {
    let file = format!("{}/../../test-fixtures/{path}", env!("CARGO_MANIFEST_DIR"));
    read_step(&std::fs::read(&file).unwrap()).unwrap()
}

/// Invariant: a model of one body comes out as it went in, triangle for
/// triangle. The join starts closed edges at a vertex of its own and
/// renumbers edges; either would change the triangles of every STEP file
/// the meshers read today.
#[test]
fn a_single_body_is_left_as_it_is() {
    for name in [
        "capsule",
        "corner_fillet",
        "perforated_tube",
        "sphere_bore",
        "torus_holes",
    ] {
        let model = fixture(&format!("step-shapes/{name}.step"));
        let a = assemble(&model);
        assert!(a.problems.is_empty(), "{name} {:?}", a.problems);
        let o = Resolution::from(Preset::Coarse)
            .options(model_size(&model))
            .unwrap();
        let (before, after) = (tessellate(&model, &[], &o), tessellate(&a.brep, &[], &o));
        // (no assert_eq: a failure would print every point)
        assert_eq!(before.points.len(), after.points.len(), "{name}");
        let moved = (0..before.points.len()).find(|&i| before.points[i] != after.points[i]);
        assert!(moved.is_none(), "{name}: point {moved:?} differs");
        assert!(
            before.triangles == after.triangles,
            "{name}: other triangles"
        );
        assert!(before.face_of == after.face_of, "{name}: other faces");
    }
}

/// Invariant (MD-10, MD-18, MD-19): the heat exchanger with its four caps
/// joins to 13 solids with 40 contacts and two closed spaces. Every tube
/// touches the two tube sheets over its whole circle (2π · 10.5 mm · 6 mm)
/// and each baffle over a whole circle or the part the baffle's cut
/// leaves; the tube sheets touch the housing over 2π · 45 mm · 6 mm; the
/// water space is closed by the caps `water_inlet` and `water_outlet` and
/// does not touch the baffles, the air space by `air_inlet` and
/// `air_outlet` and touches all 13 solids. The tubes and holes are
/// cylinders with seams at other angles than the plates', so edges cross
/// on cylinders here, which the blocks above do not have. A join that
/// misses one contact leaves a tube open to a plate: its body is reported
/// as not closed, or the two spaces are one.
#[test]
fn the_heat_exchanger_joins_to_two_closed_spaces() {
    let model = fixture("heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step");
    let (a, _, sides) = joined(&model, Preset::Fine);
    assert!(
        a.problems.is_empty() && sides.problems.is_empty(),
        "{:?} {:?}",
        a.problems,
        sides.problems
    );
    let solids = a.brep.bodies.iter().filter(|b| b.solid).count();
    assert_eq!(solids, 13);
    assert_eq!(sides.contacts.len(), 40);
    let whole = 2.0 * std::f64::consts::PI * 10.5e-3 * 6e-3;
    let tubes: Vec<&str> = a
        .brep
        .bodies
        .iter()
        .filter(|b| b.name.starts_with("tube_") && !b.name.starts_with("tube_sheet"))
        .map(|b| b.name.as_str())
        .collect();
    assert_eq!(tubes.len(), 7);
    for tube in &tubes {
        for sheet in ["tube_sheet_inlet", "tube_sheet_outlet"] {
            assert!(
                close(area_of(&sides, &a, tube, sheet), whole, 2e-3),
                "{tube} {sheet}"
            );
        }
        for baffle in ["baffle_1", "baffle_2", "baffle_3"] {
            let area = area_of(&sides, &a, tube, baffle);
            assert!(
                area > 0.25 * whole && area < 1.002 * whole,
                "{tube} {baffle} {area}"
            );
        }
    }
    let rim = 2.0 * std::f64::consts::PI * 45e-3 * 6e-3;
    for sheet in ["tube_sheet_inlet", "tube_sheet_outlet"] {
        assert!(
            close(area_of(&sides, &a, "housing", sheet), rim, 2e-3),
            "{sheet}"
        );
    }
    // the volumes of the bodies are those of each body alone
    let o = Resolution::from(Preset::Fine)
        .options(model_size(&model))
        .unwrap();
    for (b, body) in model.bodies.iter().enumerate().filter(|(_, b)| b.solid) {
        let alone = tessellate(&model, &body.faces, &o);
        let volume: f64 = alone
            .triangles
            .iter()
            .map(|t| {
                let [p, q, r] = t.map(|i| alone.points[i]);
                p.dot(q.cross(r)) / 6.0
            })
            .sum();
        assert!(
            close(sides.body_volume[b], volume, 2e-3),
            "{} {} {volume}",
            body.name,
            sides.body_volume[b]
        );
    }
    assert_eq!(sides.spaces.len(), 2);
    let caps = |s: usize| -> Vec<&str> {
        sides.spaces[s]
            .caps
            .iter()
            .map(|&b| a.brep.bodies[b].name.as_str())
            .collect()
    };
    let water = (0..2)
        .find(|&s| caps(s) == ["water_inlet", "water_outlet"])
        .unwrap();
    let air = 1 - water;
    let mut air_caps = caps(air);
    air_caps.sort_unstable();
    assert_eq!(air_caps, ["air_inlet", "air_outlet"]);
    assert_eq!(sides.spaces[air].bodies.len(), 13);
    assert_eq!(sides.spaces[water].bodies.len(), 10);
    // seven tubes of radius 7.5 mm and 300 mm are a part of the water
    let bores = 7.0 * std::f64::consts::PI * 7.5e-3 * 7.5e-3 * 0.3;
    assert!(sides.spaces[water].volume > bores);
    // the outside sees the housing and the caps only
    for (f, s) in sides.of_face.iter().enumerate() {
        if s.contains(&Side::Outside) {
            let name = a.brep.bodies[a.brep.faces[f].body].name.as_str();
            assert!(
                name == "housing" || !a.brep.bodies[a.brep.faces[f].body].solid,
                "{name}"
            );
        }
    }
}

/// Invariant: the join is the same in every run (the meshes of a file are
/// compared number by number between programs).
#[test]
fn the_join_is_the_same_in_every_run() {
    let model = fixture("heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step");
    let (a, b) = (assemble(&model), assemble(&model));
    assert!(a.brep == b.brep && a.front == b.front && a.source == b.source);
}

/// The round assemblies of `test-fixtures/step-assemblies` (written by a
/// CAD kernel, `make.py` there), each with what its join must find:
/// contacts (two bodies, area in mm²) and fluids (volume in mm³).
type Round = (
    &'static str,
    &'static [(&'static str, &'static str, f64)],
    &'static [f64],
);

const PI: f64 = std::f64::consts::PI;

fn round_assemblies() -> Vec<Round> {
    vec![
        // the whole bore of the sleeve: 2 π 6 × 40
        ("shaft_in_sleeve", &[("sleeve", "shaft", 480.0 * PI)], &[]),
        // a band of the shaft's cylinder: 2 π 6 × 16
        ("collar_on_shaft", &[("shaft", "collar", 192.0 * PI)], &[]),
        // two flat faces 20 × 20 that meet in an edge
        ("l_bracket", &[("bracket", "block", 800.0)], &[]),
        // one solid and two caps: a fluid, no contact
        ("pipe", &[], &[3840.0 * PI]),
        // a ring between the pipes, π (10² − 8²)
        (
            "two_pipes",
            &[("pipe_a", "pipe_b", 36.0 * PI)],
            &[3840.0 * PI],
        ),
        (
            "tube_in_block",
            &[("block", "tube", 1000.0 * PI)],
            &[3200.0 * PI],
        ),
        // the wall of the plate's hole: 2 π 8 × 4
        (
            "tube_through_plate",
            &[("plate", "tube", 64.0 * PI)],
            &[1960.0 * PI],
        ),
        (
            "two_tubes_in_block",
            &[
                ("block", "tube_hot", 640.0 * PI),
                ("block", "tube_cold", 640.0 * PI),
            ],
            &[1440.0 * PI, 1440.0 * PI],
        ),
    ]
}

/// Invariant (MD-10, MD-21): bodies a CAD kernel wrote join on cylinders
/// as on planes. A shaft in its sleeve, a collar round the middle of a
/// shaft (the rims of the contact lie inside the shaft's face), a block in
/// the corner of a bracket (a contact on two planes), pipes end to end,
/// tubes in the bores of a block and a tube through a plate: every pair
/// that touches is one contact with the area of the shared face, the
/// closed bores between caps are the fluids with their volumes, and no
/// problem is listed. Curved faces are cut into triangles, so areas hold
/// to 0.5 % and volumes to 1 % (a bore of radius 6 is a polygon of about
/// 35 sides at the normal resolution). Breaks when the faces of two bodies on the same
/// cylinder are not overlaid (no contact, or a contact of the wrong
/// area), when a seam of the kernel's cylinder faces is taken as a rim,
/// or when a cap closes no space; the box fixtures have only planes.
#[test]
fn round_bodies_of_a_cad_kernel_join_on_their_cylinders() {
    check_round(round_assemblies());
}

/// The cap a bore of radius 3 cuts from a ball of radius 8 (mm²).
fn bore_cap() -> f64 {
    2.0 * PI * 8.0 * (8.0 - 55f64.sqrt())
}

fn ball_assemblies() -> Vec<Round> {
    // a ball of radius 8: its surface 256 π, its volume 2144.660585
    vec![
        // half the ball: 2 π 8²
        ("ball_in_socket", &[("block", "ball", 128.0 * PI)], &[]),
        // two caps 6 high: 2 π 8 × 6 each; the blocks do not touch
        (
            "ball_between_sockets",
            &[("low", "ball", 96.0 * PI), ("high", "ball", 96.0 * PI)],
            &[],
        ),
        // the hole's wall 2 π 5 × 10 and its round bottom 2 π 5²
        ("round_pin_in_hole", &[("block", "pin", 150.0 * PI)], &[]),
    ]
}

/// Invariant (MD-10, MD-21): bodies join on a sphere as on a cylinder,
/// also where the faces of the bodies cover the sphere all round. A ball
/// half in a socket (the ball is a face without an edge), a ball between
/// two sockets (two contacts on one sphere, a bare band between them)
/// and a pin with a round end in a hole with a round bottom (the contact
/// runs from a cylinder on to half a sphere): every contact has the area
/// of the shared part of the sphere, and no problem is listed. A sphere
/// has no map to the plane that holds all of it; the map leaves out one
/// point, and the faces that hold that point cover the map's outside.
/// Breaks when the outside of the map is taken as bare (the ball in its
/// socket then touched the block over the whole sphere, 804 mm² instead
/// of 402 mm², and the block was reported as not closed), or when a
/// sphere that is covered all round is given up; the files above have
/// no sphere.
#[test]
fn bodies_of_a_cad_kernel_join_on_spheres() {
    check_round(ball_assemblies());
}

/// Invariant (MD-10, MD-19): a ball valve joins, open and shut. Open,
/// body and ball touch on the whole sphere less the two ends of the bore
/// and the water is one space through both; shut, they touch on the
/// sphere less four such caps, the water is two spaces that end at the
/// ball, and the bore of the ball is a closed space between ball and
/// body. The bore of the open ball cuts the seam of its sphere, which
/// then ends at the two poles inside the face. Breaks when a seam that
/// runs out to a pole and back is read as the rim of the face (the face
/// then held no point but its seam, and the join took the covered top of
/// the ball for bare), or when the two bodies' faces on one sphere, which
/// cover it all, are not laid over each other; the ball in its socket has
/// no seam inside a face and no fluid.
#[test]
fn a_ball_valve_joins_open_and_shut() {
    let all = 256.0 * PI;
    let water = 848.230016;
    let bore = 2144.660585 - 1708.569473;
    let open = [("body", "ball", all - 2.0 * bore_cap())];
    check_joined("ball_valve", &open, &[water]);
    let shut = [("body", "ball", all - 4.0 * bore_cap())];
    let half = 412.138909 / 2.0;
    check_joined("ball_valve_closed", &shut, &[half, half, bore]);
}

/// Invariant: the inside test of a trimmed sphere face holds for a face
/// whose seam ends at the poles inside it: the ball of the valve (a
/// sphere with a bore along x, written by the CAD kernel with its seam
/// from each pole to the rim of the bore) holds a point of its upper half
/// and does not hold the middle of the bore's end, which lies 3.06 mm
/// from its rim. The highest point of the face's loop is the tip of the
/// seam, where the loop turns back on itself and has no direction; read
/// there, the face was taken to lie outside its loop (the upper half 6
/// mm from the face, the wall point of a mesh on it moved to the seam).
/// The join test above fails with it, but only through the map of the
/// sphere; this one names the cause.
#[test]
fn a_sphere_face_whose_seam_ends_at_its_poles_holds_them() {
    let model = fixture("step-assemblies/ball_valve.step");
    let ball = model.body("ball").unwrap();
    let face = (model.faces.iter())
        .find(|f| f.body == ball && f.surface.kind() == "sphere")
        .unwrap();
    let (trimmed, why) = model.trimmed(face);
    assert!(why.is_none(), "{why:?}");
    let away = |x: f64, y: f64, z: f64| {
        let p = mesh_step::Vec3::new(x, y, z) * 0.008;
        (trimmed.closest(p).unwrap().point - p).length()
    };
    for (x, y, z) in [
        (0.0, 0.6, 0.8),
        (0.0, 0.6, -0.8),
        (0.0, 1.0, 0.0),
        (0.1, 0.1, 0.99),
    ] {
        let n = f64::sqrt(x * x + y * y + z * z);
        assert!(away(x / n, y / n, z / n) < 1e-9, "{x} {y} {z}");
    }
    for x in [1.0, -1.0] {
        let d = away(x, 0.0, 0.0);
        assert!(close(d, 3.0563e-3, 1e-3), "{d}");
    }
}

fn check_round(list: Vec<Round>) {
    for (name, contacts, fluids) in list {
        check_joined(name, contacts, fluids);
    }
}

/// The assembly `name` joins without a problem to the contacts `contacts`
/// (two bodies and their area, mm²) and the fluids `fluids` (mm³).
fn check_joined(name: &str, contacts: &[(&str, &str, f64)], fluids: &[f64]) {
    {
        let data = std::fs::read(format!(
            "{}/../../test-fixtures/step-assemblies/{name}.step",
            env!("CARGO_MANIFEST_DIR")
        ))
        .unwrap();
        let model = read_step(&data).unwrap();
        let (a, _, sides) = joined(&model, Preset::Normal);
        assert!(
            a.problems.is_empty() && sides.problems.is_empty(),
            "{name}: {:?} {:?}",
            a.problems,
            sides.problems
        );
        assert_eq!(sides.contacts.len(), contacts.len(), "{name}");
        for (x, y, area) in contacts {
            // the files are in millimetres, the join answers in metres
            let found = 1e6 * area_of(&sides, &a, x, y);
            assert!(
                close(found, *area, 5e-3),
                "{name} {x}|{y}: {found}, not {area}"
            );
        }
        let mut found: Vec<f64> = sides.spaces.iter().map(|s| 1e9 * s.volume).collect();
        found.sort_by(f64::total_cmp);
        let mut wanted = fluids.to_vec();
        wanted.sort_by(f64::total_cmp);
        assert_eq!(found.len(), wanted.len(), "{name}: {found:?}");
        for (f, w) in found.iter().zip(&wanted) {
            assert!(close(*f, *w, 1e-2), "{name}: {found:?}, not {wanted:?}");
        }
    }
}
