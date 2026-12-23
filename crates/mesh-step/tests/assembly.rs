//! Bodies joined where they touch ([`mesh_step::assembly`], MD-10,
//! MD-21): blocks built here, whose contacts are known exactly, and the
//! heat exchanger of the fixtures.

use std::collections::HashMap;

use mesh_step::Vec3;
use mesh_step::assembly::{Assembly, Side, Sides, assemble};
use mesh_step::cad::{CadSurface, Frame, NurbsCurve};
use mesh_step::resolution::{Preset, Resolution, model_size};
use mesh_step::step::{StepBody, StepBrep, StepEdge, StepFace, read_step};
use mesh_step::tessellate::{Tessellation, tessellate};

fn line(a: Vec3, b: Vec3) -> NurbsCurve {
    NurbsCurve::new(1, vec![a, b], vec![1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]).unwrap()
}

fn empty() -> StepBrep {
    StepBrep {
        unit: "METRE".into(),
        to_metre: 1.0,
        ..StepBrep::default()
    }
}

/// Add the block from `min` to `max` as a solid of its own: six plane
/// faces, twelve straight edges. Every plane has its normal along +x, +y
/// or +z, so the three low faces are of the other sense, as in CAD files.
fn block(brep: &mut StepBrep, name: &str, min: [f64; 3], max: [f64; 3]) {
    let body = brep.bodies.len();
    let corner = |i: usize| {
        let c = |k: usize| if i >> k & 1 == 0 { min[k] } else { max[k] };
        Vec3::new(c(0), c(1), c(2))
    };
    let mut edge: HashMap<(usize, usize), usize> = HashMap::new();
    for a in 0..8usize {
        for bit in [1usize, 2, 4] {
            if a & bit == 0 {
                edge.insert((a, a | bit), brep.edges.len());
                brep.edges.push(StepEdge {
                    curve: line(corner(a), corner(a | bit)),
                    ends: [corner(a), corner(a | bit)],
                    faces: Vec::new(),
                });
            }
        }
    }
    let unit = |k: usize| Vec3::new(f64::from(k == 0), f64::from(k == 1), f64::from(k == 2));
    let mut faces = Vec::new();
    for k in 0..3usize {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        for high in [false, true] {
            let at = |x: usize, y: usize| (usize::from(high) << k) | (x << i) | (y << j);
            // counter-clockwise seen from +k; the low face is seen from −k
            let mut ring = [at(0, 0), at(1, 0), at(1, 1), at(0, 1)];
            if !high {
                ring.reverse();
            }
            let runs: Vec<(usize, bool)> = (0..4)
                .map(|n| {
                    let (c, d) = (ring[n], ring[(n + 1) % 4]);
                    (edge[&(c.min(d), c.max(d))], c < d)
                })
                .collect();
            let number = brep.faces.len();
            for &(e, _) in &runs {
                brep.edges[e].faces.push(number);
            }
            faces.push(number);
            brep.faces.push(StepFace {
                name: String::new(),
                body,
                surface: CadSurface::Plane {
                    frame: Frame::from_axes(corner(ring[0]), unit(k), unit(i)).unwrap(),
                },
                same_sense: high,
                edges: runs.iter().map(|r| r.0).collect(),
                loops: vec![runs],
                color: None,
            });
        }
    }
    brep.bodies.push(StepBody {
        name: name.into(),
        part: name.into(),
        solid: true,
        faces: faces.clone(),
        shells: vec![faces],
        color: None,
        material: None,
        hidden: false,
    });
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
