//! One surface mesh for the bodies of an assembly
//! ([`mesh_algorithms::assembly_wall`], MD-10, MD-21): blocks built here,
//! whose faces, contacts and volumes are known exactly.

use mesh_algorithms::assembly_wall::{AssemblyWall, assembly_wall};
use mesh_algorithms::remesh::RemeshOptions;
use mesh_step::assembly::{Side, assemble};
use mesh_step::resolution::{Preset, Resolution, model_size};
use mesh_step::solids::block;
use mesh_step::step::{StepBrep, read_step};

fn empty() -> StepBrep {
    StepBrep {
        unit: "METRE".into(),
        to_metre: 1.0,
        ..StepBrep::default()
    }
}

fn meshed(model: &StepBrep, h: f64) -> AssemblyWall {
    let joined = assemble(model);
    let tess = Resolution::from(Preset::Normal)
        .options(model_size(&joined.brep))
        .unwrap();
    let opts = RemeshOptions {
        tolerance: 0.05 * h,
        min_size: 0.25 * h,
        max_size: h,
        ..RemeshOptions::default()
    };
    assembly_wall(&joined, &tess, opts).unwrap()
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs()
}

fn area(wall: &AssemblyWall, behind: Side, front: Side) -> f64 {
    wall.classes
        .iter()
        .filter(|c| {
            (c.behind == behind && c.front == front) || (c.behind == front && c.front == behind)
        })
        .map(|c| c.area)
        .sum()
}

/// What every mesh of an assembly must be: no open edge, no triangle
/// twice, the surface of every body and space closed with its normals out.
fn sound(wall: &AssemblyWall) {
    let check = wall.check();
    assert_eq!(check.open_edges, 0);
    assert_eq!(check.double_triangles, 0);
    assert!(
        check.unclosed.iter().all(|&n| n == 0),
        "{:?}",
        check.unclosed
    );
    // a solid has its volume inside; a cap (a surface body) has none
    for (v, exact) in check.body_volume.iter().zip(&wall.sides.body_volume) {
        assert!((*v > 0.0) == (*exact > 0.0), "{v} for {exact}");
    }
}

// Invariant: a face two bodies share is meshed once, and the lines where
// the shared face meets the free faces of both bodies (three sheets at an
// edge) are remeshed along their length with all three. Broken by a
// remesh that leaves such edges as they are (the 1 m start edges stay) or
// splits them on one sheet only (open edges). No other test meshes a
// complex.
#[test]
fn two_blocks_side_by_side_share_the_triangles_of_their_contact() {
    let mut m = empty();
    block(&mut m, "a", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    block(&mut m, "b", [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]);
    let wall = meshed(&m, 0.1);
    sound(&wall);
    let check = wall.check();
    // the four sides of the contact square, in pieces of about 0.1
    assert!(
        (30..=60).contains(&check.shared_edges),
        "{}",
        check.shared_edges
    );
    assert!(wall.stats.max_edge < 0.2, "{}", wall.stats.max_edge);
    assert!(close(area(&wall, Side::Body(0), Side::Body(1)), 1.0, 1e-9));
    assert!(close(area(&wall, Side::Body(0), Side::Outside), 5.0, 1e-9));
    assert!(close(check.body_volume[0], 1.0, 1e-9));
    assert!(close(check.body_volume[1], 1.0, 1e-9));
    // the contact's triangles are in both bodies' surfaces, turned over
    let (a, b) = (
        wall.surface_of(Side::Body(0)),
        wall.surface_of(Side::Body(1)),
    );
    let shared: Vec<_> = a
        .iter()
        .filter_map(|&(t, n)| b.iter().find(|&&(_, m)| m == n).map(|&(u, _)| (t, u)))
        .collect();
    assert!(shared.len() > 100, "{}", shared.len());
    assert!(shared.iter().all(|&(t, u)| t == [u[0], u[2], u[1]]));
}

// Invariant: a contact that covers part of a face only (a small block on
// a large one) leaves the rest of that face to the outside, and the rim
// of the contact is a line of three sheets inside a flat face. Broken by
// a remesh that lets a triangle cross the rim (the contact's area is no
// longer 0.25) or moves the rim's corners. The first test has no rim
// inside a face.
#[test]
fn a_block_on_a_larger_one_keeps_the_rim_of_its_footprint() {
    let mut m = empty();
    block(&mut m, "base", [0.0, 0.0, 0.0], [2.0, 2.0, 1.0]);
    block(&mut m, "post", [0.75, 0.75, 1.0], [1.25, 1.25, 2.0]);
    let wall = meshed(&m, 0.1);
    sound(&wall);
    let check = wall.check();
    assert!(close(area(&wall, Side::Body(0), Side::Body(1)), 0.25, 1e-9));
    assert!(close(
        area(&wall, Side::Body(0), Side::Outside),
        16.0 - 0.25,
        1e-9
    ));
    assert!(close(check.body_volume[0], 4.0, 1e-9));
    assert!(close(check.body_volume[1], 0.25, 1e-9));
}

// Invariant: plates round a room give the room's own closed surface from
// the same triangles, and the lines where two contacts and a free face
// meet (four sheets at an edge) stay shared. Broken by a collapse that
// puts a facet of one sheet onto a facet of another, or a link test that
// counts two sheets only. The other tests have no space and at most three
// sheets at an edge.
#[test]
fn plates_round_a_room_give_the_surface_of_the_room() {
    let mut m = empty();
    let t = 0.2;
    block(&mut m, "floor", [0.0, 0.0, -t], [1.0, 1.0, 0.0]);
    block(&mut m, "roof", [0.0, 0.0, 1.0], [1.0, 1.0, 1.0 + t]);
    block(&mut m, "west", [-t, 0.0, -t], [0.0, 1.0, 1.0 + t]);
    block(&mut m, "east", [1.0, 0.0, -t], [1.0 + t, 1.0, 1.0 + t]);
    block(&mut m, "south", [-t, -t, -t], [1.0 + t, 0.0, 1.0 + t]);
    block(&mut m, "north", [-t, 1.0, -t], [1.0 + t, 1.0 + t, 1.0 + t]);
    let wall = meshed(&m, 0.1);
    sound(&wall);
    let check = wall.check();
    assert_eq!(check.space_volume.len(), 1);
    assert!(
        close(check.space_volume[0], 1.0, 1e-9),
        "{}",
        check.space_volume[0]
    );
    let wet: f64 = (0..6)
        .map(|b| area(&wall, Side::Body(b), Side::Space(0)))
        .sum();
    assert!(close(wet, 6.0, 1e-9), "{wet}");
    let all: f64 = check.body_volume.iter().sum();
    assert!(close(all + check.space_volume[0], 1.4f64.powi(3), 1e-9));
}

// Invariant: the mesh is the same in every run (a requirement of every
// mesher here: the same input gives the same file). Broken by walking a
// hash map of edges in its own order when the shared lines are found.
#[test]
fn the_mesh_is_the_same_in_every_run() {
    let mut m = empty();
    block(&mut m, "a", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    block(&mut m, "b", [1.0, 0.25, 0.25], [2.0, 0.75, 0.75]);
    let (x, y) = (meshed(&m, 0.15), meshed(&m, 0.15));
    assert_eq!(x.triangles.len(), y.triangles.len());
    assert!(x.triangles == y.triangles && x.vertices == y.vertices && x.class == y.class);
}

// Invariant: on the heat exchanger (13 solids, 40 contacts on planes and
// cylinders, two fluids closed by caps) the one mesh is closed for every
// solid and for both fluids, lies on the CAD faces, and keeps the volumes.
// Broken by anything the blocks do not have: a contact on a cylinder (a
// tube in its hole) meshed apart on its two sides, a closest point taken
// from the wrong sheet at a line where sheets meet, the rim of a 6 mm
// plate cut to a wedge because its faces are narrower than a cell (then
// the plates lose volume and the mesh leaves the faces by 2 mm).
#[test]
fn the_heat_exchanger_is_closed_for_every_solid_and_both_fluids() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step"
    );
    let model = read_step(&std::fs::read(path).unwrap()).unwrap();
    let h = 0.02 * model_size(&model);
    let wall = meshed(&model, h);
    sound(&wall);
    let check = wall.check();
    let solids = wall.sides.body_volume.iter().filter(|&&v| v > 0.0).count();
    assert_eq!((solids, check.space_volume.len()), (13, 2));
    for (b, &exact) in wall.sides.body_volume.iter().enumerate() {
        if exact > 0.0 {
            let v = check.body_volume[b];
            assert!(close(v, exact, 0.03), "body {b}: {v} for {exact}");
        }
    }
    for (s, space) in wall.sides.spaces.iter().enumerate() {
        let v = check.space_volume[s];
        assert!(close(v, space.volume, 0.01), "space {s}: {v}");
    }
    // 40 contacts, each a class of its own, with the area of the join
    let contacts: Vec<_> = wall
        .classes
        .iter()
        .filter(|c| matches!((c.behind, c.front), (Side::Body(_), Side::Body(_))))
        .collect();
    assert_eq!(contacts.len(), 40);
    for c in &contacts {
        let (Side::Body(a), Side::Body(b)) = (c.behind, c.front) else {
            continue;
        };
        let exact = wall
            .sides
            .contacts
            .iter()
            .find(|k| k.bodies == [a.min(b), a.max(b)])
            .map_or(0.0, |k| k.area);
        assert!(
            close(c.area, exact, 0.03),
            "{a} {b}: {} for {exact}",
            c.area
        );
    }
    // on the faces: the chord tolerance, and what a facet may sag before
    // its longest edge is split
    assert!(
        wall.stats.max_deviation < 0.1 * h,
        "{}",
        wall.stats.max_deviation
    );
    assert!(wall.stats.min_edge > 0.05 * h, "{}", wall.stats.min_edge);
}
