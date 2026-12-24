//! Graded structures (PS-07, PS-10, PS-23, PS-24, PS-27, PS-56) against
//! numbers known in closed form: where a wall stands, how thick it is, and
//! what a report says of a grading that cannot be made.

use std::f64::consts::TAU;
use std::sync::Arc;

use mesh_porous::cell::{extract, sample};
use mesh_porous::phase::How;
use mesh_porous::{
    Body, BodyRequest, CellRequest, GradeChange, Grid, Housed, Lattice, Region, Shell, Structure,
    Zone, check, fused_body, parse, read, unit_cell, write,
};

type P = [f64; 3];

fn file(generator: &str, more: &str) -> String {
    format!(
        "format = \"koflcraft.porous\"\nformat_version = \"1.2\"\n[[zone]]\nname = \"core\"\n[zone.generator]\n{generator}\n{more}"
    )
}

fn zone(generator: &str, more: &str) -> Zone {
    let text = file(generator, more);
    let s = read(&text).unwrap_or_else(|e| panic!("{e:?}\n{text}"));
    s.zones[0].clone()
}

const COMB: &str = "family = \"honeycomb\"\nshape = \"square\"\npitch = 2.0\nwall = 0.2";
const GYROID: &str = "family = \"tpms\"\ntype = \"gyroid\"\nform = \"sheet\"\ncell = 4\nwall = 0.3";

/// Where the field changes sign between `a` (in the wall) and `b`.
fn face(l: &Lattice, a: P, b: P) -> P {
    let at = |t: f64| [0, 1, 2].map(|k| a[k] + t * (b[k] - a[k]));
    assert!(
        l.solid(a, None) < 0.0 && l.solid(b, None) > 0.0,
        "{a:?} {b:?}"
    );
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if l.solid(at(m), None) < 0.0 {
            lo = m;
        } else {
            hi = m;
        }
    }
    at(lo)
}

/// The mean wall of the solid in a box (its volume over the area of the
/// middle surface), and the mean of the wall asked for there.
fn mean_wall(l: &Lattice, region: Region, step: f64) -> (f64, f64) {
    let cubes = [0, 1, 2].map(|k| ((region.hi[k] - region.lo[k]) / step).round() as usize);
    let grid = Grid {
        lo: region.lo,
        hi: region.hi,
        cubes,
    };
    let solid = extract(&grid, &sample(&grid, &|q| l.solid(q, None)), true);
    assert_eq!(solid.open_edges(), 0);
    let middle = extract(&grid, &sample(&grid, &|q| l.walls(q, None).side), false);
    let own = l.wall().unwrap();
    (
        solid.volume() / middle.wall_area(),
        own + middle.wall_mean(&|q| l.grown(q, None)),
    )
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} is not {b} within {tol}");
}

/// Invariant: the web between two honeycomb channels is as thick as the
/// profile says, half from each channel's own cell, and its faces are
/// flat over the channel, so a graded monolith can still be swept. A wall
/// taken at the point instead of the cell's middle bends the faces; a
/// factor put on the half wall twice doubles them.
#[test]
fn a_honeycombs_webs_follow_the_profile_and_stay_flat() {
    let z = zone(
        COMB,
        "[zone.grade.thickness]\nx = { kind = \"linear\", over = [0, 20], from = 1, to = 3 }\n\
         y = { kind = \"smooth\", over = [0, 10], from = 1, to = 1.5 }",
    );
    let l = Lattice::piece(&z, [10, 5, 1], None).unwrap();
    let wall = |i: f64, j: f64| {
        let t: f64 = 2.0 * j / 10.0;
        0.2 * (1.0 + 2.0 * i * 2.0 / 20.0) * (1.0 + 0.5 * t * t * (3.0 - 2.0 * t))
    };
    for (i, j) in [(1.0, 0.0), (4.0, 2.0), (8.0, 4.0)] {
        // Channels stand round (2 i, 2 j); the web is half way.
        let web = 2.0 * i + 1.0;
        for off in [-0.5, 0.0, 0.45] {
            let y = 2.0 * j + off;
            let left = face(&l, [web, y, 0.3], [web - 1.0, y, 0.3])[0];
            let right = face(&l, [web, y, 0.3], [web + 1.0, y, 0.3])[0];
            near(web - left, 0.5 * wall(i, j), 1e-9);
            near(right - web, 0.5 * wall(i + 1.0, j), 1e-9);
        }
    }
}

/// Invariant: cells whose size changes along their own axis have their
/// webs where the integral of 1 / L says, every web as thick as ever, and
/// the other axis is left alone. The size 2 (1 + x / 20) puts web i at
/// 20 (exp((i + 1/2) / 10) - 1).
#[test]
fn a_honeycombs_cells_follow_their_size() {
    let z = zone(
        COMB,
        "[zone.grade.cell]\nx = { kind = \"linear\", over = [0, 20], from = 1, to = 2 }",
    );
    let l = Lattice::piece(&z, [10, 3, 1], None).unwrap();
    for i in 0..6 {
        let web = 20.0 * ((f64::from(i) + 0.5) / 10.0).exp_m1();
        let left = face(&l, [web, 0.2, 0.0], [web - 0.6, 0.2, 0.0])[0];
        let right = face(&l, [web, 0.2, 0.0], [web + 0.6, 0.2, 0.0])[0];
        near(0.5 * (left + right), web, 0.004);
        near(right - left, 0.2, 0.002);
        let up = face(&l, [web + 0.9, 1.0, 0.0], [web + 0.9, 1.9, 0.0])[1];
        near(up, 1.1, 1e-3);
    }
    let r = l.report.as_ref().unwrap();
    assert!(r.problems.is_empty(), "{r:?}");
    let x = r.cell_x.unwrap();
    near(x.min.value, 2.0, 0.05);
    near(x.max.value, 4.0, 0.05);
    assert!(x.min.at[0] < 1.0 && x.max.at[0] > 19.0);
    assert!(r.farthest_from_asked.is_none());
}

/// Invariant: a sheet keeps its wall where the cells change size, by
/// profile or by a solved size field, where they go round an axis, and
/// where one type turns into another; a graded wall has the mean asked
/// for. The gradient without the change of the phases (or of the blend's
/// weight) misses these by the change of size.
#[test]
fn walls_keep_their_thickness_through_every_grading() {
    let smooth = |a: f64, b: f64, from: f64, to: f64| {
        format!("{{ kind = \"smooth\", over = [{a}, {b}], from = {from}, to = {to} }}")
    };
    let even = mean_wall(
        &Lattice::piece(&zone(GYROID, ""), [2; 3], None).unwrap(),
        Region {
            lo: [0.0; 3],
            hi: [8.0; 3],
        },
        0.1,
    );
    // The nodal form's first-order error at this wall.
    let own = even.0 / 0.3;
    near(own, 0.96, 0.02);
    let cases = [
        format!("[zone.grade.cell]\nx = {}", smooth(0.0, 12.0, 1.0, 2.0)),
        "[zone.grade.cell]\nformula = \"1 + z / 12\"".to_string(),
        format!(
            "[zone.grade.cell]\nformula = \"1.5\"\n[zone.grade.thickness]\nz = {}",
            smooth(0.0, 12.0, 1.0, 2.0)
        ),
        format!(
            "[zone.grade.blend]\ntype = \"schwarz_p\"\nweight = {{ z = {} }}",
            smooth(2.0, 10.0, 0.0, 1.0)
        ),
        format!(
            "[zone.frame]\ncylindrical = {{ around = 18 }}\n[zone.grade.cell]\nr = {}",
            smooth(8.0, 20.0, 1.0, 1.5)
        ),
    ];
    for more in cases {
        let z = zone(GYROID, &more);
        let region = if z.around.is_some() {
            Region {
                lo: [8.0, -6.0, 0.0],
                hi: [20.0, 6.0, 12.0],
            }
        } else {
            Region {
                lo: [0.0; 3],
                hi: [12.0; 3],
            }
        };
        let l = Lattice::alone(&z, region).unwrap();
        let (got, asked) = mean_wall(&l, region, 0.12);
        let ratio = got / asked / own;
        assert!((ratio - 1.0).abs() < 0.04, "{ratio} with\n{more}");
    }
}

/// Invariant: a size field that changes across the cells is met on
/// average, and the report says where it is not and by how much: with
/// formula sizes nothing else tells the engineer that a wide part cannot
/// have what was typed.
#[test]
fn a_solved_size_field_says_what_it_reached() {
    let z = zone(GYROID, "[zone.grade.cell]\nformula = \"1 + z / 40\"");
    let region = |w: f64| Region {
        lo: [-w, -w, 0.0],
        hi: [w, w, 40.0],
    };
    let report = |w: f64| Lattice::alone(&z, region(w)).unwrap().report.unwrap();
    let slim = report(4.0);
    let z_size = slim.cell_z.unwrap();
    near(z_size.min.value, 4.0, 0.1);
    near(z_size.max.value, 8.0, 0.1);
    let x_size = slim.cell_x.unwrap();
    assert!(
        x_size.min.value < 4.4 && x_size.max.value > 7.3,
        "{x_size:?}"
    );
    let off = |r: &mesh_porous::GradeReport| {
        let m = r.farthest_from_asked.unwrap();
        (m.got / m.asked).ln().abs()
    };
    let wide = report(20.0);
    assert!(off(&slim) < 0.15 && off(&wide) > 2.0 * off(&slim));
    assert_eq!(wide.farthest_from_asked.unwrap().axis, 0);
}

/// Invariant: after a change of the wall the solved phases are the same
/// ones, not solved again, so a slider stays smooth; after a change of the
/// cells they are the new cells'. Phases kept too long draw cells that
/// were asked for before.
#[test]
fn phases_are_kept_only_while_the_cells_are() {
    let of = |wall: &str, slope: &str| {
        let more = format!("[zone.grade.cell]\nformula = \"1 - {slope}*x\"");
        zone(&GYROID.replace("wall = 0.3", wall), &more)
    };
    let grid = |l: &Lattice| match &l.phases.how {
        How::Solved(g) => g.values.clone(),
        _ => panic!("not solved"),
    };
    let first = Lattice::piece(&of("wall = 0.3", "0.02"), [2; 3], None).unwrap();
    let after = |z: &Zone, cells| Lattice::piece_after(Some(&first), z, cells, None).unwrap();
    let thicker = of("wall = 0.5", "0.02");
    let kept = after(&thicker, [2; 3]);
    assert!(Arc::ptr_eq(&grid(&kept), &grid(&first)));
    assert_eq!(kept, Lattice::piece(&thicker, [2; 3], None).unwrap());
    for (z, cells) in [(of("wall = 0.3", "0.03"), [2; 3]), (thicker, [3, 2, 2])] {
        assert_eq!(after(&z, cells), Lattice::piece(&z, cells, None).unwrap());
    }
}

/// Invariant: a whole number of cells goes round an axis without a seam:
/// a gyroid's field is the same on both sides of it, a square honeycomb
/// has as many webs as cells, evenly round, each as thick as the wall.
#[test]
fn cells_round_an_axis_close_without_a_seam() {
    let frame = "[zone.frame]\ncylindrical = { around = 24 }";
    let l = Lattice::piece(&zone(GYROID, frame), [4, 1, 1], None).unwrap();
    for i in 0..50 {
        let (r, z) = (9.0 + 0.1 * f64::from(i), 0.07 * f64::from(i));
        let (a, b) = (l.solid([-r, 1e-9, z], None), l.solid([-r, -1e-9, z], None));
        near(a, b, 1e-6);
    }
    // The cells that vanish at the axis do not make a piece's grid finer
    // than it can be.
    let request = CellRequest {
        cells: [2, 1, 1],
        resolution: 24,
        length: None,
    };
    let piece = unit_cell(&zone(GYROID, frame), mesh_porous::Units::Mm, &request).unwrap();
    assert!(piece.report.closed && piece.report.wetted_area > 0.0);
    let l = Lattice::piece(&zone(COMB, frame), [6, 1, 1], None).unwrap();
    // The middle of the ring of cells round r = 8.
    let r = 8.0;
    let at = |a: f64| [r * a.cos(), r * a.sin(), 0.4];
    for k in 0..24 {
        let web = (f64::from(k) + 0.5) * TAU / 24.0;
        let half = 0.5 * TAU / 24.0;
        let a = face(&l, at(web), at(web - half));
        let b = face(&l, at(web), at(web + half));
        near((a[0] - b[0]).hypot(a[1] - b[1]), 0.2, 0.004);
        let middle = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
        let turn = (middle[1].atan2(middle[0]) - web).rem_euclid(TAU);
        near(turn.min(TAU - turn), 0.0, 1e-6);
    }
    // In the ring's walls all is solid.
    assert!(l.solid([7.0, 0.1, 0.0], None) < 0.0 && l.solid([9.0, 0.1, 0.0], None) < 0.0);
    // The axis itself: cells narrower than their walls, said with a place.
    let r = l.report.as_ref().unwrap();
    assert!(
        r.problems.iter().any(|p| p.contains("fills the cell")),
        "{r:?}"
    );
    near(
        r.cell_y.unwrap().max.value,
        12.0 * 2.0f64.sqrt() * TAU / 24.0,
        0.2,
    );
}

/// Invariant: a blend is the first type where its weight is 0 and the
/// second where it is 1, wall for wall. Types mixed without their
/// steepness, or a weight that never reaches its ends, change the plain
/// parts of a structure that only turns somewhere else.
#[test]
fn a_blend_is_one_type_before_and_the_other_after() {
    let blend = "[zone.grade.blend]\ntype = \"schwarz_d\"\nweight = { x = { kind = \"smooth\", over = [8, 12], from = 0, to = 1 } }";
    let of = |z: &Zone| Lattice::piece(z, [5, 1, 1], None).unwrap();
    let both = of(&zone(GYROID, blend));
    let first = of(&zone(GYROID, ""));
    let second = of(&zone(&GYROID.replace("gyroid", "schwarz_d"), ""));
    for i in 0..200 {
        let t = f64::from(i);
        let q = [(0.377 * t) % 20.0, (0.713 * t) % 4.0, (1.13 * t) % 4.0];
        let v = both.solid(q, None);
        if q[0] < 7.9 {
            near(v, first.solid(q, None), 1e-9);
        } else if q[0] > 12.1 {
            near(v, second.solid(q, None), 1e-9);
        }
    }
}

/// Invariant: formulas measure in the lattice frame, and distances to
/// ports, datums and the housing are true lengths there, however the zone
/// is placed and turned. A datum left in file coordinates looks right
/// until a zone is turned.
#[test]
fn distances_are_true_in_a_turned_frame() {
    let text = "format = \"koflcraft.porous\"\nformat_version = \"1.2\"\n\
        [housing]\nfile = \"h.stl\"\nkind = \"flow\"\n\
        [[housing.port]]\nname = \"In 1\"\nat = [5, 6, 0]\nout = [0, 0, -1]\nradius = 2\n\
        [[datum]]\nname = \"spot\"\npoint = [1, 2, 3]\n\
        [[datum]]\nname = \"rod\"\naxis = { through = [4, 4, 0], along = [0, 0, 2] }\n\
        [[datum]]\nname = \"plate\"\nplane = { through = [0, 0, 9], normal = [0, 0, 3] }\n\
        [[zone]]\nname = \"core\"\n[zone.frame]\norigin = [2, 1, 1]\nalign_z = [0, 1, 0]\n\
        [zone.generator]\nfamily = \"tpms\"\ntype = \"gyroid\"\nform = \"sheet\"\ncell = 4\nwall = 0.5\n\
        [zone.grade.thickness]\ncombine = \"sum\"\nformula = \"FORMULA\"\n";
    let soup: Vec<[P; 3]> = block([10.0, 12.0, 14.0]);
    let at = |formula: &str, p: P| {
        let s = read(&text.replace("FORMULA", formula)).unwrap_or_else(|e| panic!("{e:?}"));
        let h = s.housing.clone().unwrap();
        // A disc port does not cover the box's face: only the grid is
        // needed here.
        let housing = mesh_porous::Housing {
            ports: Vec::new(),
            ..h
        };
        let shell = Shell::new(housing, Body::new(&soup, 1.0).unwrap(), Some(1e5)).unwrap();
        let l = Lattice::in_housing(&s.zones[0], &shell).unwrap();
        l.grown(s.zones[0].frame.to_local(p), Some(&shell.baked))
    };
    let p = [3.0, 7.0, 5.0];
    near(at("d_spot", p), (4.0f64 + 25.0 + 4.0).sqrt(), 1e-9);
    near(at("d_rod", p), 10.0f64.sqrt(), 1e-9);
    near(at("d_plate", p), 4.0, 1e-9);
    let out = (4.0f64 + 1.0).sqrt() - 2.0;
    near(at("d_in_1", p), out.hypot(5.0), 1e-9);
    near(at("d_housing", p), 3.0, 0.02);
    // The lattice's own z runs along the file's y.
    near(at("z", p), 6.0, 1e-9);
}

fn block(hi: P) -> Vec<[P; 3]> {
    let v = |i: usize| [0, 1, 2].map(|k| if i >> k & 1 == 1 { hi[k] } else { 0.0 });
    let faces = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let two = |f: [usize; 4]| [[f[0], f[1], f[2]], [f[0], f[2], f[3]]].map(|t| t.map(v));
    faces.into_iter().flat_map(two).collect()
}

/// Invariant (PS-27): a grading that cannot be made is said with its
/// place and never changed: a wall that vanishes leaves a hole there and
/// one that fills its cell closes the passages, as asked.
#[test]
fn what_cannot_be_made_is_said_and_not_changed() {
    let z = |more: &str| zone(GYROID, more);
    let line = |to: f64| {
        format!(
            "[zone.grade.thickness]\ncombine = \"sum\"\nx = {{ kind = \"linear\", over = [0, 20], from = 0, to = {to} }}"
        )
    };
    let l = Lattice::piece(&z(&line(-0.6)), [5, 1, 1], None).unwrap();
    let r = l.report.as_ref().unwrap();
    assert_eq!(r.problems.len(), 1, "{r:?}");
    assert!(r.problems[0].contains("the wall is gone (-0.2"), "{r:?}");
    assert!(r.problems[0].contains("near [19."), "{r:?}");
    let solid = |x: f64| {
        (0..400).any(|i| {
            let t = f64::from(i);
            l.solid([x, (0.713 * t) % 4.0, (1.13 * t) % 4.0], None) < 0.0
        })
    };
    assert!(solid(5.0) && !solid(15.0));
    let l = Lattice::piece(&z(&line(3.0)), [5, 1, 1], None).unwrap();
    let r = l.report.as_ref().unwrap();
    assert!(r.problems[0].contains("half the cell (4.0000)"), "{r:?}");
    near(r.thickness.unwrap().max.value, 3.3, 0.05);
    // A size that is no size cannot be drawn at all.
    let e = Lattice::piece(
        &z("[zone.grade.cell]\nformula = \"1 - z / 3\""),
        [1; 3],
        None,
    );
    let e = e.unwrap_err();
    assert!(e.message.contains("above zero near"), "{e}");
}

/// Invariant: a grading reads back as it was written, needs its own
/// format version, and what is wrong in it is refused with its place,
/// also what only looks harmless: a profile along an axis whose cells
/// cannot change, a distance nothing has, a factor of zero.
#[test]
fn gradings_are_read_checked_and_written() {
    let good = file(
        GYROID,
        "[zone.frame]\ncylindrical = { around = 12 }\n\
         [zone.grade.thickness]\nz = { kind = \"table\", points = [[0, 1], [5, 2], [9, 1.5]] }\n\
         r = { kind = \"power\", over = [0, 5], from = 1, to = 2, exponent = 2 }\n\
         [zone.grade.cell]\nformula = { r = \"1 + r/10\", z = \"2\" }\n\
         [zone.grade.blend]\ntype = \"iwp\"\nweight = { combine = \"sum\", x = { kind = \"constant\", value = 0.5 } }",
    );
    let f = parse(&good).unwrap();
    assert_eq!((f.version(), check(&f).is_ok()), ("1.2", true));
    assert_eq!(parse(&write(&f).unwrap()).unwrap(), f);
    // Taken away again it is a file of the first version, as before.
    let mut plain = f.clone();
    let none = GradeChange {
        thickness: Some(None),
        cell: Some(None),
        blend: Some(None),
        around: Some(None),
        datums: None,
    };
    assert!(plain.regrade(0, &none) && !plain.regrade(1, &none));
    assert_eq!(plain.format_version, "1.0");
    assert_eq!(
        (&plain.zones[0].grade, &plain.zones[0].frame),
        (&None, &None)
    );
    let old = good.replace("\"1.2\"", "\"1.1\"");
    assert_eq!(read(&old).unwrap_err()[0].place, "format_version");
    let bad = |generator: &str, more: &str, place: &str, word: &str| {
        let e = read(&file(generator, more)).expect_err(more);
        assert!(
            e.iter()
                .any(|i| i.place == place && i.message.contains(word)),
            "{more}: {e:?}"
        );
    };
    let line = "{ kind = \"linear\", over = [0, 9], from = 0, to = 1 }";
    let g = "zone[0].grade";
    let thick = format!("[zone.grade.thickness]\nx = {line}");
    bad(GYROID, &thick, &format!("{g}.thickness.x"), "above zero");
    let network = GYROID
        .replace("sheet", "network")
        .replace("\nwall = 0.3", "");
    bad(&network, &thick, &format!("{g}.thickness.combine"), "sum");
    let cell = |a: &str| format!("[zone.grade.cell]\n{a} = {line}");
    bad(
        COMB,
        &cell("z"),
        &format!("{g}.cell.z"),
        "channels run along z",
    );
    bad(
        GYROID,
        &cell("r"),
        &format!("{g}.cell.r"),
        "cylindrical frame",
    );
    bad(GYROID, &cell("x"), &format!("{g}.cell.x"), "above zero");
    let formula = |t: &str| format!("[zone.grade.thickness]\nformula = \"{t}\"");
    let at = format!("{g}.thickness.formula");
    bad(GYROID, &formula("d_housing"), &at, "needs a [housing]");
    bad(GYROID, &formula("d_wall"), &at, "unknown name d_wall");
    let points = "[zone.grade.thickness]\nx = { kind = \"table\", points = [[2, 1], [1, 2]] }";
    bad(GYROID, points, &format!("{g}.thickness.x.points"), "rise");
    let blend = format!("[zone.grade.blend]\ntype = \"iwp\"\nweight = {{ x = {line} }}");
    bad(COMB, &blend, &format!("{g}.blend"), "TPMS");
    let e = read(&file(GYROID, "[zone.grade.thickness]\nw = 1")).unwrap_err();
    assert!(e[0].message.contains('w'), "{e:?}");
}

/// Invariant: the piece of a graded zone is closed and its report speaks
/// of what was asked; a plain zone's says nothing new.
#[test]
fn a_graded_piece_is_closed_and_reported() {
    let z = zone(
        GYROID,
        "[zone.grade.thickness]\nz = { kind = \"linear\", over = [0, 8], from = 1, to = 2 }\n\
         [zone.grade.cell]\nx = { kind = \"linear\", over = [0, 8], from = 1, to = 1.5 }",
    );
    let request = CellRequest {
        cells: [2; 3],
        ..CellRequest::default()
    };
    let r = unit_cell(&z, mesh_porous::Units::Mm, &request)
        .unwrap()
        .report;
    assert!(r.closed, "{r:?}");
    let s = r.sheet.as_ref().unwrap();
    near(s.wall_set, 0.45, 0.02);
    assert!(s.thickness_deviation.abs() < 0.07, "{s:?}");
    let g = r.grade.as_ref().unwrap();
    near(g.cell_x.unwrap().max.value, 6.0, 0.1);
    assert!(r.to_toml().contains("[grade.thickness.max]"));
    let plain = unit_cell(
        &zone(COMB, ""),
        mesh_porous::Units::Mm,
        &CellRequest::default(),
    );
    let plain = plain.unwrap().report;
    assert!(plain.grade.is_none() && plain.honeycomb.is_some());
}

/// The graded box cold plate of PS-56: a flat flow space with a wall
/// round it, inlet and outlet at its ends, walls that grow towards the
/// hot plate at z = 0 and cells that shrink towards the outlet.
fn cold_plate() -> Structure {
    let port = |name: &str, x: f64, out: f64| {
        format!(
            "[[housing.port]]\nname = \"{name}\"\nat = [{x}, 15, 5]\nout = [{out}, 0, 0]\nradius = 15.9\nclear = 3\n"
        )
    };
    let text = format!(
        "format = \"koflcraft.porous\"\nformat_version = \"1.2\"\n\
         [housing]\nfile = \"plate.stl\"\nkind = \"flow\"\nwall = 1.5\n{}{}\
         [[datum]]\nname = \"hot plate\"\nplane = {{ through = [0, 0, 0], normal = [0, 0, 1] }}\n\
         [[zone]]\nname = \"core\"\n\
         [zone.generator]\nfamily = \"tpms\"\ntype = \"gyroid\"\nform = \"sheet\"\ncell = 6\nwall = 0.7\n\
         [zone.grade.thickness]\nformula = \"mix(2, 1, smoothstep(0, 8, d_hot_plate))\"\n\
         [zone.grade.cell]\nx = {{ kind = \"linear\", over = [3, 47], from = 1.2, to = 0.8 }}\n\
         [zone.join]\nfillet = 0.5\nramp = {{ band = 2, to = 1.2 }}\n",
        port("inlet", 0.0, -1.0),
        port("outlet", 50.0, 1.0)
    );
    read(&text).unwrap_or_else(|e| panic!("{e:?}"))
}

/// Invariant: a graded structure becomes one closed solid with its
/// housing, both passages run from port to port, there is more metal at
/// the hot plate than at the lid as asked, and the report tells the walls
/// and cells of the housing's inside only. A phase solved for another
/// region than the housing's, or a ramp put on top of a thick graded
/// wall, shows here.
#[test]
fn a_graded_cold_plate_is_one_solid() {
    let s = cold_plate();
    let body = Body::new(&block([50.0, 30.0, 10.0]), 1.0).unwrap();
    let shell = Shell::new(s.housing.clone().unwrap(), body, Some(2e5)).unwrap();
    let l = Lattice::in_housing(&s.zones[0], &shell).unwrap();
    let housed = Housed::new(&s, &l, &shell).unwrap();
    let request = BodyRequest {
        resolution: Some(18),
    };
    let f = fused_body(&housed, s.units, &request).unwrap();
    let r = &f.report;
    assert!(r.ok && r.solid_parts == 1, "{:?}", r.problems);
    assert!(r.passages.iter().all(|p| p.ports.len() == 2), "{r:?}");
    let g = r.grade.as_ref().unwrap();
    let t = g.thickness.unwrap();
    near(t.max.value, 1.4, 0.03);
    near(t.min.value, 0.7, 0.01);
    assert!(t.max.at[2] < 1.0 && t.min.at[2] > 7.9);
    let x = g.cell_x.unwrap();
    near(x.max.value, 7.2, 0.1);
    near(x.min.value, 4.8, 0.1);
    assert!(x.max.at[0] < 5.0 && x.min.at[0] > 45.0);
    // The share of metal in a layer near the plate and one near the lid,
    // clear of the walls' ramp.
    let share = |z: f64| {
        let n = 90;
        let solid = (0..n * n)
            .filter(|i| {
                let (x, y) = ((i % n) as f64 + 0.5, (i / n) as f64 + 0.5);
                let p = [5.0 + 40.0 * x / n as f64, 4.0 + 22.0 * y / n as f64, z];
                housed.solid(p) < 0.0
            })
            .count();
        solid as f64 / (n * n) as f64
    };
    let (low, high) = (share(2.5), share(7.5));
    assert!(low > 1.4 * high && high > 0.25 && low < 0.8, "{low} {high}");
    // The preview's grid gives the same field.
    let p = [20.0, 14.0, 4.0];
    near(housed.solid(p), housed.solid_baked(p), 1e-3);
}
