//! The 2D route of the engine (requirements section 4h): the section of a
//! part found in a STEP file and in triangles, the names proposed for it,
//! its settings, and the mesh pushed through the thickness.

use mesh_algorithms::mesh2d::Curve;
use mesh_core::units::Units;
use mesh_engine::mesh2d::blocks::{Judged, field_is_better};
use mesh_engine::mesh2d::detect::{Found, in_step, in_triangles};
use mesh_engine::mesh2d::edit::{Change, apply};
use mesh_engine::mesh2d::settings::{BlockLayout, Sides, levels, plan, wall_height};
use mesh_engine::mesh2d::{Part, Section, build, part, thin};
use mesh_engine::patches::PatchRole;
use mesh_engine::settings::{Level, MeshSettings};
use mesh_geometry::step::read_step;

const STEP: &[u8] = include_bytes!("../../../test-fixtures/flue-gas-channel/Flue_Gas_Channel.step");
const STL: &[u8] = include_bytes!("../../../test-fixtures/flue-gas-channel/Flue_Gas_Channel.stl");
const DISC: &[u8] = include_bytes!("../../../test-fixtures/step-shapes/disc.step");
const TORUS: &[u8] = include_bytes!("../../../test-fixtures/step-shapes/torus.step");

type P3 = [f64; 3];

/// A frame turned out of the axes: no direction of it is special.
fn turned() -> [P3; 3] {
    let (a, b) = (0.7f64, 0.4f64);
    let u = [a.cos() * b.cos(), a.sin() * b.cos(), b.sin()];
    let v = [-a.sin(), a.cos(), 0.0];
    let n = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    [u, v, n]
}

const AXES: [P3; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// The triangles of a polygon pushed along the third direction of a
/// frame. The polygon runs counter-clockwise and is seen whole from its
/// first corner (a fan of triangles from there covers it). `top` scales
/// the upper face about the first corner: 1 for a prism.
fn pushed(
    polygon: &[[f64; 2]],
    frame: &[P3; 3],
    origin: P3,
    height: f64,
    top: f64,
) -> (Vec<P3>, Vec<[usize; 3]>) {
    let n = polygon.len();
    let at = |p: [f64; 2], h: f64| {
        let mut q = origin;
        for k in 0..3 {
            q[k] += p[0] * frame[0][k] + p[1] * frame[1][k] + h * frame[2][k];
        }
        q
    };
    let mut points: Vec<P3> = polygon.iter().map(|&p| at(p, 0.0)).collect();
    let first = polygon[0];
    points.extend(polygon.iter().map(|&p| {
        at(
            [
                first[0] + top * (p[0] - first[0]),
                first[1] + top * (p[1] - first[1]),
            ],
            height,
        )
    }));
    let mut triangles = Vec::new();
    for i in 1..n - 1 {
        triangles.push([0, i + 1, i]);
        triangles.push([n, n + i, n + i + 1]);
    }
    for i in 0..n {
        let j = (i + 1) % n;
        triangles.push([i, j, n + j]);
        triangles.push([i, n + j, n + i]);
    }
    (points, triangles)
}

/// The same as the text of an STL file.
fn stl(points: &[P3], triangles: &[[usize; 3]]) -> Vec<u8> {
    let mut out = String::from("solid part\n");
    for t in triangles {
        out += "facet normal 0 0 0\nouter loop\n";
        for &v in t {
            out += &format!(
                "vertex {:e} {:e} {:e}\n",
                points[v][0], points[v][1], points[v][2]
            );
        }
        out += "endloop\nendfacet\n";
    }
    out += "endsolid part\n";
    out.into_bytes()
}

const L_SHAPE: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [2.0, 0.0],
    [2.0, 1.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [0.0, 2.0],
];

fn rectangle(w: f64, h: f64) -> [[f64; 2]; 4] {
    [[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]]
}

fn section_of(data: &[u8], units: Units) -> Section {
    match part(data, units).unwrap() {
        Part::Section(section, _) => *section,
        Part::No(why) => panic!("no section: {why}"),
    }
}

fn refused(data: &[u8]) -> String {
    match part(data, Units::Metres).unwrap() {
        Part::Section(..) => panic!("a section was found"),
        Part::No(why) => why,
    }
}

fn dist(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn area(loops: &[Vec<Curve>]) -> f64 {
    let mut total = 0.0;
    for l in loops {
        let mut points = Vec::new();
        for c in l {
            let ts = c.sample(1e-9 * c.length(), 0.0);
            points.extend(ts[..ts.len() - 1].iter().map(|&t| c.point(t)));
        }
        let n = points.len();
        // a hole runs clockwise: its area counts negative
        total += (0..n)
            .map(|i| {
                let (p, q) = (points[i], points[(i + 1) % n]);
                0.5 * (p[0] * q[1] - q[0] * p[1])
            })
            .sum::<f64>();
    }
    total
}

fn channel_from_stl() -> Found {
    let (points, triangles, _) =
        mesh_geometry::import_stl_facets(STL, mesh_geometry::StlOptions::default()).unwrap();
    let points: Vec<P3> = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let triangles: Vec<[usize; 3]> = triangles.iter().map(|t| t.vertices).collect();
    in_triangles(&points, &triangles).unwrap()
}

/// Keep: the STEP file and the STL of one part give one section (PL-01,
/// PL-04, PL-05): the flue gas channel is 50 mm thick along z from both,
/// with the same six loops, the same line or arc at every place, the same
/// corners within a hundredth of a millimetre and the same radii within a
/// thousandth, although the STL only has facets. A recogniser that cut an
/// arc of the STL in two, took the duct's four corners for an arc, or
/// started a loop at another corner than the STEP reader breaks it; so
/// does a reader that mixed up millimetres and metres.
#[test]
fn the_channel_is_one_section_from_its_step_file_and_from_its_triangles() {
    let exact = in_step(&read_step(STEP).unwrap()).unwrap();
    let facets = channel_from_stl();
    // the STEP file is read in metres, the STL is in millimetres
    let mm = 1000.0;
    assert!((exact.thickness.unwrap() * mm - 50.0).abs() < 1e-9);
    assert!((facets.thickness.unwrap() - 50.0).abs() < 1e-4);
    for found in [&exact, &facets] {
        let n = found.plane.normal;
        assert!(n[0].abs() < 1e-9 && n[1].abs() < 1e-9 && (n[2].abs() - 1.0).abs() < 1e-9);
        assert!(
            found.also.is_empty(),
            "the channel is a section along z only"
        );
    }
    assert!(exact.recognised.is_none());
    let report = facets.recognised.as_ref().unwrap();
    assert_eq!(
        report.smooth, 0,
        "every stretch of the channel is a line or an arc"
    );
    assert!(report.corner_error < 1e-3, "{}", report.corner_error);
    assert_eq!(exact.loops.len(), 6);
    assert_eq!(facets.loops.len(), exact.loops.len());
    let (mut lines, mut arcs) = (0, 0);
    for (a, b) in exact.loops.iter().zip(&facets.loops) {
        assert_eq!(a.len(), b.len());
        for (a, b) in a.iter().zip(b) {
            let s = a.start();
            assert!(
                dist([s[0] * mm, s[1] * mm], b.start()) < 0.01,
                "{a:?} and {b:?}"
            );
            match (a, b) {
                (Curve::Line { .. }, Curve::Line { .. }) => lines += 1,
                (
                    Curve::Arc {
                        radius: r,
                        sweep: s,
                        centre: c,
                        ..
                    },
                    Curve::Arc {
                        radius: q,
                        sweep: t,
                        centre: d,
                        ..
                    },
                ) => {
                    arcs += 1;
                    assert!((r * mm - q).abs() < 1e-3, "radius {r} m and {q} mm");
                    assert!((s - t).abs() < 1e-3, "sweep {s} and {t}");
                    assert!(dist([c[0] * mm, c[1] * mm], *d) < 1e-2);
                }
                _ => panic!("{a:?} from the STEP file, {b:?} from the STL"),
            }
        }
    }
    assert_eq!((lines, arcs), (report.lines, report.arcs));
    assert!(
        (area(&exact.loops) * mm * mm - area(&facets.loops)).abs() < 1e-6 * area(&facets.loops)
    );
}

/// Keep: the names proposed for the channel are the ones an engineer
/// would give (PL-07): the narrow open end is `inlet`, the wide one
/// `outlet`, the rest of the outer loop `walls`, the five equal bodies
/// `vane_1` to `vane_5` from left to right; every proposal says why,
/// nothing is marked as moving or confirmed, and the file written is read
/// back as the same section. A rule that took the longest straight edge
/// for an opening, or numbered the vanes in the order of the file, breaks
/// it; the solver would get its inlet on a wall without any error.
#[test]
fn the_channel_gets_inlet_outlet_walls_and_five_vanes() {
    let section = section_of(STEP, Units::Millimetres);
    assert_eq!(
        section.units,
        Units::Metres,
        "a STEP file is read in metres"
    );
    assert!(!section.confirmed);
    section.check().unwrap();
    let names: Vec<&str> = section.boundaries.iter().map(|b| b.name.as_str()).collect();
    assert_eq!(
        names,
        [
            "inlet", "outlet", "walls", "vane_1", "vane_2", "vane_3", "vane_4", "vane_5"
        ]
    );
    let curves = section.curves().unwrap();
    let length = |name: &str| -> f64 {
        let b = section.boundaries.iter().find(|b| b.name == name).unwrap();
        b.edges.iter().map(|&[l, e]| curves[l][e].length()).sum()
    };
    assert!((length("inlet") - 0.1).abs() < 1e-9 && (length("outlet") - 0.4).abs() < 1e-9);
    let mut last = f64::NEG_INFINITY;
    for b in &section.boundaries {
        assert!(b.why.is_some(), "{} has no reason", b.name);
        assert!(!b.moving);
        let role = match b.name.as_str() {
            "inlet" => PatchRole::Inlet,
            "outlet" => PatchRole::Outlet,
            _ => PatchRole::Wall,
        };
        assert_eq!(b.role, role, "{}", b.name);
        if b.name.starts_with("vane_") {
            // one whole inner loop each, further right than the one before
            let l = b.edges[0][0];
            assert!(l > 0 && b.edges.len() == curves[l].len() && b.edges.iter().all(|e| e[0] == l));
            let x = curves[l]
                .iter()
                .map(|c| c.start()[0])
                .fold(f64::INFINITY, f64::min);
            assert!(x > last);
            last = x;
        }
    }
    // the vanes are five copies of one shape
    let round = |l: usize| curves[l].iter().map(Curve::length).sum::<f64>();
    for l in 2..=5 {
        assert!((round(l) - round(1)).abs() < 1e-9);
    }
    let text = serde_json::to_vec_pretty(&section).unwrap();
    assert_eq!(build::read_section(&text).unwrap(), section);
}

/// Keep: the section is found in whatever plane the part lies (PL-03): an
/// L-shaped bar turned out of the axes gives the direction it was pushed
/// along, its thickness, six lines of the area of the L, and a plane that
/// puts the outline back on the part. A finder that only looked along
/// x, y and z, or built the plane with a left-handed frame (a mirrored
/// outline has the same area), breaks it: the fixture lies in the x-y
/// plane.
#[test]
fn a_part_turned_out_of_the_axes_gives_its_section() {
    let frame = turned();
    let origin = [0.3, -1.2, 2.5];
    let (points, triangles) = pushed(&L_SHAPE, &frame, origin, 0.3, 1.0);
    let found = in_triangles(&points, &triangles).unwrap();
    assert!((found.thickness.unwrap() - 0.3).abs() < 1e-9);
    let n = found.plane.normal;
    let along: f64 = (0..3).map(|k| n[k] * frame[2][k]).sum();
    assert!((along.abs() - 1.0).abs() < 1e-9, "normal {n:?}");
    assert_eq!(found.loops.len(), 1);
    assert_eq!(found.loops[0].len(), 6);
    assert!(
        found.loops[0]
            .iter()
            .all(|c| matches!(c, Curve::Line { .. }))
    );
    assert!(
        (area(&found.loops) - 3.0).abs() < 1e-9,
        "counter-clockwise, of the area of the L"
    );
    // the frame is right-handed and the outline lies on the part: every
    // corner, put back into space at the lower or the upper face, is a
    // corner of the part
    let p = found.plane;
    let cross = [
        p.u[1] * p.v[2] - p.u[2] * p.v[1],
        p.u[2] * p.v[0] - p.u[0] * p.v[2],
        p.u[0] * p.v[1] - p.u[1] * p.v[0],
    ];
    assert!((0..3).all(|k| (cross[k] - p.normal[k]).abs() < 1e-9));
    for c in &found.loops[0] {
        for h in [0.0, 0.3] {
            let q = p.global(c.start(), h);
            let near = points
                .iter()
                .map(|x| (0..3).map(|k| (x[k] - q[k]).powi(2)).sum::<f64>().sqrt())
                .fold(f64::INFINITY, f64::min);
            assert!(near < 1e-9, "{q:?} is {near} off the part");
        }
    }
}

/// Keep: a part that is not one section pushed straight through is not
/// meshed in 2D, and the reason is said (PL-01): a block whose upper face
/// is smaller than its lower one (its sides lean), a torus and a file of
/// several bodies are each refused in words. A finder that only compared
/// the two flat faces' planes would take the leaning block for a plate
/// and mesh the wrong part without any error.
#[test]
fn a_part_that_is_not_one_section_is_refused_with_the_reason() {
    let (points, triangles) = pushed(&rectangle(2.0, 2.0), &AXES, [0.0; 3], 1.0, 0.5);
    let why = refused(&stl(&points, &triangles));
    assert!(why.contains("not one section"), "{why}");
    let why = refused(TORUS);
    assert!(why.contains("no flat face"), "{why}");
    let two = include_bytes!("../../../test-fixtures/step-assemblies/two_blocks.step");
    let why = refused(two);
    assert!(why.contains("2 bodies"), "{why}");
}

/// Keep: only a thin part goes to the 2D mesher by itself (PL-01). A
/// plate and a long bar are both one section; the plate is thinner than
/// its section is wide and is thin, the bar (a straight duct, which is
/// meant in 3D) is not, and a box is reported with its other two
/// directions. A rule on the section alone would turn every straight duct
/// of the 3D tests into a 2D mesh.
#[test]
fn a_plate_is_thin_and_a_straight_duct_is_not() {
    let (points, triangles) = pushed(&rectangle(5.0, 4.0), &turned(), [0.0; 3], 1.0, 1.0);
    let plate = section_of(&stl(&points, &triangles), Units::Metres);
    assert!(
        (plate.thickness.unwrap() - 1.0).abs() < 1e-9,
        "the thinnest direction is taken"
    );
    assert!(thin(&plate).unwrap());
    // a flat bar, thinner than wide: still one that is meshed in 2D
    let (points, triangles) = pushed(&rectangle(1.0, 1.5), &turned(), [0.0; 3], 6.0, 1.0);
    assert!(thin(&section_of(&stl(&points, &triangles), Units::Metres)).unwrap());
    // a square duct, six times as long as wide
    let (points, triangles) = pushed(&rectangle(1.0, 1.0), &turned(), [0.0; 3], 6.0, 1.0);
    match part(&stl(&points, &triangles), Units::Metres).unwrap() {
        Part::Section(duct, found) => {
            assert!((duct.thickness.unwrap() - 1.0).abs() < 1e-9);
            assert!(!thin(&duct).unwrap());
            assert_eq!(
                found.also.len(),
                2,
                "a box is a section along three directions"
            );
        }
        Part::No(why) => panic!("{why}"),
    }
    // the thin disc of the STEP shapes: one full circle
    let disc = section_of(DISC, Units::Metres);
    assert!(thin(&disc).unwrap());
    assert_eq!(disc.curve_counts(), [0, 1, 0]);
    let names: Vec<&str> = disc.boundaries.iter().map(|b| b.name.as_str()).collect();
    assert_eq!(
        names,
        ["walls"],
        "a part without an open end has walls only"
    );
}

fn channel() -> Section {
    section_of(STEP, Units::Metres)
}

fn settings(text: &str) -> MeshSettings {
    serde_json::from_str(text).unwrap()
}

/// Keep: the settings nobody gave follow from the part and the level
/// (PL-14, UX first): the largest cell is a fixed share of the narrowest
/// open end, each finer level has cells smaller by the square root of two,
/// more cells on a circle and more layers, and walls get layers while
/// open ends get none. A plan that took its sizes from the bounding box
/// gives the 100 mm inlet of the channel two cells; no other test looks
/// at a default.
#[test]
fn defaults_come_from_the_narrowest_opening_and_the_level() {
    let section = channel();
    let plans: Vec<_> = [Level::Coarse, Level::Medium, Level::Fine]
        .into_iter()
        .map(|l| plan(&section, &MeshSettings::default(), Some(l)).unwrap())
        .collect();
    let inlet = 0.1;
    let across = inlet / plans[0].size.max;
    assert!(
        (across - across.round()).abs() < 1e-9 && across >= 8.0,
        "{across} cells across the inlet"
    );
    for pair in plans.windows(2) {
        let (coarser, finer) = (&pair[0], &pair[1]);
        assert!((coarser.size.max / finer.size.max - 2f64.sqrt()).abs() < 1e-9);
        assert!((coarser.size.min / finer.size.min - 2f64.sqrt()).abs() < 1e-9);
        assert!(finer.size.per_circle > coarser.size.per_circle);
        assert!(finer.size.across_gap > coarser.size.across_gap);
        let count = |p: &mesh_engine::mesh2d::settings::Plan| {
            p.layers.iter().flatten().map(|l| l.count).max()
        };
        assert!(count(finer) > count(coarser));
    }
    for p in &plans {
        assert!(p.size.min < p.size.max);
        for (b, l) in section.boundaries.iter().zip(&p.layers) {
            assert_eq!(l.is_some(), b.role == PatchRole::Wall, "{}", b.name);
        }
        // one layer of the part's own thickness, two symmetry planes
        assert_eq!(p.levels, [0.0, 0.05]);
        assert_eq!(p.sides, Sides::Symmetry);
    }
    // the level of the settings counts when none is asked for
    let from_file = plan(&section, &settings(r#"{"size": {"level": "fine"}}"#), None).unwrap();
    assert_eq!(from_file.size.max, plans[2].size.max);
}

/// Keep: what the engineer sets is what the mesher gets, wall by wall
/// (PL-09, PL-10, PL-15): sizes, layers for all walls, other layers or
/// none on a named wall, a zone, and the layers over the thickness. A
/// plan that read `layers.count` but not `mesh2d.walls`, or gave every
/// wall the y+ of one, breaks it.
#[test]
fn settings_reach_the_plan_wall_by_wall() {
    let section = channel();
    let s = settings(
        r#"{
        "size": {"min": 0.0005, "max": 0.02},
        "layers": {"count": 12, "first_height": 0.0002, "growth": 1.15, "none_on": ["vane_5"]},
        "mesh2d": {
            "walls": {"vane_1": {"count": 3, "first_height": 0.001}, "vane_2": {"count": 0}},
            "zones": [{"shape": "wake", "behind": "vane_3", "length": 0.2, "size": 0.004},
                      {"shape": "circle", "centre": [0.1, 0.2], "radius": 0.05, "size": 0.003}],
            "cells_per_circle": 40, "fan_above": 45,
            "extrude": {"layers": 6, "sides": "walls", "first_height": 0.002}
        }}"#,
    );
    let p = plan(&section, &s, None).unwrap();
    assert_eq!(
        (p.size.max, p.size.min, p.size.per_circle),
        (0.02, 0.0005, 40.0)
    );
    assert!((p.fan_above - 45f64.to_radians()).abs() < 1e-12);
    assert_eq!(p.size.zones.len(), 2);
    let of = |name: &str| {
        let b = section
            .boundaries
            .iter()
            .position(|b| b.name == name)
            .unwrap();
        p.layers[b]
    };
    let walls = of("walls").unwrap();
    assert_eq!((walls.count, walls.first, walls.growth), (12, 0.0002, 1.15));
    let one = of("vane_1").unwrap();
    assert_eq!((one.count, one.first, one.growth), (3, 0.001, 1.15));
    assert!(of("vane_2").is_none() && of("vane_5").is_none());
    assert_eq!(of("vane_3"), of("walls"));
    assert!(of("inlet").is_none());
    assert_eq!(p.sides, Sides::Walls);
    assert_eq!(p.levels.len(), 7);
}

/// Keep: a setting that cannot be meant is refused in words that name it
/// (UX first): a key of the 3D meshers, a wall the section does not have
/// (with the names it has), a first height together with a y+, and a
/// smallest cell above the largest. A plan that passed over an unknown
/// wall name meshes without the layers the engineer asked for and says
/// nothing.
#[test]
fn settings_that_cannot_be_meant_are_refused_by_name() {
    let section = channel();
    let refused = |text: &str| {
        plan(&section, &settings(text), None)
            .unwrap_err()
            .to_string()
    };
    let e = refused(r#"{"mesher": {"default": "polyhedral"}}"#);
    assert!(e.contains("mesher") && e.contains("2D"), "{e}");
    let e = refused(r#"{"mesh2d": {"walls": {"vane_9": {"count": 3}}}}"#);
    assert!(
        e.contains("vane_9") && e.contains("vane_1") && e.contains("inlet"),
        "{e}"
    );
    let e = refused(r#"{"layers": {"none_on": ["blade"]}}"#);
    assert!(e.contains("blade") && e.contains("walls"), "{e}");
    let e = refused(
        r#"{"layers": {"first_height": 0.001}, "mesh2d": {"y_plus": {"target": 1, "speed": 10, "fluid": "air"}}}"#,
    );
    assert!(e.contains("first_height") && e.contains("y_plus"), "{e}");
    let e = refused(r#"{"mesh2d": {"y_plus": {"target": 1, "speed": 10, "fluid": "oil"}}}"#);
    assert!(e.contains("oil") && e.contains("density"), "{e}");
    let e = refused(r#"{"size": {"min": 0.1, "max": 0.01}}"#);
    assert!(e.contains("size.min"), "{e}");
    let e = refused(r#"{"mesh2d": {"extrude": {"layers": 5, "first_height": 0.001}}}"#);
    assert!(e.contains("sides") && e.contains("walls"), "{e}");
    let e = refused(
        r#"{"mesh2d": {"extrude": {"layers": 2, "sides": "walls", "first_height": 0.001}}}"#,
    );
    assert!(e.contains("3 layers"), "{e}");
}

/// Keep: a y+ gives the first layer's height (PL-10): the height is the
/// one whose cell centre has that y+ at the friction of a flat plate, so
/// it doubles with the y+, falls with the speed, and for air at 10 m/s
/// over a metre and y+ 1 it is some hundredths of a millimetre; the plan
/// uses it in the unit of the part and reports the estimate. A formula
/// with the cell height in place of the centre's distance is off by two,
/// which no mesh test can see.
#[test]
fn a_y_plus_gives_the_first_height() {
    let (rho, mu, u, l) = (1.2, 1.8e-5, 10.0, 1.0);
    let (h, re) = wall_height(1.0, u, rho, mu, l);
    assert!((re - rho * u * l / mu).abs() < 1e-6 * re);
    // back from the height: the wall shear stress of the estimate gives
    // the y+ at the cell centre
    let cf = 0.026 / re.powf(1.0 / 7.0);
    let tau = 0.5 * cf * rho * u * u;
    let friction_speed = (tau / rho).sqrt();
    assert!((rho * friction_speed * (0.5 * h) / mu - 1.0).abs() < 1e-12);
    assert!(h > 2e-5 && h < 2e-4, "{h} m");
    assert!((wall_height(2.0, u, rho, mu, l).0 - 2.0 * h).abs() < 1e-15);
    assert!(wall_height(1.0, 2.0 * u, rho, mu, l).0 < h);

    // the STL of the channel is in millimetres: the height comes in mm
    let section = section_of(STL, Units::Millimetres);
    let s = settings(
        r#"{"mesh2d": {"y_plus": {"target": 30, "speed": 10, "fluid": "air", "length": 300},
                       "walls": {"vane_1": {"y_plus": 1}}}}"#,
    );
    let p = plan(&section, &s, None).unwrap();
    let of = |name: &str| {
        let b = section
            .boundaries
            .iter()
            .position(|b| b.name == name)
            .unwrap();
        p.layers[b].unwrap().first
    };
    let (metres, _) = wall_height(30.0, 10.0, 1.204, 1.825e-5, 0.3);
    assert!(
        (of("walls") - 1000.0 * metres).abs() < 1e-9 * of("walls"),
        "{} mm",
        of("walls")
    );
    assert!((of("vane_1") - of("walls") / 30.0).abs() < 1e-9 * of("walls"));
    assert!(!p.y_plus.is_empty(), "the estimate is in the report");
}

/// Keep: the layers over the thickness fill it exactly (PL-34): equal
/// ones without a first height; with one they start at that height on
/// both sides, grow to the middle, mirror each other and still end at the
/// thickness. Heights that do not add up leave the two side faces of the
/// part at the wrong distance, and the volume test only runs with one
/// layer.
#[test]
fn layers_over_the_thickness_fill_it_from_both_sides() {
    let even = levels(0.05, 5, None).unwrap();
    assert_eq!(even.len(), 6);
    for k in 0..5 {
        assert!((even[k + 1] - even[k] - 0.01).abs() < 1e-15);
    }
    for count in [3usize, 6, 9] {
        let graded = levels(0.05, count, Some(0.001)).unwrap();
        assert_eq!(graded.len(), count + 1);
        assert_eq!((graded[0], graded[count]), (0.0, 0.05));
        let steps: Vec<f64> = graded.windows(2).map(|w| w[1] - w[0]).collect();
        assert!((steps[0] - 0.001).abs() < 1e-9, "first step {}", steps[0]);
        for k in 0..count {
            assert!(
                (steps[k] - steps[count - 1 - k]).abs() < 1e-12,
                "not mirrored: {steps:?}"
            );
        }
        for k in 0..(count - 1) / 2 {
            assert!(
                steps[k + 1] > steps[k],
                "not growing to the middle: {steps:?}"
            );
        }
    }
    assert!(levels(0.05, 2, Some(0.001)).is_err());
    assert!(levels(0.05, 5, Some(0.02)).is_err());
}

/// Keep: the 3D mesh is the 2D mesh pushed through the thickness (PL-34
/// to PL-36): cells = 2D cells times layers, volume = area times
/// thickness, the patches are the boundaries of the section in their
/// order with their roles, then `front` and `back`; a boundary's patch
/// has its 2D edges times the layers as faces, the two sides one face per
/// 2D cell, and no face is turned inside out. An extrude that wound the
/// lower faces like the upper ones gives cells the solver refuses; one
/// that sent a vane's faces to `walls` loses the body the optimiser
/// moves.
#[test]
fn the_mesh_pushed_through_the_thickness_keeps_cells_patches_and_volume() {
    let section = channel();
    for (text, layers, side) in [
        ("{}", 1usize, PatchRole::Symmetry),
        (
            r#"{"mesh2d": {"extrude": {"layers": 4, "sides": "walls", "first_height": 0.004}}}"#,
            4,
            PatchRole::Wall,
        ),
    ] {
        let p = plan(&section, &settings(text), None).unwrap();
        let (flat, quality) = build::mesh(&section, &p).unwrap();
        let solid = build::extrude(&section, &p, &flat).unwrap();
        assert_eq!(solid.cell_count(), flat.cells.len() * layers);
        assert_eq!(solid.inverted_faces(), 0);
        assert!(solid.tangled_cells().is_empty());
        let volume: f64 = solid.cell_volumes().iter().map(|c| c.0).sum();
        assert!((volume - quality.area * 0.05).abs() < 1e-9 * volume);
        assert!(solid.cell_volumes().iter().all(|c| c.0 > 0.0));
        let names: Vec<&str> = solid.patches.iter().map(|p| p.name.as_str()).collect();
        let mut expected: Vec<&str> = section.boundaries.iter().map(|b| b.name.as_str()).collect();
        expected.extend(["front", "back"]);
        assert_eq!(names, expected);
        for (k, b) in section.boundaries.iter().enumerate() {
            assert_eq!(solid.patches[k].role, b.role);
            let edges = flat.boundary.iter().filter(|e| e.boundary == k).count();
            assert_eq!(solid.patch_faces(k).len(), edges * layers, "{}", b.name);
        }
        for k in [names.len() - 2, names.len() - 1] {
            assert_eq!(solid.patches[k].role, side);
            assert_eq!(solid.patch_faces(k).len(), flat.cells.len());
        }
        // the front is the lower face of the part, the back the upper one
        let z = |patch: usize| {
            let f = solid.patch_faces(patch).start;
            solid
                .face(f)
                .iter()
                .map(|&v| solid.points[v].z)
                .fold(f64::NEG_INFINITY, f64::max)
        };
        assert!(z(names.len() - 2).abs() < 1e-12 && (z(names.len() - 1) - 0.05).abs() < 1e-12);
        assert_eq!(solid.zones, ["fluid"]);
    }
}

/// Keep: a flat part without thickness is its own section (PL-02): flat
/// triangles in any plane give the outline that the solid pushed from them
/// gives, with no thickness, and so does one flat face in a STEP file; the
/// part counts as thin, and its mesh is one largest cell thick with a note
/// that names the setting, its volume the area times that thickness. A
/// finder that looked for two flat faces only would refuse the drawing of
/// a part that has no thickness yet; a plan that took the missing
/// thickness as zero would push the mesh into nothing. No other test gives
/// the finder a part without thickness.
#[test]
fn a_flat_part_without_thickness_is_its_own_section() {
    // one flat face in a STEP file, across x: 2 wide (along y), 1 high
    let sheet = mesh_step::solids::step_file(&[], &[("plate", [0.3, 0.0, 0.0], [0.3, 2.0, 1.0])]);
    let face = section_of(sheet.as_bytes(), Units::Metres);
    assert_eq!(face.thickness, None);
    assert!((face.plane.normal[0].abs() - 1.0).abs() < 1e-12);
    assert!((face.plane.origin[0] - 0.3).abs() < 1e-12);
    assert_eq!(face.loops.len(), 1);
    assert!((area(&face.curves().unwrap()) - 2.0).abs() < 1e-9);
    assert!(thin(&face).unwrap());

    let frame = turned();
    let origin = [0.3, -0.2, 0.5];
    let (solid_points, solid_triangles) = pushed(&L_SHAPE, &frame, origin, 0.25, 1.0);
    let n = L_SHAPE.len();
    // the lower face alone, wound as the fan of `pushed` winds its upper one
    let fan: Vec<[usize; 3]> = (1..n - 1).map(|i| [0, i, i + 1]).collect();
    let flat = section_of(&stl(&solid_points[..n], &fan), Units::Metres);
    let solid = section_of(&stl(&solid_points, &solid_triangles), Units::Metres);
    assert_eq!(flat.thickness, None);
    assert!(solid.thickness.is_some_and(|t| (t - 0.25).abs() < 1e-9));
    assert_eq!(flat.loops.len(), 1);
    assert_eq!(flat.loops[0].len(), L_SHAPE.len());
    let (a, b) = (
        area(&flat.curves().unwrap()),
        area(&solid.curves().unwrap()),
    );
    assert!((a - 3.0).abs() < 1e-9 && (a - b).abs() < 1e-9, "{a} {b}");
    assert!(thin(&flat).unwrap());

    let p = plan(&flat, &MeshSettings::default(), None).unwrap();
    let thickness = p.levels[p.levels.len() - 1];
    assert!((thickness - p.size.max).abs() < 1e-12 * p.size.max);
    let names_the_key =
        |notes: &[String]| notes.iter().any(|n| n.contains("mesh2d.extrude.thickness"));
    assert!(names_the_key(&p.notes), "{:?}", p.notes);
    let (mesh, quality) = build::mesh(&flat, &p).unwrap();
    let pushed_mesh = build::extrude(&flat, &p, &mesh).unwrap();
    assert_eq!(pushed_mesh.inverted_faces(), 0);
    let volume: f64 = pushed_mesh.cell_volumes().iter().map(|c| c.0).sum();
    assert!((volume - quality.area * thickness).abs() < 1e-9 * volume);
    // with a thickness of its own in the settings
    let own = settings(r#"{"mesh2d": {"extrude": {"thickness": 0.4}}}"#);
    let p = plan(&flat, &own, None).unwrap();
    assert!((p.levels[p.levels.len() - 1] - 0.4).abs() < 1e-12);
    assert!(!names_the_key(&p.notes), "{:?}", p.notes);
}

/// Keep: the mesh of the channel is good where it counts (PL-37 to PL-39, the
/// maintainer's "top notch"): no folded cell, no cell below the good
/// limit of the requirements, no triangle angle below 30 degrees, at
/// every level and from the STEP file as from the STL. A
/// change of the layer builder or the fill that lowers the quality of the
/// reference part shows here before an engineer sees it in a solver.
#[test]
fn the_channel_mesh_is_good_at_every_level() {
    for (section, levels) in [
        (channel(), vec![Level::Coarse, Level::Medium, Level::Fine]),
        (section_of(STL, Units::Millimetres), vec![Level::Coarse]),
    ] {
        let mut cells = 0;
        for level in levels {
            let p = plan(&section, &MeshSettings::default(), Some(level)).unwrap();
            let (m, q) = build::mesh(&section, &p).unwrap();
            assert_eq!(
                q.quad.folded + q.triangle.folded + q.quad.poor + q.triangle.poor,
                0
            );
            assert_eq!(
                q.quad.flagged + q.triangle.flagged,
                0,
                "cells between the kept and the good limit"
            );
            // no angle below what Delaunay refinement promises at its
            // best (Chew 1989: 30 degrees)
            assert!(q.min_angle >= 30.0, "an angle of {} degrees", q.min_angle);
            assert!(
                q.quad.least > q.triangle.least.min(0.9),
                "the layers are the better cells"
            );
            assert!(q.quads > 0 && q.triangles > 0);
            assert!(m.cells.len() > cells, "a finer level has more cells");
            cells = m.cells.len();
        }
    }
}

/// Keep: asked for quads (`mesh2d.cells`, PL-17 to PL-20), the channel
/// is meshed with quads only at every level, from the STEP file as from
/// the STL, in blocks along its centre lines: no triangle, no folded
/// cell, no cell below the good limit, hexahedra only when pushed through
/// the thickness, and the report names the method, counts the blocks and
/// the nodes where not four cells meet (a few more than the fewest
/// possible, where free quads leave some hundreds), and says what became
/// of an odd count of layers. A plan that dropped the key and meshed
/// triangles, a build that went back to free quads without a word, an
/// extrude that kept a prism, or a report that passed the built layers
/// off as the asked ones breaks it; the tests of the core never see the
/// settings, the names, the arcs of a STEP file or the extrude.
#[test]
fn the_channel_is_meshed_with_quads_only_when_asked() {
    let quads = settings(r#"{"mesh2d": {"cells": "quads"}}"#);
    for (section, levels) in [
        (channel(), vec![Level::Coarse, Level::Medium, Level::Fine]),
        (section_of(STL, Units::Millimetres), vec![Level::Coarse]),
    ] {
        let mut cells = 0;
        for level in levels {
            let p = plan(&section, &quads, Some(level)).unwrap();
            let (m, q, made) = build::mesh_reported(&section, &p).unwrap();
            let made = made.expect("what the quads were made of");
            assert_eq!((q.triangles, q.quads), (0, m.cells.len()));
            assert_eq!(q.quad.folded + q.quad.poor + q.quad.flagged, 0);
            assert!(m.cells.len() > cells, "a finer level has more cells");
            cells = m.cells.len();
            // five vanes in a channel with four square corners at its
            // open ends: 4 (1 - 5) - 4 = -20
            assert_eq!(made.least_irregular, 20);
            assert!((20..=30).contains(&made.irregular.total()), "{made:?}");
            assert!(made.backup.is_none(), "{:?}", made.backup);
            let solid = build::extrude(&section, &p, &m).unwrap();
            assert_eq!(solid.cell_count(), m.cells.len());
            assert_eq!(solid.inverted_faces(), 0);
            assert!(solid.tangled_cells().is_empty());
            let volume: f64 = solid.cell_volumes().iter().map(|c| c.0).sum();
            let thickness = section.thickness.unwrap();
            assert!((volume - q.area * thickness).abs() < 1e-9 * volume);
            let report = build::report(&section, &p, &m, &q, solid.cell_count(), Some(&made));
            assert_eq!(report["algorithm"], build::MESH2D_BLOCK_QUADS_ALGORITHM);
            assert_eq!(report["cells"], "quads");
            assert_eq!(report["quads"]["method"], "blocks");
            assert!(report["quads"]["blocks"]["count"].as_u64().unwrap() >= 50);
            assert_eq!(report["quads"]["blocks"]["flagged"], serde_json::json!([]));
            assert!(report["quads"]["backup"].is_null());
            assert_eq!(report["quads"]["irregular_nodes"]["fewest_possible"], 20);
            assert_eq!(report["mesh"]["triangles"], 0);
            assert_eq!(report["quality"]["gate"], "passed");
            // the default count of layers is 5, 7, 10 by level: the odd
            // ones get one more, in one note for all walls
            let at = section
                .boundaries
                .iter()
                .position(|b| b.name == "walls")
                .unwrap();
            let walls = &report["section"]["boundaries"][at]["layers"];
            let asked = p.layers[at].unwrap();
            let notes: Vec<&str> = report["notes"]
                .as_array()
                .unwrap()
                .iter()
                .filter_map(|n| n.as_str())
                .filter(|n| n.contains("layers at a growth"))
                .collect();
            if asked.count % 2 == 1 {
                assert_eq!(walls["count"], asked.count + 1);
                assert_eq!(walls["asked"]["count"], asked.count);
                assert_eq!(walls["first_height"], asked.first);
                let height = walls["height"].as_f64().unwrap();
                assert!((height - asked.total()).abs() < 1e-9 * asked.total());
                assert_eq!(notes.len(), 1, "{notes:?}");
                assert!(notes[0].contains("vane_5") && notes[0].contains("same thickness"));
            } else {
                assert_eq!(walls["count"], asked.count);
                assert!(walls.get("asked").is_none());
                assert!(notes.is_empty(), "{notes:?}");
            }
        }
    }
    // without the key the cells are triangles and quad layers as before
    let p = plan(&channel(), &MeshSettings::default(), Some(Level::Coarse)).unwrap();
    let (m, q, made) = build::mesh_reported(&channel(), &p).unwrap();
    assert!(made.is_none() && q.triangles > 0);
    let report = build::report(&channel(), &p, &m, &q, m.cells.len(), None);
    assert_eq!(report["algorithm"], build::MESH2D_ALGORITHM);
    assert_eq!(report["cells"], "triangles");
    assert!(report["quads"].is_null());
    // and a word that is no kind of cell is refused when the settings are read
    assert!(serde_json::from_str::<MeshSettings>(r#"{"mesh2d": {"cells": "squares"}}"#).is_err());
}

/// Keep: the report of a mesh of quads says how its inside was really
/// made (PL-17: free quads are the backup, and the report says where).
/// Asked for free quads (`mesh2d.quads`), the channel gets them without
/// the blocks being tried, under the name of that method. Where the
/// blocks were tried and not kept, the report still names the free quads
/// as the method, with the reason and the place under `quads.backup` and
/// in a note that names the key. A report that took the method from the
/// settings would call a backup mesh a block mesh, and the evidence file
/// beside it would name a method that did not make the mesh; the tests of
/// the core see the reason but never the report.
#[test]
fn the_report_names_the_quads_that_were_really_made() {
    let section = channel();
    let free = settings(r#"{"mesh2d": {"cells": "quads", "quads": "free"}}"#);
    let p = plan(&section, &free, Some(Level::Coarse)).unwrap();
    let (m, q, made) = build::mesh_reported(&section, &p).unwrap();
    let mut made = made.expect("what the quads were made of");
    assert!(made.blocks.is_none() && made.backup.is_none());
    assert!(made.irregular.total() > 100, "{:?}", made.irregular);
    assert_eq!(build::algorithm(Some(&made)), build::MESH2D_QUADS_ALGORITHM);
    let report = build::report(&section, &p, &m, &q, m.cells.len(), Some(&made));
    assert_eq!(report["algorithm"], build::MESH2D_QUADS_ALGORITHM);
    assert_eq!(report["quads"]["method"], "free quads");
    assert!(report["quads"]["blocks"].is_null() && report["quads"]["backup"].is_null());
    let about_blocks = |report: &serde_json::Value| -> Vec<String> {
        report["notes"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|n| n.as_str())
            .filter(|n| n.contains("blocks"))
            .map(str::to_owned)
            .collect()
    };
    assert!(about_blocks(&report).is_empty());

    // the same mesh as the backup of blocks that were not kept
    made.backup = Some(mesh_algorithms::mesh2d::Refusal {
        message: "a cell of the blocks has a scaled Jacobian of 0.1".to_owned(),
        at: Some([0.25, -0.5]),
    });
    assert_eq!(build::algorithm(Some(&made)), build::MESH2D_QUADS_ALGORITHM);
    let report = build::report(&section, &p, &m, &q, m.cells.len(), Some(&made));
    assert_eq!(report["algorithm"], build::MESH2D_QUADS_ALGORITHM);
    assert_eq!(report["quads"]["method"], "free quads");
    assert_eq!(
        report["quads"]["backup"],
        serde_json::json!({
            "why": "a cell of the blocks has a scaled Jacobian of 0.1",
            "at": [0.25, -0.5],
        })
    );
    let notes = about_blocks(&report);
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert!(
        notes[0].contains("scaled Jacobian of 0.1") && notes[0].contains("mesh2d.quads"),
        "{notes:?}"
    );
    // a word that is no way to make quads is refused when the settings are read
    assert!(serde_json::from_str::<MeshSettings>(r#"{"mesh2d": {"quads": "tiles"}}"#).is_err());
}

/// Where a build of a test writes: the folder `name` in `dir`.
fn out<'a>(dir: &'a mesh_engine::MeshDirectory, name: &'a str) -> build::Output<'a> {
    build::Output {
        handoff: mesh_engine::handoff::HandoffFormat::Vtu,
        paraview: false,
        gmsh: false,
        dir,
        name: std::ffi::OsStr::new(name),
        keep_blocks: false,
    }
}

/// A slot of 3 x 1 that ends in a half circle, 0.2 thick, as triangles.
fn slot_with_a_rounded_end() -> Section {
    let mut polygon = vec![[0.0, 0.0], [3.0, 0.0]];
    for k in 1..48 {
        let a = -std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * k as f64 / 48.0;
        polygon.push([3.0 + 0.5 * a.cos(), 0.5 + 0.5 * a.sin()]);
    }
    polygon.extend([[3.0, 1.0], [0.0, 1.0]]);
    let (points, triangles) = pushed(&polygon, &AXES, [0.0; 3], 0.2, 1.0);
    section_of(&stl(&points, &triangles), Units::Metres)
}

/// Keep: a mesh of blocks with free quads in a place says so everywhere
/// it speaks of the method (PL-17: the report names the places and the
/// share of the area). The rounded end of a slot has no blocks: the
/// report calls the method "blocks and free quads" under a name of its
/// own for the evidence, lists the place under `quads.free_quads` with
/// the reason, where it is, its cells and its share of the area, says it
/// in a note, and the picture has these cells in a tint with a line that
/// says what they are; the channel, all in blocks, has none of this. A
/// report that called this mesh "blocks" would pass free quads off as
/// blocks, and a list that was left out would leave the engineer looking
/// for them in the picture; the tests of the core see the regions but
/// never the report, the note or the picture.
#[test]
fn the_report_names_the_places_with_free_quads_in_a_block_mesh() {
    let quads = settings(r#"{"mesh2d": {"cells": "quads"}}"#);
    let section = slot_with_a_rounded_end();
    let p = plan(&section, &quads, Some(Level::Coarse)).unwrap();
    let (m, q, made) = build::mesh_reported(&section, &p).unwrap();
    let made = made.expect("what the quads were made of");
    assert_eq!((q.triangles, q.quads), (0, m.cells.len()));
    assert!(made.blocks.is_some() && made.backup.is_none(), "{made:?}");
    assert_eq!(made.regions.len(), 1, "{:?}", made.regions);
    assert_eq!(
        build::algorithm(Some(&made)),
        build::MESH2D_BLOCK_AND_FREE_QUADS_ALGORITHM
    );
    let report = build::report(&section, &p, &m, &q, m.cells.len(), Some(&made));
    assert_eq!(
        report["algorithm"],
        build::MESH2D_BLOCK_AND_FREE_QUADS_ALGORITHM
    );
    assert_eq!(report["quads"]["method"], "blocks and free quads");
    assert!(report["quads"]["backup"].is_null());
    assert!(report["quads"]["blocks"]["count"].as_u64().unwrap() >= 3);
    let free = &report["quads"]["free_quads"];
    let regions = free["regions"].as_array().expect("the places");
    assert_eq!(regions.len(), 1);
    let end = &regions[0];
    assert!(
        end["why"].as_str().unwrap().contains("rounded end"),
        "{end}"
    );
    let at = [
        end["at"][0].as_f64().unwrap(),
        end["at"][1].as_f64().unwrap(),
    ];
    assert!(dist(at, [3.0, 0.5]) < 0.05, "{at:?}");
    assert!(end["from"][0].as_f64().unwrap() > 2.8, "{end}");
    assert!(end["to"][0].as_f64().unwrap() <= 3.5 + 1e-9, "{end}");
    let cells = end["cells"].as_u64().unwrap();
    assert_eq!(cells as usize, made.regions[0].cells.len());
    assert_eq!(free["cells"], cells);
    let share = end["share_of_area"].as_f64().unwrap();
    assert!(share > 0.02 && share < 0.15, "{share}");
    assert_eq!(free["share_of_area"], share);
    let area = end["area"].as_f64().unwrap();
    assert!((area - share * q.area).abs() < 1e-9 * q.area);
    assert!(
        end["least_scaled_jacobian"].as_f64().unwrap() >= 0.4,
        "{end}"
    );
    assert_eq!(end["stretches_taken_out"], 0);
    assert_eq!(end["also"], serde_json::json!([]));
    let notes: Vec<&str> = report["notes"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|n| n.as_str())
        .filter(|n| n.contains("free quads"))
        .collect();
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert!(
        notes[0].contains("1 place")
            && notes[0].contains("rounded end")
            && notes[0].contains("quads.free_quads"),
        "{notes:?}"
    );

    // written: the picture has the free quads in a tint of their own
    let dir = std::env::temp_dir().join(format!("kofl-2d-free-quads-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let written = build::generate(
        &section,
        &p,
        &build::Output {
            handoff: mesh_engine::handoff::HandoffFormat::Vtu,
            paraview: false,
            gmsh: false,
            dir: &mesh_engine::MeshDirectory::open(&dir).unwrap(),
            name: std::ffi::OsStr::new("slot"),
            keep_blocks: false,
        },
    )
    .unwrap();
    assert_eq!(written.report["quads"]["method"], "blocks and free quads");
    let picture = std::fs::read_to_string(dir.join("slot/mesh.svg")).unwrap();
    let evidence = std::fs::read_to_string(dir.join("slot/mesh-evidence.json")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(picture.contains("free quads where the blocks fail"));
    // the cells and the entry that says what the tint is
    assert_eq!(picture.matches(r##"fill="#ffd8a8""##).count(), 2);
    assert!(evidence.contains(build::MESH2D_BLOCK_AND_FREE_QUADS_ALGORITHM));

    // all in blocks: no list, no note, no tint
    let section = channel();
    let p = plan(&section, &quads, Some(Level::Coarse)).unwrap();
    let (m, q, made) = build::mesh_reported(&section, &p).unwrap();
    let made = made.unwrap();
    assert!(made.regions.is_empty());
    let report = build::report(&section, &p, &m, &q, m.cells.len(), Some(&made));
    assert_eq!(report["quads"]["method"], "blocks");
    assert!(report["quads"]["free_quads"].is_null());
    assert!(
        !report["notes"]
            .as_array()
            .unwrap()
            .iter()
            .any(|n| n.as_str().unwrap().contains("free quads"))
    );
}

/// Keep: the proposal of the blocks is what the mesh gets (PL-22). The
/// blocks are proposed from the mesh itself, so `build::propose` and
/// `build::generate` with one plan write the same `blocks.json` and the
/// same `blocks.svg`, the proposal writes no mesh, no report and no
/// evidence, and the file agrees with the report of the mesh: its blocks
/// are as many, its cells in blocks, wall layers and free quads add up
/// to the cells of the section, every block is `cells[0] × cells[1]`
/// cells between four corners, the corners of an edge are corners of the
/// file, the wall layers are those of the report, and a place with free
/// quads is listed with its number, reason and share and drawn in
/// orange. A part that keeps no block has no proposal and says why. A
/// proposal laid by code of its own, without the join to the layers and
/// the check of every cell, shows blocks that the mesh then takes out;
/// the tests of the core check the blocks against the mesh but never
/// the file, and the command test reads the answer and compares files.
#[test]
fn the_proposal_of_the_blocks_is_what_the_mesh_gets() {
    let quads = settings(r#"{"mesh2d": {"cells": "quads"}}"#);
    let dir = std::env::temp_dir().join(format!("kofl-2d-proposal-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let directory = mesh_engine::MeshDirectory::open(&dir).unwrap();
    let read = |path: &str| -> serde_json::Value {
        serde_json::from_slice(&std::fs::read(dir.join(path)).unwrap()).unwrap()
    };
    for (name, section, places) in [
        ("channel", channel(), 0),
        ("slot", slot_with_a_rounded_end(), 1),
    ] {
        let p = plan(&section, &quads, Some(Level::Coarse)).unwrap();
        let plan_dir = format!("{name}-plan");
        let mesh_dir = format!("{name}-mesh");
        let proposed = build::propose(&section, &p, &out(&directory, &plan_dir)).unwrap();
        let mut files = proposed.files.clone();
        files.sort();
        assert_eq!(
            files,
            ["blocks.json", "blocks.svg", "section.json"],
            "{name}"
        );
        let meshed = build::generate(&section, &p, &out(&directory, &mesh_dir)).unwrap();
        assert!(meshed.files.iter().any(|f| f == "blocks.json"), "{name}");
        assert!(meshed.files.iter().any(|f| f == "blocks.svg"), "{name}");
        // the same file but for the other layout, which only a plan lays
        let mut of_plan = read(&format!("{plan_dir}/blocks.json"));
        let of_mesh = read(&format!("{mesh_dir}/blocks.json"));
        assert!(of_mesh["better"].is_null(), "{name}");
        assert_eq!(of_mesh["alternatives"], serde_json::json!([]), "{name}");
        assert_eq!(of_plan["alternatives"].as_array().unwrap().len(), 1);
        for key in ["better", "alternatives"] {
            of_plan[key] = of_mesh[key].clone();
        }
        assert_eq!(of_plan, of_mesh, "{name}: the plan has other blocks");
        let svg =
            |folder: &str| std::fs::read_to_string(dir.join(folder).join("blocks.svg")).unwrap();
        let own = svg(&mesh_dir);
        assert!(
            svg(&plan_dir).contains(own.strip_prefix("<svg ").unwrap()),
            "{name}: the picture of the mesh's blocks is not in that of the plan"
        );
        assert_eq!(proposed.blocks, meshed.blocks, "{name}");
        assert_eq!(proposed.report, meshed.report, "{name}");

        let blocks = read(&format!("{plan_dir}/blocks.json"));
        let report = &meshed.report;
        assert_eq!(blocks["format"], "koflcraft.section-blocks");
        assert_eq!(blocks["format_version"], 2);
        assert_eq!(blocks["state"], "proposal");
        assert_eq!(blocks["layout"], "centre_lines");
        assert_eq!(blocks["units"], "m");
        let summary = &blocks["summary"];
        assert_eq!(Some(summary), proposed.blocks.as_ref(), "{name}");
        let listed = blocks["blocks"].as_array().unwrap();
        assert_eq!(summary["blocks"], listed.len(), "{name}");
        assert_eq!(
            summary["blocks"], report["quads"]["blocks"]["count"],
            "{name}"
        );
        assert_eq!(
            summary["cells"], report["mesh"]["cells_in_section"],
            "{name}"
        );
        let n = |v: &serde_json::Value| v.as_u64().unwrap();
        assert_eq!(
            n(&summary["cells_in_blocks"])
                + n(&summary["cells_in_wall_layers"])
                + n(&summary["cells_in_free_quads"]),
            n(&summary["cells"]),
            "{name}"
        );
        assert!(n(&summary["cells_in_wall_layers"]) > 0, "{name}");
        assert_eq!(
            summary["irregular_nodes"], report["quads"]["irregular_nodes"],
            "{name}"
        );
        let corners = blocks["corners"].as_array().unwrap();
        let edges = blocks["edges"].as_array().unwrap();
        assert_eq!(summary["corners"], corners.len());
        assert_eq!(summary["edges"], edges.len());
        let mut in_blocks = 0;
        for block in listed {
            let cells = [n(&block["cells"][0]), n(&block["cells"][1])];
            in_blocks += cells[0] * cells[1];
            assert_eq!(block["corners"].as_array().unwrap().len(), 4);
            for (k, side) in block["sides"].as_array().unwrap().iter().enumerate() {
                let along: u64 = side
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|e| n(&edges[n(e) as usize]["cells"]))
                    .sum();
                assert_eq!(along, cells[k % 2], "{name}: {block}");
            }
            assert_eq!(block["grade"], "good", "{name}: {block}");
            assert!(block["least_scaled_jacobian"].as_f64().unwrap() >= 0.4);
        }
        assert_eq!(in_blocks, n(&summary["cells_in_blocks"]), "{name}");
        for edge in edges {
            for corner in edge["corners"].as_array().unwrap() {
                assert!((n(corner) as usize) < corners.len());
            }
            let points = edge["points"].as_array().unwrap();
            assert_eq!(points.len() as u64, n(&edge["cells"]) + 1);
            let across = edge["across"].as_str().unwrap();
            assert!(
                ["block", "wall layers", "free quads", "boundary"].contains(&across),
                "{across}"
            );
        }
        // the layers of the report, wall by wall
        let with_layers: Vec<&serde_json::Value> = report["section"]["boundaries"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|b| !b["layers"].is_null())
            .collect();
        let rings = blocks["wall_layers"].as_array().unwrap();
        assert_eq!(rings.len(), with_layers.len(), "{name}");
        for (ring, boundary) in rings.iter().zip(with_layers) {
            assert_eq!(ring["boundary"], boundary["name"]);
            assert_eq!(ring["count"], boundary["layers"]["count"]);
            assert_eq!(ring["first_height"], boundary["layers"]["first_height"]);
        }
        // the places with free quads
        let free = blocks["free_quads"].as_array().unwrap();
        assert_eq!(free.len(), places, "{name}");
        assert_eq!(summary["free_quads"]["places"], places);
        let picture = std::fs::read_to_string(dir.join(&plan_dir).join("blocks.svg")).unwrap();
        assert!(picture.contains("edge of a block"), "{name}");
        assert!(picture.contains(&format!("{} blocks along the centre lines", listed.len())));
        assert_eq!(
            picture.contains("free quads where a block failed"),
            places > 0,
            "{name}"
        );
        if places > 0 {
            assert_eq!(free[0]["number"], 1);
            assert!(free[0]["why"].as_str().unwrap().contains("rounded end"));
            assert_eq!(
                free[0]["share_of_area"],
                report["quads"]["free_quads"]["regions"][0]["share_of_area"]
            );
            assert_eq!(
                summary["free_quads"]["share_of_area"],
                free[0]["share_of_area"]
            );
            assert!(picture.contains("Place 1: free quads on"), "{name}");
            assert!(
                edges.iter().any(|e| e["across"] == "free quads"),
                "{name}: no edge beside the free quads"
            );
        } else {
            assert_eq!(summary["free_quads"]["share_of_area"], 0.0);
            assert!(!edges.iter().any(|e| e["across"] == "free quads"));
        }
        // nothing of a mesh in the folder of the proposal
        for file in [
            "report.json",
            "mesh.svg",
            "mesh-evidence.json",
            "foehncraft.vtu",
        ] {
            assert!(!dir.join(&plan_dir).join(file).exists(), "{name}: {file}");
            assert!(dir.join(&mesh_dir).join(file).exists(), "{name}: {file}");
        }
    }

    // asked for free quads, the part has no blocks to propose
    let free = settings(r#"{"mesh2d": {"cells": "quads", "quads": "free"}}"#);
    let section = channel();
    let p = plan(&section, &free, Some(Level::Coarse)).unwrap();
    let Err(e) = build::propose(&section, &p, &out(&directory, "none")) else {
        panic!("a proposal without blocks");
    };
    assert!(e.to_string().contains("no blocks to propose"), "{e}");
    assert!(!dir.join("none").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep: the engineer picks between two layouts of the blocks (PL-19,
/// PL-22), and what the plan says of the one not taken is what picking it
/// gives. Left out, `mesh2d.layout` is the centre lines (the maintainer's
/// choice). On the slot with a rounded end the plan names the cross field
/// as the better one, since its worst cell is, and lists it with its
/// numbers; the mesh made with the key set has those numbers to the last
/// digit, no place with free quads, a method name of its own, and blocks
/// that say what they are. The plan from the other side lists the centre
/// lines and names the same better one. The picture holds both under
/// their titles, at the height of the two. A key that was read and not
/// used, or numbers taken from the chosen layout twice, would pass every
/// other test: they mesh the centre lines or look at one layout only.
#[test]
fn the_other_layout_of_the_blocks_is_listed_and_can_be_picked() {
    let dir = std::env::temp_dir().join(format!("kofl-2d-layout-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let directory = mesh_engine::MeshDirectory::open(&dir).unwrap();
    let section = slot_with_a_rounded_end();
    let with = |layout: &str| {
        let s = settings(&format!(
            r#"{{"mesh2d": {{"cells": "quads", "layout": "{layout}"}}}}"#
        ));
        plan(&section, &s, None).unwrap()
    };
    let left_out = plan(
        &section,
        &settings(r#"{"mesh2d": {"cells": "quads"}}"#),
        None,
    )
    .unwrap();
    assert_eq!(left_out.layout, None);
    assert_eq!(with("centre_lines").layout, Some(BlockLayout::CentreLines));
    assert_eq!(with("cross_field").layout, Some(BlockLayout::CrossField));

    let centre = build::propose(&section, &left_out, &out(&directory, "centre")).unwrap();
    let field = build::propose(&section, &with("cross_field"), &out(&directory, "field")).unwrap();
    let meshed = build::generate(&section, &with("cross_field"), &out(&directory, "mesh")).unwrap();
    let compared = [centre.comparison.unwrap(), field.comparison.unwrap()];
    let summaries = [centre.blocks.unwrap(), field.blocks.unwrap()];
    assert_eq!(summaries[0]["layout"], "centre_lines");
    assert_eq!(summaries[1]["layout"], "cross_field");
    for (k, c) in compared.iter().enumerate() {
        let other = &c["alternatives"][0];
        assert_eq!(other["layout"], summaries[1 - k]["layout"]);
        assert_eq!(other["laid"], true);
        assert_eq!(other["summary"], summaries[1 - k]);
        assert_eq!(c["better"]["layout"], "cross_field", "{c}");
        assert!(
            c["better"]["why"]
                .as_str()
                .unwrap()
                .contains("worst cell is better"),
            "{c}"
        );
    }
    assert_eq!(compared[0]["better"], compared[1]["better"]);

    // the mesh of the picked layout
    assert_eq!(meshed.blocks.as_ref(), Some(&summaries[1]));
    let report = &meshed.report;
    assert_eq!(
        report["algorithm"],
        build::MESH2D_FIELD_BLOCK_QUADS_ALGORITHM
    );
    assert_eq!(report["quads"]["layout"], "cross_field");
    assert_eq!(report["quads"]["method"], "blocks");
    assert_eq!(centre.report["quads"]["layout"], "centre_lines");
    assert_eq!(summaries[0]["free_quads"]["places"], 1);
    assert_eq!(summaries[1]["free_quads"]["places"], 0);
    let read = |path: &str| std::fs::read_to_string(dir.join(path)).unwrap();
    assert!(read("mesh/mesh-evidence.json").contains(build::MESH2D_FIELD_BLOCK_QUADS_ALGORITHM));
    let blocks: serde_json::Value = serde_json::from_str(&read("mesh/blocks.json")).unwrap();
    assert_eq!(blocks["layout"], "cross_field");
    for block in blocks["blocks"].as_array().unwrap() {
        assert_eq!(block["part"], "patch");
    }

    // one picture with both, the chosen one first
    let picture = read("centre/blocks.svg");
    let first = picture.find("1. Blocks from the centre lines").unwrap();
    let second = picture.find("2. Blocks from the cross field").unwrap();
    assert!(first < second);
    assert!(picture[second..].contains("mesh2d.layout = \"cross_field\""));
    assert!(picture[second..].contains("The better one: its worst cell"));
    assert!(!picture[first..second].contains("The better one"));
    let heights: Vec<f64> = picture
        .match_indices("<svg ")
        .map(|(at, _)| {
            let tag = picture[at..].split('>').next().unwrap();
            let height = tag.split(" height=\"").nth(1).unwrap();
            height.split('"').next().unwrap().parse().unwrap()
        })
        .collect();
    assert_eq!(heights.len(), 3);
    assert_eq!(heights[0], heights[1] + heights[2] + 2.0 * 34.0);

    // picked where there are no blocks, the key is named and not used
    for (cells, quads) in [("quads", "free"), ("triangles", "blocks")] {
        let s = settings(&format!(
            r#"{{"mesh2d": {{"cells": "{cells}", "quads": "{quads}", "layout": "cross_field"}}}}"#
        ));
        let p = plan(&section, &s, None).unwrap();
        assert!(
            p.notes.iter().any(|n| n.contains("mesh2d.layout")),
            "{cells} {quads}: {:?}",
            p.notes
        );
    }
    assert!(!left_out.notes.iter().any(|n| n.contains("mesh2d.layout")));
    assert!(
        !with("cross_field")
            .notes
            .iter()
            .any(|n| n.contains("mesh2d.layout"))
    );
    assert!(serde_json::from_str::<MeshSettings>(r#"{"mesh2d": {"layout": "medial"}}"#).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep: a part whose cross field has no layout still gets its proposal
/// and its mesh from the centre lines, with the reason why there is no
/// alternative; picked there, the cross field is refused with that reason
/// and the way out, and nothing is written. A rectangle has no line of
/// the field to lay blocks from. In a needle neither layout holds, so the
/// refusal must not promise blocks from the centre lines. An alternative
/// that ended the plan when it fails would take the proposal from every
/// such part, and the parts of the other tests have both layouts.
#[test]
fn a_part_without_a_cross_field_layout_says_so_and_keeps_its_blocks() {
    let dir = std::env::temp_dir().join(format!("kofl-2d-no-field-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let directory = mesh_engine::MeshDirectory::open(&dir).unwrap();
    let flat = |polygon: &[[f64; 2]]| {
        let (points, triangles) = pushed(polygon, &AXES, [0.0; 3], 0.2, 1.0);
        section_of(&stl(&points, &triangles), Units::Metres)
    };
    let quads = settings(r#"{"mesh2d": {"cells": "quads"}}"#);
    let picked = settings(r#"{"mesh2d": {"cells": "quads", "layout": "cross_field"}}"#);

    let section = flat(&rectangle(3.0, 1.0));
    let p = plan(&section, &quads, None).unwrap();
    let made = build::propose(&section, &p, &out(&directory, "plan")).unwrap();
    let c = made.comparison.unwrap();
    assert_eq!(c["better"]["layout"], "centre_lines");
    let other = &c["alternatives"][0];
    assert_eq!(
        (&other["layout"], &other["laid"]),
        (&"cross_field".into(), &false.into())
    );
    assert!(other["summary"].is_null());
    let why = other["why_not"].as_str().unwrap();
    assert!(why.contains("the cross field has no line"), "{why}");
    let picture = std::fs::read_to_string(dir.join("plan/blocks.svg")).unwrap();
    assert!(picture.contains(&format!("no layout for this part: {why}")));
    assert!(!picture.contains("The better one"));

    let p = plan(&section, &picked, None).unwrap();
    let Err(e) = build::generate(&section, &p, &out(&directory, "mesh")) else {
        panic!("a mesh without a layout");
    };
    let e = e.to_string();
    assert!(
        e.contains(why)
            && e.contains("The centre lines can be laid")
            && e.contains("mesh2d.layout to \"centre_lines\""),
        "{e}"
    );
    assert!(!dir.join("mesh").exists());

    let section = flat(&[[0.0, 0.0], [10.0, 0.0], [9.0, 1.5]]);
    let p = plan(&section, &picked, None).unwrap();
    let e = build::mesh(&section, &p).unwrap_err().to_string();
    assert!(
        e.contains("meshed with free quads") && !e.contains("can be laid"),
        "{e}"
    );
    let p = plan(&section, &quads, None).unwrap();
    let Err(e) = build::propose(&section, &p, &out(&directory, "needle")) else {
        panic!("a proposal without blocks");
    };
    let e = e.to_string();
    assert!(
        e.contains("no blocks to propose") && !e.contains("cross_field"),
        "{e}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep: a disc, whose centre lines give no block, gets the O-grid of its
/// cross field without a setting (the maintainer's choice, 2026-12-29):
/// five blocks, no free quads, the very mesh of the picked cross field,
/// and a note that says why the layout is not the usual one. A layout that
/// was picked is kept: the centre lines leave free quads, and their plan
/// is refused with the way out. The other parts have blocks from the
/// centre lines or from neither layout, so none sees the change of layout,
/// nor a fallback that overrules the engineer.
#[test]
fn a_disc_gets_the_blocks_of_the_cross_field_by_itself() {
    let dir = std::env::temp_dir().join(format!("kofl-2d-disc-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let directory = mesh_engine::MeshDirectory::open(&dir).unwrap();
    let disc: Vec<[f64; 2]> = (0..96)
        .map(|k| std::f64::consts::TAU * f64::from(k) / 96.0)
        .map(|a| [a.cos(), a.sin()])
        .collect();
    let (points, triangles) = pushed(&disc, &AXES, [0.0; 3], 0.2, 1.0);
    let section = section_of(&stl(&points, &triangles), Units::Metres);
    let with = |more: &str| {
        let s = settings(&format!(
            r#"{{"size": {{"level": "coarse"}}, "mesh2d": {{"cells": "quads"{more}}}}}"#
        ));
        plan(&section, &s, None).unwrap()
    };
    let (left_out, centre, field) = (
        with(""),
        with(r#", "layout": "centre_lines""#),
        with(r#", "layout": "cross_field""#),
    );
    let notes = |r: &serde_json::Value| r["notes"].to_string();
    let says = "the centre lines give no block for this part";

    let shown = build::propose(&section, &left_out, &out(&directory, "plan")).unwrap();
    let blocks = shown.blocks.unwrap();
    assert_eq!(shown.layout, Some(BlockLayout::CrossField));
    assert_eq!(blocks["layout"], "cross_field");
    assert_eq!(blocks["blocks"], 5);
    assert_eq!(blocks["free_quads"]["places"], 0);
    let compared = shown.comparison.unwrap();
    assert_eq!(compared["better"]["layout"], "cross_field");
    assert_eq!(compared["alternatives"][0]["layout"], "centre_lines");
    assert_eq!(compared["alternatives"][0]["laid"], false);

    let meshed = build::generate(&section, &left_out, &out(&directory, "mesh")).unwrap();
    assert_eq!(meshed.layout, Some(BlockLayout::CrossField));
    assert_eq!(meshed.blocks.unwrap(), blocks);
    assert_eq!(meshed.report["quads"]["layout"], "cross_field");
    assert!(notes(&meshed.report).contains(says), "{}", meshed.report);
    let picked = build::generate(&section, &field, &out(&directory, "field")).unwrap();
    assert_eq!(picked.report["quality"], meshed.report["quality"]);
    assert!(!notes(&picked.report).contains(says));

    let kept = build::generate(&section, &centre, &out(&directory, "centre")).unwrap();
    assert_eq!(kept.layout, None);
    assert_eq!(kept.report["quads"]["method"], "free quads");
    let Err(e) = build::propose(&section, &centre, &out(&directory, "none")) else {
        panic!("a proposal without blocks");
    };
    let e = e.to_string();
    assert!(e.contains("leave mesh2d.layout out"), "{e}");
    assert!(!dir.join("none").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Keep: the better of two layouts is found in the order of PL-20: the
/// grade of the worst cell, its scaled Jacobian beyond the margin, then
/// the area left to free quads, the blocks, the irregular nodes, and the
/// centre lines when all is equal. Each row differs from an even pair in
/// the points that decide and in one that must not. The parts of the
/// other tests are all decided by the worst cell.
#[test]
fn the_better_layout_is_judged_by_its_cells_first() {
    let judged = |least, free, blocks, irregular| Judged {
        least,
        free,
        blocks,
        irregular,
    };
    let even = judged(0.60, 0.0, 10, 20);
    for (what, centre, field, better, says) in [
        (
            "worst cell",
            even,
            judged(0.70, 0.5, 90, 90),
            true,
            "0.70 against 0.60",
        ),
        (
            "worst cell",
            even,
            judged(0.50, 0.0, 1, 1),
            false,
            "0.60 against 0.50",
        ),
        // closer than the margin, but one of them has a flagged cell
        (
            "grade",
            judged(0.41, 0.0, 90, 20),
            judged(0.39, 0.0, 10, 20),
            false,
            "0.41 against 0.39",
        ),
        (
            "grade",
            judged(0.19, 0.0, 10, 20),
            judged(0.21, 0.0, 90, 20),
            true,
            "0.21 against 0.19",
        ),
        // few blocks, because most of the part has none
        (
            "free quads",
            judged(0.60, 0.98, 1, 20),
            judged(0.57, 0.0, 9, 20),
            true,
            "0.0 % against 98.0 %",
        ),
        (
            "blocks",
            even,
            judged(0.56, 0.0, 9, 90),
            true,
            "9 against 10",
        ),
        (
            "blocks",
            even,
            judged(0.64, 0.0, 11, 1),
            false,
            "10 against 11",
        ),
        (
            "irregular nodes",
            even,
            judged(0.60, 0.0, 10, 19),
            true,
            "19 against 20",
        ),
        (
            "irregular nodes",
            even,
            judged(0.60, 0.0, 10, 21),
            false,
            "20 against 21",
        ),
        ("a tie", even, even, false, "default"),
    ] {
        let (got, why) = field_is_better(centre, field);
        assert_eq!(got, better, "{what}: {why}");
        assert!(why.contains(says), "{what}: {why}");
    }
}

/// Keep: the names can be changed by hand and the section stays whole
/// (PL-07, PL-08, PL-25): rename, another role, moving, join, split by
/// connected stretches and picking one edge each leave every edge in
/// exactly one boundary; a change that cannot be meant (a name in use, a
/// moving inlet, a role that is not built) is refused and changes
/// nothing. An edit that lost an edge gives a section the mesher refuses
/// much later, far from the command that caused it.
#[test]
fn names_are_changed_by_hand_and_every_edge_keeps_one_boundary() {
    let mut s = channel();
    let names = |s: &Section| {
        s.boundaries
            .iter()
            .map(|b| b.name.clone())
            .collect::<Vec<_>>()
    };
    let edges = |s: &Section| s.boundaries.iter().map(|b| b.edges.len()).sum::<usize>();
    let all = edges(&s);
    let change = |s: &mut Section, c: Change| {
        let r = apply(s, &c);
        s.check().unwrap();
        assert_eq!(edges(s), all);
        r
    };
    // the walls of the channel are two stretches between the open ends
    change(
        &mut s,
        Change::Split {
            name: "walls".into(),
        },
    )
    .unwrap();
    assert_eq!(names(&s)[..4], ["inlet", "outlet", "walls_1", "walls_2"]);
    change(
        &mut s,
        Change::Rename {
            from: "walls_1".into(),
            to: "outer_wall".into(),
        },
    )
    .unwrap();
    for k in 1..=5 {
        change(
            &mut s,
            Change::Moving {
                name: format!("vane_{k}"),
                moving: true,
            },
        )
        .unwrap();
    }
    assert_eq!(s.boundaries.iter().filter(|b| b.moving).count(), 5);
    change(
        &mut s,
        Change::Join {
            names: vec!["vane_1".into(), "vane_2".into()],
            to: "front_vanes".into(),
        },
    )
    .unwrap();
    let joined = s
        .boundaries
        .iter()
        .find(|b| b.name == "front_vanes")
        .unwrap();
    assert!(joined.moving && joined.edges.len() == 8);
    change(
        &mut s,
        Change::Role {
            name: "outlet".into(),
            role: PatchRole::Unspecified,
        },
    )
    .unwrap();
    // one edge by a point beside it: the middle of the inlet
    let curves = s.curves().unwrap();
    let inlet = s
        .boundaries
        .iter()
        .find(|b| b.name == "inlet")
        .unwrap()
        .edges[0];
    let middle = curves[inlet[0]][inlet[1]].point(0.5);
    change(
        &mut s,
        Change::Pick {
            at: middle,
            to: "opening".into(),
        },
    )
    .unwrap();
    assert!(
        !names(&s).contains(&"inlet".to_owned()),
        "the inlet was one edge: it is renamed whole"
    );
    assert_eq!(
        s.boundaries
            .iter()
            .find(|b| b.name == "opening")
            .unwrap()
            .edges,
        [inlet]
    );

    // refused, and nothing changes
    let before = s.clone();
    for c in [
        Change::Rename {
            from: "opening".into(),
            to: "outer_wall".into(),
        },
        Change::Rename {
            from: "nothing".into(),
            to: "x".into(),
        },
        Change::Rename {
            from: "opening".into(),
            to: "two words".into(),
        },
        Change::Moving {
            name: "opening".into(),
            moving: true,
        },
        Change::Role {
            name: "outer_wall".into(),
            role: PatchRole::Periodic,
        },
        Change::Split {
            name: "vane_3".into(),
        },
        Change::Join {
            names: vec!["opening".into(), "outer_wall".into()],
            to: "both".into(),
        },
    ] {
        assert!(change(&mut s, c.clone()).is_err(), "{c:?}");
        assert_eq!(s, before, "{c:?}");
    }
}
