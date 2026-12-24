//! Structures in housings (PS-28 to PS-34, PS-41, PS-56): the housings
//! are made here, so every size is known.

use std::f64::consts::{PI, TAU};

use mesh_porous::housing::{Baked, propose};
use mesh_porous::{
    Body, BodyRequest, FusedBody, Housed, Kind, Lattice, Shell, Structure, fused_body, read,
};

type P = [f64; 3];

fn quad(t: &mut Vec<[P; 3]>, a: P, b: P, c: P, d: P) {
    t.push([a, b, c]);
    t.push([a, c, d]);
}

const CORNERS: usize = 48;

/// A tube along z (`ri` 0: a full cylinder) with [`CORNERS`] corners.
fn tube(ri: f64, ro: f64, l: f64) -> Vec<[P; 3]> {
    let at = |r: f64, i: usize, z: f64| {
        let a = TAU * (i % CORNERS) as f64 / CORNERS as f64;
        [r * a.cos(), r * a.sin(), z]
    };
    let mut t = Vec::new();
    for i in 0..CORNERS {
        let j = i + 1;
        let o = |i, z| at(ro, i, z);
        let r = |i, z| at(ri, i, z);
        quad(&mut t, o(i, 0.0), o(j, 0.0), o(j, l), o(i, l));
        if ri > 0.0 {
            quad(&mut t, r(j, 0.0), r(i, 0.0), r(i, l), r(j, l));
            quad(&mut t, r(i, 0.0), r(j, 0.0), o(j, 0.0), o(i, 0.0));
            quad(&mut t, o(i, l), o(j, l), r(j, l), r(i, l));
        } else {
            t.push([[0.0; 3], o(j, 0.0), o(i, 0.0)]);
            t.push([[0.0, 0.0, l], o(i, l), o(j, l)]);
        }
    }
    t
}

fn block(hi: P) -> Vec<[P; 3]> {
    let [x, y, z] = hi;
    let mut t = Vec::new();
    let v = |i: usize| {
        [
            if i & 1 == 1 { x } else { 0.0 },
            if i & 2 == 2 { y } else { 0.0 },
            if i & 4 == 4 { z } else { 0.0 },
        ]
    };
    for f in [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ] {
        quad(&mut t, v(f[0]), v(f[1]), v(f[2]), v(f[3]));
    }
    t
}

/// The area of the regular polygon the tubes are made of.
fn polygon(r: f64) -> f64 {
    0.5 * CORNERS as f64 * r * r * (TAU / CORNERS as f64).sin()
}

fn structure(housing: &str, zone: &str) -> Structure {
    let text = format!(
        "format = \"koflcraft.porous\"\nformat_version = \"1.1\"\n[housing]\nfile = \"h.stl\"\n{housing}\n[[zone]]\nname = \"core\"\n{zone}"
    );
    read(&text).unwrap_or_else(|e| panic!("{e:?}"))
}

fn shell(s: &Structure, soup: &[[P; 3]]) -> Shell {
    let housing = s.housing.clone().expect("a housing");
    let body = Body::new(soup, housing.scale(s.units)).expect("closed");
    Shell::new(housing, body, Some(2.0e5)).unwrap_or_else(|e| panic!("{e}"))
}

fn fuse(s: &Structure, shell: &Shell, resolution: usize) -> FusedBody {
    let lattice = Lattice::in_housing(&s.zones[0], shell).unwrap_or_else(|e| panic!("{e}"));
    let housed = Housed::new(s, &lattice, shell).expect("the shell is the file's");
    let request = BodyRequest {
        resolution: Some(resolution),
    };
    let f = fused_body(&housed, s.units, &request).unwrap_or_else(|e| panic!("{e}"));
    assert!(f.report.closed, "{:?}", f.report);
    // What the solid leaves of the inside is the fluid.
    let r = &f.report;
    assert!((r.fluid_volume / r.inside_volume - r.porosity).abs() < 1e-12);
    f
}

const CAN_PORTS: &str = "kind = \"solid\"\n\
    [[housing.port]]\nname = \"inlet\"\nat = [0, 0, 0]\nout = [0, 0, -1]\nradius = 10\n\
    [[housing.port]]\nname = \"outlet\"\nat = [0, 0, 24]\nout = [0, 0, 1]\nradius = 10\n";
const GYROID: &str = "[zone.generator]\nfamily = \"tpms\"\ntype = \"gyroid\"\nform = \"sheet\"\ncell = 8\nwall = 1.0\n";

/// Invariant: a can is seen as a solid with its two bore ends as ports,
/// a cylinder as a flow space with its two caps, and neither the strips
/// of a faceted wall nor a bolt hole become ports. A loop walked the
/// wrong way round finds the outer rim (radius 12) instead of the bore.
#[test]
fn the_openings_of_cans_cylinders_and_boxes_are_found() {
    let can = Body::new(&tube(10.0, 12.0, 24.0), 1.0).unwrap();
    let (kind, o) = propose(&can);
    assert_eq!(kind, Kind::Solid);
    assert_eq!(o.len(), 2, "{o:?}");
    for q in &o {
        assert!(q.likely && (q.radius - 10.0).abs() < 1e-9);
        assert!((q.area - polygon(10.0)).abs() < 1e-6);
        let out = if q.at[2] < 1.0 { -1.0 } else { 1.0 };
        assert!((q.out[2] - out).abs() < 1e-12, "{q:?}");
    }
    let full = Body::new(&tube(0.0, 10.0, 24.0), 1.0).unwrap();
    let (kind, o) = propose(&full);
    assert_eq!((kind, o.len()), (Kind::Flow, 2), "{o:?}");
    assert!(o.iter().all(|q| q.likely && q.out[2].abs() > 0.999));
    // A box: six faces, the pair farthest apart is likely.
    let (kind, o) = propose(&Body::new(&block([10.0, 12.0, 30.0]), 1.0).unwrap());
    assert_eq!((kind, o.len()), (Kind::Flow, 6));
    let likely: Vec<_> = o.iter().filter(|q| q.likely).collect();
    assert_eq!(likely.len(), 2);
    assert!(likely.iter().all(|q| q.out[2].abs() > 0.999));
}

/// Invariant: distance and side of a housing are those of the shape,
/// also for a surface turned inside out and given in other units. The far
/// clusters' dipoles must not flip a side; only here are they checked
/// against a known shape.
#[test]
fn distance_and_side_are_those_of_the_shape() {
    let mut turned = block([1.0, 1.2, 3.0]);
    for t in &mut turned {
        t.swap(0, 1);
    }
    let b = Body::new(&turned, 10.0).unwrap();
    assert!((b.volume() - 3600.0).abs() < 1e-6);
    assert_eq!(b.open_edges(), 0);
    let hi = [10.0, 12.0, 30.0];
    for i in 0..4000 {
        let t = i as f64;
        let p = [0.618_034, 0.754_878, 0.569_840]
            .iter()
            .zip(hi)
            .map(|(k, h)| (t * k) % 1.0 * 1.6 * h - 0.3 * h)
            .collect::<Vec<_>>();
        let p = [p[0], p[1], p[2]];
        let q = [0, 1, 2].map(|k| (p[k] - 0.5 * hi[k]).abs() - 0.5 * hi[k]);
        let inside = q.iter().all(|x| *x < 0.0);
        let d = if inside {
            -q.iter().fold(f64::NEG_INFINITY, |a, &b| a.max(b))
        } else {
            q.iter().map(|x| x.max(0.0).powi(2)).sum::<f64>().sqrt()
        };
        assert!((b.distance(p) - d).abs() < 1e-9, "{p:?}");
        assert_eq!(b.inside(p), inside, "{p:?}");
    }
}

/// Invariant: a gyroid in a can becomes one closed solid with the can,
/// nothing sticks out of it, its two passages both run from port to
/// port and stay apart, and the can's inside has its true volume. A
/// structure that only touches the wall shows as loose parts here; one
/// not cut at the housing makes the solid larger than the can.
#[test]
fn a_gyroid_and_its_can_become_one_solid() {
    let s = structure(
        CAN_PORTS,
        &format!("{GYROID}[zone.join]\nfillet = 0.8\nramp = {{ band = 3, to = 2 }}\n"),
    );
    let shell = shell(&s, &tube(10.0, 12.0, 24.0));
    let f = fuse(&s, &shell, 24);
    let r = &f.report;
    assert_eq!(r.solid_parts, 1, "{r:?}");
    let inside = polygon(10.0) * 24.0;
    assert!((r.inside_volume / inside - 1.0).abs() < 0.02, "{r:?}");
    let metal = polygon(12.0) * 24.0 - inside;
    let solid = metal + r.inside_volume - r.fluid_volume;
    assert!((r.solid_volume / solid - 1.0).abs() < 0.02, "{r:?}");
    for v in &f.surface.vertices {
        let rad = (v[0] * v[0] + v[1] * v[1]).sqrt();
        assert!(rad < 12.01 && v[2] > -0.01 && v[2] < 24.01, "{v:?}");
    }
    let through: Vec<&str> = r
        .passages
        .iter()
        .filter(|p| p.ports.len() == 2)
        .map(|p| p.passage)
        .collect();
    assert_eq!(through, ["a", "b"], "{r:?}");
    // A sheet-metal can thinner than the grid is still tight: the
    // structure reaches its wall and does not come through it.
    let thin = self::shell(&s, &tube(10.0, 10.3, 24.0));
    assert!(thin.baked.step > 0.3);
    let t = fuse(&s, &thin, 40);
    assert_eq!(t.report.solid_parts, 1, "{:?}", t.report);
    let rim = |v: &P| (v[0] * v[0] + v[1] * v[1]).sqrt();
    assert!(t.surface.vertices.iter().all(|v| rim(v) < 10.31));
    // The fillet and the ramp add metal at the wall.
    let plain = structure(CAN_PORTS, GYROID);
    let p = fuse(&plain, &shell, 24);
    assert!(p.report.solid_volume < r.solid_volume);
    assert!(p.report.porosity > r.porosity);
}

/// Invariant: the same cylinder given as its flow space, with a wall put
/// round it, gives the can's solid, open at both ports. A wall that also
/// closes the ports, or that ends round instead of flat at them, changes
/// the volume or the height.
#[test]
fn a_flow_space_with_a_wall_is_the_can() {
    let zone = format!("{GYROID}[zone.join]\nfillet = 0.8\n");
    let flow = structure(
        &CAN_PORTS.replace("kind = \"solid\"", "kind = \"flow\"\nwall = 2"),
        &zone,
    );
    let a = fuse(&flow, &shell(&flow, &tube(0.0, 10.0, 24.0)), 24);
    let can = structure(CAN_PORTS, &zone);
    let b = fuse(&can, &shell(&can, &tube(10.0, 12.0, 24.0)), 24);
    assert_eq!(a.report.solid_parts, 1, "{:?}", a.report);
    let ratio = a.report.solid_volume / b.report.solid_volume;
    assert!((ratio - 1.0).abs() < 0.01, "{ratio}");
    assert!((a.report.porosity - b.report.porosity).abs() < 0.01);
    assert!(
        a.surface
            .vertices
            .iter()
            .all(|v| v[2] > -0.35 && v[2] < 24.35)
    );
    // Without a wall only the structure is left, cut to the cylinder.
    let bare = structure(
        &CAN_PORTS.replace("kind = \"solid\"", "kind = \"flow\""),
        &zone,
    );
    let c = fuse(&bare, &shell(&bare, &tube(0.0, 10.0, 24.0)), 24);
    let own = c.report.inside_volume - c.report.fluid_volume;
    assert!(
        (c.report.solid_volume / own - 1.0).abs() < 0.03,
        "{:?}",
        c.report
    );
}

/// Invariant: with one passage per port pair the two fluids never meet
/// and each runs from its inlet to its outlet; without the seals the
/// report says that they meet. A seal on the wrong side closes the port
/// it belongs to.
#[test]
fn two_fluids_stay_apart() {
    let ports = |passages: bool| {
        let port = |name: &str, at: P, out: P, radius: f64, p: &str, across: &str| {
            let passage = if passages {
                format!("passage = \"{p}\"\nseal = 1.2\n")
            } else {
                String::new()
            };
            format!(
                "[[housing.port]]\nname = \"{name}\"\nat = {at:?}\nout = {out:?}\nradius = {radius}\nclear = 2\nacross = \"{across}\"\n{passage}"
            )
        };
        format!(
            "kind = \"flow\"\nwall = 1.5\n{}{}{}{}",
            port(
                "hot_in",
                [8.0, 8.0, 0.0],
                [0.0, 0.0, -1.0],
                11.4,
                "a",
                "housing"
            ),
            port(
                "hot_out",
                [8.0, 8.0, 40.0],
                [0.0, 0.0, 1.0],
                11.4,
                "a",
                "housing"
            ),
            port(
                "cold_in",
                [0.0, 8.0, 8.0],
                [-1.0, 0.0, 0.0],
                5.0,
                "b",
                "port"
            ),
            port(
                "cold_out",
                [16.0, 8.0, 32.0],
                [1.0, 0.0, 0.0],
                5.0,
                "b",
                "port"
            ),
        )
    };
    // The side ports are faces of their own: discs would do, squares are
    // simpler to cut out of a side.
    let mut soup = block([16.0, 16.0, 40.0]);
    soup.retain(|t| !(t.iter().all(|p| p[0] == 0.0) || t.iter().all(|p| p[0] == 16.0)));
    for (x, z) in [(0.0, 8.0), (16.0, 32.0)] {
        let at = |y: f64, z: f64| [x, y, z];
        let (r, o) = (3.0, [[0.0, 0.0], [16.0, 0.0], [16.0, 40.0], [0.0, 40.0]]);
        let i = [
            [8.0 - r, z - r],
            [8.0 + r, z - r],
            [8.0 + r, z + r],
            [8.0 - r, z + r],
        ];
        let mut side = Vec::new();
        for k in 0..4 {
            let m = (k + 1) % 4;
            let p = |q: [f64; 2]| at(q[0], q[1]);
            quad(&mut side, p(o[k]), p(o[m]), p(i[m]), p(i[k]));
        }
        quad(
            &mut side,
            at(i[0][0], i[0][1]),
            at(i[1][0], i[1][1]),
            at(i[2][0], i[2][1]),
            at(i[3][0], i[3][1]),
        );
        if x == 0.0 {
            side.iter_mut().for_each(|t| t.swap(1, 2));
        }
        soup.extend(side);
    }
    let zone = format!("{GYROID}[zone.join]\nfillet = 0.5\n");
    let s = structure(&ports(true), &zone);
    let r = fuse(&s, &shell(&s, &soup), 20).report;
    let of = |w: &str| r.passages.iter().find(|p| p.passage == w);
    assert!(of("a").is_some() && of("b").is_some(), "{r:?}");
    assert_eq!(of("a").unwrap().ports, ["hot_in", "hot_out"], "{r:?}");
    assert_eq!(of("b").unwrap().ports, ["cold_in", "cold_out"], "{r:?}");
    assert!(!r.problems.iter().any(|p| p.contains("meet")), "{r:?}");
    let s = structure(&ports(false), &zone);
    let r = fuse(&s, &shell(&s, &soup), 20).report;
    assert!(r.passages.iter().any(|p| p.ports.len() == 4), "{r:?}");
}

/// Invariant: a square honeycomb in a round can (PS-56) is one solid with
/// it, every channel left runs from port to port, and channels the wall
/// cuts to slivers are filled; plugged by turns no channel runs through.
/// A checkerboard that counts one axis only leaves rows of open channels.
#[test]
fn a_monolith_in_a_round_can() {
    let comb = |fill: f64| {
        format!(
            "[zone.generator]\nfamily = \"honeycomb\"\nshape = \"square\"\npitch = 2.5\nwall = 0.5\n[zone.join]\nskin = 0.5\nfill_below = {fill}\n"
        )
    };
    let s = structure(CAN_PORTS, &comb(0.4));
    let can = shell(&s, &tube(10.0, 12.0, 24.0));
    let r = fuse(&s, &can, 10).report;
    assert!(r.ok, "{r:?}");
    assert!(r.passages.iter().all(|p| p.ports.len() == 2));
    let channels: usize = r.passages.iter().map(|p| p.spaces).sum();
    let open = structure(CAN_PORTS, &comb(0.0));
    let r0 = fuse(&open, &can, 10).report;
    let more: usize = r0.passages.iter().map(|p| p.spaces).sum();
    assert!(channels < more && channels > 32, "{channels} of {more}");
    assert!((channels as f64) < PI * 100.0 / 6.25);

    let plugged = CAN_PORTS
        .replace(
            "name = \"inlet\"",
            "name = \"inlet\"\npassage = \"a\"\nseal = 3",
        )
        .replace(
            "name = \"outlet\"",
            "name = \"outlet\"\npassage = \"b\"\nseal = 3",
        );
    let s = structure(&plugged, &comb(0.4));
    let r = fuse(&s, &shell(&s, &tube(10.0, 12.0, 24.0)), 10).report;
    assert!(r.passages.iter().all(|p| p.ports.len() == 1), "{r:?}");
    assert_eq!(r.passages.iter().map(|p| p.spaces).sum::<usize>(), channels);
    assert!(r.ok, "{r:?}");
}

/// Invariant: a housing that cannot be understood says why: an opening
/// not given as a port, the flow space called a solid, a port in the air.
#[test]
fn housings_that_leak_are_refused() {
    let one = CAN_PORTS
        .split("[[housing.port]]\nname = \"outlet\"")
        .next()
        .unwrap();
    let make = |housing: &str, soup: &[[P; 3]]| {
        let s = structure(housing, GYROID);
        let h = s.housing.unwrap();
        Shell::new(h, Body::new(soup, 1.0).unwrap(), Some(5e4)).map_err(|e| e.0)
    };
    let e = make(one, &tube(10.0, 12.0, 24.0)).unwrap_err();
    assert!(e.contains("another opening"), "{e}");
    let e = make(CAN_PORTS, &tube(0.0, 10.0, 24.0)).unwrap_err();
    assert!(e.contains("there is metal"), "{e}");
    let flow = CAN_PORTS
        .replace("solid", "flow")
        .replace("[0, 0, 24]", "[0, 0, 20]");
    let e = make(&flow, &tube(0.0, 10.0, 24.0)).unwrap_err();
    assert!(e.contains("does not lie on a flat face"), "{e}");
    assert!(Body::new(&tube(0.0, 10.0, 24.0)[..1], 1.0).is_err());
    // A shell read once goes on for ports that only feed or free
    // otherwise, not for one that lies elsewhere.
    let mut can = make(CAN_PORTS, &tube(10.0, 12.0, 24.0)).unwrap();
    let other = |to: &str| structure(&CAN_PORTS.replace("radius = 10", to), GYROID).housing;
    assert!(can.rehouse(other("radius = 10\nclear = 2").unwrap()));
    assert_eq!(can.housing.ports[0].clear, 2.0);
    assert!(!can.rehouse(other("radius = 11").unwrap()));
}

/// Invariant: the grid the preview draws from gives the field of the
/// exact surface within a tenth of its spacing where both are near the
/// structure's walls, away from the housing's own edges.
#[test]
fn the_preview_grid_gives_the_exact_field() {
    let s = structure(
        CAN_PORTS,
        &format!("{GYROID}[zone.join]\nfillet = 0.8\nramp = {{ band = 3, to = 2 }}\n"),
    );
    let shell = shell(&s, &tube(10.0, 12.0, 24.0));
    let grid: &Baked = &shell.baked;
    let lattice = Lattice::in_housing(&s.zones[0], &shell).unwrap();
    let housed = Housed::new(&s, &lattice, &shell).unwrap();
    let mut worst = 0.0f64;
    for i in 0..20_000 {
        let t = i as f64;
        let a = (t * 0.618_034) % 1.0 * TAU;
        let r = ((t * 0.754_878) % 1.0).sqrt() * 9.8;
        let p = [r * a.cos(), r * a.sin(), 1.5 + (t * 0.569_840) % 1.0 * 21.0];
        worst = worst.max((housed.solid(p) - housed.solid_baked(p)).abs());
    }
    assert!(worst < 0.1 * grid.step, "{worst} at spacing {}", grid.step);
}

/// Invariant: a structure keeps to its own volume and out of what is kept
/// free, and a file with all of a housing's fields reads back as it was
/// written. A keep-out taken with the wrong sign leaves only the rod.
#[test]
fn volumes_bound_the_structure() {
    let zone = format!(
        "fill = {{ box = {{ min = [2, 2, 4], max = [18, 18, 16] }} }}\n\
         keep_out = [{{ cylinder = {{ from = [10, 10, -1], to = [10, 10, 31], radius = 3 }} }}]\n\
         {GYROID}[zone.join]\nskin = 0.2\n"
    );
    let s = structure("kind = \"flow\"", &zone);
    let f = fuse(&s, &shell(&s, &block([20.0, 20.0, 20.0])), 24);
    let mut near = [f64::INFINITY; 2];
    for v in &f.surface.vertices {
        let rod = (v[0] - 10.0).hypot(v[1] - 10.0);
        assert!(rod > 2.98 && v[2] > 3.98 && v[2] < 16.02, "{v:?}");
        assert!(v[0] > 1.98 && v[0] < 18.02, "{v:?}");
        near = [near[0].min(rod), near[1].min(v[2])];
    }
    assert!(near[0] < 3.05 && near[1] < 4.05, "{near:?}");

    let text = format!(
        "format = \"koflcraft.porous\"\nformat_version = \"1.1\"\n[housing]\nfile = \"h.step\"\nkind = \"flow\"\nwall = 1.5\n[[housing.port]]\nname = \"in\"\nrole = \"inlet\"\nat = [1, 2, 3]\nout = [0, 0, -2]\nradius = 4\nclear = 1\nacross = \"port\"\npassage = \"b\"\nseal = 0.5\n[[zone]]\nname = \"core\"\n{zone}"
    );
    let file = mesh_porous::parse(&text).unwrap();
    let again = mesh_porous::parse(&mesh_porous::write(&file).unwrap()).unwrap();
    assert_eq!(again, file);
    let h = mesh_porous::check(&file).unwrap().housing.unwrap();
    assert_eq!((h.stl_mm, h.scale(mesh_porous::Units::Mm)), (None, 1000.0));
    assert_eq!(h.ports[0].out, [0.0, 0.0, -1.0]);
}
