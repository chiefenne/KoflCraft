use std::collections::BTreeMap;

use super::*;
use crate::file::{EdgeChoices, SurfaceFile};
use crate::fixtures;

/// A tube along x of `rings` rings of `around` points each, open at both
/// ends; `ring(j, a)` is the point of ring j at angle a. Welded by index.
fn tube(
    around: usize,
    rings: usize,
    ring: impl Fn(usize, f64) -> Vec3,
) -> (Vec<Vec3>, Vec<[usize; 3]>) {
    let mut v = Vec::new();
    for j in 0..rings {
        for i in 0..around {
            v.push(ring(j, std::f64::consts::TAU * i as f64 / around as f64));
        }
    }
    let id = |i: usize, j: usize| j * around + i % around;
    let mut t = Vec::new();
    for j in 0..rings - 1 {
        for i in 0..around {
            t.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)]);
            t.push([id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
        }
    }
    (v, t)
}

const R: f64 = 0.05;
const L: f64 = 0.4;

/// A round pipe of radius R and length L along x.
fn pipe() -> Wall {
    let (v, t) = tube(64, 41, |j, a| {
        Vec3::new(L * j as f64 / 40.0, R * a.cos(), R * a.sin())
    });
    Wall::from_triangles("pipe", v, t, &[], &[])
}

/// A square duct, side 2R, length L along x: four sharp creases along it.
fn duct() -> Wall {
    let (v, t) = tube(16, 21, |j, a| {
        // 16 points round the square, 4 per side, corners at 45° + k 90°
        let k = (a / std::f64::consts::TAU * 16.0).round() as usize;
        let (side, step) = (k / 4, (k % 4) as f64 / 4.0);
        let (y, z) = match side {
            0 => (R, -R + 2.0 * R * step),
            1 => (R - 2.0 * R * step, R),
            2 => (-R, R - 2.0 * R * step),
            _ => (-R + 2.0 * R * step, -R),
        };
        Vec3::new(L * j as f64 / 20.0, y, z)
    });
    Wall::from_triangles("duct", v, t, &[], &[])
}

/// Invariant: a point near a crease snaps to that crease as a line tie,
/// near a crease's end to the line corner, away from both to the wall,
/// and to a triangle corner only when asked for. Breaks if the order of
/// card 7 (lines first, then the wall; triangle corners off) changes, or
/// if line numbers stop being the crease numbers block.check lists. No
/// other test snaps a point.
#[test]
fn a_corner_snaps_by_the_order_of_card_7() {
    let w = duct();
    assert_eq!(w.lines().len(), 4, "four creases along the duct");
    assert_eq!(w.line_corners().len(), 8, "each crease ends at both rims");
    let reach = 0.1 * R;
    // near the crease at y = z = R, halfway along
    let p = Vec3::new(0.21, R - 0.03 * R, R + 0.01 * R);
    let s = w.snap(p, &Snap::new(reach)).unwrap();
    assert_eq!(s.kind, TieKind::Line);
    let line = s.line.unwrap();
    assert!(
        (s.point - Vec3::new(0.21, R, R)).length() < 1e-9,
        "{:?}",
        s.point
    );
    assert_eq!(
        s.tie("duct"),
        Tie::Line {
            surface: "duct".into(),
            line
        }
    );
    // the same crease is line `line` of block.check's numbering
    let curve = w.line(line).unwrap();
    assert!(curve.curve.closest(Vec3::new(0.1, R, R)).unwrap().point.x > 0.0);
    // near its end
    let s = w
        .snap(Vec3::new(0.002, R, R - 0.02 * R), &Snap::new(reach))
        .unwrap();
    assert_eq!(s.kind, TieKind::LineCorner);
    assert!((s.point - Vec3::new(0.0, R, R)).length() < 1e-12);
    // on a face, away from the creases
    let p = Vec3::new(0.205, R, 0.0);
    let s = w.snap(p, &Snap::new(reach)).unwrap();
    assert_eq!(s.kind, TieKind::Wall);
    assert!((s.normal.y.abs() - 1.0).abs() < 1e-9, "{:?}", s.normal);
    // triangle corners when asked for: the duct's vertex at x = 0.2, z = R/2
    let snap = Snap {
        triangle_corners: true,
        ..Snap::new(reach)
    };
    let s = w.snap(Vec3::new(0.201, R, 0.49 * R), &snap).unwrap();
    assert_eq!(s.kind, TieKind::TriangleCorner);
    assert!((s.point - Vec3::new(0.2, R, 0.5 * R)).length() < 1e-12);
    // lines off: the wall
    let off = Snap {
        lines: false,
        ..Snap::new(reach)
    };
    assert_eq!(
        w.snap(Vec3::new(0.21, R, R), &off).unwrap().kind,
        TieKind::Wall
    );
}

/// Invariant: the ray finds the near side of the pipe and the point of
/// the curved wall over it, on the circle to Phong's second order, and a
/// ray from a wall point does not hit its own triangle. Breaks if the ray
/// returns the flat facet's point or a farther hit. The tree's own ray
/// tests are in mesh-algorithms.
#[test]
fn the_ray_finds_the_curved_wall() {
    let w = pipe();
    let hit = w
        .ray(Vec3::new(0.2, 0.0, 1.0), Vec3::new(0.0, 0.0, -1.0))
        .unwrap();
    assert!((hit.distance - (1.0 - R)).abs() < 1e-3 * R, "{hit:?}");
    // between the facets' corners the flat facet lies inside the circle
    let between = w
        .ray(Vec3::new(0.205, 0.0, 0.0), Vec3::new(0.0, 0.3, 1.0))
        .unwrap();
    let r_flat = (between.distance * Vec3::new(0.0, 0.3, 1.0).length()).abs();
    let r_wall = (between.point.y.powi(2) + between.point.z.powi(2)).sqrt();
    assert!(
        (r_wall - R).abs() < 0.25 * (R - r_flat).abs() + 1e-12,
        "{r_flat} {r_wall}"
    );
    let again = w.ray(hit.point, Vec3::new(0.0, 0.0, -1.0)).unwrap();
    assert!((again.distance - 2.0 * R).abs() < 1e-3 * R, "{again:?}");
    assert!(
        w.ray(Vec3::new(0.2, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0))
            .is_none()
    );
}

/// Invariant: the inset normal of a point beside a crease stays the face's
/// normal (the crease's other face is left out) and turns to the side
/// asked for. Breaks if the average takes in triangles across a sharp
/// line, which tips an inset corner into the next face.
#[test]
fn the_inset_normal_stays_on_its_face() {
    let w = duct();
    let p = Vec3::new(0.2, R, 0.8 * R);
    let n = w.inset_normal(p, 0.6 * R, Some(Vec3::new(0.0, -1.0, 0.0)));
    let n = n.unwrap();
    assert!((n - Vec3::new(0.0, -1.0, 0.0)).length() < 1e-9, "{n:?}");
}

fn wedge_with(wall: &Wall, vertices: Vec<Vec3>, triangles: Vec<[usize; 3]>) -> TopologyFile {
    let mut f = fixtures::wedge();
    f.format_version = "1.1".into();
    f.surfaces.push(SurfaceFile {
        name: wall.name().into(),
        shape: SurfaceShape::Stl {
            file: "duct.stl".into(),
            patch_map: None,
            patches: Vec::new(),
        },
        faces: Vec::new(),
        edges: EdgeChoices::default(),
    });
    f.meshes.push((wall.name().into(), vertices, triangles));
    f
}

/// Invariant: the tie check passes a corner on its line, its line corner
/// and its wall, and warns (never refuses) for a corner off its line, a
/// line number the surface does not have, a surface not read; a wall tie
/// on a line gets the hint. `block.check` lists them under `ties`. Breaks
/// if a tie is checked against the wrong target or the check turns into a
/// refusal. K2's tests only check that a tie names a surface.
#[test]
fn the_tie_check_finds_corners_off_their_ties() {
    let (v, t) = tube(16, 21, |j, a| {
        let k = (a / std::f64::consts::TAU * 16.0).round() as usize;
        let (side, step) = (k / 4, (k % 4) as f64 / 4.0);
        let (y, z) = match side {
            0 => (R, -R + 2.0 * R * step),
            1 => (R - 2.0 * R * step, R),
            2 => (-R, R - 2.0 * R * step),
            _ => (-R + 2.0 * R * step, -R),
        };
        Vec3::new(L * j as f64 / 20.0, y, z)
    });
    let w = Wall::from_triangles("duct", v.clone(), t.clone(), &[], &[]);
    let line = w
        .snap(Vec3::new(0.1, R, R), &Snap::new(0.1 * R))
        .unwrap()
        .line
        .unwrap();
    let mut f = wedge_with(&w, v, t);
    let n0 = f.vertices.len();
    let at = [
        [0.1, R, R],             // on the line: fine
        [0.1, R, 0.9 * R],       // off the line
        [0.0, R, R],             // a line corner: fine
        [0.1, R, 0.0],           // on the wall: fine
        [0.1, R + 0.1 * R, 0.0], // off the wall
        [0.2, R, R],             // on the wall and on a line: hint
        [0.3, R, R],             // line 99
    ];
    f.vertices.extend(at);
    let s = |n: &str| n.to_string();
    let ties: BTreeMap<usize, Tie> = [
        (
            0,
            Tie::Line {
                surface: s("duct"),
                line,
            },
        ),
        (
            1,
            Tie::Line {
                surface: s("duct"),
                line,
            },
        ),
        (
            2,
            Tie::Fixed {
                surface: s("duct"),
                at: FixedPoint::LineCorner,
            },
        ),
        (3, Tie::Wall { surface: s("duct") }),
        (4, Tie::Wall { surface: s("duct") }),
        (5, Tie::Wall { surface: s("duct") }),
        (
            6,
            Tie::Line {
                surface: s("duct"),
                line: 99,
            },
        ),
    ]
    .into_iter()
    .map(|(k, t)| (n0 + k, t))
    .collect();
    f.ties = ties;
    let walls = Walls::of(&f);
    assert_eq!(walls.len(), 1);
    let (issues, hints) = check_ties(&f, &walls);
    let words: Vec<(usize, &str)> = issues.iter().map(|i| (i.vertex - n0, i.problem)).collect();
    assert_eq!(
        words,
        vec![(1, "off_target"), (4, "off_target"), (6, "unknown_line")],
        "{issues:#?}"
    );
    assert!((issues[0].gap.unwrap() - 0.1 * R).abs() < 1e-9);
    assert_eq!(hints.len(), 1);
    assert_eq!((hints[0].vertex - n0, hints[0].line), (5, line));
    // the same through block.check, as warnings
    let checked = crate::check(&f).unwrap();
    assert_eq!(checked["ties"]["checked"], 7);
    assert_eq!(checked["ties"]["off"], 3);
    // a surface whose facets are not read
    f.meshes.clear();
    let (issues, _) = check_ties(&f, &Walls::of(&f));
    assert_eq!(issues.len(), 7);
    assert!(issues.iter().all(|i| i.problem == "not_read"));
}

/// Invariant: a dragged corner stays on its tie: on its line it slides
/// along the crease, on the wall it goes to the closest point, fixed at a
/// line corner it goes to the nearest one. Breaks if `place` loses the
/// tie's kind. The editor drags corners with it.
#[test]
fn a_tied_corner_is_placed_on_its_tie() {
    let w = duct();
    let line = w
        .snap(Vec3::new(0.1, R, R), &Snap::new(0.1 * R))
        .unwrap()
        .line
        .unwrap();
    let tie = Tie::Line {
        surface: "duct".into(),
        line,
    };
    let q = w.place(&tie, Vec3::new(0.15, 2.0 * R, 0.3 * R)).unwrap();
    assert!(
        (q.point - Vec3::new(0.15, R, R)).length() < 1e-9,
        "{:?}",
        q.point
    );
    assert_eq!(q.kind, TieKind::Line);
    let fixed = Tie::Fixed {
        surface: "duct".into(),
        at: FixedPoint::LineCorner,
    };
    let q = w.place(&fixed, Vec3::new(0.38, -0.9 * R, 0.8 * R)).unwrap();
    assert!(
        (q.point - Vec3::new(L, -R, R)).length() < 1e-12,
        "{:?}",
        q.point
    );
    let tri = Tie::Fixed {
        surface: "duct".into(),
        at: FixedPoint::TriangleCorner,
    };
    let q = w.place(&tri, Vec3::new(0.11, R, 0.1 * R)).unwrap();
    assert!(
        (q.point - Vec3::new(0.1, R, 0.0)).length() < 1e-12,
        "{:?}",
        q.point
    );
    assert_eq!(
        w.place(
            &Tie::Line {
                surface: "duct".into(),
                line: 9
            },
            Vec3::ZERO
        ),
        Err(TieProblem::UnknownLine { line: 9, lines: 4 })
    );
}

/// Invariant: a plane across the pipe cuts one closed section of radius R
/// centred on the axis; the duct normal through a wall point is the axis;
/// squaring a section cut 10 degrees askew turns its plane square to the
/// axis. Breaks if the cut's chaining or centre is wrong, or squaring
/// keeps the tilt (round 4: a copy kept a 0.5 degree tilt).
#[test]
fn a_section_is_cut_and_squared() {
    let w = pipe();
    let cuts = w.cut(Vec3::new(0.2, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    assert_eq!(cuts.len(), 1);
    let s = &cuts[0];
    assert!(s.closed);
    assert!(s.centre.length() > 0.19 && (s.centre - Vec3::new(0.2, 0.0, 0.0)).length() < 1e-9);
    assert!((s.radius() - R).abs() < 2e-3 * R, "{}", s.radius());
    let n = w.duct_normal(Vec3::new(0.21, 0.0, R)).unwrap();
    assert!(n.x.abs() > 1.0 - 1e-6, "{n:?}");
    let tilt = 10f64.to_radians();
    let s = w
        .square(
            Vec3::new(0.2, 0.0, 0.0),
            Vec3::new(tilt.cos(), tilt.sin(), 0.0),
        )
        .unwrap();
    assert!(s.normal.x > 1.0 - 1e-6, "{:?}", s.normal);
    assert!(
        (s.centre.y.abs() + s.centre.z.abs()) < 1e-6,
        "{:?}",
        s.centre
    );
    let corners = w.section_corners(&s, 30.0).unwrap();
    for c in corners {
        assert!((c - s.centre).length() > 0.99 * R);
    }
    // a square section has its four sharp corners
    let d = duct();
    let s = d
        .section(
            Vec3::new(0.2, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.2, 0.0, 0.0),
        )
        .unwrap();
    let corners = d.section_corners(&s, 30.0).unwrap();
    for c in corners {
        assert!(
            (c.y.abs() - R).abs() < 1e-12 && (c.z.abs() - R).abs() < 1e-12,
            "{c:?}"
        );
    }
}

/// Invariant: a march along a straight pipe goes the whole way and keeps
/// the section square; one past the open end stops at the end; one into
/// a step where the pipe widens stops at the branch. Breaks if the march
/// runs past where the duct ends or branches (it then sweeps blocks out
/// of the duct), which no other test sees.
#[test]
fn a_march_stops_where_the_duct_ends_or_branches() {
    let w = pipe();
    let m = w
        .march(Vec3::new(0.1, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 0.15)
        .unwrap();
    assert_eq!(m.stop, MarchStop::Reached);
    assert!(
        (m.section.centre.x - 0.25).abs() < 0.01 * R,
        "{:?}",
        m.section.centre
    );
    assert!(m.section.normal.x > 1.0 - 1e-6);
    let m = w
        .march(Vec3::new(0.1, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 1.0)
        .unwrap();
    assert_eq!(m.stop, MarchStop::End);
    assert!(m.section.centre.x > L - 0.2 * R && m.travelled < L, "{m:?}");
    // backwards
    let m = w
        .march(Vec3::new(0.1, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), -1.0)
        .unwrap();
    assert_eq!(m.stop, MarchStop::End);
    assert!(m.section.centre.x < 0.2 * R, "{m:?}");
    // a pipe that doubles its radius at x = 0.2
    let (v, t) = tube(64, 42, |j, a| {
        let (x, r) = match j {
            0..=20 => (0.2 * j as f64 / 20.0, R),
            _ => (0.2 + 0.2 * (j - 21) as f64 / 20.0, 2.0 * R),
        };
        Vec3::new(
            x + if j == 21 { 1e-6 } else { 0.0 },
            r * a.cos(),
            r * a.sin(),
        )
    });
    let step = Wall::from_triangles("step", v, t, &[], &[]);
    let m = step
        .march(Vec3::new(0.1, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 0.25)
        .unwrap();
    assert_eq!(m.stop, MarchStop::Branch, "{m:?}");
    assert!(
        m.section.centre.x < 0.2 && m.section.centre.x > 0.2 - 0.2 * R,
        "{m:?}"
    );
}

/// Invariant: the walls of a file are its read STL surfaces, found by
/// name, and a ray over all of them hits the nearest. Breaks if `Walls`
/// drops a read surface or takes an unread one.
#[test]
fn the_walls_of_a_file() {
    let (v, t) = tube(64, 41, |j, a| {
        Vec3::new(L * j as f64 / 40.0, R * a.cos(), R * a.sin())
    });
    let w = Wall::from_triangles("pipe", v.clone(), t.clone(), &[], &[]);
    let f = wedge_with(&w, v, t);
    let walls = Walls::of(&f);
    assert_eq!(walls.len(), 1);
    assert!(walls.get("pipe").is_some() && walls.get("duct").is_none());
    let (wall, hit) = walls
        .ray(Vec3::new(0.2, 0.0, 1.0), Vec3::new(0.0, 0.0, -1.0))
        .unwrap();
    assert_eq!(wall.name(), "pipe");
    assert!((hit.point.z - R).abs() < 1e-9);
    let (_, p) = walls
        .snap(Vec3::new(0.2, 0.0, 2.0 * R), &Snap::new(0.01))
        .unwrap();
    assert_eq!(p.kind, TieKind::Wall);
}

/// Invariant: on a pipe of a million triangles every query under the
/// pointer stays quick (each well under the 0.1 s a frame may wait, the
/// section with its squaring under a second), because each walks the
/// triangle tree. Breaks if a query walks every triangle again (round 4
/// measured 0.02 s for a section and seconds without the tree). Prints
/// the times; the check script reports them.
#[test]
fn a_million_triangles_answer_under_the_pointer() {
    use std::time::Instant;
    let t0 = Instant::now();
    let (v, t) = tube(1000, 501, |j, a| {
        Vec3::new(L * j as f64 / 500.0, R * a.cos(), R * a.sin())
    });
    let w = Wall::from_triangles("fine", v, t, &[], &[]);
    let built = t0.elapsed().as_secs_f64();
    assert_eq!(w.surface().triangles().len(), 1_000_000);
    // the best of three: the other tests of the crate run beside this one
    let time = |f: &dyn Fn()| {
        (0..3)
            .map(|_| {
                let t = Instant::now();
                f();
                t.elapsed().as_secs_f64()
            })
            .fold(f64::INFINITY, f64::min)
    };
    // the first rays touch the tree's memory for the first time
    for k in 0..20 {
        w.ray(
            Vec3::new(0.01 * k as f64, 0.3, 1.0),
            Vec3::new(0.0, -0.3, -1.0),
        );
    }
    let ray = time(&|| {
        for k in 0..100 {
            let x = 0.01 + 0.0038 * k as f64;
            assert!(
                w.ray(Vec3::new(x, 0.3, 1.0), Vec3::new(0.0, -0.3, -1.0))
                    .is_some()
            );
        }
    }) / 100.0;
    let snap = time(&|| {
        for k in 0..100 {
            let x = 0.01 + 0.0038 * k as f64;
            assert!(w.snap(Vec3::new(x, 0.0, R), &Snap::new(0.1 * R)).is_some());
        }
    }) / 100.0;
    let normal = time(&|| {
        assert!(
            w.inset_normal(Vec3::new(0.2, 0.0, R), 0.3 * R, None)
                .is_some()
        );
    });
    let section = time(&|| {
        assert!(
            w.section(
                Vec3::new(0.2, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.2, 0.0, 0.0)
            )
            .is_some()
        );
    });
    let square = time(&|| {
        assert!(
            w.square(Vec3::new(0.2, 0.0, 0.0), Vec3::new(1.0, 0.02, 0.0))
                .is_some()
        );
    });
    let march = time(&|| {
        assert!(
            w.march(Vec3::new(0.1, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 0.05)
                .is_some()
        );
    });
    println!(
        "million triangles: build {built:.2} s, ray {:.3} ms, snap {:.3} ms, inset normal {:.3} ms, \
         section {:.1} ms, squared {:.0} ms, march of 0.05 {:.0} ms",
        1e3 * ray,
        1e3 * snap,
        1e3 * normal,
        1e3 * section,
        1e3 * square,
        1e3 * march
    );
    assert!(
        ray < 0.01 && snap < 0.01 && normal < 0.05 && section < 0.1,
        "too slow"
    );
    assert!(square < 2.0 && march < 5.0, "too slow");
}
