// Analytic square ducts for the region proposal (regions.propose): unions
// of unit cubes, so the surface is exact and closed, with each boundary
// face tagged wall, inlet, outlet or symmetry.
// Provenance (LIC-10): written for KoflCraft by its contributors, MIT like
// the repository; no tool, no third-party geometry.

#![allow(dead_code)]

use std::collections::{HashMap, HashSet};

use mesh_core::geometry::Vec3;

#[path = "sections.rs"]
mod sections;
pub use sections::{dome_section, half_round_rim_section, reentrant_bowl_section};

/// Facet roles: 0 wall, 1 inlet, 2 outlet, 3 symmetry.
#[derive(Default)]
pub struct Duct {
    pub vertices: Vec<Vec3>,
    pub triangles: Vec<[usize; 3]>,
    pub roles: Vec<usize>,
}

/// The closed surface of a union of unit cells. `port(cell, axis, side)`
/// gives the role of the boundary face of `cell` normal to `axis` on
/// `side` (+1 or -1).
pub fn cells(cells: &[[i32; 3]], port: impl Fn([i32; 3], usize, i32) -> usize) -> Duct {
    let set: HashSet<[i32; 3]> = cells.iter().copied().collect();
    let mut index: HashMap<[i32; 3], usize> = HashMap::new();
    let mut d = Duct {
        vertices: Vec::new(),
        triangles: Vec::new(),
        roles: Vec::new(),
    };
    let mut vertex = |p: [i32; 3], d: &mut Duct| {
        *index.entry(p).or_insert_with(|| {
            d.vertices
                .push(Vec3::new(p[0] as f64, p[1] as f64, p[2] as f64));
            d.vertices.len() - 1
        })
    };
    for &c in cells {
        for axis in 0..3 {
            for side in [-1, 1] {
                let mut n = c;
                n[axis] += side;
                if set.contains(&n) {
                    continue;
                }
                let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                let mut base = c;
                if side > 0 {
                    base[axis] += 1;
                }
                let corner = |du: i32, dv: i32| {
                    let mut p = base;
                    p[u] += du;
                    p[v] += dv;
                    p
                };
                let mut q = [corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)];
                if side < 0 {
                    q.reverse();
                }
                let q = q.map(|p| vertex(p, &mut d));
                let role = port(c, axis, side);
                d.triangles.push([q[0], q[1], q[2]]);
                d.triangles.push([q[0], q[2], q[3]]);
                d.roles.extend([role, role]);
            }
        }
    }
    d
}

/// A T: a straight duct along x (cells 0..8) with a side branch at x = 4
/// along y (cells 1..5); inlet at x = 0, outlets at x = 8 and y = 5.
pub fn tee() -> Duct {
    let mut c: Vec<[i32; 3]> = (0..8).map(|x| [x, 0, 0]).collect();
    c.extend((1..5).map(|y| [4, y, 0]));
    cells(&c, |cell, axis, side| match (cell, axis, side) {
        ([0, 0, 0], 0, -1) => 1,
        ([7, 0, 0], 0, 1) | ([4, 4, 0], 1, 1) => 2,
        _ => 0,
    })
}

/// A Y (fork): an inlet duct along x (cells 0..4) splits at x = 4 into two
/// parallel arms (y = -1 and y = 1, cells 5..10); inlet at x = 0, outlets
/// at the ends of the arms.
pub fn fork() -> Duct {
    let mut c: Vec<[i32; 3]> = (0..5).map(|x| [x, 0, 0]).collect();
    c.extend([[4, -1, 0], [4, 1, 0]]);
    for x in 5..10 {
        c.extend([[x, -1, 0], [x, 1, 0]]);
    }
    cells(&c, |cell, axis, side| match (cell, axis, side) {
        ([0, 0, 0], 0, -1) => 1,
        ([9, _, 0], 0, 1) => 2,
        _ => 0,
    })
}

/// The STL (ASCII) and a patch map of a duct.
pub fn files(d: &Duct) -> (Vec<u8>, String) {
    let mut s = String::from("solid duct\n");
    for t in &d.triangles {
        let [a, b, c] = t.map(|i| d.vertices[i]);
        let n = (b - a).cross(c - a);
        let n = n / n.length();
        s.push_str(&format!(
            "facet normal {} {} {}\nouter loop\n",
            n.x, n.y, n.z
        ));
        for p in [a, b, c] {
            s.push_str(&format!("vertex {} {} {}\n", p.x, p.y, p.z));
        }
        s.push_str("endloop\nendfacet\n");
    }
    s.push_str("endsolid duct\n");
    let roles: Vec<String> = d.roles.iter().map(|r| r.to_string()).collect();
    // role 3: the symmetry faces of a part cut out of a larger one
    let symmetry = if d.roles.contains(&3) {
        ", {\"name\": \"symmetry\", \"role\": \"symmetry\"}"
    } else {
        ""
    };
    let map = format!(
        "{{\"patches\": [{{\"name\": \"walls\", \"role\": \"wall\"}}, {{\"name\": \"inlet\", \"role\": \"inlet\"}}, {{\"name\": \"outlet\", \"role\": \"outlet\"}}{symmetry}], \"facet_patch\": [{}]}}\n",
        roles.join(", ")
    );
    (s.into_bytes(), map)
}

/// A plenum with three round pipes: the box [-1, 1]^3 with a pipe of
/// radius 0.5 and length 4 on its -x face (inlet), its +x face and its +y
/// face (one outlet patch with two caps). Each box edge has 16 segments;
/// a face with a pipe is the ring between its square rim and the pipe's
/// circle, both at the rim points' polar angles, so the pipes have 64
/// sides. The region behind the three cuts of a sweep fill has three
/// openings.
pub fn pipe_box() -> Duct {
    let mut b = Builder::default();
    b.plenum(
        Vec3::ZERO,
        [
            Some((4.0, Some(2))),
            Some((4.0, Some(1))),
            Some((4.0, Some(2))),
            None,
            None,
            None,
        ],
    );
    b.d
}

/// Two plenums like [`pipe_box`]'s joined by one round pipe of length 4:
/// an inlet pipe on the -x face of the first, the joining pipe from its +x
/// face to the -x face of the second (centre x = 6) and an outlet pipe on
/// the second's +x face. The joining pipe is cut at both ends, and the
/// region behind the cuts is two closed shells.
pub fn box_pipe_box() -> Duct {
    let mut b = Builder::default();
    b.plenum(
        Vec3::ZERO,
        [
            Some((4.0, None)),
            Some((4.0, Some(1))),
            None,
            None,
            None,
            None,
        ],
    );
    b.plenum(
        Vec3::new(6.0, 0.0, 0.0),
        [
            Some((4.0, Some(2))),
            Some((0.0, None)),
            None,
            None,
            None,
            None,
        ],
    );
    b.d
}

#[derive(Default)]
struct Builder {
    d: Duct,
    index: HashMap<[i64; 3], usize>,
}

impl Builder {
    fn vertex(&mut self, p: Vec3) -> usize {
        let key = [p.x, p.y, p.z].map(|c| (c * 1e9).round() as i64);
        let d = &mut self.d;
        *self.index.entry(key).or_insert_with(|| {
            d.vertices.push(p);
            d.vertices.len() - 1
        })
    }

    fn tri(&mut self, t: [usize; 3], role: usize) {
        self.d.triangles.push(t);
        self.d.roles.push(role);
    }

    /// The box `centre` + [-1, 1]^3; `pipes` per face (+x, -x, +y, -y, +z,
    /// -z): a pipe of radius 0.5 and the given length, ended by a cap of
    /// the given role or left open (to meet the flush ring of another
    /// plenum's face).
    fn plenum(&mut self, centre: Vec3, pipes: [Option<(f64, Option<usize>)>; 6]) {
        const M: usize = 16;
        const R: f64 = 0.5;
        const K: usize = 40;
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        // (outward normal, u, v with u x v = normal)
        let faces = [
            (x, y, z),
            (x * -1.0, z, y),
            (y, z, x),
            (y * -1.0, x, z),
            (z, x, y),
            (z * -1.0, y, x),
        ];
        for ((n, u, v), pipe) in faces.into_iter().zip(pipes) {
            // the square rim, counter-clockwise about n from (-1, -1)
            let mut rim: Vec<(f64, f64)> = Vec::new();
            for side in 0..4 {
                for k in 0..M {
                    let t = -1.0 + 2.0 * k as f64 / M as f64;
                    rim.push(match side {
                        0 => (t, -1.0),
                        1 => (1.0, t),
                        2 => (-t, 1.0),
                        _ => (-1.0, -t),
                    });
                }
            }
            let outer: Vec<usize> = rim
                .iter()
                .map(|&(a, b)| self.vertex(centre + n + u * a + v * b))
                .collect();
            let count = outer.len();
            let Some((length, cap)) = pipe else {
                let c = self.vertex(centre + n);
                for i in 0..count {
                    self.tri([c, outer[i], outer[(i + 1) % count]], 0);
                }
                continue;
            };
            // the pipe's rings at the rim points' polar angles, out along n
            let segments = if length > 0.0 { K } else { 0 };
            let mut rings: Vec<Vec<usize>> = Vec::with_capacity(segments + 1);
            for j in 0..=segments {
                let t = if segments > 0 {
                    length * j as f64 / segments as f64
                } else {
                    0.0
                };
                let ring = rim
                    .iter()
                    .map(|&(a, b)| {
                        let s = R / (a * a + b * b).sqrt();
                        self.vertex(centre + n * (1.0 + t) + u * (a * s) + v * (b * s))
                    })
                    .collect();
                rings.push(ring);
            }
            for i in 0..count {
                let i1 = (i + 1) % count;
                let inner = rings[0].clone();
                self.tri([outer[i], outer[i1], inner[i1]], 0);
                self.tri([outer[i], inner[i1], inner[i]], 0);
                for j in 0..segments {
                    let (a, b) = (rings[j][i], rings[j][i1]);
                    let (c, e) = (rings[j + 1][i1], rings[j + 1][i]);
                    self.tri([a, b, c], 0);
                    self.tri([a, c, e], 0);
                }
                if let Some(role) = cap {
                    let end = &rings[segments];
                    let (p, q) = (end[i], end[i1]);
                    let c = self.vertex(centre + n * (1.0 + length));
                    self.tri([c, p, q], role);
                }
            }
        }
    }
}

/// Two headers joined by three parallel tubes, from unit cubes: an inlet
/// duct (x = 0) into a header column (x = 1, y = -3..3), tubes at y = -2,
/// 0 and 2 (x = 2..6), a second header (x = 7) and an outlet duct
/// (x = 8). The tubes lie on loops of the slab graph but each is one duct.
/// No tube wall is flush with a header wall (a flush square branch is a
/// known gap of the join).
pub fn header_tubes() -> Duct {
    let mut c: Vec<[i32; 3]> = vec![[0, 0, 0], [8, 0, 0]];
    for y in -3..=3 {
        c.extend([[1, y, 0], [7, y, 0]]);
    }
    for x in 2..7 {
        c.extend([[x, -2, 0], [x, 0, 0], [x, 2, 0]]);
    }
    cells(&c, |cell, axis, side| match (cell, axis, side) {
        ([0, 0, 0], 0, -1) => 1,
        ([8, 0, 0], 0, 1) => 2,
        _ => 0,
    })
}

/// A body of revolution about the x axis: `profile` lists (x, r) with x
/// increasing, `sides` the segments around; the cap at the first x is the
/// inlet, the cap at the last the outlet.
pub fn revolved(profile: &[(f64, f64)], sides: usize) -> Duct {
    let mut d = Duct {
        vertices: Vec::new(),
        triangles: Vec::new(),
        roles: Vec::new(),
    };
    for &(x, r) in profile {
        for i in 0..sides {
            let a = std::f64::consts::TAU * i as f64 / sides as f64;
            d.vertices.push(Vec3::new(x, r * a.cos(), r * a.sin()));
        }
    }
    let at = |j: usize, i: usize| j * sides + i % sides;
    for j in 0..profile.len() - 1 {
        for i in 0..sides {
            let (a, b, c, e) = (at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j + 1, i));
            d.triangles.extend([[a, b, c], [a, c, e]]);
            d.roles.extend([0, 0]);
        }
    }
    let last = profile.len() - 1;
    for (j, role, x) in [(0, 1, profile[0].0), (last, 2, profile[last].0)] {
        let centre = d.vertices.len();
        d.vertices.push(Vec3::new(x, 0.0, 0.0));
        for i in 0..sides {
            let (a, b) = (at(j, i), at(j, i + 1));
            d.triangles.push(if j == 0 {
                [centre, b, a]
            } else {
                [centre, a, b]
            });
            d.roles.push(role);
        }
    }
    d
}

/// A round tube through rings: each ring is its centre and two unit
/// vectors that span its plane, `n1` x `n2` along the tube; `sides`
/// segments around. The cap at the first ring is the inlet, the cap at the
/// last the outlet.
pub fn tube(rings: &[(Vec3, Vec3, Vec3)], radius: f64, sides: usize) -> Duct {
    let rings: Vec<(Vec3, Vec3, Vec3, f64)> = rings
        .iter()
        .map(|&(c, n1, n2)| (c, n1, n2, radius))
        .collect();
    stepped_tube(&rings, sides)
}

/// A round tube whose radius may change from ring to ring: each ring is
/// its centre, two unit vectors that span its plane (`n1` x `n2` along the
/// tube) and its radius. Two rings with the same centre and two radii make
/// the flat ring between them, a step square to the tube. The cap at the
/// first ring is the inlet, the cap at the last the outlet.
pub fn stepped_tube(rings: &[(Vec3, Vec3, Vec3, f64)], sides: usize) -> Duct {
    let mut d = Duct::default();
    for &(c, n1, n2, radius) in rings {
        for i in 0..sides {
            let a = std::f64::consts::TAU * i as f64 / sides as f64;
            d.vertices
                .push(c + n1 * (radius * a.cos()) + n2 * (radius * a.sin()));
        }
    }
    let at = |j: usize, i: usize| j * sides + i % sides;
    for j in 0..rings.len() - 1 {
        for i in 0..sides {
            let (a, b, c, e) = (at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j + 1, i));
            d.triangles.extend([[a, b, c], [a, c, e]]);
            d.roles.extend([0, 0]);
        }
    }
    let last = rings.len() - 1;
    for (j, role) in [(0, 1), (last, 2)] {
        let centre = d.vertices.len();
        d.vertices.push(rings[j].0);
        for i in 0..sides {
            let (a, b) = (at(j, i), at(j, i + 1));
            d.triangles.push(if j == 0 {
                [centre, b, a]
            } else {
                [centre, a, b]
            });
            d.roles.push(role);
        }
    }
    d
}

/// A stepped chamber between two pipes, all round about the x axis, with
/// a bend beyond: a pipe of radius 0.5 from x = 0 to 1.5, a step out to a
/// chamber of radius 1.2 up to x = 4.5, a step out to a collector of
/// radius 1.8 up to x = 5.5, an end plate in to a pipe of radius 0.5 up to
/// x = 7, then a bend of 90° (centreline radius 1.5) in the xy plane and a
/// leg of 1.5 along y to the outlet; rings every 0.25 along x, every 3° in
/// the bend and every 0.1 on the leg, `sides` round. With `low_bend` the pipe
/// at x = 0 comes out of a bend of its own (centreline radius 1.5, in the
/// xz plane) after a leg of 1.5 down from the inlet; without, the inlet is
/// the end of the pipe at x = 0, square to the axis.
pub fn stepped_chamber(low_bend: bool, sides: usize) -> Duct {
    stepped_chamber_to(low_bend, sides, 0.5)
}

/// [`stepped_chamber`] with the pipe after the collector, its bend and its
/// leg of radius `outlet` in place of 0.5.
pub fn stepped_chamber_to(low_bend: bool, sides: usize, outlet: f64) -> Duct {
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let mut rings: Vec<(Vec3, Vec3, Vec3, f64)> = Vec::new();
    if low_bend {
        // the leg down from the inlet, along -z, then the bend from -z to
        // +x: the frame turned about y by phi, so n1 x n2 points along the
        // pipe
        for j in (1..=15).rev() {
            let s = 0.1 * j as f64;
            rings.push((Vec3::new(-1.5, 0.0, 1.5 + s), y, x, 0.5));
        }
        for j in (1..=30).rev() {
            let phi = (3.0 * j as f64).to_radians();
            rings.push((
                Vec3::new(-1.5 * phi.sin(), 0.0, 1.5 - 1.5 * phi.cos()),
                y,
                Vec3::new(phi.sin(), 0.0, phi.cos()),
                0.5,
            ));
        }
    }
    // (x, r) along the axis: two rings at one x are a step
    let mut profile: Vec<(f64, f64)> = Vec::new();
    let run = |profile: &mut Vec<(f64, f64)>, from: f64, to: f64, r: f64| {
        let n = ((to - from) / 0.25).round() as usize;
        for j in 0..=n {
            profile.push((from + (to - from) * j as f64 / n as f64, r));
        }
    };
    run(&mut profile, 0.0, 1.5, 0.5);
    run(&mut profile, 1.5, 4.5, 1.2);
    run(&mut profile, 4.5, 5.5, 1.8);
    run(&mut profile, 5.5, 7.0, outlet);
    for (a, r) in profile {
        rings.push((x * a, y, z, r));
    }
    for j in 1..=30 {
        let phi = (3.0 * j as f64).to_radians();
        rings.push((
            Vec3::new(7.0 + 1.5 * phi.sin(), 1.5 - 1.5 * phi.cos(), 0.0),
            Vec3::new(-phi.sin(), phi.cos(), 0.0),
            z,
            outlet,
        ));
    }
    for j in 1..=15 {
        rings.push((
            Vec3::new(8.5, 1.5 + 0.1 * j as f64, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
            z,
            outlet,
        ));
    }
    stepped_tube(&rings, sides)
}

/// A round pipe with a 90° bend: diameter 1, a leg of length 2 along x, a
/// bend of centreline radius 1.5 in the xy plane and a leg of length 2
/// along y; rings every 0.1 on the legs and every 3° in the bend, 48
/// sides.
pub fn bent_pipe() -> Duct {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let mut rings = Vec::new();
    for j in 0..20 {
        rings.push((
            Vec3::new(j as f64 * 0.1, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            z,
        ));
    }
    for j in 0..30 {
        let phi = (3.0 * j as f64).to_radians();
        rings.push((
            Vec3::new(2.0 + 1.5 * phi.sin(), 1.5 - 1.5 * phi.cos(), 0.0),
            Vec3::new(-phi.sin(), phi.cos(), 0.0),
            z,
        ));
    }
    for j in 0..=20 {
        rings.push((
            Vec3::new(3.5, 1.5 + j as f64 * 0.1, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
            z,
        ));
    }
    tube(&rings, 0.5, 48)
}

/// A round pipe bent to a hook: diameter 1, a leg of length 0.5 along x,
/// a bend of 270° with centreline radius 1.5 in the xy plane and a leg of
/// length 0.5 along -y, so the pipe ends heading back past its start;
/// rings every 0.1 on the legs and every 3° in the bend, 48 sides.
pub fn hook_pipe() -> Duct {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let mut rings = Vec::new();
    for j in 0..5 {
        rings.push((
            Vec3::new(0.5 + j as f64 * 0.1, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            z,
        ));
    }
    for j in 0..90 {
        let phi = (3.0 * j as f64).to_radians();
        rings.push((
            Vec3::new(1.0 + 1.5 * phi.sin(), 1.5 - 1.5 * phi.cos(), 0.0),
            Vec3::new(-phi.sin(), phi.cos(), 0.0),
            z,
        ));
    }
    for j in 0..=5 {
        rings.push((
            Vec3::new(-0.5, 1.5 - j as f64 * 0.1, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            z,
        ));
    }
    tube(&rings, 0.5, 48)
}

/// A round concentric reducer: radius 0.5 over x = 0..3, a cone to radius
/// 0.3 over x = 3..4, radius 0.3 over x = 4..7; rings every 0.1, 48 sides.
pub fn reducer() -> Duct {
    let profile: Vec<(f64, f64)> = (0..=70)
        .map(|j| {
            let x = j as f64 / 10.0;
            let r = if x <= 3.0 {
                0.5
            } else if x >= 4.0 {
                0.3
            } else {
                0.5 - 0.2 * (x - 3.0)
            };
            (x, r)
        })
        .collect();
    revolved(&profile, 48)
}

/// A round chamber with a dip tube: an inlet pipe (radius 0.5, x = -2..0)
/// into a chamber (radius 2, x = 0..3) whose end plate at x = 3 the outlet
/// tube (outer radius 0.6, inner 0.4) passes through, reaching back to
/// x = 1 inside the chamber and out to x = 5. The tube's outer wall meets
/// the plate in a concave 90° corner all round, as where the tubes of a
/// heat exchanger pass through a tube plate; rings about every 0.2,
/// 48 sides.
pub fn dip_tube() -> Duct {
    let step = 0.2;
    let corners: [(f64, f64); 8] = [
        (-2.0, 0.5),
        (0.0, 0.5),
        (0.0, 2.0),
        (3.0, 2.0),
        (3.0, 0.6),
        (1.0, 0.6),
        (1.0, 0.4),
        (5.0, 0.4),
    ];
    let mut profile = vec![corners[0]];
    for w in corners.windows(2) {
        let ((x0, r0), (x1, r1)) = (w[0], w[1]);
        let n = (((x1 - x0).hypot(r1 - r0)) / step).ceil().max(1.0) as usize;
        for k in 1..=n {
            let t = k as f64 / n as f64;
            profile.push((x0 + t * (x1 - x0), r0 + t * (r1 - r0)));
        }
    }
    revolved(&profile, 48)
}

/// A duct along the x axis lofted through sections: each station is an x
/// and a closed (y, z) polygon, counter-clockwise, all with the same
/// number of points; the cap at the first x is the inlet, the cap at the
/// last the outlet (fans from the section's centre of points).
pub fn lofted(stations: &[(f64, Vec<(f64, f64)>)]) -> Duct {
    let sides = stations[0].1.len();
    let mut d = Duct::default();
    for (x, sec) in stations {
        assert_eq!(sec.len(), sides, "every section has the same points");
        for &(y, z) in sec {
            d.vertices.push(Vec3::new(*x, y, z));
        }
    }
    let at = |j: usize, i: usize| j * sides + i % sides;
    for j in 0..stations.len() - 1 {
        for i in 0..sides {
            let (a, b, c, e) = (at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j + 1, i));
            d.triangles.extend([[a, b, c], [a, c, e]]);
            d.roles.extend([0, 0]);
        }
    }
    let last = stations.len() - 1;
    for (j, role) in [(0, 1), (last, 2)] {
        let (x, sec) = &stations[j];
        let n = sec.len() as f64;
        let (cy, cz) = sec
            .iter()
            .fold((0.0, 0.0), |(a, b), &(y, z)| (a + y / n, b + z / n));
        let centre = d.vertices.len();
        d.vertices.push(Vec3::new(*x, cy, cz));
        for i in 0..sides {
            let (a, b) = (at(j, i), at(j, i + 1));
            d.triangles.push(if j == 0 {
                [centre, b, a]
            } else {
                [centre, a, b]
            });
            d.roles.push(role);
        }
    }
    d
}

/// The point at polar angle `theta` on a square of half side `a` whose
/// corners are rounded with radius `rho` (0 a sharp square, `a` the
/// inscribed circle).
pub fn rounded_square(a: f64, rho: f64, theta: f64) -> (f64, f64) {
    let (c, s) = (theta.cos(), theta.sin());
    let (ca, sa) = (c.abs(), s.abs());
    // flat side x = a (or y = a by symmetry)
    let (big, small) = if ca >= sa { (ca, sa) } else { (sa, ca) };
    let t_side = a / big;
    let t = if t_side * small <= a - rho {
        t_side
    } else {
        // the corner arc about (a - rho, a - rho)
        let k = a - rho;
        let b = k * (ca + sa);
        b + (b * b - 2.0 * k * k + rho * rho).max(0.0).sqrt()
    };
    (t * c, t * s)
}

/// A square to round transition: a square duct of side 1 (x = 0..2), a
/// transition (x = 2..4) whose corner radius grows smoothly (smoothstep)
/// from 0 to 0.5, and a round pipe of diameter 1 (x = 4..6), the circle
/// inscribed in the square. Points at 64 equal polar angles (the corners
/// at 45° + 90° m are points); rings every 0.1, every 0.05 in the
/// transition.
pub fn square_to_round() -> Duct {
    let a = 0.5;
    let sides = 64;
    let mut xs: Vec<f64> = (0..20).map(|j| j as f64 * 0.1).collect();
    xs.extend((0..40).map(|j| 2.0 + j as f64 * 0.05));
    xs.extend((0..=20).map(|j| 4.0 + j as f64 * 0.1));
    let stations: Vec<(f64, Vec<(f64, f64)>)> = xs
        .iter()
        .map(|&x| {
            let u = ((x - 2.0) / 2.0).clamp(0.0, 1.0);
            let rho = a * u * u * (3.0 - 2.0 * u);
            let sec = (0..sides)
                .map(|i| rounded_square(a, rho, std::f64::consts::TAU * i as f64 / sides as f64))
                .collect();
            (x, sec)
        })
        .collect();
    lofted(&stations)
}

/// A duct swept through rings with a section of its own: each ring is its
/// centre and two unit vectors that span its plane (`n1` x `n2` along the
/// duct), `section` a closed polygon in (`n1`, `n2`) coordinates,
/// counter-clockwise, and star-shaped about (0, 0), from where the caps
/// are fanned. The cap at the first ring is the inlet, the cap at the last
/// the outlet.
pub fn swept(rings: &[(Vec3, Vec3, Vec3)], section: &[(f64, f64)]) -> Duct {
    let sides = section.len();
    let mut d = Duct::default();
    for &(c, n1, n2) in rings {
        for &(u, v) in section {
            d.vertices.push(c + n1 * u + n2 * v);
        }
    }
    let at = |j: usize, i: usize| j * sides + i % sides;
    for j in 0..rings.len() - 1 {
        for i in 0..sides {
            let (a, b, c, e) = (at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j + 1, i));
            d.triangles.extend([[a, b, c], [a, c, e]]);
            d.roles.extend([0, 0]);
        }
    }
    let last = rings.len() - 1;
    for (j, role) in [(0, 1), (last, 2)] {
        let centre = d.vertices.len();
        d.vertices.push(rings[j].0);
        for i in 0..sides {
            let (a, b) = (at(j, i), at(j, i + 1));
            d.triangles.push(if j == 0 {
                [centre, b, a]
            } else {
                [centre, a, b]
            });
            d.roles.push(role);
        }
    }
    d
}

/// A closed polygon through `corners` with every side cut into pieces of
/// about `size`.
fn polygon(corners: &[(f64, f64)], size: f64) -> Vec<(f64, f64)> {
    let n = corners.len();
    let mut out = Vec::new();
    for i in 0..n {
        let (a, b) = (corners[i], corners[(i + 1) % n]);
        let pieces = (((b.0 - a.0).hypot(b.1 - a.1) / size).round() as usize).max(1);
        for k in 0..pieces {
            let t = k as f64 / pieces as f64;
            out.push((a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
        }
    }
    out
}

/// The section of a half-round duct: a half disc of radius 0.5, its flat
/// side on the line v = -0.2 from u = -0.5 to 0.5 (16 pieces), its arc
/// above (48 pieces). Two sharp corners.
pub fn half_round_section() -> Vec<(f64, f64)> {
    let mut s = polygon(&[(-0.5, -0.2), (0.5, -0.2)], 1.0 / 16.0);
    s.truncate(16);
    s.extend((0..48).map(|i| {
        let a = std::f64::consts::PI * i as f64 / 48.0;
        (0.5 * a.cos(), 0.5 * a.sin() - 0.2)
    }));
    s
}

/// Rings every 0.1 along x from 0 to `length`, their plane spanned by y
/// and z.
fn straight_rings(length: f64) -> Vec<(Vec3, Vec3, Vec3)> {
    let n = (length / 0.1).round() as usize;
    (0..=n)
        .map(|j| {
            (
                Vec3::new(length * j as f64 / n as f64, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
        })
        .collect()
}

/// A straight half-round duct of length 4 along x
/// ([`half_round_section`]).
pub fn half_round() -> Duct {
    swept(&straight_rings(4.0), &half_round_section())
}

/// A straight quarter-round duct of length 4 along x: a quarter disc of
/// radius 1, its corner at (-0.4, -0.4), two flat sides of 16 pieces and
/// the arc of 24 between them. Three sharp corners.
pub fn quarter_round() -> Duct {
    let mut s = polygon(&[(-0.4, -0.4), (0.6, -0.4)], 1.0 / 16.0);
    s.truncate(16);
    s.extend((0..24).map(|i| {
        let a = std::f64::consts::FRAC_PI_2 * i as f64 / 24.0;
        (a.cos() - 0.4, a.sin() - 0.4)
    }));
    s.extend((0..16).map(|i| (-0.4, 0.6 - i as f64 / 16.0)));
    swept(&straight_rings(4.0), &s)
}

/// A half-round duct with a 90° bend, its flat side on the outside of the
/// bend's plane (z down): a leg of length 2 along x, a bend of centreline
/// radius 1.5 in the xy plane, a leg of length 2 along y; rings every 0.1
/// on the legs and every 3° in the bend.
pub fn bent_half_round() -> Duct {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let mut rings = Vec::new();
    for j in 0..20 {
        rings.push((
            Vec3::new(j as f64 * 0.1, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            z,
        ));
    }
    for j in 0..30 {
        let phi = (3.0 * j as f64).to_radians();
        rings.push((
            Vec3::new(2.0 + 1.5 * phi.sin(), 1.5 - 1.5 * phi.cos(), 0.0),
            Vec3::new(-phi.sin(), phi.cos(), 0.0),
            z,
        ));
    }
    for j in 0..=20 {
        rings.push((
            Vec3::new(3.5, 1.5 + j as f64 * 0.1, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
            z,
        ));
    }
    swept(&rings, &half_round_section())
}

/// A straight duct of length 4 along x with an L-shaped section: two arms
/// of width 0.5 and length 1 (the unit square without its upper right
/// quarter, moved so that (0, 0) lies in the corner both arms share).
/// Six sharp corners, one of them re-entrant.
pub fn l_duct() -> Duct {
    let l = [
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 0.5),
        (0.5, 0.5),
        (0.5, 1.0),
        (0.0, 1.0),
    ]
    .map(|(u, v)| (u - 0.25, v - 0.25));
    swept(&straight_rings(4.0), &polygon(&l, 1.0 / 16.0))
}

/// A straight slot duct of length 4 along x: a section 1.5 wide and 0.5
/// high with half-round ends (two flat sides of length 1 in 16 pieces,
/// two half circles of radius 0.25 in 16 pieces). No sharp corner.
pub fn slot() -> Duct {
    let mut s = Vec::new();
    for i in 0..16 {
        s.push((-0.5 + i as f64 / 16.0, -0.25));
    }
    for i in 0..16 {
        let a = -std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * i as f64 / 16.0;
        s.push((0.5 + 0.25 * a.cos(), 0.25 * a.sin()));
    }
    for i in 0..16 {
        s.push((0.5 - i as f64 / 16.0, 0.25));
    }
    for i in 0..16 {
        let a = std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * i as f64 / 16.0;
        s.push((-0.5 + 0.25 * a.cos(), 0.25 * a.sin()));
    }
    swept(&straight_rings(4.0), &s)
}

/// A tube that closes on itself, without an opening: the section (as for
/// [`swept`]) carried through `rings` and from the last ring back to the
/// first. Every facet is wall.
pub fn closed_swept(rings: &[(Vec3, Vec3, Vec3)], section: &[(f64, f64)]) -> Duct {
    let (count, sides) = (rings.len(), section.len());
    let mut d = Duct::default();
    for &(c, n1, n2) in rings {
        for &(u, v) in section {
            d.vertices.push(c + n1 * u + n2 * v);
        }
    }
    let at = |j: usize, i: usize| (j % count) * sides + i % sides;
    for j in 0..count {
        for i in 0..sides {
            let (a, b, c, e) = (at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j + 1, i));
            d.triangles.extend([[a, b, c], [a, c, e]]);
            d.roles.extend([0, 0]);
        }
    }
    d
}

/// A closed coil: a round tube of diameter 1 (32 sides) along a closed
/// curve with five lobes, at the distance 5 + 0.5 cos 5a from the z axis
/// and the height 0.5 sin 5a at the angle a; 240 rings. No opening.
pub fn coil() -> Duct {
    let centre = |a: f64| {
        let r = 5.0 + 0.5 * (5.0 * a).cos();
        Vec3::new(r * a.cos(), r * a.sin(), 0.5 * (5.0 * a).sin())
    };
    let rings: Vec<(Vec3, Vec3, Vec3)> = (0..240)
        .map(|j| {
            let a = std::f64::consts::TAU * j as f64 / 240.0;
            let tangent = centre(a + 1e-6) - centre(a - 1e-6);
            let tangent = tangent / tangent.length();
            // the frame: outward from the axis, made square to the tangent
            let out = Vec3::new(a.cos(), a.sin(), 0.0);
            let n1 = out - tangent * out.dot(tangent);
            let n1 = n1 / n1.length();
            (centre(a), n1, tangent.cross(n1))
        })
        .collect();
    let section: Vec<(f64, f64)> = (0..32)
        .map(|i| {
            let b = std::f64::consts::TAU * i as f64 / 32.0;
            (0.5 * b.cos(), 0.5 * b.sin())
        })
        .collect();
    closed_swept(&rings, &section)
}

/// The meridional section of the bowl sector ([`bowl_sector`]) as (r, z),
/// from the axis at the head round the wall to the axis at the bowl's
/// centre: the head (z = 0) out to r = 4, the liner down to the crown
/// (z = -0.5), the crown in to the bowl's lip, the bowl's wall down to
/// z = -1.5, a quarter round of radius 0.5 to its floor at z = -2, and the
/// floor up as a cone to the axis at z = -1. `inset` moves the lip, the
/// wall and the round in by that much (the wave of [`bowl_sector`]).
pub fn bowl_section(inset: f64, round: f64) -> Vec<(f64, f64)> {
    let mut p = Vec::new();
    let line = |a: (f64, f64), b: (f64, f64), n: usize, p: &mut Vec<(f64, f64)>| {
        for i in 0..n {
            let t = i as f64 / n as f64;
            p.push((a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
        }
    };
    let lip = 2.5 - inset;
    line((0.0, 0.0), (4.0, 0.0), 16, &mut p);
    line((4.0, 0.0), (4.0, -0.5), 2, &mut p);
    line((4.0, -0.5), (lip, -0.5), 6, &mut p);
    if round > 0.0 {
        line((lip, -0.5), (lip, -2.0 + round), 4, &mut p);
        for i in 0..8 {
            let a = std::f64::consts::FRAC_PI_2 * i as f64 / 8.0;
            p.push((
                lip - round + round * a.cos(),
                -2.0 + round - round * a.sin(),
            ));
        }
    } else {
        line((lip, -0.5), (lip, -2.0), 6, &mut p);
    }
    line((lip - round, -2.0), (0.0, -1.0), 10, &mut p);
    p.push((0.0, -1.0));
    p
}

/// One 45° sector of a round chamber with a piston bowl, its axis on the
/// sector's edge: the section of [`bowl_section`] carried round the z axis
/// from the plane y = 0 (angle 0) to the angle 45° in 12 steps. The two
/// planes of the cut are symmetry faces (role 3), every other facet is
/// wall. With `wave` the bowl's wall is not round: it comes in by
/// `wave (1 + cos 8a) / 2` at the angle a, by `wave` at both planes of the
/// cut and not at all half way between them, as a bowl with eight bumps
/// on its wall.
pub fn bowl_sector(wave: f64, round: f64) -> Duct {
    let steps = 12;
    let angle = std::f64::consts::FRAC_PI_4;
    let sections: Vec<Vec<(f64, f64)>> = (0..=steps)
        .map(|j| {
            let a = angle * j as f64 / steps as f64;
            bowl_section(wave * (1.0 + (8.0 * a).cos()) / 2.0, round)
        })
        .collect();
    sector_of(&sections, angle)
}

/// A third of the round chamber with a piston bowl of [`bowl_sector`]: the
/// same section carried round the z axis from the plane y = 0 through 120°
/// in 32 steps, both planes of the cut symmetry faces (role 3).
pub fn bowl_third() -> Duct {
    let angle = 2.0 * std::f64::consts::FRAC_PI_3;
    sector_of(&vec![bowl_section(0.0, 0.0); 33], angle)
}

/// Half of the round chamber with a piston bowl of [`bowl_sector`], cut by
/// the plane y = 0 through its axis: the section of [`bowl_section`]
/// carried round the z axis through 180° in 48 steps. The cut is one plane
/// face on either side of the axis (role 3), every other facet is wall.
/// With `wave` the bowl's wall comes in by `wave (1 + cos 8a) / 2` at the
/// angle a, as for the sector.
pub fn bowl_half(wave: f64, round: f64) -> Duct {
    let steps = 48;
    let angle = std::f64::consts::PI;
    let sections: Vec<Vec<(f64, f64)>> = (0..=steps)
        .map(|j| {
            let a = angle * j as f64 / steps as f64;
            bowl_section(wave * (1.0 + (8.0 * a).cos()) / 2.0, round)
        })
        .collect();
    sector_of(&sections, angle)
}

/// Half of the round chamber with a piston bowl of [`bowl_half`], without
/// bumps, `steps` facets round instead of 48: with an odd number a station
/// in the middle of the half turn falls between two facet lines.
pub fn bowl_half_facets(steps: usize) -> Duct {
    sector_of(
        &vec![bowl_section(0.0, 0.0); steps + 1],
        std::f64::consts::PI,
    )
}

/// Half of the body of revolution with the meridional section `section`
/// ((radius, height), from the axis round the wall to the axis), cut by
/// the plane y = 0 through its axis, the z axis: the section carried
/// through 180° in 48 steps. The cut is one plane face on either side of
/// the axis (role 3), every other facet is wall.
pub fn revolved_half(section: &[(f64, f64)]) -> Duct {
    sector_of(&vec![section.to_vec(); 49], std::f64::consts::PI)
}

/// Half a dome of `depth` under a flat head of radius 2
/// ([`dome_section`]), cut by the plane y = 0 through its axis, 48 facets
/// round ([`revolved_half`]).
pub fn dome_half(depth: f64) -> Duct {
    revolved_half(&dome_section(depth))
}

/// The meridional section of a tank: a cylinder of radius 1 from z = -1 to
/// z = -1.8 between two half balls, from the axis at the top (0, 0) round
/// to the axis at (0, -2.8). Its wall has no edge, so the cut face of half
/// the tank is a face whose whole rim turns into one wall, as a pipe end.
pub fn tank_section() -> Vec<(f64, f64)> {
    let quarter = std::f64::consts::FRAC_PI_2;
    let mut s: Vec<(f64, f64)> = (0..12)
        .map(|i| {
            let a = quarter * i as f64 / 12.0;
            (a.sin(), -1.0 + a.cos())
        })
        .collect();
    s.extend((0..4).map(|i| (1.0, -1.0 - 0.2 * i as f64)));
    s.extend((0..=12).map(|i| {
        let a = quarter * i as f64 / 12.0;
        (a.cos(), -1.8 - a.sin())
    }));
    s
}

/// One 45° sector of a thin disc whose rim is a half round, its axis on
/// the sector's edge ([`half_round_rim_section`]): the section runs from
/// the axis at the top (0, 0) out to (3, 0), round a half circle of radius
/// 0.1 about (3, -0.1) and back in to the axis at (0, -0.2). The half
/// round is one rounded corner that turns by half a turn, which no sharp
/// corner stands for.
pub fn half_round_rim_sector() -> Duct {
    sector_of(
        &vec![half_round_rim_section(); 13],
        std::f64::consts::FRAC_PI_4,
    )
}

/// One 45° sector of a chamber with a re-entrant piston bowl
/// ([`reentrant_bowl_section`]), its axis on the sector's edge.
pub fn reentrant_bowl_sector() -> Duct {
    sector_of(
        &vec![reentrant_bowl_section(); 13],
        std::f64::consts::FRAC_PI_4,
    )
}

/// One 45° sector of a disc whose rim is a knife edge: the section runs
/// from the axis at the top (0, 0) out to the edge at (3, 0) and straight
/// back in to the axis at (0, -0.3). The edge turns by nearly half a turn
/// at one point, two quarter turns where a corner stands for one.
pub fn knife_rim_sector() -> Duct {
    sector_of(&vec![knife_rim_section(); 13], std::f64::consts::FRAC_PI_4)
}

/// The meridional section of a disc whose rim is a knife edge
/// ([`knife_rim_sector`]).
pub fn knife_rim_section() -> Vec<(f64, f64)> {
    let mut s: Vec<(f64, f64)> = (0..12).map(|i| (3.0 * i as f64 / 12.0, 0.0)).collect();
    s.extend((0..=12).map(|i| {
        let t = i as f64 / 12.0;
        (3.0 - 3.0 * t, -0.3 * t)
    }));
    s
}

/// A sector of a ring about the z axis, a part of revolution that does not
/// reach its axis: the closed `section` (radius, height; star-shaped about
/// (2, 0), from where its two cut faces are fanned) carried from the plane
/// y = 0 through `angle` in `steps` steps. The two cut faces are symmetry
/// faces (role 3), which lie in one plane for half a ring; every other
/// facet is wall.
pub fn ring_sector(section: &[(f64, f64)], angle: f64, steps: usize) -> Duct {
    let rings: Vec<(Vec3, Vec3, Vec3)> = (0..=steps)
        .map(|j| {
            let a = angle * j as f64 / steps as f64;
            let out = Vec3::new(a.cos(), a.sin(), 0.0);
            (out * 2.0, Vec3::new(0.0, 0.0, 1.0), out)
        })
        .collect();
    // in the coordinates of `swept`: (height, radius - 2), counter-clockwise
    let mut around: Vec<(f64, f64)> = section.iter().map(|&(r, z)| (z, r - 2.0)).collect();
    let n = around.len();
    let twice: f64 = (0..n)
        .map(|i| {
            let (a, b) = (around[i], around[(i + 1) % n]);
            a.0 * b.1 - a.1 * b.0
        })
        .sum();
    if twice < 0.0 {
        around.reverse();
    }
    let mut d = swept(&rings, &around);
    for role in &mut d.roles {
        if *role != 0 {
            *role = 3;
        }
    }
    d
}

/// A square of side 1 about (2, 0) in (radius, height), four pieces to a
/// side: the section of a ring ([`ring_sector`]).
pub fn square_ring_section() -> Vec<(f64, f64)> {
    polygon(&[(1.5, -0.5), (2.5, -0.5), (2.5, 0.5), (1.5, 0.5)], 0.25)
}

/// A circle of radius 0.5 about (2, 0) in (radius, height), 48 pieces: the
/// section of a torus ([`ring_sector`]).
pub fn round_ring_section() -> Vec<(f64, f64)> {
    (0..48)
        .map(|i| {
            let a = std::f64::consts::TAU * i as f64 / 48.0;
            (2.0 + 0.5 * a.cos(), 0.5 * a.sin())
        })
        .collect()
}

/// A whole body of revolution about the z axis: the meridional `section`
/// (radius, height; from the axis round to the axis) carried round a whole
/// turn in `steps` facets, every facet wall (role 0). It has no cut face
/// and no opening.
pub fn revolved_whole(section: &[(f64, f64)], steps: usize) -> Duct {
    whole_of(&vec![section.to_vec(); steps])
}

/// The whole round chamber with a piston bowl of [`bowl_half`], 96 facets
/// round, every facet wall: with `wave` the bowl's wall comes in by
/// `wave (1 + cos 8a) / 2` at the angle a, eight bumps round the bowl.
pub fn bowl_whole(wave: f64, round: f64) -> Duct {
    let steps = 96;
    let sections: Vec<Vec<(f64, f64)>> = (0..steps)
        .map(|j| {
            let a = std::f64::consts::TAU * j as f64 / steps as f64;
            bowl_section(wave * (1.0 + (8.0 * a).cos()) / 2.0, round)
        })
        .collect();
    whole_of(&sections)
}

/// The whole round chamber with a piston bowl of [`bowl_whole`] with one
/// pocket in the bowl's wall, on one side: the wall comes in by
/// `depth cos^8 a` at the angles a within a quarter turn of 0.
pub fn bowl_whole_pocket(depth: f64) -> Duct {
    let steps = 96;
    let sections: Vec<Vec<(f64, f64)>> = (0..steps)
        .map(|j| {
            let a = std::f64::consts::TAU * j as f64 / steps as f64;
            bowl_section(depth * a.cos().max(0.0).powi(8), 0.0)
        })
        .collect();
    whole_of(&sections)
}

/// The whole round chamber with a piston bowl of [`bowl_whole`], without
/// bumps and 95 facets round, its flat head tessellated as a CAD program
/// does a flat round face: the innermost ring of the head (radius 0.25)
/// closed by a fan from one of its points, no vertex where the axis meets
/// the head. With an odd number of points round, no edge of the fan is a
/// diameter: the axis passes through the middle of a facet.
pub fn bowl_whole_fan_head() -> Duct {
    let section = bowl_section(0.0, 0.0);
    let steps = 95;
    let mut d = revolved_whole(&section, steps);
    let n = section.len();
    let ring = |j: usize| 2 + (j % steps) * (n - 2);
    // vertex 0 is the head's middle: its facets go, a fan takes their place
    let kept: Vec<[usize; 3]> = d
        .triangles
        .iter()
        .copied()
        .filter(|t| !t.contains(&0))
        .collect();
    d.triangles = kept;
    for j in 1..steps - 1 {
        d.triangles.push([ring(0), ring(j), ring(j + 1)]);
    }
    d.roles = vec![0; d.triangles.len()];
    d
}

/// The meridional section of a stepped chamber about the z axis, from the
/// axis at the top round to the axis at the bottom, in pieces of about
/// 0.25: a pipe of radius 1 from the top (height 10) down to 8, a sudden
/// step out to a chamber of radius 3 down to 2, a step back in to a pipe
/// of radius `outlet` down to 0. Its two re-entrant corners are the inner
/// corners of the steps; with `outlet` 1 they lie on one line along the
/// axis.
pub fn stepped_section(outlet: f64) -> Vec<(f64, f64)> {
    let corners = [
        (0.0, 10.0),
        (1.0, 10.0),
        (1.0, 8.0),
        (3.0, 8.0),
        (3.0, 2.0),
        (outlet, 2.0),
        (outlet, 0.0),
        (0.0, 0.0),
    ];
    let mut s = Vec::new();
    for w in corners.windows(2) {
        let (a, b) = (w[0], w[1]);
        let pieces = (((b.0 - a.0).hypot(b.1 - a.1) / 0.25).round() as usize).max(1);
        s.extend((0..pieces).map(|k| {
            let t = k as f64 / pieces as f64;
            (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t)
        }));
    }
    s.push(corners[7]);
    s
}

/// The meridional section of a ball of radius 2 about the origin, from the
/// axis at the top round to the axis at the bottom in 24 pieces: a part
/// that turns about every line through its centre.
pub fn ball_section() -> Vec<(f64, f64)> {
    (0..=24)
        .map(|i| {
            let a = std::f64::consts::PI * i as f64 / 24.0;
            (2.0 * a.sin(), 2.0 * a.cos())
        })
        .collect()
}

/// The wall of a whole turn about the z axis through the sections of
/// `sections` (radius, height; from the axis round to the axis), one per
/// step at even angles, the last one joined to the first; every facet wall
/// (role 0).
fn whole_of(sections: &[Vec<(f64, f64)>]) -> Duct {
    let steps = sections.len();
    let n = sections[0].len();
    let mut d = Duct::default();
    // the two points on the axis once, the others once per step
    d.vertices.push(Vec3::new(0.0, 0.0, sections[0][0].1));
    d.vertices.push(Vec3::new(0.0, 0.0, sections[0][n - 1].1));
    let at = |j: usize, i: usize| -> usize {
        if i == 0 {
            0
        } else if i == n - 1 {
            1
        } else {
            2 + (j % steps) * (n - 2) + i - 1
        }
    };
    for (j, s) in sections.iter().enumerate() {
        let a = std::f64::consts::TAU * j as f64 / steps as f64;
        for &(r, z) in &s[1..n - 1] {
            d.vertices.push(Vec3::new(r * a.cos(), r * a.sin(), z));
        }
    }
    for j in 0..steps {
        for i in 0..n - 1 {
            let (a, b, c, e) = (at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j + 1, i));
            if i == 0 {
                d.triangles.push([a, b, c]);
            } else if i == n - 2 {
                d.triangles.push([a, b, e]);
            } else {
                d.triangles.extend([[a, b, c], [a, c, e]]);
            }
        }
    }
    d.roles = vec![0; d.triangles.len()];
    d
}

/// The wall of a sector of `angle` about the z axis through the sections
/// of `sections` (radius, height; from the axis round to the axis, one per
/// step), the two planes of the cut as symmetry faces (role 3).
fn sector_of(sections: &[Vec<(f64, f64)>], angle: f64) -> Duct {
    let steps = sections.len() - 1;
    let n = sections[0].len();
    let mut d = Duct::default();
    // the two points on the axis once, the others once per step
    d.vertices.push(Vec3::new(0.0, 0.0, sections[0][0].1));
    d.vertices.push(Vec3::new(0.0, 0.0, sections[0][n - 1].1));
    let at = |j: usize, i: usize| -> usize {
        if i == 0 {
            0
        } else if i == n - 1 {
            1
        } else {
            2 + j * (n - 2) + i - 1
        }
    };
    for (j, s) in sections.iter().enumerate() {
        let a = angle * j as f64 / steps as f64;
        for &(r, z) in &s[1..n - 1] {
            d.vertices.push(Vec3::new(r * a.cos(), r * a.sin(), z));
        }
    }
    for j in 0..steps {
        for i in 0..n - 1 {
            let (a, b, c, e) = (at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j + 1, i));
            if i == 0 {
                d.triangles.push([a, b, c]);
                d.roles.push(0);
            } else if i == n - 2 {
                d.triangles.push([a, b, e]);
                d.roles.push(0);
            } else {
                d.triangles.extend([[a, b, c], [a, c, e]]);
                d.roles.extend([0, 0]);
            }
        }
    }
    // the planes of the cut: the section triangulated (constrained
    // Delaunay), facing out of the sector
    for (j, out) in [(0, false), (steps, true)] {
        let s = &sections[j];
        // a box round the section, at least the one the first fixtures
        // were made in
        let (mut lo, mut hi): ([f64; 2], [f64; 2]) = ([-1.0, -3.0], [5.0, 1.0]);
        for &(r, z) in s {
            lo = [lo[0].min(r - 1.0), lo[1].min(z - 1.0)];
            hi = [hi[0].max(r + 1.0), hi[1].max(z + 1.0)];
        }
        let mut cdt = mesh_algorithms::planar::Cdt::new(lo, hi);
        let ids: Vec<usize> = s
            .iter()
            .map(|&(r, z)| cdt.insert([r, z]).expect("a section point"))
            .collect();
        for i in 0..n {
            cdt.constrain(ids[i], ids[(i + 1) % n])
                .expect("a side of the section");
        }
        cdt.label_regions();
        let local: HashMap<usize, usize> = ids.iter().enumerate().map(|(i, &v)| (v, i)).collect();
        for t in 0..cdt.tris.len() {
            if !cdt.alive[t] || cdt.region[t] == 0 {
                continue;
            }
            let tri = cdt.tris[t].map(|v| at(j, local[&v]));
            d.triangles
                .push(if out { [tri[0], tri[2], tri[1]] } else { tri });
            d.roles.push(3);
        }
    }
    d
}

/// One passage of a made-up vaned wheel (BS-32): an axial passage between
/// a hub of radius 1 and a shroud of radius 2 about the z axis, from the
/// inlet at z = -2 to the outlet at z = 2, cut out of the wheel by the
/// planes at the angles 0 and 45° (eight vanes; role 3), with one vane
/// half way between them. The vane runs from the hub to the shroud along
/// the radius; its section at every radius is the same ellipse in angle
/// and height: a chord of 1.2 along z about z = 0 and a half thickness of
/// 0.06 rad about 22.5°, in 48 pieces. Hub, shroud and vane are wall
/// (role 0), the inlet role 1, the outlet role 2. The hub and the shroud
/// are triangulated round the vane (constrained Delaunay) over a grid of
/// 40 steps along z and 12 round the axis; the radius has 10 steps.
pub fn vaned_sector() -> Duct {
    let vane: Vec<(f64, f64)> = (0..48)
        .map(|i| {
            let a = std::f64::consts::TAU * i as f64 / 48.0;
            (
                0.6 * a.cos(),
                std::f64::consts::FRAC_PI_4 / 2.0 + 0.06 * a.sin(),
            )
        })
        .collect();
    vaned_passage(&vane)
}

/// The passage of `vaned_sector` with a cambered, staggered vane (BS-32,
/// plan step 3): the ellipse of that vane, a chord of 1.2 along z and a
/// half thickness of 0.06 rad, bent along a camber line in angle and
/// height, the same at every radius (a vane of radial elements). The
/// camber line is a parabola whose slope falls evenly from the leading
/// edge (z = -0.6) to zero at the trailing edge (z = 0.6): at the radius
/// 1.5 the vane leaves the axis by 40° at its leading edge and runs along
/// it at its trailing edge (camber 40°, stagger 23°), at the hub by
/// 29° and at the shroud by 48°; its ends lie 9.6° either side of 22.5°.
/// The section has 96 points, twice the straight vane's: the nose is as
/// sharp, and on finer facets the corners the stack picks at the nose
/// move less from station to station. Such a vane takes the turn out of
/// a flow that turns about the axis like a solid body (a guide vane
/// behind a rotor).
pub fn cambered_vaned_sector() -> Duct {
    use std::f64::consts::FRAC_PI_4;
    // slope of the camber line (rad per unit of height) at the leading edge
    let k = 40f64.to_radians().tan() / 1.5;
    let camber = |z: f64| {
        let x = z + 0.6;
        k * (x - x * x / 2.4) - k * 0.3 + FRAC_PI_4 / 2.0
    };
    let vane: Vec<(f64, f64)> = (0..96)
        .map(|i| {
            let a = std::f64::consts::TAU * i as f64 / 96.0;
            let z = 0.6 * a.cos();
            (z, camber(z) + 0.06 * a.sin())
        })
        .collect();
    vaned_passage(&vane)
}

/// The passage of `vaned_sector` round a vane whose section at every
/// radius is `vane`, (height, angle) counter-clockwise.
fn vaned_passage(vane: &[(f64, f64)]) -> Duct {
    use std::f64::consts::FRAC_PI_4;
    let (steps_z, steps_t, steps_r, around) = (40, 12, 10, vane.len());
    let zs: Vec<f64> = (0..=steps_z)
        .map(|k| -2.0 + 4.0 * k as f64 / steps_z as f64)
        .collect();
    let ts: Vec<f64> = (0..=steps_t)
        .map(|j| FRAC_PI_4 * j as f64 / steps_t as f64)
        .collect();
    let rs: Vec<f64> = (0..=steps_r)
        .map(|m| 1.0 + m as f64 / steps_r as f64)
        .collect();
    let mut d = Duct::default();
    let mut index: HashMap<[u64; 3], usize> = HashMap::new();
    let mut point = |d: &mut Duct, r: f64, t: f64, z: f64| -> usize {
        let p = Vec3::new(r * t.cos(), r * t.sin(), z);
        *index
            .entry([p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
            .or_insert_with(|| {
                d.vertices.push(p);
                d.vertices.len() - 1
            })
    };
    // a triangle facing `out` (seen from its centroid)
    let face = |d: &mut Duct, t: [usize; 3], role: usize, out: &dyn Fn(Vec3) -> Vec3| {
        let [a, b, c] = t.map(|i| d.vertices[i]);
        let n = (b - a).cross(c - a);
        let t = if n.dot(out((a + b + c) / 3.0)) < 0.0 {
            [t[0], t[2], t[1]]
        } else {
            t
        };
        d.triangles.push(t);
        d.roles.push(role);
    };
    let radial = |p: Vec3| Vec3::new(p.x, p.y, 0.0);
    // a grid of (u, v) steps: two triangles to a quad
    let grid = |d: &mut Duct,
                nu: usize,
                nv: usize,
                at: &mut dyn FnMut(&mut Duct, usize, usize) -> usize,
                role: usize,
                out: &dyn Fn(Vec3) -> Vec3| {
        for u in 0..nu {
            for v in 0..nv {
                let (a, b, c, e) = (
                    at(d, u, v),
                    at(d, u + 1, v),
                    at(d, u + 1, v + 1),
                    at(d, u, v + 1),
                );
                face(d, [a, b, c], role, out);
                face(d, [a, c, e], role, out);
            }
        }
    };
    // the inlet and the outlet: radius by angle
    for (k, role, sign) in [(0, 1, -1.0), (steps_z, 2, 1.0)] {
        let z = zs[k];
        grid(
            &mut d,
            steps_r,
            steps_t,
            &mut |d, u, v| point(d, rs[u], ts[v], z),
            role,
            &move |_| Vec3::new(0.0, 0.0, sign),
        );
    }
    // the two cut planes: radius by height
    for (j, sign) in [(0, -1.0), (steps_t, 1.0)] {
        let t = ts[j];
        grid(
            &mut d,
            steps_r,
            steps_z,
            &mut |d, u, v| point(d, rs[u], t, zs[v]),
            3,
            &move |_| Vec3::new(-t.sin(), t.cos(), 0.0) * sign,
        );
    }
    // the vane: radius by its section, each piece facing into the vane
    // (against the outward normal of its side of the section)
    for u in 0..steps_r {
        for v in 0..around {
            let ((z0, t0), (z1, t1)) = (vane[v], vane[(v + 1) % around]);
            let (a, b, c, e) = (
                point(&mut d, rs[u], t0, z0),
                point(&mut d, rs[u + 1], t0, z0),
                point(&mut d, rs[u + 1], t1, z1),
                point(&mut d, rs[u], t1, z1),
            );
            let tm = (t0 + t1) / 2.0;
            let into =
                Vec3::new(-tm.sin(), tm.cos(), 0.0) * (z1 - z0) - Vec3::new(0.0, 0.0, t1 - t0);
            face(&mut d, [a, b, c], 0, &|_| into);
            face(&mut d, [a, c, e], 0, &|_| into);
        }
    }
    // the hub and the shroud: the grid in (z, r t) round the vane
    let inside = |z: f64, t: f64| -> bool {
        let mut odd = false;
        for i in 0..around {
            let (a, b) = (vane[i], vane[(i + 1) % around]);
            if (a.1 > t) != (b.1 > t) && z < a.0 + (t - a.1) / (b.1 - a.1) * (b.0 - a.0) {
                odd = !odd;
            }
        }
        odd
    };
    for (r, sign) in [(1.0, -1.0), (2.0, 1.0)] {
        let h = 4.0 / steps_z as f64;
        let mut cdt = mesh_algorithms::planar::Cdt::new([-2.0, 0.0], [2.0, r * FRAC_PI_4]);
        let mut param: HashMap<usize, (f64, f64)> = HashMap::new();
        let mut add = |cdt: &mut mesh_algorithms::planar::Cdt, z: f64, t: f64| -> usize {
            let id = cdt
                .insert([z, r * t])
                .expect("a point of the hub or shroud");
            param.insert(id, (z, t));
            id
        };
        let mut rim = Vec::new();
        for &z in &zs {
            rim.push(add(&mut cdt, z, 0.0));
        }
        for &t in &ts[1..] {
            rim.push(add(&mut cdt, 2.0, t));
        }
        for &z in zs.iter().rev().skip(1) {
            rim.push(add(&mut cdt, z, FRAC_PI_4));
        }
        for &t in ts.iter().rev().skip(1).take(steps_t - 1) {
            rim.push(add(&mut cdt, -2.0, t));
        }
        let hole: Vec<usize> = vane.iter().map(|&(z, t)| add(&mut cdt, z, t)).collect();
        for &z in &zs[1..steps_z] {
            for &t in &ts[1..steps_t] {
                // clear of the vane by a third of a step
                let near = vane
                    .iter()
                    .any(|&(vz, vt)| ((vz - z).powi(2) + (r * (vt - t)).powi(2)).sqrt() < h / 3.0);
                if !inside(z, t) && !near {
                    add(&mut cdt, z, t);
                }
            }
        }
        for loop_ in [&rim, &hole] {
            for i in 0..loop_.len() {
                cdt.constrain(loop_[i], loop_[(i + 1) % loop_.len()])
                    .expect("a side of the hub or shroud");
            }
        }
        cdt.label_regions();
        for t in 0..cdt.tris.len() {
            if !cdt.alive[t] || cdt.region[t] == 0 {
                continue;
            }
            let ids = cdt.tris[t];
            let (z, a) = ids.iter().fold((0.0, 0.0), |s, v| {
                let (z, a) = param[v];
                (s.0 + z / 3.0, s.1 + a / 3.0)
            });
            if inside(z, a) {
                continue;
            }
            let tri = ids.map(|v| {
                let (z, a) = param[&v];
                point(&mut d, r, a, z)
            });
            face(&mut d, tri, 0, &move |p| radial(p) * sign);
        }
    }
    d
}

/// A point of a meridian that starts at the height 0 and the radius `r0`,
/// runs along the axis for `a`, turns outward on a quarter circle of
/// radius `rho` and runs outward for `b`: (height, radius) at the share
/// `u` of its length.
fn axial_to_radial(r0: f64, a: f64, rho: f64, b: f64, u: f64) -> (f64, f64) {
    let quarter = std::f64::consts::FRAC_PI_2 * rho;
    let l = u * (a + quarter + b);
    if l <= a {
        (l, r0)
    } else if l <= a + quarter {
        let phi = (l - a) / rho;
        (a + rho * phi.sin(), r0 + rho * (1.0 - phi.cos()))
    } else {
        (a + rho, r0 + rho + (l - a - quarter))
    }
}

/// One passage of a made-up radial wheel (BS-32): the flow enters along
/// the z axis and leaves outward. The hub starts at the radius 1 and the
/// shroud at the radius 2, both at z = 0; each runs along the axis for 1,
/// turns outward on a quarter circle (radius 2 for the hub, 1.5 for the
/// shroud) and runs outward to the radius 4.5, where the passage is 0.5
/// high (the hub at z = 3, the shroud at z = 2.5). The inlet is the ring
/// at z = 0 (role 1), the outlet the piece of the cylinder of radius 4.5
/// (role 2); the planes at the angles 0 and 45° cut the passage out of the
/// wheel (eight vanes; role 3). One vane stands half way between them on
/// the plane at 22.5°, from the hub to the shroud: along each meridian it
/// reaches from the share 0.28 of the length to the share 0.82 (it starts
/// in the bend and ends on the way out), and its thickness is an ellipse
/// along that stretch, 0.16 at its middle, in 96 pieces. Hub, shroud and
/// vane are wall (role 0). The surfaces between hub and shroud are ruled:
/// the point at the share `s` of the span lies on the straight line from
/// the hub's point to the shroud's at the same share of their lengths.
/// The hub and the shroud are triangulated round the vane (constrained
/// Delaunay) over a grid of 56 steps along the meridian and 24 round the
/// axis; the span has 10 steps.
pub fn radial_vaned_sector() -> Duct {
    radial_passage(0.0)
}

/// The passage of `radial_vaned_sector` with a swept-back vane, cut out
/// of the wheel along curved faces that follow the vane (BS-32): every
/// point of that passage at the share `u` of the way along the meridians
/// is turned about the axis by tan(`sweep_deg`) ln(r(u) / r(0)), r the
/// radius of the meridian half way between hub and shroud (1.5 at the
/// inlet, 4.5 at the rim). The vane and the two cut faces are then
/// logarithmic spirals where the passage runs outward: they leave the
/// radius by `sweep_deg` there, by less in the bend (the turn grows with
/// the radius, and the radius grows slowly where the passage still runs
/// along the axis) and not at all before it, where the cut faces are
/// planes. At 45° the vane's tail lies 48° round the axis from its nose,
/// more than the passage is wide (45°), and the rim 63° round from the
/// inlet. Hub, shroud, inlet and rim keep their surfaces (each is a
/// surface of revolution); the roles are those of `radial_vaned_sector`,
/// the cut faces role 3.
pub fn swept_vaned_sector(sweep_deg: f64) -> Duct {
    radial_passage(sweep_deg)
}

/// One passage of a made-up radial wheel whose vane is swept back
/// strongly at a round nose (BS-32). The passage is 1 high all the way:
/// the hub runs along the axis at the radius 1 for a length of 1, turns
/// outward on a quarter circle of radius 2 and runs outward at z = 3 from
/// the radius 3 to the rim at 6; the shroud does the same at the radius 2,
/// on a quarter circle of radius 1 about the same centre, and at z = 2.
/// The share `u` of the way along is the same place on both (0.2 where
/// the bend starts, 0.5 where it ends), so a line from hub to shroud at
/// one `u` stands square on both. Eight vanes, so the cut faces lie 45°
/// apart. The vane's line leaves the radius by the angle `nose_deg` at
/// its nose (the radius 3.5) and by `tail_deg` at its tail (the radius
/// 5.5), the tangent of the angle falling evenly with the radius
/// between; ahead of the nose the line keeps the nose's angle to the
/// radius 3 and loses it smoothly to the radius 2 of the meridian half
/// way between hub and shroud, before which it lies in a plane through
/// the axis, and behind the tail it keeps the tail's angle. Every point
/// of the passage at the share `u` is turned about the axis as that line
/// is at `u` half way between hub and shroud, so the two cut faces are
/// that line's surface turned by ∓22.5°: planes at the inlet, and where
/// they meet the rim they leave the radius by `tail_deg`. The vane is
/// 0.12 thick all along (measured on its station, a surface of
/// revolution), with a round nose (a half circle of radius 0.06) and a
/// tail that thins evenly to a point over its last 0.5 of length. The
/// roles are those of `radial_vaned_sector`.
pub fn swept_nose_sector(nose_deg: f64, tail_deg: f64) -> Duct {
    use std::f64::consts::FRAC_PI_8;
    let (bend_from, bend_to) = (0.2, 0.5);
    let meridian = move |s: f64, u: f64| -> (f64, f64) {
        // the bend's radius: 2 at the hub, 1 at the shroud
        let rho = 2.0 - s;
        if u <= bend_from {
            (u / bend_from, 1.0 + s)
        } else if u <= bend_to {
            let a = std::f64::consts::FRAC_PI_2 * (u - bend_from) / (bend_to - bend_from);
            (1.0 + rho * a.sin(), 3.0 - rho * a.cos())
        } else {
            (1.0 + rho, 3.0 + 3.0 * (u - bend_to) / (1.0 - bend_to))
        }
    };
    // a station by its samples: the radius and the length m′ (∫ dm / r)
    let samples = 4000;
    let station = move |s: f64| -> (Vec<f64>, Vec<f64>) {
        let mut radius = vec![meridian(s, 0.0).1];
        let mut m = vec![0.0];
        for k in 1..=samples {
            let (a, b) = (
                meridian(s, (k - 1) as f64 / samples as f64),
                meridian(s, k as f64 / samples as f64),
            );
            let step = ((b.0 - a.0).powi(2) + (b.1 - a.1).powi(2)).sqrt();
            m.push(m[k - 1] + step / (0.5 * (a.1 + b.1)));
            radius.push(b.1);
        }
        (radius, m)
    };
    // a table read at the share u, and the share at which a rising table
    // reaches a value
    let read = move |table: &[f64], u: f64| -> f64 {
        let x = (u * samples as f64).clamp(0.0, samples as f64);
        let k = (x.floor() as usize).min(samples - 1);
        table[k] + (x - k as f64) * (table[k + 1] - table[k])
    };
    let reach = move |table: &[f64], value: f64| -> f64 {
        let k = table.partition_point(|&x| x <= value).clamp(1, samples) - 1;
        (k as f64 + (value - table[k]) / (table[k + 1] - table[k])) / samples as f64
    };
    // the tangent of the line's angle to the meridian at a radius of the
    // middle station, and the line's turn about the axis along it
    let (nose, tail) = (nose_deg.to_radians().tan(), tail_deg.to_radians().tan());
    let (r_plane, r_full, r_nose, r_tail) = (2.0, 3.0, 3.5, 5.5);
    let lean = move |r: f64| -> f64 {
        if r <= r_plane {
            0.0
        } else if r < r_full {
            let x = (r - r_plane) / (r_full - r_plane);
            nose * x * x * (3.0 - 2.0 * x)
        } else if r <= r_nose {
            nose
        } else if r < r_tail {
            nose + (tail - nose) * (r - r_nose) / (r_tail - r_nose)
        } else {
            tail
        }
    };
    let (mid_radius, mid_m) = station(0.5);
    let mut turn = vec![0.0];
    for k in 1..=samples {
        let slope = 0.5 * (lean(mid_radius[k - 1]) + lean(mid_radius[k]));
        turn.push(turn[k - 1] + slope * (mid_m[k] - mid_m[k - 1]));
    }
    let sweep = {
        let turn = turn.clone();
        move |u: f64| read(&turn, u)
    };
    let (u_nose, u_tail) = (reach(&mid_radius, r_nose), reach(&mid_radius, r_tail));
    // the vane's section on a station, in its plane (m′, angle): the
    // line from nose to tail by its length on the station, the half
    // thickness laid off square to it either side
    let (half, taper) = (0.06, 0.5);
    let (round, even, thin) = (8, 40, 12);
    let section = move |s: f64| -> Vec<(f64, f64)> {
        let (radius, m) = station(s);
        let fine = 2000;
        let line: Vec<(f64, f64, f64)> = (0..=fine)
            .map(|i| {
                let u = u_nose + (u_tail - u_nose) * i as f64 / fine as f64;
                (read(&m, u), FRAC_PI_8 + read(&turn, u), read(&radius, u))
            })
            .collect();
        let mut along = vec![0.0];
        for w in line.windows(2) {
            let r = 0.5 * (w[0].2 + w[1].2);
            let step = r * ((w[1].0 - w[0].0).powi(2) + (w[1].1 - w[0].1).powi(2)).sqrt();
            along.push(along[along.len() - 1] + step);
        }
        let length = along[fine];
        // the places along the line: close together round the nose
        let mut places: Vec<f64> = (0..round)
            .map(|i| half * (1.0 - (std::f64::consts::FRAC_PI_2 * i as f64 / round as f64).cos()))
            .collect();
        places.extend((0..even).map(|i| half + (length - taper - half) * i as f64 / even as f64));
        places.extend((0..=thin).map(|i| length - taper + taper * i as f64 / thin as f64));
        let side = |sign: f64| -> Vec<(f64, f64)> {
            places
                .iter()
                .map(|&d| {
                    let k = along.partition_point(|&a| a <= d).clamp(1, fine) - 1;
                    let f = (d - along[k]) / (along[k + 1] - along[k]);
                    let (a, b) = (line[k], line[k + 1]);
                    let (x, y, r) = (
                        a.0 + f * (b.0 - a.0),
                        a.1 + f * (b.1 - a.1),
                        a.2 + f * (b.2 - a.2),
                    );
                    let (tx, ty) = (b.0 - a.0, b.1 - a.1);
                    let l = tx.hypot(ty);
                    let h = if d < half {
                        (half * half - (half - d).powi(2)).max(0.0).sqrt()
                    } else if d > length - taper {
                        half * (length - d) / taper
                    } else {
                        half
                    };
                    (x - sign * ty / l * h / r, y + sign * tx / l * h / r)
                })
                .collect()
        };
        // round the vane: the tail's point, one side back to the nose,
        // the other side to the tail; as (share of the meridian, angle
        // before the turn), counter-clockwise
        let (up, down) = (side(1.0), side(-1.0));
        let last = places.len() - 1;
        let mut loop_: Vec<(f64, f64)> = vec![up[last]];
        loop_.extend(up[1..last].iter().rev());
        loop_.push(up[0]);
        loop_.extend(&down[1..last]);
        let mut out: Vec<(f64, f64)> = loop_
            .into_iter()
            .map(|(x, y)| {
                let u = reach(&m, x);
                (u, y - read(&turn, u))
            })
            .collect();
        let area: f64 = (0..out.len())
            .map(|i| {
                let (a, b) = (out[i], out[(i + 1) % out.len()]);
                a.0 * b.1 - a.1 * b.0
            })
            .sum();
        if area < 0.0 {
            out.reverse();
        }
        out
    };
    wheel_passage(&meridian, &sweep, &section, 0.5 * (u_nose + u_tail), 72)
}

/// `radial_vaned_sector` swept back by `sweep_deg` (`swept_vaned_sector`;
/// 0 for the passage between two planes).
fn radial_passage(sweep_deg: f64) -> Duct {
    use std::f64::consts::{FRAC_PI_4, TAU};
    let around = 96;
    let hub = |u: f64| axial_to_radial(1.0, 1.0, 2.0, 1.5, u);
    let shroud = |u: f64| axial_to_radial(2.0, 1.0, 1.5, 1.0, u);
    // (height, radius) at the share s of the span and u of the meridian
    let meridian = move |s: f64, u: f64| {
        let (h, t) = (hub(u), shroud(u));
        ((1.0 - s) * h.0 + s * t.0, (1.0 - s) * h.1 + s * t.1)
    };
    // the turn about the axis at the share u of the meridian
    let slope = sweep_deg.to_radians().tan();
    let sweep = move |u: f64| {
        if slope == 0.0 {
            0.0
        } else {
            slope * (meridian(0.5, u).1 / meridian(0.5, 0.0).1).ln()
        }
    };
    // the vane's section at the span share s: (share of the meridian,
    // angle), counter-clockwise
    let (mid, half_chord, half_thick) = (0.55, 0.27, 0.08);
    let section = move |s: f64| -> Vec<(f64, f64)> {
        (0..around)
            .map(|i| {
                let a = TAU * i as f64 / around as f64;
                let u = mid + half_chord * a.cos();
                (u, FRAC_PI_4 / 2.0 + half_thick * a.sin() / meridian(s, u).1)
            })
            .collect()
    };
    wheel_passage(&meridian, &sweep, &section, mid, 56)
}

/// One passage of a wheel of eight vanes between the meridians
/// `meridian(s, u)` ((height, radius) at the share `s` of the span and
/// `u` of the length), every point turned about the axis by `sweep(u)`:
/// the inlet at `u` = 0 (role 1), the outlet at 1 (role 2), the cut faces
/// at the angles 0 and 45° before the turn (role 3), and the vane whose
/// section at the span share `s` is `section(s)` ((`u`, angle before the
/// turn), counter-clockwise) round the share `mid` of the length; hub,
/// shroud and vane are wall (role 0). The grid has `steps_u` steps along
/// the meridian.
fn wheel_passage(
    meridian: &dyn Fn(f64, f64) -> (f64, f64),
    sweep: &dyn Fn(f64) -> f64,
    section: &dyn Fn(f64) -> Vec<(f64, f64)>,
    mid: f64,
    steps_u: usize,
) -> Duct {
    use std::f64::consts::FRAC_PI_4;
    let (steps_t, steps_s) = (24, 10);
    let around = section(0.0).len();
    let us: Vec<f64> = (0..=steps_u).map(|k| k as f64 / steps_u as f64).collect();
    let ts: Vec<f64> = (0..=steps_t)
        .map(|j| FRAC_PI_4 * j as f64 / steps_t as f64)
        .collect();
    let ss: Vec<f64> = (0..=steps_s).map(|m| m as f64 / steps_s as f64).collect();
    let at = move |s: f64, t: f64, u: f64| -> Vec3 {
        let (z, r) = meridian(s, u);
        let t = t + sweep(u);
        Vec3::new(r * t.cos(), r * t.sin(), z)
    };
    let mut d = Duct::default();
    let mut index: HashMap<[u64; 3], usize> = HashMap::new();
    let mut point = |d: &mut Duct, s: f64, t: f64, u: f64| -> usize {
        let p = at(s, t, u);
        *index
            .entry([p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
            .or_insert_with(|| {
                d.vertices.push(p);
                d.vertices.len() - 1
            })
    };
    // a triangle facing `out`
    let face = |d: &mut Duct, t: [usize; 3], role: usize, out: Vec3| {
        let [a, b, c] = t.map(|i| d.vertices[i]);
        let t = if (b - a).cross(c - a).dot(out) < 0.0 {
            [t[0], t[2], t[1]]
        } else {
            t
        };
        d.triangles.push(t);
        d.roles.push(role);
    };
    // the inlet and the outlet: span by angle, facing away from the passage
    for (k, inward, role) in [(0, 1, 1), (steps_u, steps_u - 1, 2)] {
        for m in 0..steps_s {
            for j in 0..steps_t {
                let (sm, tm) = ((ss[m] + ss[m + 1]) / 2.0, (ts[j] + ts[j + 1]) / 2.0);
                let out = at(sm, tm, us[k]) - at(sm, tm, us[inward]);
                let (a, b, c, e) = (
                    point(&mut d, ss[m], ts[j], us[k]),
                    point(&mut d, ss[m + 1], ts[j], us[k]),
                    point(&mut d, ss[m + 1], ts[j + 1], us[k]),
                    point(&mut d, ss[m], ts[j + 1], us[k]),
                );
                face(&mut d, [a, b, c], role, out);
                face(&mut d, [a, c, e], role, out);
            }
        }
    }
    // the two cut faces: span by meridian, each piece facing round the
    // axis, away from the passage
    for (j, sign) in [(0, -1.0), (steps_t, 1.0)] {
        let t = ts[j];
        for m in 0..steps_s {
            for k in 0..steps_u {
                let round = t + sweep((us[k] + us[k + 1]) / 2.0);
                let out = Vec3::new(-round.sin(), round.cos(), 0.0) * sign;
                let (a, b, c, e) = (
                    point(&mut d, ss[m], t, us[k]),
                    point(&mut d, ss[m + 1], t, us[k]),
                    point(&mut d, ss[m + 1], t, us[k + 1]),
                    point(&mut d, ss[m], t, us[k + 1]),
                );
                face(&mut d, [a, b, c], 3, out);
                face(&mut d, [a, c, e], 3, out);
            }
        }
    }
    // the vane: span by its section, each piece facing into the vane
    // (toward the plane it stands on)
    for m in 0..steps_s {
        let (lo, hi) = (section(ss[m]), section(ss[m + 1]));
        for v in 0..around {
            let w = (v + 1) % around;
            let (a, b, c, e) = (
                point(&mut d, ss[m], lo[v].1, lo[v].0),
                point(&mut d, ss[m + 1], hi[v].1, hi[v].0),
                point(&mut d, ss[m + 1], hi[w].1, hi[w].0),
                point(&mut d, ss[m], lo[w].1, lo[w].0),
            );
            let sm = (ss[m] + ss[m + 1]) / 2.0;
            let (um, tm) = ((lo[v].0 + lo[w].0) / 2.0, (lo[v].1 + lo[w].1) / 2.0);
            let into = at(sm, FRAC_PI_4 / 2.0, mid + 0.9 * (um - mid)) - at(sm, tm, um);
            face(&mut d, [a, b, c], 0, into);
            face(&mut d, [a, c, e], 0, into);
        }
    }
    // the hub and the shroud: the grid in (meridian, angle) round the
    // vane, triangulated in the plane (length along the meridian, arc at
    // the vane's middle)
    for (s, other) in [(0.0, 0.5), (1.0, 0.5)] {
        let vane = section(s);
        let inside = |u: f64, t: f64| -> bool {
            let mut odd = false;
            for i in 0..around {
                let (a, b) = (vane[i], vane[(i + 1) % around]);
                if (a.1 > t) != (b.1 > t) && u < a.0 + (t - a.1) / (b.1 - a.1) * (b.0 - a.0) {
                    odd = !odd;
                }
            }
            odd
        };
        let length: f64 = (0..steps_u)
            .map(|k| {
                let (a, b) = (meridian(s, us[k]), meridian(s, us[k + 1]));
                ((b.0 - a.0).powi(2) + (b.1 - a.1).powi(2)).sqrt()
            })
            .sum();
        let radius = meridian(s, mid).1;
        let h = length / steps_u as f64;
        let mut cdt = mesh_algorithms::planar::Cdt::new([0.0, 0.0], [length, radius * FRAC_PI_4]);
        let mut param: HashMap<usize, (f64, f64)> = HashMap::new();
        let mut add = |cdt: &mut mesh_algorithms::planar::Cdt, u: f64, t: f64| -> usize {
            let id = cdt
                .insert([u * length, radius * t])
                .expect("a point of the hub or shroud");
            param.insert(id, (u, t));
            id
        };
        let mut rim = Vec::new();
        for &u in &us {
            rim.push(add(&mut cdt, u, 0.0));
        }
        for &t in &ts[1..] {
            rim.push(add(&mut cdt, 1.0, t));
        }
        for &u in us.iter().rev().skip(1) {
            rim.push(add(&mut cdt, u, FRAC_PI_4));
        }
        for &t in ts.iter().rev().skip(1).take(steps_t - 1) {
            rim.push(add(&mut cdt, 0.0, t));
        }
        let hole: Vec<usize> = vane.iter().map(|&(u, t)| add(&mut cdt, u, t)).collect();
        for &u in &us[1..steps_u] {
            for &t in &ts[1..steps_t] {
                // clear of the vane by a third of a step
                let near = vane.iter().any(|&(vu, vt)| {
                    (((vu - u) * length).powi(2) + (radius * (vt - t)).powi(2)).sqrt() < h / 3.0
                });
                if !inside(u, t) && !near {
                    add(&mut cdt, u, t);
                }
            }
        }
        for loop_ in [&rim, &hole] {
            for i in 0..loop_.len() {
                cdt.constrain(loop_[i], loop_[(i + 1) % loop_.len()])
                    .expect("a side of the hub or shroud");
            }
        }
        cdt.label_regions();
        for t in 0..cdt.tris.len() {
            if !cdt.alive[t] || cdt.region[t] == 0 {
                continue;
            }
            let ids = cdt.tris[t];
            let (u, a) = ids.iter().fold((0.0, 0.0), |m, v| {
                let (u, a) = param[v];
                (m.0 + u / 3.0, m.1 + a / 3.0)
            });
            if inside(u, a) {
                continue;
            }
            let tri = ids.map(|v| {
                let (u, a) = param[&v];
                point(&mut d, s, a, u)
            });
            face(&mut d, tri, 0, at(s, a, u) - at(other, a, u));
        }
    }
    d
}
