//! Tangled cells: a cell whose shell passes through itself (CORE-09;
//! `research/tangled-cells.md`).
//!
//! **The shell.** A finite-volume solver takes a face as the fan of
//! triangles from its node average over its edges (a triangle as it is).
//! The triangles of all faces of a cell are its shell, and the cell is what
//! that shell encloses. Closed, with a positive volume and every face
//! pointing away from the centre, a shell can still pass through itself:
//! the fan of a warped face that is not convex leaves the face and cuts
//! through a neighbouring face. Space near such a crossing is counted twice
//! or taken off, so two meshes of one domain no longer overlap cell by cell
//! (the pair volumes of a hand-over turn negative), and a path traced
//! through the cell's tetrahedra finds no way out.
//!
//! **The check** ([`Shell::crossing`]). Two triangles of the shell cross
//! when an edge of the one passes through the inside of the other, with its
//! two ends on the two sides (Guigue and Devillers 2003: the test is a
//! handful of orientation signs). Every sign is exact
//! ([`crate::predicates::orient3d`]). Triangles that share an edge cannot
//! cross. Triangles that lie in one plane do not count either: the fan of
//! a flat face that is not convex folds over inside its plane, which
//! encloses the same space. A cell that is star-shaped about its centre
//! (every fan triangle seen from the front, [`Shell::star_shaped`]) cannot
//! be tangled; only the others are searched pair by pair.
//!
//! **Rounding is not a tangle.** The points of a flat face lie in its plane
//! only up to the rounding of their coordinates, so the folded fan of a
//! flat face that is not convex crosses itself, and the faces beside it,
//! by that rounding. A point therefore counts as off a plane, and a
//! segment as passing beside an edge, only beyond [`ROUNDING`] times the
//! largest coordinate of the cell: what rounding can explain is contact,
//! not a crossing. The space such a contact counts twice is below 10⁻¹⁰ of
//! the cell, the closure limit of a hand-over.
//!
//! A shell that only touches itself in a point or along an edge, without
//! passing through, is not reported.

use std::cmp::Ordering;

use mesh_core::geometry::Vec3;

use crate::predicates::orient3d;

/// The shell of one cell as triangles. The buffers are kept from cell to
/// cell.
#[derive(Default)]
pub struct Shell {
    /// Corner ids: a point of the mesh, or `points + face` for the node
    /// average of a face.
    ids: Vec<[usize; 3]>,
    corners: Vec<[Vec3; 3]>,
    /// The face each triangle belongs to (its number in the cell).
    faces: Vec<usize>,
    boxes: Vec<[f64; 6]>,
    /// [`ROUNDING`] times the largest coordinate of the cell.
    slack: f64,
}

/// Two triangles of a shell that pass through each other.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Crossing {
    /// The faces of the two triangles, as numbered in the cell (equal when
    /// one face's own fan crosses itself).
    pub faces: [usize; 2],
}

fn bounds(t: &[Vec3; 3]) -> [f64; 6] {
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for p in t {
        for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
            b[k] = b[k].min(x);
            b[k + 3] = b[k + 3].max(x);
        }
    }
    b
}

fn apart(a: &[f64; 6], b: &[f64; 6]) -> bool {
    (0..3).any(|k| a[k] > b[k + 3] || b[k] > a[k + 3])
}

/// A point this many times the machine epsilon times the largest
/// coordinate of its cell from a plane lies on it, and two lines that
/// close pass through each other: the rounding of coordinates that were
/// computed (a face's node average, a point cut on an edge). The same
/// allowance as for a flat face in the volume check of a polyhedron.
pub const ROUNDING: f64 = 256.0 * f64::EPSILON;

/// The side of the plane of `t` that `p` lies on; equal within `slack`
/// (a length) of the plane.
fn side(t: &[Vec3; 3], p: Vec3, slack: f64) -> Ordering {
    let exact = orient3d(t[0], t[1], t[2], p);
    if exact == Ordering::Equal {
        return exact;
    }
    let normal = (t[1] - t[0]).cross(t[2] - t[0]);
    let height = normal.dot(p - t[0]);
    if height * height <= slack * slack * normal.dot(normal) {
        Ordering::Equal
    } else {
        exact
    }
}

/// The side on which the line from `p` to `q` passes the line from `a` to
/// `b`; equal when they pass within `slack` (a length) of each other.
fn passes(p: Vec3, q: Vec3, a: Vec3, b: Vec3, slack: f64) -> Ordering {
    let exact = orient3d(p, q, a, b);
    if exact == Ordering::Equal {
        return exact;
    }
    let across = (q - p).cross(b - a);
    let gap = across.dot(a - p);
    if gap * gap <= slack * slack * across.dot(across) {
        Ordering::Equal
    } else {
        exact
    }
}

/// Whether the segment from `p` to `q` passes through the inside of the
/// triangle, its ends on the two sides, by more than `slack`.
fn pierces(p: Vec3, q: Vec3, t: &[Vec3; 3], slack: f64) -> bool {
    let sp = side(t, p, slack);
    if sp == Ordering::Equal {
        return false;
    }
    let sq = side(t, q, slack);
    if sq == Ordering::Equal || sq == sp {
        return false;
    }
    let s = passes(p, q, t[0], t[1], slack);
    s != Ordering::Equal
        && s == passes(p, q, t[1], t[2], slack)
        && s == passes(p, q, t[2], t[0], slack)
}

impl Shell {
    /// Takes the cell with the given face rings (points of `p`, wound
    /// outward).
    pub fn load<'a>(&mut self, p: &[Vec3], rings: impl Iterator<Item = &'a [usize]>) {
        self.ids.clear();
        self.corners.clear();
        self.faces.clear();
        self.boxes.clear();
        let mut largest = 0.0_f64;
        for (f, ring) in rings.enumerate() {
            for &v in ring {
                largest = largest.max(p[v].max_abs_component());
            }
            if let [a, b, c] = *ring {
                self.push(f, [a, b, c], [p[a], p[b], p[c]]);
                continue;
            }
            let mean = ring.iter().fold(Vec3::ZERO, |s, &v| s + p[v]) / ring.len() as f64;
            for (k, &a) in ring.iter().enumerate() {
                let b = ring[(k + 1) % ring.len()];
                self.push(f, [p.len() + f, a, b], [mean, p[a], p[b]]);
            }
        }
        self.slack = ROUNDING * largest;
    }

    fn push(&mut self, face: usize, ids: [usize; 3], corners: [Vec3; 3]) {
        self.ids.push(ids);
        self.boxes.push(bounds(&corners));
        self.corners.push(corners);
        self.faces.push(face);
    }

    /// The number of triangles.
    pub fn len(&self) -> usize {
        self.ids.len()
    }

    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    /// The triangles that are not seen strictly from the front from
    /// `centre`. With none the cell is star-shaped about that point and
    /// its shell cannot cross itself.
    pub fn turned_from(&self, centre: Vec3) -> usize {
        self.corners
            .iter()
            .filter(|t| orient3d(centre, t[0], t[1], t[2]) != Ordering::Greater)
            .count()
    }

    /// Whether every triangle is seen strictly from the front from `centre`.
    pub fn star_shaped(&self, centre: Vec3) -> bool {
        self.corners
            .iter()
            .all(|t| orient3d(centre, t[0], t[1], t[2]) == Ordering::Greater)
    }

    fn cross(&self, i: usize, j: usize) -> bool {
        let (a, b) = (&self.ids[i], &self.ids[j]);
        let shared = a.iter().filter(|v| b.contains(v)).count();
        if shared >= 2 || apart(&self.boxes[i], &self.boxes[j]) {
            return false;
        }
        let (s, t) = (&self.corners[i], &self.corners[j]);
        if shared == 1 {
            // only the edges opposite the shared corner can pass through
            // the other triangle
            let (Some(ka), Some(kb)) = (
                a.iter().position(|v| b.contains(v)),
                b.iter().position(|v| a.contains(v)),
            ) else {
                return false;
            };
            return pierces(s[(ka + 1) % 3], s[(ka + 2) % 3], t, self.slack)
                || pierces(t[(kb + 1) % 3], t[(kb + 2) % 3], s, self.slack);
        }
        (0..3).any(|k| {
            pierces(s[k], s[(k + 1) % 3], t, self.slack)
                || pierces(t[k], t[(k + 1) % 3], s, self.slack)
        })
    }

    /// The first two triangles that pass through each other, if any.
    pub fn crossing(&self) -> Option<Crossing> {
        let n = self.len();
        for i in 0..n {
            for j in i + 1..n {
                if self.cross(i, j) {
                    return Some(Crossing {
                        faces: [self.faces[i], self.faces[j]],
                    });
                }
            }
        }
        None
    }

    /// Every pair of triangles that pass through each other.
    pub fn crossings(&self) -> Vec<Crossing> {
        let n = self.len();
        let mut out = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                if self.cross(i, j) {
                    out.push(Crossing {
                        faces: [self.faces[i], self.faces[j]],
                    });
                }
            }
        }
        out
    }
}

/// Whether the cell with the given outward face rings is tangled. `centre`
/// is a point of the cell (its centroid): a cell that is star-shaped about
/// it is clean without a search.
pub fn tangled<'a>(
    shell: &mut Shell,
    p: &[Vec3],
    rings: impl Iterator<Item = &'a [usize]>,
    centre: Vec3,
) -> bool {
    shell.load(p, rings);
    !shell.star_shaped(centre) && shell.crossing().is_some()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    /// Volume and centroid of a shell from its fans, as a solver takes them.
    fn measure(p: &[Vec3], rings: &[Vec<usize>]) -> (f64, Vec3) {
        let origin = p[rings[0][0]];
        let (mut six, mut moment) = (0.0, Vec3::ZERO);
        for ring in rings {
            let m = ring.iter().fold(Vec3::ZERO, |s, &i| s + p[i]) / ring.len() as f64 - origin;
            for (k, &a) in ring.iter().enumerate() {
                let (pa, pb) = (p[a] - origin, p[ring[(k + 1) % ring.len()]] - origin);
                let t6 = m.dot(pa.cross(pb));
                six += t6;
                moment = moment + (m + pa + pb) * (t6 / 4.0);
            }
        }
        (six / 6.0, origin + moment / six)
    }

    fn check(p: &[Vec3], rings: &[Vec<usize>]) -> (bool, f64, Option<Crossing>) {
        let (volume, centre) = measure(p, rings);
        let mut shell = Shell::default();
        let found = tangled(&mut shell, p, rings.iter().map(Vec::as_slice), centre);
        (found, volume, shell.crossing())
    }

    /// An L-shaped bar along y: the unit square in x and z without the
    /// square from `e` to 1. Points 0..6 are the L at y = 0, 6..12 at y = 1.
    /// `merged` takes the two outer sides (in z = 0 and in x = 0) as one
    /// bent face, as the hand-off does when both lead to the same cell.
    fn bar(e: f64, merged: bool) -> (Vec<Vec3>, Vec<Vec<usize>>) {
        let section = [(0., 0.), (1., 0.), (1., e), (e, e), (e, 1.), (0., 1.)];
        let mut p: Vec<Vec3> = section.iter().map(|&(x, z)| v(x, 0., z)).collect();
        p.extend(section.iter().map(|&(x, z)| v(x, 1., z)));
        let mut rings = vec![
            vec![0, 1, 2, 3, 4, 5],   // the L at y = 0
            vec![11, 10, 9, 8, 7, 6], // the L at y = 1
            vec![1, 7, 8, 2],         // x = 1
            vec![2, 8, 9, 3],         // z = e, inner
            vec![3, 9, 10, 4],        // x = e, inner
            vec![4, 10, 11, 5],       // z = 1
        ];
        if merged {
            rings.push(vec![1, 0, 5, 11, 6, 7]);
        } else {
            rings.push(vec![0, 6, 7, 1]); // z = 0
            rings.push(vec![5, 11, 6, 0]); // x = 0
        }
        (p, rings)
    }

    /// Keep rule (SW-18). Invariant: a convex cell is clean without a
    /// search, and a cell with flat faces that are not convex (the fan of
    /// an L-shaped face folds over inside its plane) is clean too: it
    /// encloses the space it should. Breaks if triangles in one plane are
    /// counted as crossing, which would refuse every such cell.
    #[test]
    fn flat_faces_do_not_tangle_also_when_they_are_not_convex() {
        let p: Vec<Vec3> = (0..8)
            .map(|i| v((i & 1) as f64, ((i >> 1) & 1) as f64, (i >> 2) as f64))
            .collect();
        let cube = vec![
            vec![0, 2, 3, 1],
            vec![4, 5, 7, 6],
            vec![0, 1, 5, 4],
            vec![2, 6, 7, 3],
            vec![0, 4, 6, 2],
            vec![1, 3, 7, 5],
        ];
        let (volume, centre) = measure(&p, &cube);
        assert!((volume - 1.0).abs() < 1e-15);
        let mut shell = Shell::default();
        shell.load(&p, cube.iter().map(Vec::as_slice));
        assert_eq!(shell.len(), 24);
        assert!(shell.star_shaped(centre));
        assert_eq!(shell.crossing(), None);

        let (p, rings) = bar(0.25, false);
        let (found, volume, crossing) = check(&p, &rings);
        assert!((volume - 0.4375).abs() < 1e-15, "{volume}");
        assert!(!found);
        assert_eq!(crossing, None);
        // the search ran: the bar is not star-shaped about its centre
        let (_, centre) = measure(&p, &rings);
        let mut shell = Shell::default();
        shell.load(&p, rings.iter().map(Vec::as_slice));
        assert!(!shell.star_shaped(centre));
    }

    /// Keep rule (SW-18). Invariant: the defect this module is for. The two
    /// outer sides of the L-shaped bar as one bent face are fanned from
    /// their node average (1/3, 1/2, 1/3), which lies beyond the inner
    /// sides at 1/4: the fan passes through them. The shell is closed and
    /// its volume positive (0.4375 − 2/9), so no other rule sees it.
    /// Breaks if the crossing test loses a case (shared corner, edge
    /// through the inside).
    #[test]
    fn a_bent_face_whose_fan_cuts_through_a_neighbour_is_tangled() {
        let (p, rings) = bar(0.25, true);
        let (found, volume, crossing) = check(&p, &rings);
        assert!((volume - (0.4375 - 2.0 / 9.0)).abs() < 1e-15, "{volume}");
        assert!(found);
        // the bent face (6) against an inner side (3 or 4)
        let faces = crossing.map(|c| c.faces);
        assert!(matches!(faces, Some([3, 6]) | Some([4, 6])), "{faces:?}");
        let mut shell = Shell::default();
        shell.load(&p, rings.iter().map(Vec::as_slice));
        assert!(shell.crossings().iter().all(|c| c.faces.contains(&6)));
    }

    /// Keep rule (SW-18). Invariant: touching is not crossing, and what the
    /// rounding of the coordinates can explain is touching. With inner
    /// sides at 1/3 the fan's centre lies on their common edge: the shell
    /// touches itself in one point (not reported). One step of the last
    /// digit thinner it passes through by 10⁻¹⁶, which is rounding (not
    /// reported); 10⁻¹² thinner it is a crossing. Breaks if a tolerance of
    /// the size of a cell creeps in, or if the allowance for rounding is
    /// dropped (then flat faces that are not convex tangle by noise, see
    /// the next test).
    #[test]
    fn touching_and_rounding_are_not_a_crossing() {
        let third = 2.0 / 6.0;
        let (p, rings) = bar(third, true);
        assert!(!check(&p, &rings).0);
        let (p, rings) = bar(f64::from_bits(third.to_bits() - 1), true);
        assert!(!check(&p, &rings).0);
        let (p, rings) = bar(third - 1e-12, true);
        assert!(check(&p, &rings).0);
        let (p, rings) = bar(third + 1e-12, true);
        assert!(!check(&p, &rings).0);
    }

    /// Keep rule (SW-18). Invariant: a cell with flat faces stays clean
    /// when it is turned and moved, so that its points lie in their planes
    /// only up to rounding and no determinant is zero any more. The folded
    /// fans of the two L-shaped ends then cross themselves and the inner
    /// sides by 10⁻¹⁶. The bar with the bent face stays tangled. Breaks
    /// if a decision is taken from the bare sign of a determinant of
    /// points that lie in one plane (40 turns, all must agree).
    #[test]
    fn a_turned_cell_with_flat_faces_is_not_tangled_by_rounding() {
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for case in 0..40 {
            // a rotation from two angles and a shift of a few cell sizes
            let (a, b) = (6.0 * rnd(), 6.0 * rnd());
            let shift = v(3.0 * rnd(), -2.0 * rnd(), 5.0 * rnd());
            let turn = |q: Vec3| {
                let q = v(
                    q.x * a.cos() - q.y * a.sin(),
                    q.x * a.sin() + q.y * a.cos(),
                    q.z,
                );
                v(
                    q.x,
                    q.y * b.cos() - q.z * b.sin(),
                    q.y * b.sin() + q.z * b.cos(),
                ) + shift
            };
            let (p, rings) = bar(0.25, false);
            let p: Vec<Vec3> = p.into_iter().map(turn).collect();
            assert!(!check(&p, &rings).0, "case {case}: flat faces");
            let (p, rings) = bar(0.25, true);
            let p: Vec<Vec3> = p.into_iter().map(turn).collect();
            assert!(check(&p, &rings).0, "case {case}: bent face");
        }
    }
}
