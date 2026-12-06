//! The overlap of two polyhedral meshes that fill the same domain (MOT-14,
//! MOT-15; `research/motion-polyhedral-overlap.md`): for every cell of the
//! one mesh the volume and the centroid of its intersection with every cell
//! of the other. A motion bundle hands a solution over with it when the
//! mesh changes (`docs/motion-bundle.md`, section 6).
//!
//! **Cells.** A cell is taken as FoehnCraft takes it: every face is the fan
//! of triangles (face node average, edge), and the cell is the sum of the
//! tetrahedra from one point over those triangles, each with the sign of
//! its orientation ([`TetSoup`]). That sum is the cell whatever its shape:
//! a warped face or a cell that is not convex needs no special case, and
//! two cells that share a face share its triangles, so the cells of a mesh
//! fill the domain without gap or overlap by construction. The point is
//! the centroid here, which keeps the tetrahedra of a flat face away from
//! zero volume.
//!
//! **Two tetrahedra** ([`Clipper`]). The first is clipped by the four face
//! planes of the second (Sutherland and Hodgman 1974, in space). Every
//! side decision is exact and uses input points only. A vertex of the
//! clipped body is a corner of the first tetrahedron, a corner of the
//! second, an edge of the first through a face of the second, or an edge
//! of the second through a face of the first, and it is kept as that
//! combination, not as coordinates. Its side of a further plane is then
//! the sign of one orientation determinant of four input points (the two
//! ends of the edge and the two corners the planes share: the determinant
//! that says how two lines pass each other), or of one step determinant
//! ([`crate::predicates::orient3d_step`]) where two corners on the same
//! side of a face are compared. No constructed point is ever tested, so
//! nothing has to be perturbed, and a vertex that lies exactly on a plane
//! is known to lie on it: faces in one plane, shared edges and shared
//! corners, the rule between two meshes of one domain, give an empty
//! overlap or the right one. Coordinates are computed last, from the input
//! points of each surviving vertex, and enter only the volume and the
//! first moment, which are closed sums over the faces.
//!
//! **Two meshes** ([`overlap`]). Candidates come from a uniform grid of
//! bounding boxes; a box test never drops a pair with a volume in common
//! (ALG-13), since an intersection lies in both boxes.

#![allow(clippy::needless_range_loop)] // parallel per-corner and per-face tables

use std::cmp::Ordering;
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering as Atomic};

use mesh_core::geometry::Vec3;

use crate::predicates::{
    orient3d, orient3d_rounded, orient3d_sized, orient3d_step, orient3d_step_rounded,
    orient3d_value,
};

/// The faces of a positively oriented tetrahedron, wound counterclockwise
/// seen from outside; face k lies opposite corner k.
const LOOP: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];

fn sgn(x: f64) -> i8 {
    if x > 0.0 {
        1
    } else if x < 0.0 {
        -1
    } else {
        0
    }
}

fn ord(o: Ordering) -> i8 {
    match o {
        Ordering::Less => -1,
        Ordering::Equal => 0,
        Ordering::Greater => 1,
    }
}

/// `ids` in rising order and the sign of the permutation that sorts them.
fn sorted<const N: usize>(mut ids: [u32; N]) -> ([u32; N], i8) {
    let mut parity = 1;
    for i in 1..N {
        let mut j = i;
        while j > 0 && ids[j - 1] > ids[j] {
            ids.swap(j - 1, j);
            parity = -parity;
            j -= 1;
        }
    }
    (ids, parity)
}

/// The two of 0..4 that are neither `k` nor `m`, rising.
fn others(k: usize, m: usize) -> (usize, usize) {
    let mut rest = (0..4).filter(|i| *i != k && *i != m);
    (rest.next().unwrap_or(0), rest.next().unwrap_or(0))
}

/// The sign of the permutation (k, m, r, s) of (0, 1, 2, 3).
fn parity(order: [usize; 4]) -> i8 {
    let mut sign = 1;
    for i in 0..4 {
        for j in i + 1..4 {
            if order[i] > order[j] {
                sign = -sign;
            }
        }
    }
    sign
}

/// A rounded orientation determinant above this fraction of the sum of its
/// terms' sizes is taken as it is: it has kept thirteen digits. Below, the
/// determinant is computed exactly.
const ACCURATE: f64 = 1e-3;

/// The orientation tests of one overlap computation. Points have one
/// number across both meshes: the first mesh's, then the second's.
///
/// A determinant whose floating-point value is well beyond its rounding
/// error is taken as it is. The others are computed exactly, once: the
/// table keeps them, since neighbouring tetrahedra ask for the same planes
/// and points again and again.
pub struct Oracle<'a> {
    first: &'a [Vec3],
    second: &'a [Vec3],
    exact: bool,
    orientations: HashMap<[u32; 4], f64>,
    steps: HashMap<[u32; 5], i8>,
    /// Determinants that had to be computed exactly.
    pub exact_evaluations: u64,
}

impl<'a> Oracle<'a> {
    /// With `exact` false every sign is the sign of the floating-point
    /// determinant (the classical method, kept for the benchmark).
    pub fn new(first: &'a [Vec3], second: &'a [Vec3], exact: bool) -> Self {
        Self {
            first,
            second,
            exact,
            orientations: HashMap::new(),
            steps: HashMap::new(),
            exact_evaluations: 0,
        }
    }

    /// Forget the table (between cells, to bound it).
    pub fn forget(&mut self) {
        self.orientations.clear();
        self.steps.clear();
    }

    fn point(&self, id: u32) -> Vec3 {
        let i = id as usize;
        match self.first.get(i) {
            Some(p) => *p,
            None => self.second[i - self.first.len()],
        }
    }

    /// Sign and size of det[b − a, c − a, d − a]. The size places the
    /// vertex where an edge passes a plane, as the ratio of two sizes, so
    /// it must be right also where the edge almost lies in the plane:
    /// there the rounded determinant is noise, the vertex would land
    /// anywhere on the edge, and the next plane would cut a body whose
    /// coordinates disagree with its exact side decisions.
    fn orient(&mut self, ids: [u32; 4]) -> (i8, f64) {
        let [a, b, c, d] = ids.map(|i| self.point(i));
        let (det, terms) = orient3d_sized(a, b, c, d);
        if !self.exact || det.abs() > ACCURATE * terms {
            return (sgn(det), det.abs());
        }
        let (key, parity) = sorted(ids);
        let value = match self.orientations.get(&key) {
            Some(value) => *value,
            None => {
                self.exact_evaluations += 1;
                let [a, b, c, d] = key.map(|i| self.point(i));
                let value = orient3d_value(a, b, c, d);
                self.orientations.insert(key, value);
                value
            }
        };
        (sgn(value) * parity, value.abs())
    }

    /// Sign of det[b − a, c − a, q − p] for the plane a, b, c.
    fn step(&mut self, plane: [u32; 3], p: u32, q: u32) -> i8 {
        let [a, b, c] = plane.map(|i| self.point(i));
        let (det, certain) = orient3d_step_rounded(a, b, c, self.point(p), self.point(q));
        if certain || !self.exact {
            return sgn(det);
        }
        let (plane, mut parity) = sorted(plane);
        let (p, q) = if p <= q {
            (p, q)
        } else {
            parity = -parity;
            (q, p)
        };
        let key = [plane[0], plane[1], plane[2], p, q];
        let sign = match self.steps.get(&key) {
            Some(sign) => *sign,
            None => {
                self.exact_evaluations += 1;
                let [a, b, c] = plane.map(|i| self.point(i));
                let sign = ord(orient3d_step(a, b, c, self.point(p), self.point(q)));
                self.steps.insert(key, sign);
                sign
            }
        };
        sign * parity
    }
}

/// What a vertex of the clipped body is. `A` is the tetrahedron that is
/// clipped, `B` the one whose faces clip.
#[derive(Clone, Copy, Debug)]
enum Kind {
    /// Corner i of A.
    A(usize),
    /// Corner i of B.
    B(usize),
    /// The edge p–q of A through the plane of face k of B.
    EdgeA { p: usize, q: usize, k: usize },
    /// The edge p–q of B through the plane of face f of A.
    EdgeB { p: usize, q: usize, f: usize },
    /// Coordinates only (the floating-point method).
    Free,
}

/// The intersection of two tetrahedra.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Piece {
    /// No volume in common.
    Empty,
    /// The volume in common and its first moment about the origin given
    /// to [`Clipper::clip`].
    Solid { volume: f64, moment: Vec3 },
    /// The clipped faces did not form a closed body. With exact signs this
    /// does not happen; with floating-point signs it can.
    Inconsistent,
}

enum Step {
    Empty,
    Cut,
    Bad,
}

/// The sides of the corners of both tetrahedra: `sa[i][m]` is the side of
/// corner i of A relative to face m of B (1 inside, 0 on its plane), `da`
/// the size of its determinant; `sb`, `db` the same for B against A.
struct Sides {
    a: [u32; 4],
    b: [u32; 4],
    sa: [[i8; 4]; 4],
    da: [[f64; 4]; 4],
    sb: [[i8; 4]; 4],
    db: [[f64; 4]; 4],
}

/// Clips one tetrahedron by another; keeps its buffers between calls.
#[derive(Default)]
pub struct Clipper {
    kind: Vec<Kind>,
    /// The planes a vertex lies on: bits 0–3 the faces of A, 4–7 of B.
    mask: Vec<u8>,
    position: Vec<Vec3>,
    sign: Vec<i8>,
    size: Vec<f64>,
    /// The face of the body on each of the eight planes.
    loops: [Vec<u8>; 8],
    live: Vec<u8>,
    work: Vec<u8>,
    cuts: Vec<(u8, u8, u8)>,
    cap: Vec<(u8, u8)>,
    /// Positions are kept relative to this point (see [`Clipper::clip`]).
    origin: Vec3,
}

impl Clipper {
    /// The intersection of the positively oriented tetrahedra `a` and `b`
    /// (point numbers of `oracle`). Coordinates are taken relative to
    /// `origin`, a point near both: a clipped vertex is then rounded at
    /// the size of the cell and not at its distance from zero, which is
    /// what the closure of small cells far from zero needs. The moment is
    /// about `origin`.
    pub fn clip(&mut self, oracle: &mut Oracle, a: [u32; 4], b: [u32; 4], origin: Vec3) -> Piece {
        // a tetrahedron wholly on the outer side of a face of the other
        // has no volume in common with it
        let mut t = Sides {
            a,
            b,
            sa: [[0; 4]; 4],
            da: [[0.0; 4]; 4],
            sb: [[0; 4]; 4],
            db: [[0.0; 4]; 4],
        };
        for m in 0..4 {
            let l = LOOP[m];
            let mut inside = false;
            for i in 0..4 {
                let (s, d) = oracle.orient([b[l[0]], b[l[1]], b[l[2]], a[i]]);
                t.sa[i][m] = -s;
                t.da[i][m] = d;
                inside |= s < 0;
            }
            if !inside {
                return Piece::Empty;
            }
        }
        for f in 0..4 {
            let l = LOOP[f];
            let mut inside = false;
            for i in 0..4 {
                let (s, d) = oracle.orient([a[l[0]], a[l[1]], a[l[2]], b[i]]);
                t.sb[i][f] = -s;
                t.db[i][f] = d;
                inside |= s < 0;
            }
            if !inside {
                return Piece::Empty;
            }
        }

        self.kind.clear();
        self.mask.clear();
        self.position.clear();
        for i in 0..4 {
            self.kind
                .push(if oracle.exact { Kind::A(i) } else { Kind::Free });
            self.mask.push(0x0F ^ (1 << i));
            self.position.push(oracle.point(a[i]) - origin);
        }
        for (f, face) in self.loops.iter_mut().enumerate() {
            face.clear();
            if f < 4 {
                face.extend(LOOP[f].iter().map(|&i| i as u8));
            }
        }
        self.origin = origin;
        for m in 0..4 {
            match self.clip_plane(oracle, m, &t) {
                Step::Empty => return Piece::Empty,
                Step::Bad => return Piece::Inconsistent,
                Step::Cut => {}
            }
        }
        self.measure(oracle, &t, origin)
    }

    /// The side of vertex `v` relative to face `m` of B.
    fn side(&mut self, oracle: &mut Oracle, v: usize, m: usize, t: &Sides) -> i8 {
        match self.kind[v] {
            Kind::A(i) => t.sa[i][m],
            // a corner of B lies on every face of B but the opposite one
            Kind::B(i) => i8::from(i == m),
            Kind::EdgeA { p, q, k } => {
                // the planes k and m of B meet in the line of the corners
                // r and s; the edge passes that line on the side the
                // orientation of the four points gives
                let (r, s) = others(k, m);
                let (pass, _) = oracle.orient([t.a[p], t.a[q], t.b[r], t.b[s]]);
                parity([k, m, r, s]) * pass * t.sa[p][k]
            }
            Kind::EdgeB { p, q, f } => {
                // face m of B holds one end of the edge; the vertex is
                // inside when it lies from that end towards the other
                let (near, far) = if m == p {
                    (q, p)
                } else if m == q {
                    (p, q)
                } else {
                    return 0;
                };
                let (sn, sf) = (t.sb[near][f], t.sb[far][f]);
                if sn == 0 {
                    return 0;
                }
                let l = LOOP[f];
                let grows = if sn != sf {
                    sn
                } else {
                    -oracle.step([t.a[l[0]], t.a[l[1]], t.a[l[2]]], t.b[far], t.b[near])
                };
                sn * grows
            }
            Kind::Free => {
                let l = LOOP[m];
                let (o, u, w) = (
                    oracle.point(t.b[l[0]]) - self.origin,
                    oracle.point(t.b[l[1]]) - self.origin,
                    oracle.point(t.b[l[2]]) - self.origin,
                );
                let value = -(u - o).cross(w - o).dot(self.position[v] - o);
                self.size[v] = value.abs();
                sgn(value)
            }
        }
    }

    /// The vertex where the edge u–w of the body passes face `m` of B.
    fn cut(&mut self, exact: bool, u: u8, w: u8, m: usize) -> Option<u8> {
        if let Some(c) = self
            .cuts
            .iter()
            .find(|c| (c.0 == u && c.1 == w) || (c.0 == w && c.1 == u))
        {
            return Some(c.2);
        }
        let (iu, iw) = (u as usize, w as usize);
        let common = self.mask[iu] & self.mask[iw];
        let on_m = 1u8 << (4 + m);
        let (kind, mask, position) = if !exact {
            let (du, dw) = (self.size[iu], self.size[iw]);
            let s = if du + dw > 0.0 { du / (du + dw) } else { 0.5 };
            let (pu, pw) = (self.position[iu], self.position[iw]);
            (Kind::Free, 0, pu + (pw - pu) * s)
        } else {
            let (on_a, on_b) = (common & 0x0F, common >> 4);
            if on_a.count_ones() == 2 {
                // an edge of A: its ends are the corners off both faces
                let mut ends = (0..4).filter(|i| on_a & (1 << i) == 0);
                let (p, q) = (ends.next()?, ends.next()?);
                (Kind::EdgeA { p, q, k: m }, common | on_m, Vec3::ZERO)
            } else if on_b.count_ones() >= 2 {
                // an edge of B through a third face of B: a corner of B
                let k1 = on_b.trailing_zeros() as usize;
                let k2 = (on_b & (on_b - 1)).trailing_zeros() as usize;
                let i = (0..4).find(|i| *i != k1 && *i != k2 && *i != m)?;
                (Kind::B(i), common | ((0x0F ^ (1 << i)) << 4), Vec3::ZERO)
            } else if on_a.count_ones() == 1 && on_b.count_ones() == 1 {
                // the line of a face of A and a face of B, through face m:
                // the edge of B on both of its faces, through the face of A
                let f = on_a.trailing_zeros() as usize;
                let (p, q) = others(on_b.trailing_zeros() as usize, m);
                (Kind::EdgeB { p, q, f }, common | on_m, Vec3::ZERO)
            } else {
                return None;
            }
        };
        let id = u8::try_from(self.kind.len()).ok()?;
        self.kind.push(kind);
        self.mask.push(mask);
        self.position.push(position);
        self.cuts.push((u, w, id));
        Some(id)
    }

    /// Clip the body by face `m` of B.
    fn clip_plane(&mut self, oracle: &mut Oracle, m: usize, t: &Sides) -> Step {
        let n = self.kind.len();
        self.sign.clear();
        self.sign.resize(n, 2);
        self.size.clear();
        self.size.resize(n, 0.0);
        self.live.clear();
        for face in &self.loops {
            for &v in face {
                if self.sign[v as usize] == 2 {
                    self.sign[v as usize] = 0;
                    self.live.push(v);
                }
            }
        }
        let (mut inside, mut outside) = (false, false);
        for k in 0..self.live.len() {
            let v = self.live[k] as usize;
            let s = self.side(oracle, v, m, t);
            self.sign[v] = s;
            if s == 0 {
                self.mask[v] |= 1 << (4 + m);
            }
            inside |= s > 0;
            outside |= s < 0;
        }
        if !inside {
            return Step::Empty;
        }
        if !outside {
            return Step::Cut;
        }
        self.cuts.clear();
        self.cap.clear();
        for f in 0..8 {
            if !self.loops[f].iter().any(|&v| self.sign[v as usize] < 0) {
                continue;
            }
            let mut face = std::mem::take(&mut self.loops[f]);
            self.work.clear();
            let (mut exit, mut entry) = (None, None);
            let mut bad = false;
            for i in 0..face.len() {
                let (u, w) = (face[i], face[(i + 1) % face.len()]);
                let (su, sw) = (self.sign[u as usize], self.sign[w as usize]);
                if su >= 0 {
                    self.work.push(u);
                }
                let mut crossing = None;
                if su * sw < 0 {
                    match self.cut(oracle.exact, u, w, m) {
                        Some(c) => {
                            self.work.push(c);
                            crossing = Some(c);
                        }
                        None => bad = true,
                    }
                }
                if su >= 0 && sw < 0 {
                    bad |= exit.replace(crossing.unwrap_or(u)).is_some();
                }
                if su < 0 && sw >= 0 {
                    bad |= entry.replace(crossing.unwrap_or(w)).is_some();
                }
            }
            face.clear();
            if self.work.len() >= 3 {
                face.extend_from_slice(&self.work);
            }
            self.loops[f] = face;
            match (exit, entry) {
                // the kept part runs exit → entry along the plane, so the
                // new face runs entry → exit
                (Some(e), Some(n)) if !bad => {
                    if e != n {
                        self.cap.push((n, e));
                    }
                }
                (None, None) if !bad => {}
                _ => return Step::Bad,
            }
        }
        // the new face on the plane: the chain of those edges
        if self.cap.len() < 3 || !self.loops[4 + m].is_empty() {
            return Step::Bad;
        }
        let start = self.cap[0].0;
        let mut at = start;
        for _ in 0..self.cap.len() {
            if self.loops[4 + m].contains(&at) {
                return Step::Bad;
            }
            self.loops[4 + m].push(at);
            match self.cap.iter().find(|e| e.0 == at) {
                Some(e) => at = e.1,
                None => return Step::Bad,
            }
        }
        if at == start { Step::Cut } else { Step::Bad }
    }

    /// Volume and first moment of the body: the tetrahedra from one vertex
    /// over the triangles of every face.
    fn measure(&mut self, oracle: &Oracle, t: &Sides, origin: Vec3) -> Piece {
        let share = |near: f64, far: f64| {
            if near + far > 0.0 {
                near / (near + far)
            } else {
                0.5
            }
        };
        let mut first = None;
        for face in &self.loops {
            for &v in face {
                let v = v as usize;
                first.get_or_insert(v);
                let local = |id: u32| oracle.point(id) - origin;
                self.position[v] = match self.kind[v] {
                    Kind::A(i) => local(t.a[i]),
                    Kind::B(i) => local(t.b[i]),
                    Kind::EdgeA { p, q, k } => {
                        let (x, y) = (local(t.a[p]), local(t.a[q]));
                        x + (y - x) * share(t.da[p][k], t.da[q][k])
                    }
                    Kind::EdgeB { p, q, f } => {
                        let (x, y) = (local(t.b[p]), local(t.b[q]));
                        x + (y - x) * share(t.db[p][f], t.db[q][f])
                    }
                    Kind::Free => self.position[v],
                };
            }
        }
        let Some(first) = first else {
            return Piece::Empty;
        };
        let base = self.position[first];
        let (mut six, mut moment) = (0.0, Vec3::ZERO);
        for face in &self.loops {
            let Some((&v0, rest)) = face.split_first() else {
                continue;
            };
            let p0 = self.position[v0 as usize] - base;
            for pair in rest.windows(2) {
                let (p1, p2) = (
                    self.position[pair[0] as usize] - base,
                    self.position[pair[1] as usize] - base,
                );
                let t6 = p0.dot(p1.cross(p2));
                six += t6;
                moment = moment + (p0 + p1 + p2) * (t6 / 4.0);
            }
        }
        if six.is_nan() || six <= 0.0 {
            return Piece::Empty;
        }
        let volume = six / 6.0;
        Piece::Solid {
            volume,
            moment: moment * (1.0 / 6.0) + base * volume,
        }
    }
}

/// The cells of a polyhedral mesh as signed tetrahedra (see the module
/// text).
#[derive(Clone, Debug)]
pub struct TetSoup {
    /// The points of the mesh, then one point per face (its node average),
    /// then one per cell (its centroid).
    points: Vec<Vec3>,
    /// Positively oriented tetrahedra.
    tets: Vec<[u32; 4]>,
    /// +1, or −1 for a tetrahedron that is taken off its cell.
    signs: Vec<i8>,
    /// Cell c owns the tetrahedra `start[c]..start[c + 1]`.
    start: Vec<usize>,
    volumes: Vec<f64>,
    boxes: Vec<Box3>,
    /// Tetrahedra of exactly zero volume, left out.
    pub flat: usize,
    /// Tetrahedra with the sign −1: the cell is not star-shaped about its
    /// centroid there.
    pub reversed: usize,
}

/// A bounding box: the low corner, then the high one.
type Box3 = [f64; 6];

fn empty_box() -> Box3 {
    [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ]
}

fn grow(b: &mut Box3, p: Vec3) {
    for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
        b[k] = b[k].min(x);
        b[k + 3] = b[k + 3].max(x);
    }
}

fn touch(a: &Box3, b: &Box3) -> bool {
    (0..3).all(|k| a[k] <= b[k + 3] && b[k] <= a[k + 3])
}

impl TetSoup {
    /// `rings[f]` is face f as a ring of points; `cells[c]` lists the faces
    /// of cell c with `true` where the ring is wound outward from it.
    pub fn new(
        points: &[Vec3],
        rings: &[&[usize]],
        cells: &[Vec<(usize, bool)>],
    ) -> Result<Self, String> {
        let total = points.len() + rings.len() + cells.len();
        if u32::try_from(total).is_err() {
            return Err("the mesh has more than 2^32 points, faces and cells".into());
        }
        let mut all = Vec::with_capacity(total);
        all.extend_from_slice(points);
        for ring in rings {
            let mut sum = Vec3::ZERO;
            for &v in *ring {
                sum = sum + *points.get(v).ok_or("a face names an unknown point")?;
            }
            all.push(sum * (1.0 / ring.len() as f64));
        }
        let centre = |f: usize| points.len() + f;
        let mut soup = Self {
            points: Vec::new(),
            tets: Vec::new(),
            signs: Vec::new(),
            start: vec![0],
            volumes: Vec::with_capacity(cells.len()),
            boxes: Vec::with_capacity(cells.len()),
            flat: 0,
            reversed: 0,
        };
        for (c, faces) in cells.iter().enumerate() {
            // the centroid, from the tetrahedra about the first point
            let first = faces
                .first()
                .and_then(|(f, _)| rings.get(*f)?.first())
                .ok_or_else(|| format!("cell {c} has no face"))?;
            let base = points[*first];
            let (mut six, mut moment) = (0.0, Vec3::ZERO);
            let mut bounds = empty_box();
            for &(f, out) in faces {
                let ring = rings.get(f).ok_or("a cell names an unknown face")?;
                let s = if out { 1.0 } else { -1.0 };
                let m = all[centre(f)] - base;
                for (k, &a) in ring.iter().enumerate() {
                    let b = ring[(k + 1) % ring.len()];
                    let (pa, pb) = (points[a] - base, points[b] - base);
                    let t6 = s * m.dot(pa.cross(pb));
                    six += t6;
                    moment = moment + (m + pa + pb) * (t6 / 4.0);
                    grow(&mut bounds, points[a]);
                }
            }
            if !(six.is_finite() && six > 0.0) {
                return Err(format!("cell {c} has the volume {:e}", six / 6.0));
            }
            let centroid = base + moment * (1.0 / six);
            let o = all.len();
            all.push(centroid);
            grow(&mut bounds, centroid);
            let mut volume = 0.0;
            for &(f, out) in faces {
                let ring = rings[f];
                for (k, &a) in ring.iter().enumerate() {
                    let b = ring[(k + 1) % ring.len()];
                    let (a, b) = if out { (a, b) } else { (b, a) };
                    let mut tet = [o, centre(f), a, b];
                    let [p0, p1, p2, p3] = tet.map(|i| all[i]);
                    let sign = ord(orient3d(p0, p1, p2, p3));
                    if sign == 0 {
                        soup.flat += 1;
                        continue;
                    }
                    if sign < 0 {
                        tet.swap(2, 3);
                        soup.reversed += 1;
                    }
                    volume += f64::from(sign) * orient3d_rounded(p0, p1, p2, p3).0.abs() / 6.0;
                    soup.tets.push(tet.map(|i| i as u32));
                    soup.signs.push(sign);
                }
            }
            soup.start.push(soup.tets.len());
            soup.volumes.push(volume);
            soup.boxes.push(bounds);
        }
        soup.points = all;
        Ok(soup)
    }

    pub fn cell_count(&self) -> usize {
        self.volumes.len()
    }

    /// The volume of cell `c`, from its tetrahedra.
    pub fn volume(&self, c: usize) -> f64 {
        self.volumes[c]
    }

    /// The centroid of cell `c`: the point its tetrahedra start from.
    pub fn centroid(&self, c: usize) -> Vec3 {
        self.points[self.points.len() - self.volumes.len() + c]
    }

    /// The tetrahedra of all cells.
    pub fn tet_count(&self) -> usize {
        self.tets.len()
    }

    fn tet_box(&self, t: usize) -> Box3 {
        let mut b = empty_box();
        for &p in &self.tets[t] {
            grow(&mut b, self.points[p as usize]);
        }
        b
    }
}

/// How [`overlap`] works.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Exact side decisions (the method); `false` is the floating-point
    /// method of the benchmark.
    pub exact: bool,
    /// Threads; 0 takes what the machine offers.
    pub threads: usize,
    /// A pair is left out when its overlap is at most this fraction of the
    /// smaller of its two cells in size: what cells that only touch leave
    /// in rounding. What is left out is missing in the closure, so this
    /// stays at the size of the rounding itself; the slivers between two
    /// meshes whose wall points differ in the last bits are larger and are
    /// kept. A larger negative overlap is kept too: a tangled cell (two
    /// triangles of its shell pass through each other, as in a mesh that
    /// moved) counts a sliver of space negatively where a neighbour counts
    /// it twice, and only the signed pairs hand that over exactly.
    pub drop: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            exact: true,
            threads: 0,
            drop: 1e-15,
        }
    }
}

/// What [`overlap`] did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Stats {
    /// Pairs of cells whose boxes touch.
    pub cell_pairs: u64,
    /// Pairs of tetrahedra that were clipped.
    pub tet_pairs: u64,
    /// Of those, the ones with a volume in common.
    pub pieces: u64,
    /// Determinants that had to be computed exactly.
    pub exact_evaluations: u64,
    /// Clips that did not give a closed body (never with exact signs).
    pub inconsistent: u64,
    /// Pairs left out as rounding, and the largest of their volumes
    /// relative to the smaller cell.
    pub dropped_pairs: u64,
    pub largest_dropped: f64,
    /// Threads that stopped before their rows were done (a fault of the
    /// program): their rows are missing, and the caller must refuse the
    /// result.
    pub threads_lost: u64,
}

impl Stats {
    fn add(&mut self, o: &Stats) {
        self.cell_pairs += o.cell_pairs;
        self.tet_pairs += o.tet_pairs;
        self.pieces += o.pieces;
        self.exact_evaluations += o.exact_evaluations;
        self.inconsistent += o.inconsistent;
        self.dropped_pairs += o.dropped_pairs;
        self.largest_dropped = self.largest_dropped.max(o.largest_dropped);
    }
}

/// The overlap of one cell with a cell of the other mesh.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pair {
    /// The cell of the other mesh.
    pub cell: usize,
    pub volume: f64,
    pub centroid: Vec3,
}

/// A uniform grid of the boxes of the cells of a mesh.
struct Grid {
    low: [f64; 3],
    scale: [f64; 3],
    n: [usize; 3],
    start: Vec<usize>,
    items: Vec<u32>,
}

impl Grid {
    fn new(boxes: &[Box3], active: &[bool]) -> Self {
        let mut all = empty_box();
        let mut count = 0usize;
        for (b, _) in boxes.iter().zip(active).filter(|(_, a)| **a) {
            for k in 0..3 {
                all[k] = all[k].min(b[k]);
                all[k + 3] = all[k + 3].max(b[k + 3]);
            }
            count += 1;
        }
        let extent: [f64; 3] = std::array::from_fn(|k| (all[k + 3] - all[k]).max(0.0));
        let longest = extent.iter().copied().fold(0.0, f64::max);
        // about one cell per bin, as cubes
        let volume: f64 = extent.iter().map(|e| e.max(longest * 1e-6)).product();
        let h = (volume / count.max(1) as f64).cbrt();
        let mut n = [1usize; 3];
        let mut scale = [0.0; 3];
        for k in 0..3 {
            if count > 0 && h > 0.0 && extent[k] > 0.0 {
                n[k] = ((extent[k] / h).ceil() as usize).clamp(1, 512);
                scale[k] = n[k] as f64 / extent[k];
            }
        }
        let mut grid = Self {
            low: [all[0], all[1], all[2]],
            scale,
            n,
            start: vec![0; n[0] * n[1] * n[2] + 1],
            items: Vec::new(),
        };
        // two passes: count, then fill
        let mut fill = vec![0usize; grid.start.len()];
        for (b, _) in boxes.iter().zip(active).filter(|(_, a)| **a) {
            grid.bins(b, |bin| fill[bin + 1] += 1);
        }
        for i in 1..fill.len() {
            fill[i] += fill[i - 1];
        }
        grid.start.clone_from(&fill);
        let mut items = vec![0u32; fill[fill.len() - 1]];
        for (c, (b, _)) in boxes
            .iter()
            .zip(active)
            .enumerate()
            .filter(|(_, (_, a))| **a)
        {
            grid.bins(b, |bin| {
                items[fill[bin]] = c as u32;
                fill[bin] += 1;
            });
        }
        grid.items = items;
        grid
    }

    /// The bin of a coordinate along axis k; a coordinate outside the grid
    /// goes to the nearest bin, and the bin never falls as the coordinate
    /// rises, so two boxes that touch share a bin.
    fn bin(&self, k: usize, x: f64) -> usize {
        let i = ((x - self.low[k]) * self.scale[k]).floor();
        if i > 0.0 {
            (i as usize).min(self.n[k] - 1)
        } else {
            0
        }
    }

    /// Call `visit` with every bin the box reaches.
    fn bins(&self, b: &Box3, mut visit: impl FnMut(usize)) {
        let lo: [usize; 3] = std::array::from_fn(|k| self.bin(k, b[k]));
        let hi: [usize; 3] = std::array::from_fn(|k| self.bin(k, b[k + 3]));
        for z in lo[2]..=hi[2] {
            for y in lo[1]..=hi[1] {
                for x in lo[0]..=hi[0] {
                    visit(x + self.n[0] * (y + self.n[1] * z));
                }
            }
        }
    }
}

/// The overlaps of the cells `rows` of `new` with the cells of `old`: per
/// row its pairs, by rising old cell. Cells of `old` that are not `active`
/// are left out (the ones known to equal a new cell). The two meshes must
/// fill the same domain for the result to close; that is measured by the
/// caller, not assumed here.
pub fn overlap(
    new: &TetSoup,
    old: &TetSoup,
    rows: &[usize],
    active: &[bool],
    options: Options,
) -> (Vec<Vec<Pair>>, Stats) {
    let grid = Grid::new(&old.boxes, active);
    let threads = match options.threads {
        0 => std::thread::available_parallelism().map_or(1, usize::from),
        n => n,
    }
    .min(rows.len().max(1));
    let next = AtomicUsize::new(0);
    const CHUNK: usize = 32;
    let work = || -> Part {
        let mut done: Vec<(usize, Vec<Pair>)> = Vec::new();
        let mut stats = Stats::default();
        let mut state = Worker::new(new, old, options.exact);
        loop {
            let from = next.fetch_add(CHUNK, Atomic::Relaxed);
            if from >= rows.len() {
                break;
            }
            for r in from..(from + CHUNK).min(rows.len()) {
                done.push((r, state.row(rows[r], &grid, options.drop, &mut stats)));
            }
        }
        stats.exact_evaluations = state.oracle.exact_evaluations;
        (done, stats)
    };
    let parts: Vec<Option<Part>> = if threads <= 1 {
        vec![Some(work())]
    } else {
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
            handles.into_iter().map(|h| h.join().ok()).collect()
        })
    };
    let mut result: Vec<Vec<Pair>> = (0..rows.len()).map(|_| Vec::new()).collect();
    let mut stats = Stats {
        threads_lost: parts.iter().filter(|p| p.is_none()).count() as u64,
        ..Stats::default()
    };
    let parts = parts.into_iter().flatten();
    for (done, part) in parts {
        stats.add(&part);
        for (r, pairs) in done {
            result[r] = pairs;
        }
    }
    (result, stats)
}

/// What one thread of [`overlap`] hands back: its rows by their place in
/// `rows`, and its counts.
type Part = (Vec<(usize, Vec<Pair>)>, Stats);

/// The buffers of one thread of [`overlap`].
struct Worker<'a> {
    new: &'a TetSoup,
    old: &'a TetSoup,
    oracle: Oracle<'a>,
    clipper: Clipper,
    offset: u32,
    seen: Vec<u32>,
    stamp: u32,
    candidates: Vec<u32>,
    new_boxes: Vec<Box3>,
    old_boxes: Vec<Box3>,
}

impl<'a> Worker<'a> {
    fn new(new: &'a TetSoup, old: &'a TetSoup, exact: bool) -> Self {
        Self {
            new,
            old,
            oracle: Oracle::new(&new.points, &old.points, exact),
            clipper: Clipper::default(),
            offset: new.points.len() as u32,
            seen: vec![0; old.cell_count()],
            stamp: 0,
            candidates: Vec::new(),
            new_boxes: Vec::new(),
            old_boxes: Vec::new(),
        }
    }

    /// The pairs of the new cell `j`.
    fn row(&mut self, j: usize, grid: &Grid, drop: f64, stats: &mut Stats) -> Vec<Pair> {
        let (new, old) = (self.new, self.old);
        self.oracle.forget();
        self.stamp += 1;
        self.candidates.clear();
        let bounds = new.boxes[j];
        grid.bins(&bounds, |bin| {
            for &i in &grid.items[grid.start[bin]..grid.start[bin + 1]] {
                if self.seen[i as usize] != self.stamp {
                    self.seen[i as usize] = self.stamp;
                    if touch(&bounds, &old.boxes[i as usize]) {
                        self.candidates.push(i);
                    }
                }
            }
        });
        self.candidates.sort_unstable();
        let tets = new.start[j]..new.start[j + 1];
        self.new_boxes.clear();
        self.new_boxes.extend(tets.clone().map(|t| new.tet_box(t)));
        // moments about the centre of the new cell: its last point
        let origin = new.points[new.tets.get(tets.start).map_or(0, |t| t[0] as usize)];
        let mut pairs = Vec::new();
        for c in 0..self.candidates.len() {
            let i = self.candidates[c] as usize;
            stats.cell_pairs += 1;
            let old_tets = old.start[i]..old.start[i + 1];
            self.old_boxes.clear();
            self.old_boxes
                .extend(old_tets.clone().map(|t| old.tet_box(t)));
            let (mut volume, mut moment) = (0.0, Vec3::ZERO);
            let mut signed = false;
            for (ta, box_a) in tets.clone().zip(&self.new_boxes) {
                if !touch(box_a, &old.boxes[i]) {
                    continue;
                }
                for (tb, box_b) in old_tets.clone().zip(&self.old_boxes) {
                    if !touch(box_a, box_b) {
                        continue;
                    }
                    stats.tet_pairs += 1;
                    let b = old.tets[tb].map(|p| p + self.offset);
                    match self.clipper.clip(&mut self.oracle, new.tets[ta], b, origin) {
                        Piece::Solid {
                            volume: v,
                            moment: m,
                        } => {
                            let s = f64::from(new.signs[ta] * old.signs[tb]);
                            signed |= s < 0.0;
                            volume += s * v;
                            moment = moment + m * s;
                            stats.pieces += 1;
                        }
                        Piece::Inconsistent => stats.inconsistent += 1,
                        Piece::Empty => {}
                    }
                }
            }
            let smaller = new.volumes[j].min(old.volumes[i]);
            // a negative pair is no rounding when it is larger: a cell
            // whose shell passes through itself counts a sliver of space
            // negatively, and its neighbour counts it twice
            if volume != 0.0 && volume.abs() > drop * smaller {
                // the centroid of an overlap lies in the boxes of both
                // cells; the rounding of a sliver can put it outside.
                // With a piece taken off (a tetrahedron of a tangled
                // cell turned over) the pieces have both signs, and the
                // centroid of their sum lies anywhere: clamped, it would
                // move the moment the pair hands over
                let c = origin + moment * (1.0 / volume);
                let (a, b) = (&bounds, &old.boxes[i]);
                let within = |x: f64, k: usize| {
                    let (low, high) = (a[k].max(b[k]), a[k + 3].min(b[k + 3]));
                    if low <= high && !signed {
                        x.clamp(low, high)
                    } else {
                        x
                    }
                };
                pairs.push(Pair {
                    cell: i,
                    volume,
                    centroid: Vec3::new(within(c.x, 0), within(c.y, 1), within(c.z, 2)),
                });
            } else if volume != 0.0 {
                stats.dropped_pairs += 1;
                stats.largest_dropped = stats.largest_dropped.max(volume.abs() / smaller);
            }
        }
        pairs
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    /// Pseudo-random numbers in 0..1, the same on every machine.
    struct Random(u64);

    impl Random {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// `tet` with a positive orientation, or `None` when it is flat.
    fn positive(points: &[Vec3], mut tet: [u32; 4]) -> Option<[u32; 4]> {
        let [a, b, c, d] = tet.map(|i| points[i as usize]);
        match orient3d(a, b, c, d) {
            Ordering::Equal => None,
            Ordering::Less => {
                tet.swap(2, 3);
                Some(tet)
            }
            Ordering::Greater => Some(tet),
        }
    }

    fn volume(points: &[Vec3], tet: [u32; 4]) -> f64 {
        let [a, b, c, d] = tet.map(|i| points[i as usize]);
        (b - a).dot((c - a).cross(d - a)) / 6.0
    }

    /// Volume and first moment about zero of the overlap of two
    /// tetrahedra of one point list.
    fn common(points: &[Vec3], a: [u32; 4], b: [u32; 4], exact: bool) -> (f64, Vec3) {
        let mut oracle = Oracle::new(points, &[], exact);
        match Clipper::default().clip(&mut oracle, a, b, Vec3::ZERO) {
            Piece::Solid { volume, moment } => (volume, moment),
            Piece::Empty => (0.0, Vec3::ZERO),
            Piece::Inconsistent => panic!("an open body from {a:?} and {b:?}"),
        }
    }

    /// Keep rule (SW-18). Invariant (MOT-14): the overlap of two
    /// tetrahedra has the volume and the centroid of the closed form: a
    /// tetrahedron with itself and inside a larger one, a corner cut off
    /// by a shifted copy, two that share a face from both sides (nothing)
    /// and two that only touch in an edge or a corner (nothing). A wrong
    /// sign of a clipped vertex, a new face wound the wrong way or a
    /// vertex on a plane taken as outside breaks one of them.
    #[test]
    fn two_tetrahedra_overlap_as_in_closed_form() {
        let points = [
            v(0., 0., 0.),
            v(1., 0., 0.),
            v(0., 1., 0.),
            v(0., 0., 1.),
            // the corner tetrahedron moved by a quarter along x
            v(0.25, 0., 0.),
            v(1.25, 0., 0.),
            v(0.25, 1., 0.),
            v(0.25, 0., 1.),
            // a large one around the first
            v(-1., -1., -1.),
            v(4., -1., -1.),
            v(-1., 4., -1.),
            v(-1., -1., 4.),
            // the mirror image of the first in the plane z = 0
            v(0., 0., -1.),
            // beyond the edge 1–2, and beyond corner 3
            v(1., 1., 0.),
            v(1., 1., 1.),
            v(0., 0., 2.),
            v(1., 0., 2.),
            v(0., 1., 2.),
        ];
        let unit = [0, 1, 2, 3];
        for exact in [true, false] {
            let (volume, moment) = common(&points, unit, unit, exact);
            assert!((volume - 1.0 / 6.0).abs() < 1e-15, "{volume}");
            assert!((moment * (1.0 / volume) - v(0.25, 0.25, 0.25)).length() < 1e-15);

            let (volume, _) = common(&points, unit, [8, 9, 10, 11], exact);
            assert!((volume - 1.0 / 6.0).abs() < 1e-15, "{volume}");
            let (volume, _) = common(&points, [8, 9, 10, 11], unit, exact);
            assert!((volume - 1.0 / 6.0).abs() < 1e-15, "{volume}");

            // x >= 1/4 of the corner tetrahedron: its copy with edge 3/4
            for (a, b) in [(unit, [4, 5, 6, 7]), ([4, 5, 6, 7], unit)] {
                let (volume, moment) = common(&points, a, b, exact);
                let want = 0.75f64.powi(3) / 6.0;
                assert!((volume - want).abs() < 1e-15, "{volume}");
                let centroid = moment * (1.0 / volume);
                let at = v(0.25 + 0.75 / 4.0, 0.75 / 4.0, 0.75 / 4.0);
                assert!((centroid - at).length() < 1e-15, "{centroid:?}");
            }

            // a shared face, an edge, a corner
            let mirror = positive(&points, [0, 1, 2, 12]).unwrap();
            let at_edge = positive(&points, [1, 2, 13, 14]).unwrap();
            let at_corner = positive(&points, [3, 15, 16, 17]).unwrap();
            for other in [mirror, at_edge, at_corner] {
                assert_eq!(common(&points, unit, other, exact).0, 0.0, "{other:?}");
                assert_eq!(common(&points, other, unit, exact).0, 0.0, "{other:?}");
            }
        }
    }

    /// The six tetrahedra of every unit cube of an n³ lattice along the
    /// diagonal from its low corner to its high one, with the axes in the
    /// order `axes`.
    fn kuhn(n: usize, axes: [usize; 3], points: &[Vec3], first: u32) -> Vec<[u32; 4]> {
        let id = |c: [usize; 3]| first + (c[0] + (n + 1) * (c[1] + (n + 1) * c[2])) as u32;
        let mut tets = Vec::new();
        for cube in 0..n * n * n {
            let low = [cube % n, cube / n % n, cube / (n * n)];
            for order in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                let mut corner = low;
                let mut tet = [id(corner); 4];
                for (k, step) in order.into_iter().enumerate() {
                    corner[axes[step]] += 1;
                    tet[k + 1] = id(corner);
                }
                tets.extend(positive(points, tet));
            }
        }
        tets
    }

    fn lattice(n: usize, shift: Vec3, mirror_x: bool) -> Vec<Vec3> {
        let mut points = Vec::new();
        for k in 0..=n {
            for j in 0..=n {
                for i in 0..=n {
                    let x = if mirror_x { (n - i) as f64 } else { i as f64 };
                    points.push(v(x, j as f64, k as f64) + shift);
                }
            }
        }
        points
    }

    /// Keep rule (SW-18). Invariant (MOT-14): two sets of tetrahedra that
    /// each fill the same cube hand each other over completely: the
    /// overlaps of a tetrahedron with all of the other set add up to its
    /// volume, to round-off, although nearly every pair shares a plane, an
    /// edge or a corner (lattices with diagonals that run the other way,
    /// and one moved by half a cell so that edges cross edges). A vertex
    /// on a plane counted on the wrong side, or a clipped face lost when a
    /// plane passes through an edge, leaves a hole here; random
    /// tetrahedra would never meet these cases.
    #[test]
    fn tetrahedra_that_share_planes_hand_over_completely() {
        let n = 2;
        let count = ((n + 1) * (n + 1) * (n + 1)) as u32;
        let mut points = lattice(n, Vec3::ZERO, false);
        points.extend(lattice(n, Vec3::ZERO, true));
        // twice as fine and moved by half a cell: it covers the cube too
        points.extend(lattice(2 * n + 1, v(-0.5, -0.5, -0.5), false));
        let first = kuhn(n, [0, 1, 2], &points, 0);
        let mirrored = kuhn(n, [2, 0, 1], &points, count);
        let shifted = kuhn(2 * n + 1, [1, 2, 0], &points, 2 * count);
        assert_eq!((first.len(), mirrored.len()), (48, 48));
        let inside = |t: &[u32; 4]| {
            t.iter().all(|&p| {
                let q = points[p as usize];
                [q.x, q.y, q.z].iter().all(|x| (0.0..=n as f64).contains(x))
            })
        };
        for (set, other, whole) in [
            (&first, &mirrored, true),
            (&mirrored, &first, true),
            (&first, &shifted, true),
            // the moved lattice reaches beyond the cube: only its inner
            // tetrahedra are covered
            (&shifted, &first, false),
        ] {
            for a in set.iter().filter(|a| whole || inside(a)) {
                let mut sum = 0.0;
                let mut moment = Vec3::ZERO;
                for b in other.iter() {
                    let (volume, m) = common(&points, *a, *b, true);
                    sum += volume;
                    moment = moment + m;
                }
                let want = volume(&points, *a);
                assert!((sum - want).abs() < 1e-14 * want, "{a:?}: {sum} of {want}");
                let centre = a
                    .iter()
                    .fold(Vec3::ZERO, |s, &p| s + points[p as usize] * 0.25);
                assert!((moment * (1.0 / sum) - centre).length() < 1e-13);
            }
        }
    }

    /// Keep rule (SW-18). Invariant (MOT-14): for tetrahedra in general
    /// position the overlap does not depend on which one is clipped, and
    /// it is the sum of the overlaps with the four parts of the other
    /// about a point inside it. A side rule that holds for one order of
    /// the planes only breaks it.
    #[test]
    fn the_overlap_is_symmetric_and_additive() {
        let mut random = Random(5);
        let mut met = 0;
        for _ in 0..400 {
            let mut points: Vec<Vec3> = (0..8)
                .map(|_| v(random.next(), random.next(), random.next()))
                .collect();
            let (Some(a), Some(b)) = (
                positive(&points, [0, 1, 2, 3]),
                positive(&points, [4, 5, 6, 7]),
            ) else {
                continue;
            };
            let centre = b
                .iter()
                .fold(Vec3::ZERO, |s, &p| s + points[p as usize] * 0.25);
            points.push(centre);
            let (ab, m_ab) = common(&points, a, b, true);
            let (ba, m_ba) = common(&points, b, a, true);
            assert!((ab - ba).abs() < 1e-15, "{ab} {ba}");
            assert!((m_ab - m_ba).length() < 1e-15);
            let mut parts = 0.0;
            for corner in 0..4 {
                let mut part = b;
                part[corner] = 8;
                let part = positive(&points, part).unwrap();
                parts += common(&points, a, part, true).0;
            }
            assert!((parts - ab).abs() < 1e-15, "{parts} {ab}");
            met += usize::from(ab > 0.0);
        }
        assert!(met > 100, "{met} pairs met");
    }

    /// A mesh for [`TetSoup::new`].
    #[derive(Default)]
    struct Cells {
        points: Vec<Vec3>,
        rings: Vec<Vec<usize>>,
        cells: Vec<Vec<(usize, bool)>>,
    }

    impl Cells {
        fn soup(&self) -> TetSoup {
            let rings: Vec<&[usize]> = self.rings.iter().map(Vec::as_slice).collect();
            TetSoup::new(&self.points, &rings, &self.cells).unwrap()
        }

        /// The unit cube as n³ hexahedra whose inner points are moved by
        /// up to `warp` of a cell, so their faces are not flat; points of
        /// the boundary stay in it.
        fn warped_cube(n: usize, warp: f64, seed: u64) -> Self {
            let mut random = Random(seed);
            let mut mesh = Self::default();
            let id = |i: usize, j: usize, k: usize| i + (n + 1) * (j + (n + 1) * k);
            for k in 0..=n {
                for j in 0..=n {
                    for i in 0..=n {
                        let mut p = [i, j, k].map(|c| c as f64 / n as f64);
                        for (x, c) in p.iter_mut().zip([i, j, k]) {
                            let d = (random.next() - 0.5) * 2.0 * warp / n as f64;
                            if c > 0 && c < n {
                                *x += d;
                            }
                        }
                        mesh.points.push(v(p[0], p[1], p[2]));
                    }
                }
            }
            // faces by their normal axis, wound about the rising axis
            let mut face = vec![[0usize; 3]; (n + 1) * n * n];
            for axis in 0..3 {
                for a in 0..=n {
                    for c in 0..n {
                        for b in 0..n {
                            let at = |da: usize, db: usize, dc: usize| {
                                let mut q = [0; 3];
                                q[axis] = a + da;
                                q[(axis + 1) % 3] = b + db;
                                q[(axis + 2) % 3] = c + dc;
                                id(q[0], q[1], q[2])
                            };
                            face[a + (n + 1) * (b + n * c)][axis] = mesh.rings.len();
                            mesh.rings.push(vec![
                                at(0, 0, 0),
                                at(0, 1, 0),
                                at(0, 1, 1),
                                at(0, 0, 1),
                            ]);
                        }
                    }
                }
            }
            for k in 0..n {
                for j in 0..n {
                    for i in 0..n {
                        let q = [i, j, k];
                        let mut faces = Vec::new();
                        for axis in 0..3 {
                            let (b, c) = (q[(axis + 1) % 3], q[(axis + 2) % 3]);
                            for (side, out) in [(0, false), (1, true)] {
                                let f = face[q[axis] + side + (n + 1) * (b + n * c)][axis];
                                faces.push((f, out));
                            }
                        }
                        mesh.cells.push(faces);
                    }
                }
            }
            mesh
        }

        /// A cell that is the polygon `outline` (counterclockwise) between
        /// two heights.
        fn prism(&mut self, outline: &[(f64, f64)], low: f64, high: f64) {
            let first = self.points.len();
            let n = outline.len();
            for z in [low, high] {
                self.points.extend(outline.iter().map(|&(x, y)| v(x, y, z)));
            }
            let mut faces = Vec::new();
            let mut add = |ring: Vec<usize>, rings: &mut Vec<Vec<usize>>| {
                faces.push((rings.len(), true));
                rings.push(ring);
            };
            add((0..n).rev().map(|i| first + i).collect(), &mut self.rings);
            add((0..n).map(|i| first + n + i).collect(), &mut self.rings);
            for i in 0..n {
                let j = (i + 1) % n;
                let side = vec![first + i, first + j, first + n + j, first + n + i];
                add(side, &mut self.rings);
            }
            self.cells.push(faces);
        }
    }

    /// The three closure measures of the format page, section 6: rows,
    /// columns, moments.
    fn closure(new: &TetSoup, old: &TetSoup, rows: &[Vec<Pair>]) -> [f64; 3] {
        let mut handed = vec![0.0; old.cell_count()];
        let mut moment = vec![Vec3::ZERO; old.cell_count()];
        let mut worst = [0.0f64; 3];
        for (j, row) in rows.iter().enumerate() {
            let mut sum = 0.0;
            for pair in row {
                sum += pair.volume;
                handed[pair.cell] += pair.volume;
                moment[pair.cell] = moment[pair.cell] + pair.centroid * pair.volume;
            }
            worst[0] = worst[0].max((sum - new.volume(j)).abs() / new.volume(j));
        }
        for i in 0..old.cell_count() {
            let volume = old.volume(i);
            worst[1] = worst[1].max((handed[i] - volume).abs() / volume);
            let miss = (moment[i] - old.centroid(i) * volume).length();
            worst[2] = worst[2].max(miss / (volume * volume.cbrt()));
        }
        worst
    }

    /// The columns and moments of the closure (`closure`) alone, for a new
    /// mesh that reaches beyond the old one.
    fn columns_and_moments(old: &TetSoup, rows: &[Vec<Pair>]) -> [f64; 2] {
        let mut handed = vec![0.0; old.cell_count()];
        let mut moment = vec![Vec3::ZERO; old.cell_count()];
        let mut worst = [0.0f64; 2];
        for row in rows {
            for pair in row {
                handed[pair.cell] += pair.volume;
                moment[pair.cell] = moment[pair.cell] + pair.centroid * pair.volume;
            }
        }
        for i in 0..old.cell_count() {
            let volume = old.volume(i);
            worst[0] = worst[0].max((handed[i] - volume).abs() / volume);
            let miss = (moment[i] - old.centroid(i) * volume).length();
            worst[1] = worst[1].max(miss / (volume * volume.cbrt()));
        }
        worst
    }

    fn all_rows(new: &TetSoup, old: &TetSoup, exact: bool) -> (Vec<Vec<Pair>>, Stats) {
        let rows: Vec<usize> = (0..new.cell_count()).collect();
        let options = Options {
            exact,
            ..Options::default()
        };
        overlap(new, old, &rows, &vec![true; old.cell_count()], options)
    }

    /// Keep rule (SW-18). Invariant (MOT-14, MOT-15): two meshes of one
    /// domain whose cells have warped faces hand each other over to
    /// round-off: every new cell is filled, every old cell is given away
    /// completely and its centroid is kept, with one thread or several.
    /// A face taken as flat, a cell not split along the triangles the
    /// volumes are defined by, or a candidate the grid does not find
    /// breaks the closure; the tetrahedron tests do not see whole cells.
    #[test]
    fn warped_meshes_of_one_domain_close() {
        let old = Cells::warped_cube(3, 0.3, 1).soup();
        let new = Cells::warped_cube(4, 0.3, 2).soup();
        assert_eq!((old.tet_count(), new.tet_count()), (27 * 24, 64 * 24));
        for (a, b) in [(&new, &old), (&old, &new)] {
            let (rows, stats) = all_rows(a, b, true);
            assert_eq!(stats.inconsistent, 0);
            let worst = closure(a, b, &rows);
            assert!(worst.iter().all(|w| *w < 1e-12), "{worst:?}");
            let total: f64 = rows.iter().flatten().map(|p| p.volume).sum();
            assert!((total - 1.0).abs() < 1e-13, "{total}");
            // the same rows from one thread
            let options = Options {
                threads: 1,
                ..Options::default()
            };
            let cells: Vec<usize> = (0..a.cell_count()).collect();
            let single = overlap(a, b, &cells, &vec![true; b.cell_count()], options);
            assert_eq!(single.0, rows);
            assert_eq!(single.1, stats);
        }
    }

    /// Keep rule (SW-18). Invariant (MOT-14, MOT-15): two layerings of one
    /// column of prisms hand over as in closed form, cross-section times
    /// the common height, also for heights like 1/3 that have no exact
    /// floating-point value. Then the side faces of the two meshes lie in
    /// one plane only up to the last bit, edges pass planes they almost
    /// lie in, and a clipped vertex placed by rounded determinants lands
    /// anywhere on its edge: the closure was 4e-3 before the determinants
    /// near zero were computed exactly. The lattice test has only exact
    /// zeros and the warped test none, so neither sees it.
    #[test]
    fn layered_columns_hand_over_as_in_closed_form() {
        let quad = [(0., 0.), (1., 0.), (1.2, 0.9), (0.1, 1.1)];
        let area = 1.065;
        let column = |n: usize| {
            let mut mesh = Cells::default();
            for k in 0..n {
                mesh.prism(&quad, k as f64 / n as f64, (k + 1) as f64 / n as f64);
            }
            mesh.soup()
        };
        for (na, nb) in [(1usize, 2usize), (2, 3), (3, 5), (7, 3)] {
            let (old, new) = (column(na), column(nb));
            let (rows, stats) = all_rows(&new, &old, true);
            assert_eq!(stats.inconsistent, 0);
            let worst = closure(&new, &old, &rows);
            assert!(worst.iter().all(|w| *w < 1e-13), "{na} {nb}: {worst:?}");
            let mut pairs = 0;
            for (j, row) in rows.iter().enumerate() {
                for pair in row {
                    let (a0, a1) = (
                        pair.cell as f64 / na as f64,
                        (pair.cell + 1) as f64 / na as f64,
                    );
                    let (b0, b1) = (j as f64 / nb as f64, (j + 1) as f64 / nb as f64);
                    let (low, high) = (a0.max(b0), a1.min(b1));
                    let want = area * (high - low);
                    assert!(
                        (pair.volume - want).abs() < 1e-13 * area,
                        "{na} {nb}: new {j}, old {}: {} against {want}",
                        pair.cell,
                        pair.volume
                    );
                    assert!((pair.centroid.z - 0.5 * (low + high)).abs() < 1e-13);
                    pairs += 1;
                }
            }
            // every layer of the one meets the layers of the other it
            // shares a height with, and no other
            assert_eq!(pairs, na + nb - 1, "{na} {nb}");
        }
    }

    /// Keep rule (SW-18). Invariant (MOT-14): a cell that is not convex
    /// is handed over as it is. A U-shaped cell, whose centroid does not
    /// see its two arms, and the cell in its notch meet cubes of two
    /// sizes: the U takes all of each cube in it and nothing of the cubes
    /// in the notch, although its bounding box holds them. Dropping the
    /// tetrahedra of negative sign, or giving them a positive one, puts
    /// volume into the notch.
    #[test]
    fn a_cell_that_is_not_convex_keeps_its_shape() {
        let mut old = Cells::default();
        let u = [
            (0., 0.),
            (3., 0.),
            (3., 2.),
            (2., 2.),
            (2., 1.),
            (1., 1.),
            (1., 2.),
            (0., 2.),
        ];
        old.prism(&u, 0.0, 1.0);
        old.prism(&[(1., 1.), (2., 1.), (2., 2.), (1., 2.)], 0.0, 1.0);
        let old = old.soup();
        assert!(old.reversed > 0, "the centroid sees the whole cell");
        assert!((old.volume(0) - 5.0).abs() < 1e-14 && (old.volume(1) - 1.0).abs() < 1e-14);
        for n in [1usize, 2] {
            let mut new = Cells::default();
            let h = 1.0 / n as f64;
            for k in 0..n {
                for j in 0..2 * n {
                    for i in 0..3 * n {
                        let (x, y) = (i as f64 * h, j as f64 * h);
                        let square = [(x, y), (x + h, y), (x + h, y + h), (x, y + h)];
                        new.prism(&square, k as f64 * h, (k + 1) as f64 * h);
                    }
                }
            }
            let new = new.soup();
            let (rows, stats) = all_rows(&new, &old, true);
            assert_eq!(stats.inconsistent, 0);
            for (j, row) in rows.iter().enumerate() {
                let centre = new.centroid(j);
                let notch = centre.x > 1.0 && centre.x < 2.0 && centre.y > 1.0;
                assert_eq!(row.len(), 1, "cube {j} meets {row:?}");
                assert_eq!(row[0].cell, usize::from(notch));
                assert!((row[0].volume - h * h * h).abs() < 1e-14, "{row:?}");
                assert!((row[0].centroid - centre).length() < 1e-13, "{row:?}");
            }
            let worst = closure(&new, &old, &rows);
            assert!(worst.iter().all(|w| *w < 1e-13), "{worst:?}");
        }
    }

    /// The three prisms of `a_tangled_cell_hands_over_with_negative_pairs`:
    /// the tangled L (cell 0), its notch, and the L around both; and the
    /// number of points of a section.
    fn tangled_prisms() -> (Cells, usize) {
        let e = 0.25;
        let section = [
            (0., 0.),
            (1., 0.),
            (1., e),
            (e, e),
            (e, 1.),
            (0., 1.),
            (1., 1.),
            (-1., -1.),
            (1., -1.),
            (-1., 1.),
        ];
        let m = section.len();
        let mut old = Cells::default();
        for z in [0.0, 1.0] {
            old.points.extend(section.iter().map(|&(x, y)| v(x, y, z)));
        }
        // a face is found again by its points, wound the other way
        let face = |ring: Vec<usize>, rings: &mut Vec<Vec<usize>>| {
            let mut key = ring.clone();
            key.sort_unstable();
            match rings.iter().position(|r| {
                let mut k = r.clone();
                k.sort_unstable();
                k == key
            }) {
                Some(f) => (f, false),
                None => {
                    rings.push(ring);
                    (rings.len() - 1, true)
                }
            }
        };
        let bent = vec![5, 0, 1, 1 + m, m, 5 + m];
        for (outline, merged) in [
            (vec![0, 1, 2, 3, 4, 5], true),
            (vec![3, 2, 6, 4], false),
            (vec![7, 8, 1, 0, 5, 9], true),
        ] {
            let n = outline.len();
            let mut faces = Vec::new();
            faces.push(face(
                outline.iter().rev().copied().collect(),
                &mut old.rings,
            ));
            faces.push(face(
                outline.iter().map(|i| i + m).collect(),
                &mut old.rings,
            ));
            for k in 0..n {
                let (i, j) = (outline[k], outline[(k + 1) % n]);
                let side = vec![i, j, j + m, i + m];
                if merged && side.iter().all(|p| bent.contains(p)) {
                    continue;
                }
                faces.push(face(side, &mut old.rings));
            }
            if merged {
                faces.push(face(bent.clone(), &mut old.rings));
            }
            old.cells.push(faces);
        }
        (old, m)
    }

    /// Keep rule (SW-18). Invariant (MOT-15): a tangled cell is handed
    /// over exactly, with signed pairs. Three prisms over the square
    /// [−1, 1]²: an L (A), the square of its notch (N) and the L around
    /// both (C). The two sides A shares with C are one bent face, as the
    /// hand-off makes it when two sides lead to the same cell; its fan
    /// centre (1/3, 1/3) lies in the notch, so the fan passes through the
    /// sides A shares with N (the defect of `tangle`). There A counts
    /// space negatively, C and N each once: together once, so the cubes
    /// of a lattice still close, but only with the negative pairs of A.
    /// Dropping them as rounding, as before format 0.3, opens the rows by
    /// 0.11 and the columns by 0.016 (a moved valve mesh failed so at
    /// 8e-7).
    #[test]
    fn a_tangled_cell_hands_over_with_negative_pairs() {
        let (old, m) = tangled_prisms();
        // the cell A is tangled, and its volume is the L less 2/9
        let mut shell = crate::tangle::Shell::default();
        let rings: Vec<Vec<usize>> = old.cells[0]
            .iter()
            .map(|&(f, out)| {
                let mut r = old.rings[f].clone();
                if !out {
                    r.reverse();
                }
                r
            })
            .collect();
        let old = old.soup();
        assert!((old.volume(0) - (0.4375 - 2.0 / 9.0)).abs() < 1e-15);
        assert!(crate::tangle::tangled(
            &mut shell,
            &old.points[..2 * m],
            rings.iter().map(Vec::as_slice),
            old.centroid(0),
        ));
        let total = old.volume(0) + old.volume(1) + old.volume(2);
        assert!((total - 4.0).abs() < 1e-14, "{total}");

        let mut new = Cells::default();
        let h = 0.25;
        for k in 0..4 {
            for j in 0..8 {
                for i in 0..8 {
                    let (x, y) = (-1.0 + i as f64 * h, -1.0 + j as f64 * h);
                    let square = [(x, y), (x + h, y), (x + h, y + h), (x, y + h)];
                    new.prism(&square, k as f64 * h, (k + 1) as f64 * h);
                }
            }
        }
        let new = new.soup();
        let (rows, stats) = all_rows(&new, &old, true);
        assert_eq!(stats.inconsistent, 0);
        let negative: Vec<&Pair> = rows.iter().flatten().filter(|p| p.volume < 0.0).collect();
        assert!(negative.len() == 2 && negative.iter().all(|p| p.cell == 0));
        // the part of the fan's pyramid beyond the inner sides: 1/288
        let lost: f64 = negative.iter().map(|p| -p.volume).sum();
        assert!((lost - 1.0 / 288.0).abs() < 1e-15, "{lost}");
        let worst = closure(&new, &old, &rows);
        assert!(worst.iter().all(|w| *w < 1e-13), "{worst:?}");
        // the old rule, which drops every pair below 1e-15 of a cell
        let kept: Vec<Vec<Pair>> = rows
            .iter()
            .map(|row| row.iter().filter(|p| p.volume > 0.0).copied().collect())
            .collect();
        let open = closure(&new, &old, &kept);
        assert!(open[0] > 0.1 && open[1] > 0.016, "{open:?}");
    }

    /// Keep rule (SW-18). Invariant (MOT-15): a pair with pieces of both
    /// signs hands over its moment. Lattices of cubes coarser than the one
    /// above, some shifted, meet the tangled L of `tangled_prisms` with
    /// cells that hold a positive piece of it and the sliver it counts
    /// negatively. The centroid of such a pair lies outside the box of the
    /// L; clamped into the boxes of the two cells, as a rounded sliver is,
    /// it moved the moment the L hands over by 2e-3 of its size (and a
    /// hand-over of the seat chamber, lift 2.6 to 2.2 mm, by 2e-9). No
    /// other test has a pair with pieces of both signs.
    #[test]
    fn a_pair_with_pieces_of_both_signs_keeps_its_moment() {
        let (old, _) = tangled_prisms();
        let old = old.soup();
        let mut outside = 0;
        for (n, shift) in [
            (2usize, 0.0),
            (3, 0.0),
            (5, 0.0),
            (6, 0.0),
            (2, 0.3),
            (3, 0.17),
            (4, 0.11),
            (5, 0.07),
        ] {
            let h = 2.0 / n as f64;
            let mut new = Cells::default();
            for k in 0..n.div_ceil(2) + 1 {
                for j in 0..n + 1 {
                    for i in 0..n + 1 {
                        let (x, y) = (-1.0 - shift + i as f64 * h, -1.0 - shift + j as f64 * h);
                        let square = [(x, y), (x + h, y), (x + h, y + h), (x, y + h)];
                        new.prism(&square, -shift + k as f64 * h, -shift + (k + 1) as f64 * h);
                    }
                }
            }
            let new = new.soup();
            let (rows, stats) = all_rows(&new, &old, true);
            assert_eq!(stats.inconsistent, 0);
            let b = old.boxes[0];
            outside += rows
                .iter()
                .flatten()
                .filter(|p| p.cell == 0)
                .filter(|p| {
                    let c = [p.centroid.x, p.centroid.y, p.centroid.z];
                    (0..3).any(|k| c[k] < b[k] || c[k] > b[k + 3])
                })
                .count();
            let worst = columns_and_moments(&old, &rows);
            assert!(
                worst.iter().all(|w| *w < 1e-13),
                "lattice {n}, shift {shift}: {worst:?}"
            );
        }
        assert!(
            outside > 0,
            "no pair of the L has its centroid outside the L's box"
        );
    }
}
