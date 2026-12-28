//! Section layouts from a boundary-aligned cross field (BS-25): the 2D
//! blocks of one section of a sweep, found from the section's outline
//! alone.
//!
//! A *cross* is four directions a quarter turn apart; a cross field that
//! lies along the wall and is as smooth as possible inside tells where
//! block edges want to run. It is smooth everywhere but at a few *singular
//! points*, where three (index +¼) or five (index −¼) blocks meet. The
//! lines that leave the singular points along the field (*separatrices*)
//! and the wall cut the section into four-sided patches: the layout.
//!
//! **Method**, in the plane of the section, from the literature below:
//!
//! 1. *Count.* The wall turns once around the section. A sharp corner
//!    takes m quarter turns of that (m = its turning angle over 90°,
//!    rounded: 1 at a square corner, 0 at a flat one, −1 at a re-entrant
//!    one); the singular points carry the rest: their indices sum to
//!    4 − Σm quarter turns (Poincaré–Hopf). A disc has four, a half disc
//!    two, a triangle one, a square none.
//! 2. *Start.* The field as a unit vector z = e^{4iθ} per mesh point (θ
//!    the cross angle), fixed to the wall tangent on the wall, harmonic
//!    inside and normalised, then a few steps of "diffuse a short time,
//!    normalise" (Merriman–Bence–Osher steps for the Ginzburg–Landau
//!    energy, Viertel & Osting 2019). Where z winds around a triangle
//!    there is a singular point. This gives their number, signs and rough
//!    places; the places stick to the mesh, so they are refined:
//! 3. *Refine.* With singular points a_j of index k_j/4 the cross angle is
//!    θ(x) = Σ (k_j/4) arg(x − a_j) + H(x) with H harmonic (Bunin 2008;
//!    Viertel & Osting 2019), its wall values the wall angle (quarter
//!    turns at corners taken out) minus the arg terms. The field energy is
//!    smallest where the gradient of the regular part of θ vanishes at
//!    every a_i (the renormalised energy of Bethuel, Brezis & Hélein
//!    1994); a damped Gauss–Newton iteration (Levenberg 1944, Marquardt
//!    1963) moves the points there. On a disc this gives the four points
//!    at (3/11)^(1/8) = 0.850 of the radius, the theory value.
//! 4. *Trace.* At a_i the separatrices leave at the angles
//!    φ = 4/(4 − k)·(c + mπ/2), c the regular part there: three lines
//!    120° apart for k = 1, five for k = −1. They follow the field by
//!    midpoint steps until they meet the wall or another singular point.
//!    A corner with m ≤ 0 sends 1 − m lines of its own.
//! 5. *Layout.* The lines and the wall form a planar graph; its faces are
//!    the patches, and each must have four corners.
//!
//! **Holes** (bodies in the flow; [`Field::with_holes`], derived here on
//! the method above, `research/mesher-2d.md`): the field and its singular
//! points, not yet a layout. The section lies to the left of every wall,
//! the outline counter-clockwise and each hole clockwise, and the mesh
//! leaves the holes out. The count becomes 4 (1 − holes) − Σm over the
//! corners of all loops. θ is no single-valued function there: round a
//! hole it grows by K = 4 + Σm of the hole's corners quarter turns, so
//! θ = Σ (k_j/4) arg(x − a_j) + Σ (K_h/4) arg(x − c_h) + H with a fixed
//! point c_h inside each hole and H harmonic and single-valued. A cross
//! is the same after a quarter turn, so the wall of a hole gives θ up to
//! a whole number of quarter turns against the outline: with the
//! harmonic measure of each hole the field energy is a quadratic form in
//! these numbers, and the ones of least energy are taken, for the places
//! the singular points end at. Round a round body in a wide section the
//! four points of index −¼ lie at (13/5)^(1/8) = 1.127 radii from its
//! middle.
//!
//! Sources (papers only, no code read): N. Kowalski, F. Ledoux, P. Frey,
//! "A PDE based approach to multidomain partitioning and quadrilateral
//! meshing", Proc. 21st International Meshing Roundtable, 2012; H. J.
//! Fogg, C. G. Armstrong, T. T. Robinson, "Automatic generation of
//! multiblock decompositions of surfaces", Int. J. Numer. Meth. Engng
//! 101, 2015; R. Viertel, B. Osting, "An approach to quad meshing based
//! on harmonic cross-valued maps and the Ginzburg–Landau theory", SIAM J.
//! Sci. Comput. 41(1), 2019; G. Bunin, "A continuum theory for
//! unstructured mesh generation in two dimensions", Comput. Aided Geom.
//! Design 25, 2008; F. Bethuel, H. Brezis, F. Hélein, *Ginzburg–Landau
//! Vortices*, Birkhäuser 1994; B. Merriman, J. K. Bence, S. J. Osher,
//! "Diffusion generated motion by mean curvature", 1992. The cotangent
//! Laplacian is that of Pinkall & Polthier 1993.

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::fmt::Write as _;

use crate::fields::sparse::{Csr, solve};
use crate::planar::{CORNERS, Cdt, NONE, P2};

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn add(a: P2, b: P2) -> P2 {
    [a[0] + b[0], a[1] + b[1]]
}

fn mul(a: P2, s: f64) -> P2 {
    [a[0] * s, a[1] * s]
}

fn dot(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn norm(a: P2) -> f64 {
    dot(a, a).sqrt()
}

fn unit(angle: f64) -> P2 {
    [angle.cos(), angle.sin()]
}

/// An angle in (−π, π].
fn wrap(a: f64) -> f64 {
    let x = a.rem_euclid(TAU);
    if x > PI { x - TAU } else { x }
}

/// How a layout is computed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    /// Points on the wall of the triangulation the field is solved on.
    pub wall_points: usize,
    /// Steps of the "diffuse and normalise" start.
    pub start_steps: usize,
    /// Most steps of the refinement of the singular points.
    pub refine_steps: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            wall_points: 160,
            start_steps: 40,
            refine_steps: 16,
        }
    }
}

/// A singular point of the cross field.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Singular {
    pub at: P2,
    /// Its index in quarter turns: +1 where three blocks meet, −1 where
    /// five do.
    pub index: i32,
}

/// The triangulation of a section.
struct Mesh {
    /// The wall points (the outline counter-clockwise, then the holes
    /// clockwise), then the inner points.
    points: Vec<P2>,
    wall: usize,
    outline: Outline,
    /// A point inside each hole.
    holes: Vec<P2>,
    tris: Vec<[usize; 3]>,
    /// The triangle across the edge opposite each corner.
    nbr: Vec<[usize; 3]>,
    h: f64,
    area: f64,
}

fn signed_area(p: &[P2]) -> f64 {
    let n = p.len();
    0.5 * (0..n).map(|i| cross(p[i], p[(i + 1) % n])).sum::<f64>()
}

/// Whether `p` is inside the closed polygon (crossing number).
fn inside(polygon: &[P2], p: P2) -> bool {
    let n = polygon.len();
    let mut odd = false;
    for i in 0..n {
        let (a, b) = (polygon[i], polygon[(i + 1) % n]);
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if x > p[0] {
                odd = !odd;
            }
        }
    }
    odd
}

fn segment_distance(p: P2, a: P2, b: P2) -> f64 {
    let d = sub(b, a);
    let l = dot(d, d);
    let t = if l > 0.0 {
        (dot(sub(p, a), d) / l).clamp(0.0, 1.0)
    } else {
        0.0
    };
    norm(sub(p, add(a, mul(d, t))))
}

/// A loop the way the field wants it round: the outline counter-clockwise,
/// a hole clockwise, so the section lies to the left of either; with its
/// corners and the quarter turns given to its rounded ones, and its
/// length.
fn oriented(
    outline: &[P2],
    corners: &[usize],
    rounded: &[(usize, i32)],
    hole: bool,
) -> Result<(Resampled, f64), String> {
    let n = outline.len();
    if n < 3 {
        return Err("a section needs at least three points".into());
    }
    if corners.iter().any(|&c| c >= n) || rounded.iter().any(|&(c, _)| c >= n) {
        return Err("a corner names a point the section does not have".into());
    }
    let mut points = outline.to_vec();
    let mut corner: Vec<bool> = vec![false; n];
    let mut given: Vec<Option<i32>> = vec![None; n];
    for &c in corners {
        corner[c] = true;
    }
    for &(c, quarters) in rounded {
        corner[c] = true;
        given[c] = Some(quarters);
    }
    let area = signed_area(&points);
    if area == 0.0 || !area.is_finite() {
        return Err(if hole {
            "a hole of the section has no area".into()
        } else {
            "the section has no area".into()
        });
    }
    if (area < 0.0) != hole {
        points.reverse();
        corner.reverse();
        given.reverse();
    }
    let length = |i: usize| norm(sub(points[(i + 1) % n], points[i]));
    let perimeter: f64 = (0..n).map(length).sum();
    Ok(((points, corner, given), perimeter))
}

/// A loop resampled to points about `h` apart at equal arc length between
/// its sharp corners (which stay).
fn resample((points, corner, given): Resampled, h: f64, least: usize) -> Result<Resampled, String> {
    let n = points.len();
    let length = |i: usize| norm(sub(points[(i + 1) % n], points[i]));
    let mut breaks: Vec<usize> = (0..n).filter(|&i| corner[i]).collect();
    let cornered = !breaks.is_empty();
    if !cornered {
        breaks.push(0);
    }
    let mut out = Vec::new();
    let mut sharp = Vec::new();
    let mut quarters = Vec::new();
    for (k, &from) in breaks.iter().enumerate() {
        let to = breaks[(k + 1) % breaks.len()];
        let edges = if to > from { to - from } else { to + n - from };
        let span: f64 = (0..edges).map(|e| length((from + e) % n)).sum();
        let pieces = ((span / h).round() as usize).max(1);
        let (mut edge, mut before) = (0, 0.0);
        for q in 0..pieces {
            let s = span * q as f64 / pieces as f64;
            while edge + 1 < edges && before + length((from + edge) % n) <= s {
                before += length((from + edge) % n);
                edge += 1;
            }
            let i = (from + edge) % n;
            let l = length(i);
            let t = if l > 0.0 { (s - before) / l } else { 0.0 };
            out.push(add(points[i], mul(sub(points[(i + 1) % n], points[i]), t)));
            sharp.push(cornered && q == 0);
            quarters.push(if q == 0 { given[from] } else { None });
        }
    }
    if out.len() < least {
        return Err("the section is too small to lay a field into".into());
    }
    Ok((out, sharp, quarters))
}

/// The resampled loop, its corners, and the quarter turns given to its
/// rounded corners.
type Resampled = (Vec<P2>, Vec<bool>, Vec<Option<i32>>);

/// A hole of a section: a closed loop inside its outline (either way
/// round), with its sharp and its rounded corners as for the outline.
#[derive(Clone, Copy, Debug, Default)]
pub struct Hole<'a> {
    pub points: &'a [P2],
    pub corners: &'a [usize],
    pub rounded: &'a [(usize, i32)],
}

/// A section's wall: its outline counter-clockwise and its holes
/// clockwise (the section to the left of each), one loop after the other,
/// resampled at about equal arc length between the sharp corners, which
/// stay.
#[derive(Clone, Debug)]
pub struct Outline {
    pub points: Vec<P2>,
    /// Which points are sharp corners.
    pub sharp: Vec<bool>,
    /// The quarter turns of a rounded corner: a corner of the layout where
    /// the wall itself does not turn at one point.
    pub rounded: Vec<Option<i32>>,
    /// The arc length along the wall at each point, the loops laid end to
    /// end; one more entry, the length of all loops.
    pub arc: Vec<f64>,
    /// The first point of each loop (the outline, then the holes); one
    /// more entry, the number of points.
    pub first: Vec<usize>,
}

impl Outline {
    /// The outline (a closed loop, either way round) with the indices of
    /// its sharp corners, resampled to about `count` points.
    pub fn new(outline: &[P2], corners: &[usize], count: usize) -> Result<Self, String> {
        Self::with_rounded(outline, corners, &[], count)
    }

    /// The outline with its sharp corners and its rounded ones: each a
    /// point of the loop and the quarter turns the wall takes around it
    /// (+1 a convex rounding, −1 a re-entrant one).
    pub fn with_rounded(
        outline: &[P2],
        corners: &[usize],
        rounded: &[(usize, i32)],
        count: usize,
    ) -> Result<Self, String> {
        Self::with_holes(outline, corners, rounded, &[], count)
    }

    /// The outline and the holes of a section, resampled to about `count`
    /// points on all loops together.
    pub fn with_holes(
        outline: &[P2],
        corners: &[usize],
        rounded: &[(usize, i32)],
        holes: &[Hole<'_>],
        count: usize,
    ) -> Result<Self, String> {
        let mut loops = vec![oriented(outline, corners, rounded, false)?];
        for hole in holes {
            loops.push(oriented(hole.points, hole.corners, hole.rounded, true)?);
        }
        let length: f64 = loops.iter().map(|l| l.1).sum();
        let h = length / count.max(8) as f64;
        let (mut points, mut sharp, mut rounded) = (Vec::new(), Vec::new(), Vec::new());
        let mut first = vec![0];
        for (k, (lap, _)) in loops.into_iter().enumerate() {
            // a body may be as small as a box with a point at each corner
            let (p, s, r) = resample(lap, h, if k == 0 { 8 } else { 4 }).map_err(|e| {
                if k == 0 {
                    e
                } else {
                    "a hole of the section is too small to lay a field round it".to_string()
                }
            })?;
            points.extend(p);
            sharp.extend(s);
            rounded.extend(r);
            first.push(points.len());
        }
        let n = points.len();
        let mut out = Self {
            points,
            sharp,
            rounded,
            arc: vec![0.0; n + 1],
            first,
        };
        for i in 0..n {
            out.arc[i + 1] = out.arc[i] + norm(sub(out.points[out.next(i)], out.points[i]));
        }
        Ok(out)
    }

    /// The loop a wall point lies on: 0 the outline, then the holes.
    pub fn loop_of(&self, i: usize) -> usize {
        self.first.partition_point(|&f| f <= i) - 1
    }

    /// The wall point after `i` on its loop.
    pub fn next(&self, i: usize) -> usize {
        let k = self.loop_of(i);
        if i + 1 == self.first[k + 1] {
            self.first[k]
        } else {
            i + 1
        }
    }

    /// The wall point before `i` on its loop.
    pub fn prev(&self, i: usize) -> usize {
        let k = self.loop_of(i);
        if i == self.first[k] {
            self.first[k + 1] - 1
        } else {
            i - 1
        }
    }

    /// The number of holes.
    pub fn holes(&self) -> usize {
        self.first.len() - 2
    }

    /// The length of all loops.
    pub fn perimeter(&self) -> f64 {
        self.arc[self.points.len()]
    }

    /// The mean distance of two points.
    pub fn spacing(&self) -> f64 {
        self.perimeter() / self.points.len() as f64
    }

    /// Point i, counted round the loop.
    pub fn point(&self, i: usize) -> P2 {
        self.points[i % self.points.len()]
    }

    /// The wall point at an arc length.
    pub fn at_arc(&self, s: f64) -> P2 {
        let n = self.points.len();
        let s = s.rem_euclid(self.perimeter());
        let i = self.arc.partition_point(|&a| a <= s).clamp(1, n) - 1;
        let l = self.arc[i + 1] - self.arc[i];
        let t = if l > 0.0 { (s - self.arc[i]) / l } else { 0.0 };
        let (a, b) = (self.points[i], self.points[self.next(i)]);
        add(a, mul(sub(b, a), t))
    }

    /// The wall from arc length `a` on to `b` on the same loop (round the
    /// end of the loop when `b` is not after `a`).
    pub fn between(&self, a: f64, b: f64) -> Vec<P2> {
        let n = self.points.len();
        let at = self.arc.partition_point(|&s| s <= a);
        let k = self.loop_of(at.clamp(1, n) - 1);
        let (first, count) = (self.first[k], self.first[k + 1] - self.first[k]);
        let (from, lap) = (self.arc[first], self.arc[first + count] - self.arc[first]);
        let b = if b > a { b } else { b + lap };
        let mut path = vec![self.at_arc(a)];
        let mut i = at - first;
        loop {
            let s = self.arc[first + i % count] + lap * (i / count) as f64;
            if s >= b {
                break;
            }
            path.push(self.points[first + i % count]);
            i += 1;
        }
        // one loop: `at_arc` takes the lap off itself
        let single = self.first.len() == 2;
        path.push(self.at_arc(if single || b < from + lap { b } else { b - lap }));
        let tiny = 1e-12 * self.spacing();
        path.dedup_by(|p, q| norm(sub(*p, *q)) < tiny);
        path
    }

    /// The points of one loop: 0 the outline, then the holes.
    pub fn lap(&self, k: usize) -> &[P2] {
        &self.points[self.first[k]..self.first[k + 1]]
    }

    /// Inside the outline and in no hole.
    pub fn inside(&self, p: P2) -> bool {
        inside(self.lap(0), p) && (1..self.first.len() - 1).all(|k| !inside(self.lap(k), p))
    }

    /// The arc length of the wall point nearest to `p`, and their distance.
    pub fn nearest(&self, p: P2) -> (f64, f64) {
        let mut best = (0.0, f64::INFINITY);
        for i in 0..self.points.len() {
            let (a, b) = (self.points[i], self.points[self.next(i)]);
            let e = sub(b, a);
            let l = dot(e, e);
            let u = if l > 0.0 {
                (dot(sub(p, a), e) / l).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let gap = norm(sub(p, add(a, mul(e, u))));
            if gap < best.1 {
                best = (self.arc[i] + u * (self.arc[i + 1] - self.arc[i]), gap);
            }
        }
        best
    }

    /// The centroid of the section's area.
    pub fn centroid(&self) -> P2 {
        let n = self.points.len();
        let (mut area, mut c) = (0.0, [0.0, 0.0]);
        for i in 0..n {
            let (a, b) = (self.points[i], self.points[self.next(i)]);
            let w = cross(a, b);
            area += w;
            c = add(c, mul(add(a, b), w));
        }
        mul(c, 1.0 / (3.0 * area))
    }
}

impl Mesh {
    fn new(
        outline: &[P2],
        corners: &[usize],
        rounded: &[(usize, i32)],
        holes: &[Hole<'_>],
        count: usize,
    ) -> Result<Self, String> {
        let outline = Outline::with_holes(outline, corners, rounded, holes, count)?;
        let wall = outline.points.clone();
        let nb = wall.len();
        let h = outline.spacing();
        let (mut lo, mut hi) = (wall[0], wall[0]);
        for p in &wall {
            lo = [lo[0].min(p[0]), lo[1].min(p[1])];
            hi = [hi[0].max(p[0]), hi[1].max(p[1])];
        }
        let mut cdt = Cdt::new(lo, hi);
        for (i, &p) in wall.iter().enumerate() {
            let v = cdt
                .insert(p)
                .map_err(|_| "the section's outline touches itself".to_string())?;
            if v != CORNERS + i {
                return Err("the section's outline touches itself".into());
            }
        }
        // a triangular lattice inside, clear of the wall
        let dy = h * 3f64.sqrt() / 2.0;
        let rows = ((hi[1] - lo[1]) / dy) as usize + 2;
        let columns = ((hi[0] - lo[0]) / h) as usize + 2;
        for j in 0..rows {
            for i in 0..columns {
                let p = [
                    lo[0] + (i as f64 + 0.5 * (j % 2) as f64) * h,
                    lo[1] + j as f64 * dy,
                ];
                if !outline.inside(p) {
                    continue;
                }
                let clear =
                    (0..nb).all(|k| segment_distance(p, wall[k], wall[outline.next(k)]) > 0.6 * h);
                if clear {
                    // a point the triangulation refuses is left out
                    let _ = cdt.insert(p);
                }
            }
        }
        for i in 0..nb {
            cdt.constrain(CORNERS + i, CORNERS + outline.next(i))?;
        }
        cdt.make_delaunay();
        let points: Vec<P2> = cdt.points[CORNERS..].to_vec();
        let mut tris = Vec::new();
        // the largest triangle inside each hole: its centre is the point
        // the hole's turn of the field is counted round
        let mut in_hole: Vec<(f64, P2)> = vec![(0.0, [0.0; 2]); outline.holes()];
        for (t, tri) in cdt.tris.iter().enumerate() {
            if !cdt.alive[t] || tri.iter().any(|&v| v < CORNERS) {
                continue;
            }
            let tri = tri.map(|v| v - CORNERS);
            let [a, b, c] = tri.map(|v| points[v]);
            let centre = mul(add(add(a, b), c), 1.0 / 3.0);
            let twice = cross(sub(b, a), sub(c, a));
            if twice > 1e-14 * h * h && outline.inside(centre) {
                tris.push(tri);
            } else if let Some(k) =
                (0..outline.holes()).find(|&k| inside(outline.lap(k + 1), centre))
                && twice > in_hole[k].0
            {
                in_hole[k] = (twice, centre);
            }
        }
        if in_hole.iter().any(|hole| hole.0 <= 0.0) {
            return Err("a hole of the section is too thin to lay a field round it".into());
        }
        let mut across: HashMap<(usize, usize), (usize, usize)> = HashMap::new();
        for (t, tri) in tris.iter().enumerate() {
            for i in 0..3 {
                across.insert((tri[(i + 1) % 3], tri[(i + 2) % 3]), (t, i));
            }
        }
        let mut nbr = vec![[NONE; 3]; tris.len()];
        for (t, tri) in tris.iter().enumerate() {
            for i in 0..3 {
                if let Some(&(u, _)) = across.get(&(tri[(i + 2) % 3], tri[(i + 1) % 3])) {
                    nbr[t][i] = u;
                }
            }
        }
        let area = tris
            .iter()
            .map(|t| {
                0.5 * cross(
                    sub(points[t[1]], points[t[0]]),
                    sub(points[t[2]], points[t[0]]),
                )
            })
            .sum();
        if tris.is_empty() || points.len() == nb {
            return Err("the section is too thin to lay a field into".into());
        }
        Ok(Self {
            points,
            wall: nb,
            holes: in_hole.into_iter().map(|hole| hole.1).collect(),
            outline,
            tris,
            nbr,
            h,
            area,
        })
    }

    /// The cotangent stiffness matrix and the lumped mass of each point.
    fn laplacian(&self) -> (Csr, Vec<f64>) {
        let n = self.points.len();
        let mut entries = Vec::with_capacity(12 * self.tris.len());
        let mut mass = vec![0.0; n];
        for tri in &self.tris {
            let p = tri.map(|v| self.points[v]);
            let area = 0.5 * cross(sub(p[1], p[0]), sub(p[2], p[0]));
            for k in 0..3 {
                let (i, j) = (tri[(k + 1) % 3], tri[(k + 2) % 3]);
                let (u, v) = (sub(p[(k + 1) % 3], p[k]), sub(p[(k + 2) % 3], p[k]));
                let w = 0.5 * dot(u, v) / cross(u, v);
                entries.push((i, j, -w));
                entries.push((j, i, -w));
                entries.push((i, i, w));
                entries.push((j, j, w));
                mass[tri[k]] += area / 3.0;
            }
        }
        (Csr::from_triplets(n, entries), mass)
    }

    fn contains(&self, t: usize, p: P2) -> Result<[f64; 3], usize> {
        let q = self.tris[t].map(|v| self.points[v]);
        let total = cross(sub(q[1], q[0]), sub(q[2], q[0]));
        let mut w = [0.0; 3];
        let mut worst = (0.0, NONE);
        for i in 0..3 {
            let (a, b) = (q[(i + 1) % 3], q[(i + 2) % 3]);
            w[i] = cross(sub(b, a), sub(p, a)) / total;
            if w[i] < worst.0 {
                worst = (w[i], i);
            }
        }
        if worst.0 < -1e-9 { Err(worst.1) } else { Ok(w) }
    }

    /// The triangle that holds `p` and its weights there, by a walk from
    /// `hint`, then by a search (a walk can leave a section that is not
    /// convex).
    fn locate(&self, p: P2, hint: usize) -> Option<(usize, [f64; 3])> {
        let mut t = hint.min(self.tris.len() - 1);
        for _ in 0..self.tris.len() {
            match self.contains(t, p) {
                Ok(w) => return Some((t, w)),
                Err(i) => {
                    if self.nbr[t][i] == NONE {
                        break;
                    }
                    t = self.nbr[t][i];
                }
            }
        }
        (0..self.tris.len()).find_map(|t| self.contains(t, p).ok().map(|w| (t, w)))
    }
}

/// The wall's direction as the field sees it.
struct WallAngle {
    /// The angle of each wall edge, continuous along the wall but for the
    /// quarter turns taken out at sharp corners.
    edge: Vec<f64>,
    /// The raw angle of each wall edge, of the edge that ends at each
    /// wall point (the last one of its own loop at the first point of a
    /// loop), and the turn between the two at the point.
    raw: Vec<f64>,
    back: Vec<f64>,
    turn: Vec<f64>,
    /// Quarter turns taken out at each wall point (0 where it is smooth).
    quarter: Vec<i32>,
    /// The indices of the singular points sum to this.
    total: i32,
    /// The quarter turns the field takes round each hole: 4 round a
    /// smooth one, one less for every corner that points into the section.
    hole: Vec<i32>,
    /// The quarter turns by which the cross angle on each hole is taken
    /// on from the angle of its wall ([`quarter_turns`]).
    offset: Vec<i32>,
}

impl WallAngle {
    fn new(m: &Mesh) -> Self {
        let nb = m.wall;
        let raw: Vec<f64> = (0..nb)
            .map(|i| {
                let d = sub(m.outline.points[m.outline.next(i)], m.outline.points[i]);
                d[1].atan2(d[0])
            })
            .collect();
        let back: Vec<f64> = (0..nb).map(|i| raw[m.outline.prev(i)]).collect();
        let turn: Vec<f64> = (0..nb).map(|i| wrap(raw[i] - back[i])).collect();
        let quarter: Vec<i32> = (0..nb)
            .map(|i| {
                if let Some(quarters) = m.outline.rounded[i] {
                    quarters.clamp(-1, 1)
                } else if m.outline.sharp[i] {
                    // a cusp counts as a square corner
                    ((turn[i] / FRAC_PI_2).round() as i32).clamp(-1, 1)
                } else {
                    0
                }
            })
            .collect();
        // continuous along each loop from its first edge
        let mut edge = vec![raw[0]; nb];
        for i in 1..nb {
            edge[i] = if m.outline.first.contains(&i) {
                raw[i]
            } else {
                edge[i - 1] + turn[i] - quarter[i] as f64 * FRAC_PI_2
            };
        }
        // Poincaré–Hopf: 4 (1 − holes) − Σm over all loops
        let holes = m.outline.holes();
        let total = 4 - 4 * holes as i32 - quarter.iter().sum::<i32>();
        let hole = (1..=holes)
            .map(|k| {
                4 + quarter[m.outline.first[k]..m.outline.first[k + 1]]
                    .iter()
                    .sum::<i32>()
            })
            .collect();
        Self {
            edge,
            raw,
            back,
            turn,
            quarter,
            total,
            hole,
            offset: vec![0; holes],
        }
    }

    /// The holes as points the cross angle turns round, like singular
    /// points that stay where they are: the angle of a field along the
    /// wall of a smooth hole turns once round it.
    fn poles<'a>(&'a self, m: &'a Mesh) -> impl Iterator<Item = Singular> + 'a {
        m.holes
            .iter()
            .zip(&self.hole)
            .map(|(&at, &index)| Singular { at, index })
    }
}

/// Solve a small dense system by Gaussian elimination with pivoting.
fn gauss(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for c in 0..n {
        let pivot = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[pivot][c].abs() < 1e-300 {
            return None;
        }
        a.swap(c, pivot);
        b.swap(c, pivot);
        let (above, below) = a.split_at_mut(c + 1);
        let (top, right) = (&above[c], b[c]);
        for (row, rhs) in below.iter_mut().zip(&mut b[c + 1..]) {
            let f = row[c] / top[c];
            if f != 0.0 {
                for (x, t) in row[c..].iter_mut().zip(&top[c..]) {
                    *x -= f * t;
                }
                *rhs -= f * right;
            }
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let s: f64 = (r + 1..n).map(|k| a[r][k] * x[k]).sum();
        x[r] = (b[r] - s) / a[r][r];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// The singular point the smooth wall leaves beside a rounding lies within
/// this share of the wall's length of the rounded corner.
const OWN_REACH: f64 = 0.05;

/// The solver's stop: the fields are smooth, the systems small.
const TOLERANCE: f64 = 1e-10;
const MOST_ITERATIONS: usize = 20_000;

/// The start of step 2: number, signs and rough places of the singular
/// points.
fn start(m: &Mesh, l: &Csr, mass: &[f64], wall: &WallAngle, steps: usize) -> Vec<Singular> {
    let n = m.points.len();
    let mut re: Vec<Option<f64>> = vec![None; n];
    let mut im: Vec<Option<f64>> = vec![None; n];
    for i in 0..m.wall {
        let (a, b) = (wall.back[i], wall.raw[i]);
        let (za, zb) = (unit(4.0 * a), unit(4.0 * b));
        // a corner whose two walls ask for different crosses stays free
        if m.outline.sharp[i] && norm(sub(za, zb)) > 0.5 {
            continue;
        }
        let z = add(za, zb);
        let l = norm(z);
        if l > 0.0 {
            re[i] = Some(z[0] / l);
            im[i] = Some(z[1] / l);
        }
    }
    let zero = vec![0.0; n];
    let normalise = |x: &mut [f64], y: &mut [f64]| {
        for i in 0..n {
            if re[i].is_none() {
                let l = (x[i] * x[i] + y[i] * y[i]).sqrt();
                if l > 0.0 {
                    x[i] /= l;
                    y[i] /= l;
                }
            }
        }
    };
    let (mut x, _) = solve(l, &zero, &re, None, TOLERANCE, MOST_ITERATIONS);
    let (mut y, _) = solve(l, &zero, &im, None, TOLERANCE, MOST_ITERATIONS);
    normalise(&mut x, &mut y);
    let tau = (4.0 * m.h).powi(2);
    let a = l.scaled_plus_diagonal(tau, mass);
    for _ in 0..steps {
        let bx: Vec<f64> = (0..n).map(|i| mass[i] * x[i]).collect();
        let by: Vec<f64> = (0..n).map(|i| mass[i] * y[i]).collect();
        x = solve(&a, &bx, &re, Some(&x), TOLERANCE, MOST_ITERATIONS).0;
        y = solve(&a, &by, &im, Some(&y), TOLERANCE, MOST_ITERATIONS).0;
        normalise(&mut x, &mut y);
    }
    let angle: Vec<f64> = (0..n).map(|i| y[i].atan2(x[i])).collect();
    let mut found = Vec::new();
    for tri in &m.tris {
        let winding: f64 = (0..3)
            .map(|k| wrap(angle[tri[(k + 1) % 3]] - angle[tri[k]]))
            .sum();
        let index = (winding / TAU).round() as i32;
        if index != 0 {
            let p = tri.map(|v| m.points[v]);
            found.push(Singular {
                at: mul(add(add(p[0], p[1]), p[2]), 1.0 / 3.0),
                index,
            });
        }
    }
    // a pair of opposite sign a few triangles apart is noise of the mesh
    'pairs: loop {
        for i in 0..found.len() {
            for j in i + 1..found.len() {
                if found[i].index + found[j].index == 0
                    && norm(sub(found[i].at, found[j].at)) < 3.0 * m.h
                {
                    found.swap_remove(j);
                    found.swap_remove(i);
                    continue 'pairs;
                }
            }
        }
        break;
    }
    found
}

/// The harmonic part H of the cross angle for singular points `s` (step
/// 3), at the mesh points.
fn regular_part(
    m: &Mesh,
    l: &Csr,
    wall: &WallAngle,
    s: &[Singular],
    warm: Option<&[f64]>,
) -> Vec<f64> {
    let nb = m.wall;
    let mut edge = wall.edge.clone();
    for point in s.iter().copied().chain(wall.poles(m)) {
        // arg(x − a) at the edge midpoints, continuous along the wall and
        // taken on from loop to loop: a whole turn more or less on a hole
        // is a quarter turn of the cross for each quarter of the index,
        // which the choice of the quarter turns on the holes takes back
        let (mut last, mut sum) = (0.0, 0.0);
        for (i, e) in edge.iter_mut().enumerate() {
            let mid = mul(
                add(m.outline.points[i], m.outline.points[m.outline.next(i)]),
                0.5,
            );
            let d = sub(mid, point.at);
            let a = d[1].atan2(d[0]);
            sum = if i == 0 { a } else { sum + wrap(a - last) };
            last = a;
            *e -= 0.25 * point.index as f64 * sum;
        }
    }
    let n = m.points.len();
    let mut fixed: Vec<Option<f64>> = vec![None; n];
    for i in 0..nb {
        fixed[i] = Some(0.5 * (edge[i] + edge[m.outline.prev(i)]));
    }
    // a cross is the same after a quarter turn, so the angle on a hole is
    // known up to quarter turns against that on the outline
    for (k, &quarters) in wall.offset.iter().enumerate() {
        for value in &mut fixed[m.outline.first[k + 1]..m.outline.first[k + 2]] {
            *value = value.map(|v| v + quarters as f64 * FRAC_PI_2);
        }
    }
    solve(l, &vec![0.0; n], &fixed, warm, TOLERANCE, MOST_ITERATIONS).0
}

/// Value and gradient at `p` of a smooth function given at the mesh
/// points, from a least-squares quadratic over the points around `p`.
fn fit(m: &Mesh, f: &[f64], p: P2) -> Option<(f64, P2)> {
    let mut radius = 3.0 * m.h;
    for _ in 0..4 {
        let near: Vec<usize> = (0..m.points.len())
            .filter(|&i| norm(sub(m.points[i], p)) < radius)
            .collect();
        if near.len() >= 10 {
            let mut a = vec![vec![0.0; 6]; 6];
            let mut b = vec![0.0; 6];
            for &i in &near {
                let d = mul(sub(m.points[i], p), 1.0 / m.h);
                let row = [1.0, d[0], d[1], d[0] * d[0], d[0] * d[1], d[1] * d[1]];
                for r in 0..6 {
                    for c in 0..6 {
                        a[r][c] += row[r] * row[c];
                    }
                    b[r] += row[r] * f[i];
                }
            }
            let c = gauss(a, b)?;
            return Some((c[0], [c[1] / m.h, c[2] / m.h]));
        }
        radius *= 1.5;
    }
    None
}

/// The gradient of the regular part of the cross angle at each singular
/// point (two numbers per point; all zero at the field of least energy),
/// and H.
fn residual(
    m: &Mesh,
    l: &Csr,
    wall: &WallAngle,
    s: &[Singular],
    warm: Option<&[f64]>,
) -> Option<(Vec<f64>, Vec<f64>)> {
    let h = regular_part(m, l, wall, s, warm);
    let mut g = Vec::with_capacity(2 * s.len());
    for (i, a) in s.iter().enumerate() {
        let (_, mut gi) = fit(m, &h, a.at)?;
        for (j, b) in s.iter().enumerate() {
            if j != i {
                let v = sub(a.at, b.at);
                let f = 0.25 * b.index as f64 / dot(v, v);
                gi = add(gi, [-v[1] * f, v[0] * f]);
            }
        }
        for b in wall.poles(m) {
            let v = sub(a.at, b.at);
            let f = 0.25 * b.index as f64 / dot(v, v);
            gi = add(gi, [-v[1] * f, v[0] * f]);
        }
        g.extend(gi);
    }
    g.iter().all(|v| v.is_finite()).then_some((g, h))
}

/// Step 3: move the singular points to where the field energy is smallest.
/// Returns H of the final places.
fn refine(
    m: &Mesh,
    l: &Csr,
    wall: &WallAngle,
    s: &mut Vec<Singular>,
    steps: usize,
) -> Result<Vec<f64>, String> {
    let lost = || "the cross field could not be refined".to_string();
    if s.is_empty() {
        return Ok(regular_part(m, l, wall, s, None));
    }
    let n = 2 * s.len();
    let scale = (m.area / PI).sqrt();
    let (mut g, mut h) = residual(m, l, wall, s, None).ok_or_else(lost)?;
    let mut best: f64 = g.iter().map(|v| v * v).sum();
    let mut damping = 1e-3;
    for _ in 0..steps {
        if best.sqrt() * scale < 1e-3 {
            break;
        }
        // the Jacobian by differences: one Laplace solve per column
        let eps = 0.25 * m.h;
        let mut jac = vec![vec![0.0; n]; n];
        for c in 0..n {
            let mut moved = s.clone();
            moved[c / 2].at[c % 2] += eps;
            let (g2, _) = residual(m, l, wall, &moved, Some(&h)).ok_or_else(lost)?;
            for r in 0..n {
                jac[r][c] = (g2[r] - g[r]) / eps;
            }
        }
        let mut normal = vec![vec![0.0; n]; n];
        let mut rhs = vec![0.0; n];
        for r in 0..n {
            for c in 0..n {
                normal[r][c] = (0..n).map(|k| jac[k][r] * jac[k][c]).sum();
            }
            rhs[r] = -(0..n).map(|k| jac[k][r] * g[k]).sum::<f64>();
        }
        let trace: f64 = (0..n).map(|r| normal[r][r]).sum::<f64>() / n as f64;
        let mut accepted = false;
        while damping < 1e7 {
            let mut a = normal.clone();
            for (r, row) in a.iter_mut().enumerate() {
                row[r] += damping * trace;
            }
            let Some(mut step) = gauss(a, rhs.clone()) else {
                damping *= 10.0;
                continue;
            };
            // no point moves more than four mesh sizes a step
            let most = step.iter().fold(0.0f64, |a, v| a.max(v.abs()));
            if most > 4.0 * m.h {
                for v in &mut step {
                    *v *= 4.0 * m.h / most;
                }
            }
            let mut moved = s.clone();
            for (c, v) in step.iter().enumerate() {
                moved[c / 2].at[c % 2] += v;
            }
            let stays = moved.iter().all(|p| m.outline.inside(p.at));
            if let Some((g2, h2)) = stays
                .then(|| residual(m, l, wall, &moved, Some(&h)))
                .flatten()
            {
                let value: f64 = g2.iter().map(|v| v * v).sum();
                if value < best {
                    *s = moved;
                    g = g2;
                    h = h2;
                    best = value;
                    damping = (damping / 10.0).max(1e-9);
                    accepted = true;
                    break;
                }
            }
            damping *= 10.0;
        }
        if !accepted {
            break;
        }
    }
    Ok(h)
}

/// The harmonic measure of each hole: the harmonic function that is 1 on
/// its wall and 0 on every other wall. A quarter turn more of the cross
/// angle on a hole adds π/2 of its measure to the harmonic part of the
/// angle.
struct HoleMeasures {
    /// Per hole, the stiffness matrix times its measure.
    stiff: Vec<Vec<f64>>,
    /// The Dirichlet products of the measures of two holes.
    products: Vec<Vec<f64>>,
}

impl HoleMeasures {
    fn new(m: &Mesh, l: &Csr) -> Self {
        let n = m.points.len();
        let holes = m.outline.holes();
        let measures: Vec<Vec<f64>> = (0..holes)
            .map(|k| {
                let mut fixed: Vec<Option<f64>> = vec![None; n];
                for value in &mut fixed[..m.wall] {
                    *value = Some(0.0);
                }
                for value in &mut fixed[m.outline.first[k + 1]..m.outline.first[k + 2]] {
                    *value = Some(1.0);
                }
                solve(l, &vec![0.0; n], &fixed, None, TOLERANCE, MOST_ITERATIONS).0
            })
            .collect();
        let stiff: Vec<Vec<f64>> = measures
            .iter()
            .map(|w| {
                let mut y = vec![0.0; n];
                l.mul(w, &mut y);
                y
            })
            .collect();
        let products = measures
            .iter()
            .map(|a| {
                stiff
                    .iter()
                    .map(|b| a.iter().zip(b).map(|(x, y)| x * y).sum())
                    .collect()
            })
            .collect();
        Self { stiff, products }
    }

    /// The quarter turns on the holes that give the field of least energy
    /// for singular points `s`. With H₀ the harmonic part for no turns
    /// and ω the measures, the energy of H₀ + (π/2) Σ n ω is a quadratic
    /// form in the whole numbers n: its smallest value over the real
    /// numbers is rounded, then single turns are added or taken away
    /// while that lowers the energy.
    fn quarter_turns(&self, m: &Mesh, l: &Csr, wall: &WallAngle, s: &[Singular]) -> Vec<i32> {
        let holes = self.stiff.len();
        if holes == 0 {
            return Vec::new();
        }
        let none = WallAngle {
            edge: wall.edge.clone(),
            raw: wall.raw.clone(),
            back: wall.back.clone(),
            turn: wall.turn.clone(),
            quarter: wall.quarter.clone(),
            total: wall.total,
            hole: wall.hole.clone(),
            offset: vec![0; holes],
        };
        let base = regular_part(m, l, &none, s, None);
        // E(n) − E(0) = 2 b·n + n·C n, in units of (π/2)²
        let b: Vec<f64> = self
            .stiff
            .iter()
            .map(|y| base.iter().zip(y).map(|(h, y)| h * y).sum::<f64>() / FRAC_PI_2)
            .collect();
        let c = &self.products;
        let energy = |n: &[i32]| -> f64 {
            (0..holes)
                .map(|i| {
                    let ni = n[i] as f64;
                    2.0 * b[i] * ni + (0..holes).map(|j| ni * c[i][j] * n[j] as f64).sum::<f64>()
                })
                .sum()
        };
        let real = gauss(c.clone(), b.iter().map(|v| -v).collect()).unwrap_or(vec![0.0; holes]);
        let mut n: Vec<i32> = real.iter().map(|v| v.round() as i32).collect();
        let mut best = energy(&n);
        loop {
            let mut better = None;
            for i in 0..holes {
                for step in [-1, 1] {
                    n[i] += step;
                    let e = energy(&n);
                    if e < best - 1e-12 * best.abs().max(1.0) {
                        best = e;
                        better = Some((i, step));
                    }
                    n[i] -= step;
                }
            }
            match better {
                Some((i, step)) => n[i] += step,
                None => break n,
            }
        }
    }
}

/// A boundary-aligned cross field on a section, with its singular points
/// at the places of least field energy.
pub struct Field {
    mesh: Mesh,
    wall: WallAngle,
    /// The harmonic part of the cross angle at the mesh points.
    regular: Vec<f64>,
    pub singular: Vec<Singular>,
}

/// Where a line of the field ends.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum End {
    /// On the wall, at this arc length from the first wall point.
    Wall(f64),
    /// At a singular point.
    Singular(usize),
    /// Nowhere: the line was stopped (it would spiral).
    Open,
}

/// Where a line of the field starts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Start {
    Singular(usize),
    /// A sharp corner of the wall (its wall point).
    Corner(usize),
}

/// How close a line of the field has to come to a singular point or to a
/// sharp corner to end there, in mesh sizes of the field. Without (0) a
/// line runs on to the wall, and a line whose first step would leave the
/// section ends where it meets the wall, not at its own corner.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Catch {
    pub point: f64,
    pub corner: f64,
}

impl Default for Catch {
    fn default() -> Self {
        Self {
            point: 2.0,
            corner: 1.0,
        }
    }
}

/// A line of the field from a singular point or a corner.
#[derive(Clone, Debug)]
pub struct Separatrix {
    pub start: Start,
    pub end: End,
    pub points: Vec<P2>,
}

impl Field {
    /// The field of a section: its outline (a closed loop, either way
    /// round) and the indices of its sharp corners.
    pub fn new(outline: &[P2], corners: &[usize], o: &Options) -> Result<Self, String> {
        Self::with_rounded(outline, corners, &[], o)
    }

    /// The field of a section with rounded corners: points of the outline
    /// where the layout has a corner although the wall does not turn at
    /// one point, each with its quarter turns (+1 convex, −1 re-entrant).
    /// The singular point the smooth wall would put beside such a rounding
    /// sits on the wall there.
    pub fn with_rounded(
        outline: &[P2],
        corners: &[usize],
        rounded: &[(usize, i32)],
        o: &Options,
    ) -> Result<Self, String> {
        Self::with_holes(outline, corners, rounded, &[], o)
    }

    /// The field of a section with holes: bodies in the flow, each a
    /// closed loop inside the outline with its own corners. The field
    /// lies along the wall of every hole as along the outline. The cross
    /// angle then turns round each hole (once round a smooth one), and
    /// the indices of the singular points sum to 4 (1 − holes) less the
    /// quarter turns of all corners: a ring has none, a square with a
    /// round hole four where five blocks meet.
    pub fn with_holes(
        outline: &[P2],
        corners: &[usize],
        rounded: &[(usize, i32)],
        holes: &[Hole<'_>],
        o: &Options,
    ) -> Result<Self, String> {
        let mesh = Mesh::new(outline, corners, rounded, holes, o.wall_points)?;
        let wall = WallAngle::new(&mesh);
        let (l, mass) = mesh.laplacian();
        let mut singular = start(&mesh, &l, &mass, &wall, o.start_steps);
        // The start does not see a rounded corner: it leaves the singular
        // point of the smooth wall beside the rounding (within a fiftieth
        // of the loop of its middle, for roundings from a hundredth to a
        // seventh of the loop in radius). That point is the corner. Each
        // rounded corner takes the nearest singular point of its sign
        // within reach, the closest pairs first; a rounding the start left
        // no point beside (a small one next to a sharp corner) takes none,
        // and never the point of another rounding further along.
        let mut pairs: Vec<(f64, usize, usize)> = Vec::new();
        for i in 0..mesh.wall {
            let Some(quarters) = mesh.outline.rounded[i] else {
                continue;
            };
            for (k, s) in singular.iter().enumerate() {
                if s.index.signum() == quarters.signum() {
                    pairs.push((norm(sub(s.at, mesh.outline.point(i))), i, k));
                }
            }
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let reach = OWN_REACH * mesh.outline.perimeter();
        let (mut served, mut gone): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
        for &(d, i, k) in &pairs {
            if d <= reach && !served.contains(&i) && !gone.contains(&k) {
                served.push(i);
                gone.push(k);
            }
        }
        gone.sort_unstable();
        for &k in gone.iter().rev() {
            singular.swap_remove(k);
        }
        Self::finished(mesh, wall, &l, singular, o)
    }

    /// The field of a section whose singular points are known about
    /// where they lie: no start is made, the points are refined from
    /// the places given. For a field that is laid again after some of
    /// its points were taken onto the wall as rounded corners: the
    /// points that stay keep their places, where a new start could lose
    /// one that lies close to a wall.
    pub fn with_points(
        outline: &[P2],
        corners: &[usize],
        rounded: &[(usize, i32)],
        holes: &[Hole<'_>],
        singular: &[Singular],
        o: &Options,
    ) -> Result<Self, String> {
        let mesh = Mesh::new(outline, corners, rounded, holes, o.wall_points)?;
        let wall = WallAngle::new(&mesh);
        let (l, _) = mesh.laplacian();
        Self::finished(mesh, wall, &l, singular.to_vec(), o)
    }

    /// The field from the singular points of its start: their indices
    /// checked against the corners, the quarter turns on the holes
    /// chosen and the points refined.
    fn finished(
        mesh: Mesh,
        mut wall: WallAngle,
        l: &Csr,
        mut singular: Vec<Singular>,
        o: &Options,
    ) -> Result<Self, String> {
        let sum: i32 = singular.iter().map(|s| s.index).sum();
        if sum != wall.total {
            return Err(format!(
                "the corners of the section do not add up to a block layout: one of them turns by far more or less than a quarter turn (a knife edge, a very flat corner), which no block corner stands for, or the field has a singular point closer to a wall than its mesh resolves (a small rounding, a thin body) (singular points of total index {sum} where the corners call for {})",
                wall.total
            ));
        }
        // The quarter turns on the holes are chosen for the places of the
        // start, the points are moved, and the choice is looked at again:
        // points that have moved far can call for another.
        let harmonic = HoleMeasures::new(&mesh, l);
        let mut regular = Vec::new();
        for _ in 0..3 {
            wall.offset = harmonic.quarter_turns(&mesh, l, &wall, &singular);
            regular = refine(&mesh, l, &wall, &mut singular, o.refine_steps)?;
            if harmonic.quarter_turns(&mesh, l, &wall, &singular) == wall.offset {
                break;
            }
        }
        Ok(Self {
            mesh,
            wall,
            regular,
            singular,
        })
    }

    /// The mesh size the field was solved with.
    pub fn mesh_size(&self) -> f64 {
        self.mesh.h
    }

    /// The wall as the field sees it: counter-clockwise, resampled.
    pub fn wall(&self) -> &[P2] {
        &self.mesh.points[..self.mesh.wall]
    }

    /// The length of the wall.
    pub fn perimeter(&self) -> f64 {
        self.mesh.outline.perimeter()
    }

    /// The point of the wall nearest to `p`, and its distance.
    pub fn nearest_wall(&self, p: P2) -> (P2, f64) {
        let (arc, distance) = self.mesh.outline.nearest(p);
        (self.mesh.outline.at_arc(arc), distance)
    }

    /// The cross angle at `p` (one of its four directions), and the
    /// triangle `p` is in; `None` outside the section.
    fn angle(&self, p: P2, hint: usize) -> Option<(f64, usize)> {
        let (t, w) = self.mesh.locate(p, hint)?;
        let tri = self.mesh.tris[t];
        let mut a: f64 = (0..3).map(|k| w[k] * self.regular[tri[k]]).sum();
        for s in &self.singular {
            let d = sub(p, s.at);
            a += 0.25 * s.index as f64 * d[1].atan2(d[0]);
        }
        for s in self.wall.poles(&self.mesh) {
            let d = sub(p, s.at);
            a += 0.25 * s.index as f64 * d[1].atan2(d[0]);
        }
        Some((a, t))
    }

    /// The direction of the cross at `p` nearest to `along`.
    pub fn direction(&self, p: P2, along: P2) -> Option<P2> {
        self.direction_from(p, along, 0).map(|(d, _)| d)
    }

    fn direction_from(&self, p: P2, along: P2, hint: usize) -> Option<(P2, usize)> {
        let (a, t) = self.angle(p, hint)?;
        let mut best = unit(a);
        for k in 1..4 {
            let d = unit(a + k as f64 * FRAC_PI_2);
            if dot(d, along) > dot(best, along) {
                best = d;
            }
        }
        Some((best, t))
    }

    /// Where the step from `p` (inside) to `q` (outside) meets the wall,
    /// as an arc length; `after` leaves out the wall at `p` itself (a
    /// share of the step) for a step that starts on the wall.
    fn wall_hit(&self, p: P2, q: P2, after: f64) -> (f64, P2) {
        let m = &self.mesh;
        let d = sub(q, p);
        let mut best: Option<(f64, f64)> = None;
        for i in 0..m.wall {
            let (a, b) = (m.outline.points[i], m.outline.points[m.outline.next(i)]);
            let e = sub(b, a);
            let det = cross(d, e);
            if det.abs() < 1e-300 {
                continue;
            }
            let t = cross(sub(a, p), e) / det;
            let u = cross(sub(a, p), d) / det;
            if (-1e-9..=1.0 + 1e-9).contains(&u) && t >= after && best.is_none_or(|(s, _)| t < s) {
                best = Some((
                    t,
                    m.outline.arc[i]
                        + u.clamp(0.0, 1.0) * (m.outline.arc[i + 1] - m.outline.arc[i]),
                ));
            }
        }
        let arc = match best {
            Some((_, arc)) => arc,
            // no crossing found (a graze): the wall point nearest to q
            None => m.outline.nearest(q).0,
        };
        (arc, m.outline.at_arc(arc))
    }

    /// Follow the field from `from` in the direction `dir` (step 4).
    fn trace(&self, start: Start, from: P2, dir: P2, catch: Catch) -> Separatrix {
        let m = &self.mesh;
        let step = 0.5 * m.h;
        let capture = catch.point * m.h;
        // lines that are not caught say where they really meet the wall
        let free = catch.corner <= 0.0;
        let own = match start {
            Start::Singular(i) => i,
            Start::Corner(_) => NONE,
        };
        // a line that reaches a sharp corner ends there, as at a singular
        // point: one that passes it runs on along the wall beyond it
        let corners: Vec<(usize, P2)> = (0..m.wall)
            .filter(|&i| m.outline.sharp[i])
            .map(|i| (i, m.outline.point(i)))
            .collect();
        let mut points = vec![from];
        let mut p = add(from, mul(dir, m.h));
        let mut d = dir;
        let mut hint = 0;
        let mut travelled = m.h;
        // a line longer than this goes round and round
        let limit = 4.0 * self.perimeter();
        if self.angle(p, hint).is_none() {
            let after = if free && matches!(start, Start::Corner(_)) {
                1e-6
            } else {
                -1e-9
            };
            let (arc, at) = self.wall_hit(from, p, after);
            points.push(at);
            return Separatrix {
                start,
                end: End::Wall(arc),
                points,
            };
        }
        points.push(p);
        let end = loop {
            if travelled > limit {
                break End::Open;
            }
            let Some((d1, t)) = self.direction_from(p, d, hint) else {
                break End::Open;
            };
            hint = t;
            let middle = add(p, mul(d1, 0.5 * step));
            let Some((d2, _)) = self.direction_from(middle, d1, hint) else {
                let (arc, at) = self.wall_hit(p, add(p, mul(d1, step)), -1e-9);
                points.push(at);
                break End::Wall(arc);
            };
            let next = add(p, mul(d2, step));
            if self.angle(next, hint).is_none() {
                let (arc, at) = self.wall_hit(p, next, -1e-9);
                points.push(at);
                break End::Wall(arc);
            }
            p = next;
            d = d2;
            travelled += step;
            let caught = self.singular.iter().enumerate().find(|(j, s)| {
                norm(sub(p, s.at)) < capture && (*j != own || travelled > 8.0 * m.h)
            });
            if let Some((j, s)) = caught {
                points.push(p);
                points.push(s.at);
                break End::Singular(j);
            }
            // within a mesh size: no cell fits between the line and the
            // corner
            if let Some(&(i, c)) = corners
                .iter()
                .find(|(_, c)| norm(sub(p, *c)) < catch.corner * m.h)
            {
                points.push(p);
                points.push(c);
                break End::Wall(m.outline.arc[i]);
            }
            points.push(p);
        };
        Separatrix { start, end, points }
    }

    /// The lines of the field from its singular points and from the
    /// corners that need one (step 4).
    pub fn separatrices(&self) -> Vec<Separatrix> {
        self.separatrices_with(Catch::default())
    }

    /// The lines of the field, each ended at a singular point or a sharp
    /// corner it comes as close to as `catch` says.
    pub fn separatrices_with(&self, catch: Catch) -> Vec<Separatrix> {
        let m = &self.mesh;
        let mut lines = Vec::new();
        for (i, s) in self.singular.iter().enumerate() {
            // the regular part of the cross angle at the point
            let Some((mut c, _)) = fit(m, &self.regular, s.at) else {
                continue;
            };
            for (j, other) in self.singular.iter().enumerate() {
                if j != i {
                    let d = sub(s.at, other.at);
                    c += 0.25 * other.index as f64 * d[1].atan2(d[0]);
                }
            }
            for other in self.wall.poles(m) {
                let d = sub(s.at, other.at);
                c += 0.25 * other.index as f64 * d[1].atan2(d[0]);
            }
            let count = 4 - s.index;
            for k in 0..count.max(0) {
                let phi = 4.0 / count as f64 * (c + k as f64 * FRAC_PI_2);
                lines.push(self.trace(Start::Singular(i), s.at, unit(phi), catch));
            }
        }
        for i in 0..m.wall {
            let count = 1 - self.wall.quarter[i];
            if !m.outline.sharp[i] || count < 1 || self.wall.quarter[i] > 0 {
                continue;
            }
            // split the inside angle of the corner evenly
            let open = PI - self.wall.turn[i];
            for k in 1..=count {
                let a = self.wall.raw[i] + open * k as f64 / (count + 1) as f64;
                lines.push(self.trace(Start::Corner(i), m.outline.point(i), unit(a), catch));
            }
        }
        lines
    }

    /// The wall as the field sees it, loop by loop: the outline
    /// counter-clockwise, then the holes clockwise.
    pub fn outline(&self) -> &Outline {
        &self.mesh.outline
    }

    /// The holes of the section.
    pub fn holes(&self) -> usize {
        self.mesh.outline.holes()
    }

    /// The quarter turns of the cross angle on each hole against the
    /// angle of its wall.
    pub fn quarter_turns(&self) -> &[i32] {
        &self.wall.offset
    }

    /// The quarter turns a layout takes at each wall point: +1, 0 or −1
    /// at a corner (a sharp one or one put on the wall), 0 elsewhere.
    pub fn corner_turns(&self) -> &[i32] {
        &self.wall.quarter
    }

    /// The layout of the section (step 5).
    pub fn layout(&self) -> Result<Layout, String> {
        if self.holes() > 0 {
            return Err("the layout of a section with holes is not built: its field and its singular points are".into());
        }
        arrange(self, self.separatrices())
    }
}

/// What a node of a layout is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NodeKind {
    /// On the wall at this arc length; `corner` at a sharp corner.
    Wall { arc: f64, corner: bool },
    /// A singular point of this index (quarter turns).
    Singular(i32),
    /// An inner node where four patches meet (two lines of the field
    /// cross).
    Crossing,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Node {
    pub at: P2,
    pub kind: NodeKind,
}

/// A layout edge with its path.
#[derive(Clone, Debug)]
pub struct Line {
    pub nodes: [usize; 2],
    pub points: Vec<P2>,
    pub on_wall: bool,
}

/// A layout of a section: four-sided patches that tile it.
#[derive(Clone, Debug)]
pub struct Layout {
    pub nodes: Vec<Node>,
    /// The patches, counter-clockwise.
    pub quads: Vec<[usize; 4]>,
    pub lines: Vec<Line>,
    pub singular: Vec<Singular>,
}

/// Where two segments cross, as their parameters.
fn crossing(a: P2, b: P2, c: P2, d: P2) -> Option<(f64, f64)> {
    let (e, f) = (sub(b, a), sub(d, c));
    let det = cross(e, f);
    if det.abs() < 1e-300 {
        return None;
    }
    let s = cross(sub(c, a), f) / det;
    let t = cross(sub(c, a), e) / det;
    ((0.0..1.0).contains(&s) && (0.0..1.0).contains(&t)).then_some((s, t))
}

/// The node a half-edge leaves: half-edge 2e runs along edge e, 2e + 1
/// against it.
pub(super) fn tail(edges: &[Line], h: usize) -> usize {
    edges[h / 2].nodes[h % 2]
}

/// The path of a half-edge, from its tail.
pub(super) fn path(edges: &[Line], h: usize) -> Vec<P2> {
    let mut p = edges[h / 2].points.clone();
    if h % 2 == 1 {
        p.reverse();
    }
    p
}

/// The inner faces of the planar graph of `edges` over `nodes` nodes, each
/// as its half-edges in order with the face on their left. At a node the
/// outgoing half-edges are sorted by their heading, taken `clear` along the
/// path; the next half-edge of a face is the one clockwise from the way
/// back. The one face of negative area, the outside, is left out.
pub(super) fn faces(nodes: usize, edges: &[Line], clear: f64) -> Vec<Vec<usize>> {
    let heading = |h: usize| -> f64 {
        let p = path(edges, h);
        let far = p
            .iter()
            .skip(1)
            .find(|q| norm(sub(**q, p[0])) >= clear)
            .unwrap_or(&p[p.len() - 1]);
        let d = sub(*far, p[0]);
        d[1].atan2(d[0])
    };
    let mut out: Vec<Vec<(f64, usize)>> = vec![Vec::new(); nodes];
    for h in 0..2 * edges.len() {
        out[tail(edges, h)].push((heading(h), h));
    }
    for o in &mut out {
        o.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    let next = |h: usize| -> usize {
        let o = &out[tail(edges, h ^ 1)];
        let at = o.iter().position(|&(_, x)| x == h ^ 1).unwrap_or(0);
        o[(at + o.len() - 1) % o.len()].1
    };
    let mut seen = vec![false; 2 * edges.len()];
    let mut found = Vec::new();
    for first in 0..2 * edges.len() {
        if seen[first] {
            continue;
        }
        let mut face = Vec::new();
        let mut area = 0.0;
        let mut h = first;
        while !seen[h] {
            seen[h] = true;
            face.push(h);
            let p = path(edges, h);
            area += 0.5 * p.windows(2).map(|w| cross(w[0], w[1])).sum::<f64>();
            h = next(h);
        }
        if area > 0.0 {
            found.push(face);
        }
    }
    found
}

/// How far apart two paths are: the largest distance of a point of
/// either from the other (Hausdorff).
fn apart(a: &[P2], b: &[P2]) -> f64 {
    let one_way = |a: &[P2], b: &[P2]| {
        a.iter()
            .map(|&p| match b {
                [only] => norm(sub(p, *only)),
                _ => b
                    .windows(2)
                    .map(|w| segment_distance(p, w[0], w[1]))
                    .fold(f64::INFINITY, f64::min),
            })
            .fold(0.0, f64::max)
    };
    one_way(a, b).max(one_way(b, a))
}

/// One line from two lines of the field that join the same two nodes from
/// opposite ends. Each follows the field where it leaves its node and
/// meets the other node only at its last step, after running a little
/// beside the other's way: from two corners at different distances from
/// the axis, each keeps its own corner's distance and jumps at the other
/// end. The line is the first where it starts and the second where it
/// ends, each point weighed by its share of the way: the two corners'
/// difference spreads along the whole line. The points are the first's,
/// the second's taken at the same share of its length.
fn blend(first: &[P2], second: &[P2]) -> Vec<P2> {
    let lengths = |p: &[P2]| -> Vec<f64> {
        let mut s = vec![0.0];
        for w in p.windows(2) {
            s.push(s[s.len() - 1] + norm(sub(w[1], w[0])));
        }
        s
    };
    let back: Vec<P2> = second.iter().rev().copied().collect();
    let (la, lb) = (lengths(first), lengths(&back));
    let (total_a, total_b) = (la[la.len() - 1], lb[lb.len() - 1]);
    let end = back[back.len() - 1];
    first
        .iter()
        .zip(&la)
        .map(|(&p, &s)| {
            let t = s / total_a;
            let want = t * total_b;
            // the piece of the second that holds that length (none at its end)
            let q = lb
                .windows(2)
                .zip(back.windows(2))
                .find(|(l, _)| want < l[1])
                .map_or(end, |(l, q)| {
                    add(q[0], mul(sub(q[1], q[0]), (want - l[0]) / (l[1] - l[0])))
                });
            add(mul(p, 1.0 - t), mul(q, t))
        })
        .collect()
}

fn arrange(field: &Field, mut lines: Vec<Separatrix>) -> Result<Layout, String> {
    let m = &field.mesh;
    let perimeter = field.perimeter();
    if lines.iter().any(|l| l.end == End::Open) {
        return Err("a line of the cross field does not end (it spirals)".into());
    }
    // a line caught by a singular point stands for the line that leaves
    // that point towards it: keep one of the two
    let mut keep = vec![true; lines.len()];
    for a in 0..lines.len() {
        let (Start::Singular(_), End::Singular(j)) = (lines[a].start, lines[a].end) else {
            continue;
        };
        if !keep[a] {
            continue;
        }
        let n = lines[a].points.len();
        let arriving = sub(lines[a].points[n - 3], lines[a].points[n - 1]);
        let partner = (0..lines.len())
            .filter(|&b| b != a && keep[b] && lines[b].start == Start::Singular(j))
            .map(|b| {
                let leaving = sub(lines[b].points[1], lines[b].points[0]);
                (
                    cross(arriving, leaving).atan2(dot(arriving, leaving)).abs(),
                    b,
                )
            })
            .min_by(|x, y| x.0.total_cmp(&y.0));
        if let Some((angle, b)) = partner
            && angle < PI / 4.0
        {
            keep[b] = false;
        }
    }
    let mut k = 0;
    lines.retain(|_| {
        k += 1;
        keep[k - 1]
    });

    // nodes: singular points, wall nodes (corners and line ends), crossings
    let mut nodes: Vec<Node> = field
        .singular
        .iter()
        .map(|s| Node {
            at: s.at,
            kind: NodeKind::Singular(s.index),
        })
        .collect();
    let mut on_wall: Vec<(f64, bool)> = (0..m.wall)
        .filter(|&i| m.outline.sharp[i])
        .map(|i| (m.outline.arc[i], true))
        .collect();
    for l in &lines {
        if let End::Wall(arc) = l.end {
            on_wall.push((arc.rem_euclid(perimeter), false));
        }
    }
    on_wall.sort_by(|a, b| a.0.total_cmp(&b.0));
    // line ends within half a mesh size of a node are that node
    let near = 0.5 * m.h;
    let mut merged: Vec<(f64, bool)> = Vec::new();
    for (arc, corner) in on_wall {
        match merged.last_mut() {
            Some(last) if arc - last.0 < near => {
                if corner && !last.1 {
                    *last = (arc, true);
                }
            }
            _ => merged.push((arc, corner)),
        }
    }
    if merged.len() > 1 {
        let (first, last) = (merged[0], merged[merged.len() - 1]);
        if first.0 + perimeter - last.0 < near {
            if last.1 && !first.1 {
                merged[0] = last;
            }
            merged.pop();
        }
    }
    if merged.len() < 2 {
        return Err("the cross field leaves the wall in one piece: no layout".into());
    }
    let wall_start = nodes.len();
    for &(arc, corner) in &merged {
        nodes.push(Node {
            at: m.outline.at_arc(arc),
            kind: NodeKind::Wall { arc, corner },
        });
    }
    let wall_node = |arc: f64| -> usize {
        let arc = arc.rem_euclid(perimeter);
        let gap = |a: f64| {
            let d = (a - arc).abs();
            d.min(perimeter - d)
        };
        let best = (0..merged.len())
            .min_by(|&a, &b| gap(merged[a].0).total_cmp(&gap(merged[b].0)))
            .unwrap_or(0);
        wall_start + best
    };

    // the nodes along each line, by their place on it
    let mut along: Vec<Vec<(f64, usize)>> = lines
        .iter()
        .map(|l| {
            let first = match l.start {
                Start::Singular(i) => i,
                Start::Corner(i) => wall_node(m.outline.arc[i]),
            };
            let last = match l.end {
                End::Singular(j) => j,
                End::Wall(arc) => wall_node(arc),
                End::Open => first,
            };
            vec![(0.0, first), ((l.points.len() - 1) as f64, last)]
        })
        .collect();
    // two lines that join the same two nodes and run within a mesh size of
    // each other are one line: the lines from two re-entrant corners on
    // one line run into each other head on, or side by side when the
    // corners are a little apart and the end of each was merged into the
    // other corner; the first is kept, and where the two left from
    // opposite nodes it takes the second's way near the second's node
    let ends = |e: &[(f64, usize)]| (e[0].1.min(e[1].1), e[0].1.max(e[1].1));
    let mut one = vec![true; lines.len()];
    for a in 0..lines.len() {
        for b in a + 1..lines.len() {
            if one[a]
                && one[b]
                && ends(&along[a]) == ends(&along[b])
                && apart(&lines[a].points, &lines[b].points) <= m.h
            {
                one[b] = false;
                if along[a][0].1 == along[b][1].1 && along[a][1].1 == along[b][0].1 {
                    lines[a].points = blend(&lines[a].points, &lines[b].points);
                }
            }
        }
    }
    let mut k = 0;
    lines.retain(|_| {
        k += 1;
        one[k - 1]
    });
    let mut k = 0;
    along.retain(|_| {
        k += 1;
        one[k - 1]
    });
    for a in 0..lines.len() {
        for b in a + 1..lines.len() {
            let (pa, pb) = (&lines[a].points, &lines[b].points);
            for i in 0..pa.len() - 1 {
                for j in 0..pb.len() - 1 {
                    let Some((s, t)) = crossing(pa[i], pa[i + 1], pb[j], pb[j + 1]) else {
                        continue;
                    };
                    // lines that share an end meet there, they do not cross
                    let (sa, sb) = (i as f64 + s, j as f64 + t);
                    let at_end = |v: f64, n: usize| v < 1e-9 || v > (n - 1) as f64 - 1e-9;
                    if at_end(sa, pa.len()) || at_end(sb, pb.len()) {
                        continue;
                    }
                    let at = add(pa[i], mul(sub(pa[i + 1], pa[i]), s));
                    // on the last stretch into a shared singular point
                    let shared = [along[a][1].1, along[a][0].1].iter().any(|n| {
                        [along[b][0].1, along[b][1].1].contains(n)
                            && norm(sub(nodes[*n].at, at)) < 2.5 * m.h
                    });
                    if shared {
                        continue;
                    }
                    nodes.push(Node {
                        at,
                        kind: NodeKind::Crossing,
                    });
                    along[a].push((sa, nodes.len() - 1));
                    along[b].push((sb, nodes.len() - 1));
                }
            }
        }
    }

    // edges: the pieces of the lines and of the wall between nodes
    let mut edges: Vec<Line> = Vec::new();
    for (l, on) in lines.iter().zip(&mut along) {
        on.sort_by(|a, b| a.0.total_cmp(&b.0));
        for w in on.windows(2) {
            let ((s0, n0), (s1, n1)) = (w[0], w[1]);
            let mut points = vec![nodes[n0].at];
            let (from, to) = (s0.floor() as usize + 1, s1.ceil() as usize);
            points.extend(l.points[from.min(to)..to].iter().copied());
            points.push(nodes[n1].at);
            points.dedup_by(|a, b| norm(sub(*a, *b)) < 1e-12 * m.h);
            if n0 != n1 && points.len() >= 2 {
                edges.push(Line {
                    nodes: [n0, n1],
                    points,
                    on_wall: false,
                });
            }
        }
    }
    for k in 0..merged.len() {
        edges.push(Line {
            nodes: [wall_start + k, wall_start + (k + 1) % merged.len()],
            points: m
                .outline
                .between(merged[k].0, merged[(k + 1) % merged.len()].0),
            on_wall: true,
        });
    }

    let mut quads = Vec::new();
    for face in faces(nodes.len(), &edges, 0.5 * m.h) {
        let corners: Vec<usize> = face.iter().map(|&h| tail(&edges, h)).collect();
        let Ok(quad) = <[usize; 4]>::try_from(corners.as_slice()) else {
            return Err(format!(
                "the lines of the cross field leave a patch with {} corners",
                corners.len()
            ));
        };
        quads.push(quad);
    }
    if quads.is_empty() {
        return Err("the cross field gives no patch".into());
    }
    Ok(Layout {
        nodes,
        quads,
        lines: edges,
        singular: field.singular.clone(),
    })
}

/// The layout of a section from its cross field: the outline (a closed
/// loop) and the indices of its sharp corners.
pub fn layout(outline: &[P2], corners: &[usize], o: &Options) -> Result<Layout, String> {
    Field::new(outline, corners, o)?.layout()
}

impl Layout {
    /// A picture of the layout: the wall, the lines, the singular points
    /// (three blocks: filled, five: open) and the corners.
    pub fn svg(&self) -> String {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in self.lines.iter().flat_map(|l| &l.points) {
            lo = [lo[0].min(p[0]), lo[1].min(p[1])];
            hi = [hi[0].max(p[0]), hi[1].max(p[1])];
        }
        let size = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-300);
        let scale = 360.0 / size;
        let (w, h) = (
            (hi[0] - lo[0]) * scale + 40.0,
            (hi[1] - lo[1]) * scale + 40.0,
        );
        let map = |p: P2| ((p[0] - lo[0]) * scale + 20.0, (hi[1] - p[1]) * scale + 20.0);
        let mut s = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w:.0}\" height=\"{h:.0}\" viewBox=\"0 0 {w:.0} {h:.0}\">\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n"
        );
        for line in &self.lines {
            let points: Vec<String> = line
                .points
                .iter()
                .map(|&p| {
                    let (x, y) = map(p);
                    format!("{x:.1},{y:.1}")
                })
                .collect();
            let (colour, width) = if line.on_wall {
                ("#202020", 2.0)
            } else {
                ("#1f5fa8", 1.4)
            };
            let _ = writeln!(
                s,
                "<polyline points=\"{}\" fill=\"none\" stroke=\"{colour}\" stroke-width=\"{width}\"/>",
                points.join(" ")
            );
        }
        for node in &self.nodes {
            let (x, y) = map(node.at);
            match node.kind {
                NodeKind::Singular(index) => {
                    let fill = if index > 0 { "#c0392b" } else { "#ffffff" };
                    let _ = writeln!(
                        s,
                        "<circle cx=\"{x:.1}\" cy=\"{y:.1}\" r=\"4\" fill=\"{fill}\" stroke=\"#c0392b\" stroke-width=\"1.5\"/>"
                    );
                }
                NodeKind::Wall { corner: true, .. } => {
                    let _ = writeln!(
                        s,
                        "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"6\" height=\"6\" fill=\"#202020\"/>",
                        x - 3.0,
                        y - 3.0
                    );
                }
                _ => {}
            }
        }
        s.push_str("</svg>\n");
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn arc(centre: P2, radius: f64, from: f64, to: f64, pieces: usize) -> Vec<P2> {
        (0..=pieces)
            .map(|k| {
                let a = from + (to - from) * k as f64 / pieces as f64;
                [centre[0] + radius * a.cos(), centre[1] + radius * a.sin()]
            })
            .collect()
    }

    /// The test sections: outline and sharp corners.
    fn section(name: &str) -> (Vec<P2>, Vec<usize>) {
        match name {
            "disc" => {
                let mut p = arc([0.0, 0.0], 1.0, 0.0, TAU, 240);
                p.pop();
                (p, vec![])
            }
            "square" => (
                vec![[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]],
                vec![0, 1, 2, 3],
            ),
            "rectangle" => (
                vec![[-3.0, -1.0], [3.0, -1.0], [3.0, 1.0], [-3.0, 1.0]],
                vec![0, 1, 2, 3],
            ),
            "triangle" => (
                (0..3)
                    .map(|k| unit(FRAC_PI_2 + TAU * k as f64 / 3.0))
                    .collect(),
                vec![0, 1, 2],
            ),
            "half" => (arc([0.0, 0.0], 1.0, 0.0, PI, 120), vec![0, 120]),
            "quarter" => {
                let mut p = vec![[0.0, 0.0]];
                p.extend(arc([0.0, 0.0], 1.0, 0.0, FRAC_PI_2, 60));
                (p, vec![0, 1, 61])
            }
            "slot" => {
                let mut p = arc([2.0, 0.0], 1.0, -FRAC_PI_2, FRAC_PI_2, 60);
                p.extend(arc([-2.0, 0.0], 1.0, FRAC_PI_2, 3.0 * FRAC_PI_2, 60));
                (p, vec![])
            }
            "ellipse" => (
                (0..240)
                    .map(|k| {
                        let a = TAU * k as f64 / 240.0;
                        [2.0 * a.cos(), a.sin()]
                    })
                    .collect(),
                vec![],
            ),
            "rounded" => {
                let r = 0.3;
                let mut p = Vec::new();
                for (k, c) in [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]]
                    .iter()
                    .enumerate()
                {
                    let centre = [c[0] * (1.0 - r), c[1] * (1.0 - r)];
                    let from = k as f64 * FRAC_PI_2;
                    p.extend(arc(centre, r, from, from + FRAC_PI_2, 15));
                }
                (p, vec![])
            }
            "ell" => (
                vec![
                    [0.0, 0.0],
                    [2.0, 0.0],
                    [2.0, 1.0],
                    [1.0, 1.0],
                    [1.0, 2.0],
                    [0.0, 2.0],
                ],
                vec![0, 1, 2, 3, 4, 5],
            ),
            // the meridional section of a pipe that widens into a
            // chamber and narrows back to a pipe of the same size, its
            // axis below: the lines from the two re-entrant corners run
            // along one line, head on
            "stepped" => (
                vec![
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 1.0],
                    [8.0, 1.0],
                    [8.0, 3.0],
                    [2.0, 3.0],
                    [2.0, 1.0],
                    [0.0, 1.0],
                ],
                (0..8).collect(),
            ),
            // "stepped" with the second pipe 0.1 narrower: the lines along
            // the two pipes' walls are 0.1 apart
            "stepped_narrow" => (
                vec![
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 0.9],
                    [8.0, 0.9],
                    [8.0, 3.0],
                    [2.0, 3.0],
                    [2.0, 1.0],
                    [0.0, 1.0],
                ],
                (0..8).collect(),
            ),
            // a pipe, a chamber that steps out twice, and a pipe 0.05
            // narrower than the first: the lines along the two pipes'
            // walls pass a tenth of a mesh size apart
            "stepped_near" => (
                vec![
                    [0.0, 0.0],
                    [30.0, 0.0],
                    [30.0, 1.2],
                    [26.0, 1.2],
                    [26.0, 5.0],
                    [22.0, 5.0],
                    [22.0, 3.0],
                    [4.0, 3.0],
                    [4.0, 1.25],
                    [0.0, 1.25],
                ],
                (0..10).collect(),
            ),
            _ => panic!("no test section {name}"),
        }
    }

    fn dump(name: &str, layout: &Layout) {
        if let Some(dir) = std::env::var_os("KOFL_SECTION_OUT") {
            let path = std::path::Path::new(&dir).join(format!("{name}.svg"));
            std::fs::write(path, layout.svg()).unwrap();
        }
    }

    fn coarse() -> Options {
        Options {
            wall_points: 120,
            ..Options::default()
        }
    }

    /// A layout is a planar tiling by four-sided patches: Euler's formula
    /// holds, every inner line has a patch on both sides and every wall
    /// line on one, every patch is counter-clockwise.
    fn check(name: &str, layout: &Layout) {
        let (v, e, f) = (
            layout.nodes.len() as i64,
            layout.lines.len() as i64,
            layout.quads.len() as i64,
        );
        assert_eq!(v - e + f, 1, "{name}: Euler's formula");
        let wall = layout.lines.iter().filter(|l| l.on_wall).count() as i64;
        assert_eq!(4 * f, 2 * (e - wall) + wall, "{name}: sides of the patches");
        for quad in &layout.quads {
            let p = quad.map(|n| layout.nodes[n].at);
            assert!(signed_area(&p) > 0.0, "{name}: a patch is turned over");
            for k in 0..4 {
                let pair = [quad[k], quad[(k + 1) % 4]];
                assert!(
                    layout
                        .lines
                        .iter()
                        .any(|l| l.nodes == pair || l.nodes == [pair[1], pair[0]]),
                    "{name}: a patch side is no line"
                );
            }
        }
        dump(name, layout);
    }

    fn singular_nodes(layout: &Layout, quad: &[usize; 4]) -> usize {
        quad.iter()
            .filter(|&&n| matches!(layout.nodes[n].kind, NodeKind::Singular(_)))
            .count()
    }

    /// Keep: on a disc the singular points sit where the field energy is
    /// smallest, the corners of a square at (3/11)^(1/8) = 0.850 of the
    /// radius (the renormalised energy of four points of index 1/4 in a
    /// disc), whatever the mesh; the layout is the O-grid, a core patch
    /// between the four points and four ring patches. Dropping the
    /// refinement breaks it: the start alone leaves the points where the
    /// mesh pins them, at 0.75 to 0.82 of the radius depending on the mesh
    /// size (checked below). No other test compares a place with a theory
    /// value.
    #[test]
    fn a_disc_gets_the_o_grid_at_the_radius_of_the_theory() {
        let (outline, corners) = section("disc");
        let theory = (3.0f64 / 11.0).powf(0.125);
        for options in [Options::default(), coarse()] {
            let field = Field::new(&outline, &corners, &options).unwrap();
            assert_eq!(field.singular.len(), 4);
            let mut angles = Vec::new();
            for s in &field.singular {
                assert_eq!(s.index, 1);
                let r = norm(s.at);
                assert!((r - theory).abs() < 0.01, "radius {r}, theory {theory}");
                angles.push(s.at[1].atan2(s.at[0]));
            }
            angles.sort_by(f64::total_cmp);
            for k in 0..4 {
                let step = wrap(angles[(k + 1) % 4] - angles[k]).rem_euclid(TAU);
                assert!((step - FRAC_PI_2).abs() < 0.03, "{step} between two points");
            }
            let layout = field.layout().unwrap();
            check("disc", &layout);
            assert_eq!(layout.quads.len(), 5);
            let cores = layout
                .quads
                .iter()
                .filter(|q| singular_nodes(&layout, q) == 4)
                .count();
            let rings = layout
                .quads
                .iter()
                .filter(|q| singular_nodes(&layout, q) == 2)
                .count();
            assert_eq!((cores, rings), (1, 4), "a core and four ring patches");
        }
        let start_only = Options {
            refine_steps: 0,
            ..coarse()
        };
        let field = Field::new(&outline, &corners, &start_only).unwrap();
        assert!(
            field
                .singular
                .iter()
                .all(|s| (norm(s.at) - theory).abs() > 0.02),
            "the start alone is pinned by the mesh"
        );
    }

    /// Keep: on the sections of the template catalogue the field gives the
    /// catalogue's layout, so the two can be compared patch by patch: a
    /// section with four square corners is one patch with no singular
    /// point; a triangle is three patches around one singular point at its
    /// centroid, the lines ending at the middles of the sides (the
    /// triangle split). A wrong count of quarter turns at the corners
    /// breaks it (a singular point appears in the square, or none in the
    /// triangle); the disc test has no corners.
    #[test]
    fn catalogue_sections_get_the_catalogue_layouts() {
        for name in ["square", "rectangle"] {
            let (outline, corners) = section(name);
            let layout = layout(&outline, &corners, &coarse()).unwrap();
            check(name, &layout);
            assert!(layout.singular.is_empty(), "{name}");
            assert_eq!(layout.quads.len(), 1, "{name}");
            assert!(
                layout
                    .nodes
                    .iter()
                    .all(|n| matches!(n.kind, NodeKind::Wall { corner: true, .. }))
            );
        }
        let (outline, corners) = section("triangle");
        let layout = layout(&outline, &corners, &coarse()).unwrap();
        check("triangle", &layout);
        assert_eq!(layout.singular.len(), 1);
        assert!(norm(layout.singular[0].at) < 0.01, "at the centroid");
        assert_eq!(layout.quads.len(), 3);
        let side = 3f64.sqrt();
        for node in &layout.nodes {
            if let NodeKind::Wall { arc, corner: false } = node.kind {
                let along = (arc / side).rem_euclid(1.0);
                assert!(
                    (along - 0.5).abs() < 0.02,
                    "a line ends at {along} of a side"
                );
            }
        }
    }

    // Invariant: a rounded corner given to the field is a corner of the
    // layout on the wall as it is: the field takes its quarter turns
    // there, the singular point the smooth wall leaves beside the rounding
    // is gone, a convex one starts no line and a re-entrant one two. The
    // rounded square with the middles of its four roundings given is one
    // patch with those four points as its corners (without them: a
    // singular point beside each rounding, five patches); the L whose
    // inner corner is a fillet is three patches, as the L with a sharp
    // inner corner. A field that kept the singular points beside the
    // roundings (their indices then do not sum as the corners call for),
    // or laid the corner off the given point, breaks it. The proposal
    // tests see rounded corners only through the blocks.
    #[test]
    fn a_rounded_corner_is_a_corner_of_the_field_on_the_wall() {
        let o = Options::default();
        let (p, _) = section("rounded");
        assert_eq!(Field::new(&p, &[], &o).unwrap().singular.len(), 4);
        let given: Vec<(usize, i32)> = (0..4).map(|k| (16 * k + 8, 1)).collect();
        let f = Field::with_rounded(&p, &[], &given, &o).unwrap();
        assert!(f.singular.is_empty(), "{:?}", f.singular);
        assert!(f.separatrices().is_empty());
        let l = f.layout().unwrap();
        assert_eq!(l.quads.len(), 1);
        for &(c, _) in &given {
            assert!(
                l.nodes.iter().any(|n| {
                    matches!(n.kind, NodeKind::Wall { corner: true, .. })
                        && norm(sub(n.at, p[c])) < 1e-9
                }),
                "no corner at point {c}"
            );
        }
        // the L with its inner corner (1, 1) rounded with radius 0.3
        let mut ell: Vec<P2> = vec![[0.0, 0.0], [2.0, 0.0], [2.0, 1.0]];
        ell.extend(arc([1.3, 1.3], 0.3, -FRAC_PI_2, -PI, 12));
        ell.extend([[1.0, 2.0], [0.0, 2.0]]);
        let f = Field::with_rounded(&ell, &[0, 1, 2, 16, 17], &[(9, -1)], &o).unwrap();
        assert!(f.singular.is_empty(), "{:?}", f.singular);
        let lines = f.separatrices();
        assert_eq!(lines.len(), 2);
        assert!(lines.iter().all(|l| matches!(l.end, End::Wall(_))));
        assert_eq!(f.layout().unwrap().quads.len(), 3);
    }

    /// Keep: sections the catalogue has no template for get a layout too.
    /// A half disc (two square corners) has two singular points, mirror
    /// images of each other, and four patches; a quarter disc (three
    /// square corners) one point on its diagonal and three patches; a slot
    /// and a square with rounded corners the O-grid, their four points in
    /// the rounded ends; an ellipse four points on its long axis, lines
    /// that cross and ten patches; an L-shape no point, two lines from the
    /// re-entrant corner and three patches. Tracing, the catch at a
    /// singular point, the crossings and the faces of the graph are only
    /// run together here.
    #[test]
    fn sections_without_a_template_get_four_sided_patches() {
        let run = |name: &str| {
            let (outline, corners) = section(name);
            let layout = layout(&outline, &corners, &coarse()).unwrap();
            check(name, &layout);
            layout
        };
        let half = run("half");
        assert_eq!((half.singular.len(), half.quads.len()), (2, 4));
        let (a, b) = (half.singular[0].at, half.singular[1].at);
        assert!((a[0] + b[0]).abs() < 0.01 && (a[1] - b[1]).abs() < 0.01);
        assert!(a[1] > 0.5 && a[1] < 0.7, "{a:?}");

        let quarter = run("quarter");
        assert_eq!((quarter.singular.len(), quarter.quads.len()), (1, 3));
        let p = quarter.singular[0].at;
        assert!(
            (p[0] - p[1]).abs() < 0.01 && p[0] > 0.5 && p[0] < 0.7,
            "{p:?}"
        );

        let slot = run("slot");
        assert_eq!((slot.singular.len(), slot.quads.len()), (4, 5));
        assert!(slot.singular.iter().all(|s| s.at[0].abs() > 2.0));

        let rounded = run("rounded");
        assert_eq!((rounded.singular.len(), rounded.quads.len()), (4, 5));
        assert!(
            rounded
                .singular
                .iter()
                .all(|s| s.at[0].abs() > 0.7 && s.at[1].abs() > 0.7)
        );

        let ellipse = run("ellipse");
        assert_eq!((ellipse.singular.len(), ellipse.quads.len()), (4, 10));
        assert!(ellipse.singular.iter().all(|s| s.at[1].abs() < 0.03));
        let crossings = ellipse
            .nodes
            .iter()
            .filter(|n| n.kind == NodeKind::Crossing)
            .count();
        assert_eq!(crossings, 4);

        let ell = run("ell");
        assert_eq!((ell.singular.len(), ell.quads.len()), (0, 3));
        // the two lines leave the re-entrant corner along the walls
        let ends: Vec<P2> = ell
            .nodes
            .iter()
            .filter(|n| matches!(n.kind, NodeKind::Wall { corner: false, .. }))
            .map(|n| n.at)
            .collect();
        assert_eq!(ends.len(), 2);
        for end in ends {
            let on_left = norm(sub(end, [0.0, 1.0])) < 0.02;
            let below = norm(sub(end, [1.0, 0.0])) < 0.02;
            assert!(on_left || below, "{end:?}");
        }
    }

    /// Pin: two lines of the field that join the same two nodes and run
    /// within a mesh size of each other are one line of the layout. The
    /// meridional section of a pipe that widens into a chamber and narrows
    /// back has two re-entrant corners on one line: the line from each
    /// runs along the pipe's wall into the other, head on, and the two
    /// gave two edges between the same corners with no patch between them
    /// (the sweep then found an edge open inside the section). With the
    /// outlet pipe 0.05 narrower each line ends a tenth of a mesh size
    /// from the other corner, is merged into it, and the strip between the
    /// two lines, crossed by the line from the third corner, was a patch
    /// with three corners. Keeping both lines breaks it; no other section
    /// has two re-entrant corners.
    #[test]
    fn lines_that_join_the_same_corners_side_by_side_are_one() {
        for (name, quads) in [("stepped", 4), ("stepped_near", 7)] {
            let (outline, corners) = section(name);
            let layout = layout(&outline, &corners, &Options::default())
                .unwrap_or_else(|e| panic!("{name}: {e}"));
            check(name, &layout);
            assert_eq!(layout.singular.len(), 0, "{name}");
            assert_eq!(layout.quads.len(), quads, "{name}");
        }
    }

    /// Invariant (BS-25): two lines of the field that join the same two
    /// corners from opposite ends become one line that runs from the one
    /// corner's place to the other's, each followed near the corner it
    /// left. The meridional section of a pipe of radius 1 that widens into
    /// a chamber and narrows to a pipe of radius 0.9: the line along each
    /// pipe's wall keeps its own pipe's radius across the chamber and
    /// jumps by 0.1 within a step of the other corner. The line of the
    /// layout stays within 0.02 of the straight line between the corners.
    /// Breaking change: the first line kept as it was traced (0.1 off by
    /// the other corner: on a revolved part, the first cells after a step
    /// taper opposite ways on either side of it, 40° on a twin with an
    /// outlet pipe a fifth narrower); the second's points taken in the
    /// wrong order or the weights the wrong way round (0.1 off at both
    /// ends). The pipes of the other stepped sections are alike or 0.05
    /// apart.
    #[test]
    fn a_line_merged_from_two_corners_runs_from_the_one_to_the_other() {
        let (outline, corners) = section("stepped_narrow");
        let layout = layout(&outline, &corners, &Options::default()).unwrap();
        check("stepped_narrow", &layout);
        assert_eq!(layout.quads.len(), 4);
        let node = |p: P2| {
            (0..layout.nodes.len())
                .find(|&n| norm(sub(layout.nodes[n].at, p)) < 1e-6)
                .unwrap()
        };
        let (a, b) = (node([2.0, 1.0]), node([8.0, 0.9]));
        let line = layout
            .lines
            .iter()
            .find(|l| l.nodes == [a, b] || l.nodes == [b, a])
            .unwrap();
        let off = line
            .points
            .iter()
            .map(|p| (p[1] - (1.0 - 0.1 * (p[0] - 2.0) / 6.0)).abs())
            .fold(0.0, f64::max);
        assert!(off < 0.02, "{off} {:?}", line.points);
    }

    /// Keep: the field lies along the wall: a little inside the wall one
    /// direction of the cross is the wall's tangent, on a curved wall and
    /// beside a singular point that sits close to it. A wrong sign or
    /// branch of the arg terms in the wall values of the harmonic part
    /// breaks it while the counts of the other tests can survive.
    #[test]
    fn the_field_lies_along_the_wall() {
        for name in ["disc", "rounded", "half"] {
            let (outline, corners) = section(name);
            let field = Field::new(&outline, &corners, &coarse()).unwrap();
            let wall = field.wall();
            let n = wall.len();
            let h = field.mesh_size();
            for i in 0..n {
                let (a, b) = (wall[i], wall[(i + 1) % n]);
                let tangent = mul(sub(b, a), 1.0 / norm(sub(b, a)));
                // skip the edges at a sharp corner
                let before = sub(a, wall[(i + n - 1) % n]);
                let after = sub(wall[(i + 2) % n], b);
                if cross(before, tangent).abs() > 0.2 * norm(before)
                    || cross(tangent, after).abs() > 0.2 * norm(after)
                {
                    continue;
                }
                let inward = [-tangent[1], tangent[0]];
                let p = add(mul(add(a, b), 0.5), mul(inward, 0.3 * h));
                let d = field.direction(p, tangent).unwrap();
                let off = cross(tangent, d).abs().asin().to_degrees();
                assert!(off < 4.0, "{name}: {off:.1} degrees off the wall at {p:?}");
            }
        }
    }

    /// A circle without its last point (the first again).
    fn circle(centre: P2, radius: f64, pieces: usize) -> Vec<P2> {
        let mut points = arc(centre, radius, 0.0, TAU, pieces);
        points.pop();
        points
    }

    /// The largest angle between a direction of the cross and the wall's
    /// tangent, a little inside the wall, over all smooth wall edges.
    fn off_the_walls(field: &Field) -> f64 {
        let o = field.outline();
        let h = field.mesh_size();
        let mut worst: f64 = 0.0;
        for i in 0..o.points.len() {
            let (a, b) = (o.points[i], o.points[o.next(i)]);
            let tangent = mul(sub(b, a), 1.0 / norm(sub(b, a)));
            let before = sub(a, o.points[o.prev(i)]);
            let after = sub(o.points[o.next(o.next(i))], b);
            if cross(before, tangent).abs() > 0.2 * norm(before)
                || cross(tangent, after).abs() > 0.2 * norm(after)
            {
                continue;
            }
            // the section lies to the left of every loop
            let inward = [-tangent[1], tangent[0]];
            let p = add(mul(add(a, b), 0.5), mul(inward, 0.3 * h));
            let d = field.direction(p, tangent).unwrap();
            worst = worst.max(cross(tangent, d).abs().asin().to_degrees());
        }
        worst
    }

    /// Keep: a ring has no singular point, and its field runs round it:
    /// at every radius one direction of the cross is the tangent of the
    /// circle (Poincaré–Hopf with one hole: 4 (1 − 1) = 0, and the cross
    /// angle turns once round the hole). Three rules give this and each
    /// breaks it alone. Without the turn round the hole the wall values
    /// of the harmonic part jump on the outline. Without the count of the
    /// holes in the sum of the indices the field is refused (four points
    /// wanted, none there). And the angle on the hole is known up to
    /// quarter turns only: here the wall of the hole gives it two quarter
    /// turns off the one that fits the outline, and a field built on that
    /// lies along both walls but is turned by 45° half way between them.
    /// No section with one wall has any of the three.
    #[test]
    fn a_ring_has_no_singular_point_and_its_field_runs_round() {
        let outline = circle([0.0, 0.0], 1.0, 96);
        let hole = circle([0.0, 0.0], 0.4, 48);
        let holes = [Hole {
            points: &hole,
            ..Hole::default()
        }];
        let field = Field::with_holes(&outline, &[], &[], &holes, &coarse()).unwrap();
        assert_eq!(field.holes(), 1);
        assert!(field.singular.is_empty(), "{:?}", field.singular);
        assert_eq!(field.quarter_turns()[0].rem_euclid(4), 2);
        for radius in [0.5, 0.6, 0.7, 0.8, 0.9] {
            for k in 0..12 {
                let a = TAU * k as f64 / 12.0 + 0.1;
                let p = [radius * a.cos(), radius * a.sin()];
                let tangent = [-a.sin(), a.cos()];
                let d = field.direction(p, tangent).unwrap();
                let off = cross(tangent, d).abs().asin().to_degrees();
                assert!(off < 2.0, "{off:.1} degrees off the circle at {p:?}");
            }
        }
        assert!(off_the_walls(&field) < 4.0);
        // a point in the hole is not in the section
        assert!(field.direction([0.1, 0.1], [1.0, 0.0]).is_none());
        assert!(field.layout().is_err(), "no layout with holes yet");
    }

    /// Keep: a round hole in a square gets the four points where five
    /// blocks meet, on the diagonals, at one distance from the middle and
    /// close to the hole: the O-grid round a tube in a duct. Their
    /// indices sum to 4 (1 − 1) − 4 = −4, the four quarter turns of the
    /// square's corners taken off nothing. The hole pulls a point of
    /// index −1 like a point of index 4 in its middle and pushes it off
    /// its wall, and in a wide section the two balance at 1.13 times the
    /// radius of the hole (`research/mesher-2d.md`); at this mesh size
    /// the points stay a mesh size or two off the wall, within 1.5 times
    /// the radius. A refinement without the pull of the hole in the
    /// gradient at a point leaves them where the start put them, half
    /// way to the corners or further. The ring has no point to place.
    /// The five lines that leave each point start along the cross: the
    /// turn of the field round the hole is part of the angle they start
    /// at, and without it they start 36° off, between two directions of
    /// the cross.
    #[test]
    fn a_round_hole_in_a_square_gets_four_points_on_the_diagonals() {
        let outline = vec![[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
        let hole = circle([0.0, 0.0], 0.35, 48);
        let holes = [Hole {
            points: &hole,
            ..Hole::default()
        }];
        let field =
            Field::with_holes(&outline, &[0, 1, 2, 3], &[], &holes, &Options::default()).unwrap();
        assert_eq!(field.singular.len(), 4, "{:?}", field.singular);
        let radii: Vec<f64> = field.singular.iter().map(|s| norm(s.at)).collect();
        for s in &field.singular {
            assert_eq!(s.index, -1);
            assert!(
                (s.at[0].abs() - s.at[1].abs()).abs() < 0.03,
                "off the diagonal: {:?}",
                s.at
            );
            assert!((norm(s.at) - radii[0]).abs() < 0.03, "{radii:?}");
        }
        assert!(radii[0] > 0.35 && radii[0] < 1.5 * 0.35, "{radii:?}");
        let mut quadrants: Vec<(bool, bool)> = field
            .singular
            .iter()
            .map(|s| (s.at[0] > 0.0, s.at[1] > 0.0))
            .collect();
        quadrants.sort_unstable();
        quadrants.dedup();
        assert_eq!(quadrants.len(), 4, "one point in every quadrant");
        assert!(off_the_walls(&field) < 4.0);
        // five lines leave each of the points, each along a direction of
        // the cross a mesh size on
        let lines = field.separatrices();
        assert_eq!(lines.len(), 20);
        for line in &lines {
            let d = sub(line.points[1], line.points[0]);
            let d = mul(d, 1.0 / norm(d));
            let along = field.direction(line.points[1], d).unwrap();
            let off = cross(d, along).abs().asin().to_degrees();
            assert!(off < 10.0, "a line leaves {off:.0} degrees off the cross");
        }
    }

    /// Keep: a field is laid again from points that are known, with no
    /// new start, and the points are refined from the places given. The
    /// four points of a disc, each pushed from 0.85 radii to 0.6, come
    /// back to 0.85. Round a round hole in a square the field comes back
    /// as it is from its own four points; when two of the four are taken
    /// onto the hole (the point of the hole nearest to each becomes a
    /// corner of a quarter turn less, as for a point where five blocks
    /// meet), the field laid again from the other two keeps those two
    /// in the flow, in the quadrants they were in: five lines leave each
    /// of them and two each of the corners on the hole. Points that do
    /// not add up to what the walls call for are refused.
    /// Breaks when: the points given are handed back as they are, not
    /// refined; the sum of their indices is not checked against the
    /// walls; or a corner put on a hole is not counted in what the walls
    /// call for (two points of the four would be refused).
    /// No other test sees it: every other field here starts from its
    /// own start; `mesh2d::field::of` lays its field again this way, but
    /// only its counts are tested there.
    #[test]
    fn a_field_is_laid_again_from_the_points_that_stay() {
        let disc = circle([0.0, 0.0], 1.0, 96);
        let o = Options::default();
        let own = Field::with_holes(&disc, &[], &[], &[], &o).unwrap();
        let pushed: Vec<Singular> = own
            .singular
            .iter()
            .map(|s| Singular {
                at: mul(s.at, 0.7),
                index: s.index,
            })
            .collect();
        let back = Field::with_points(&disc, &[], &[], &[], &pushed, &o).unwrap();
        assert_eq!(back.singular.len(), 4);
        for s in &back.singular {
            assert!((norm(s.at) - 0.85).abs() < 0.005, "at {}", norm(s.at));
        }

        let outline = vec![[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
        let hole = circle([0.0, 0.0], 0.35, 48);
        let o = Options {
            wall_points: 320,
            ..Options::default()
        };
        let smooth = [Hole {
            points: &hole,
            ..Hole::default()
        }];
        let lay = |holes: &[Hole<'_>], points: &[Singular]| {
            Field::with_points(&outline, &[0, 1, 2, 3], &[], holes, points, &o)
        };
        let first = Field::with_holes(&outline, &[0, 1, 2, 3], &[], &smooth, &o).unwrap();
        assert_eq!(first.singular.len(), 4);
        let again = lay(&smooth, &first.singular).unwrap();
        for (a, b) in again.singular.iter().zip(&first.singular) {
            assert!(norm(sub(a.at, b.at)) < 0.005, "{:?} for {:?}", a.at, b.at);
        }
        assert!(
            lay(&smooth, &first.singular[..3]).is_err(),
            "three points where the walls call for four"
        );
        // the first two onto the hole, each at the point nearest to it
        let onto: Vec<(usize, i32)> = first.singular[..2]
            .iter()
            .map(|s| {
                let v = (0..hole.len())
                    .min_by(|&a, &b| norm(sub(hole[a], s.at)).total_cmp(&norm(sub(hole[b], s.at))))
                    .unwrap();
                (v, -1)
            })
            .collect();
        let cornered = [Hole {
            points: &hole,
            corners: &[],
            rounded: &onto,
        }];
        let stay = &first.singular[2..];
        let two = lay(&cornered, stay).unwrap();
        assert_eq!(two.singular.len(), 2);
        for (a, b) in two.singular.iter().zip(stay) {
            assert_eq!(a.index, -1);
            assert_eq!(
                (a.at[0] > 0.0, a.at[1] > 0.0),
                (b.at[0] > 0.0, b.at[1] > 0.0),
                "a point left its quadrant: {:?} for {:?}",
                a.at,
                b.at
            );
        }
        assert_eq!(two.separatrices().len(), 2 * 5 + 2 * 2);
    }

    /// Keep: the quarter turns on the holes are those of least field
    /// energy for the places the singular points end at, not for those
    /// the start left them at. With a large and a small body in a duct
    /// the choice made for the places of the start ([2, −1]) is another
    /// than the one that fits the refined places ([2, 0]): a field kept
    /// on the first choice lies along every wall, with more energy than
    /// it needs and its lines turned between the bodies. In the sections
    /// with one hole of the other tests the choice never changes.
    #[test]
    fn the_turns_on_the_holes_fit_the_places_the_points_end_at() {
        let outline = vec![[-1.5, -1.0], [1.5, -1.0], [1.5, 1.0], [-1.5, 1.0]];
        let large = circle([-1.0, -0.5], 0.25, 40);
        let small = circle([0.85, 0.43], 0.12, 24);
        let holes = [
            Hole {
                points: &large,
                ..Hole::default()
            },
            Hole {
                points: &small,
                ..Hole::default()
            },
        ];
        let field =
            Field::with_holes(&outline, &[0, 1, 2, 3], &[], &holes, &Options::default()).unwrap();
        assert_eq!(field.singular.len(), 8, "{:?}", field.singular);
        let (l, _) = field.mesh.laplacian();
        let again = HoleMeasures::new(&field.mesh, &l).quarter_turns(
            &field.mesh,
            &l,
            &field.wall,
            &field.singular,
        );
        assert_eq!(field.quarter_turns(), again);
    }

    /// Keep: a hole with corners takes a quarter turn of the field's turn
    /// round it for each corner. A square hole in a square, side by side,
    /// has none left (4 − 4), the section needs no singular point, and
    /// the field is the same cross everywhere, along the sides. With the
    /// corners of a hole left out of its count the hole would turn the
    /// field once and four points would be wanted; with their sign taken
    /// as on the outline (where a square's corners are convex) the hole
    /// would count eight. The round holes of the other tests have no
    /// corners.
    #[test]
    fn a_square_hole_takes_the_turn_of_its_corners() {
        let outline = vec![[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
        let hole = vec![[-0.4, -0.4], [0.4, -0.4], [0.4, 0.4], [-0.4, 0.4]];
        let holes = [Hole {
            points: &hole,
            corners: &[0, 1, 2, 3],
            rounded: &[],
        }];
        let field = Field::with_holes(&outline, &[0, 1, 2, 3], &[], &holes, &coarse()).unwrap();
        assert!(field.singular.is_empty(), "{:?}", field.singular);
        for p in [
            [0.7, 0.0],
            [0.6, 0.65],
            [-0.7, 0.3],
            [0.1, -0.8],
            [0.55, -0.5],
        ] {
            let d = field.direction(p, [1.0, 0.0]).unwrap();
            assert!(d[1].abs() < 0.02, "the cross at {p:?} is turned: {d:?}");
        }
    }

    /// Keep: a hole is the same hole either way round, and wherever it is
    /// given: counter-clockwise or clockwise, the field and its singular
    /// points are the same. A hole taken as it comes (not turned so that
    /// the section lies to its left) has its wall angle half a turn off
    /// and its turn with the wrong sign.
    #[test]
    fn a_hole_is_taken_either_way_round() {
        let outline = vec![[-1.5, -1.0], [1.5, -1.0], [1.5, 1.0], [-1.5, 1.0]];
        let hole = circle([-0.3, 0.1], 0.3, 40);
        let mut turned = hole.clone();
        turned.reverse();
        let places = |hole: &[P2]| -> Vec<P2> {
            let holes = [Hole {
                points: hole,
                ..Hole::default()
            }];
            let field = Field::with_holes(&outline, &[0, 1, 2, 3], &[], &holes, &coarse()).unwrap();
            let mut at: Vec<P2> = field.singular.iter().map(|s| s.at).collect();
            at.sort_by(|a, b| a[1].atan2(a[0]).total_cmp(&b[1].atan2(b[0])));
            at
        };
        let (a, b) = (places(&hole), places(&turned));
        assert_eq!(a.len(), 4);
        assert_eq!(b.len(), 4);
        for (p, q) in a.iter().zip(&b) {
            assert!(norm(sub(*p, *q)) < 0.02, "{p:?} against {q:?}");
        }
    }

    /// Keep: the layout belongs to the shape, not to how it is given: the
    /// outline the other way round, turned by 20 degrees, a thousand times
    /// larger and moved gives the same layout. A mesh size or tolerance in
    /// absolute units, or an outline assumed counter-clockwise, breaks it.
    #[test]
    fn the_layout_does_not_depend_on_how_the_outline_is_given() {
        let (outline, _) = section("half");
        let turn = unit(20f64.to_radians());
        let mut moved: Vec<P2> = outline
            .iter()
            .map(|p| {
                [
                    1000.0 * (turn[0] * p[0] - turn[1] * p[1]) + 5000.0,
                    1000.0 * (turn[1] * p[0] + turn[0] * p[1]) - 300.0,
                ]
            })
            .collect();
        moved.reverse();
        let last = moved.len() - 1;
        let layout = layout(&moved, &[0, last], &coarse()).unwrap();
        check("half-moved", &layout);
        assert_eq!((layout.singular.len(), layout.quads.len()), (2, 4));
        let gap = norm(sub(layout.singular[0].at, layout.singular[1].at));
        assert!((gap - 1205.0).abs() < 15.0, "{gap}");
    }

    /// Keep: a section no field can be laid into is refused with a reason,
    /// not meshed into nonsense and not a panic: too few points, no area,
    /// a corner that is not a point of the outline.
    #[test]
    fn a_broken_section_is_refused() {
        let o = Options::default();
        assert!(layout(&[[0.0, 0.0], [1.0, 0.0]], &[], &o).is_err());
        assert!(layout(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]], &[], &o).is_err());
        let (outline, _) = section("square");
        assert!(layout(&outline, &[7], &o).is_err());
    }
}
