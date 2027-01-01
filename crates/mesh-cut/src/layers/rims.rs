//! Tops split along the rims of patches.
//!
//! A patch that ends inside a flat wall (the opening of a duct in an end
//! wall) has no edge the layers could find: a column over its rim would give
//! all its wall to one of the two patches, and the rim would follow the
//! background cells in steps. Here the faces of the outer cut over a
//! [`Rim`] are split along it before the columns grow:
//!
//! 1. points of the cut nearer to the rim than a part of their edges move
//!    onto it, first to its corners, as long as the cells there stay sound;
//! 2. the edges that cross the rim get a point there;
//! 3. every top is cut from one point on the rim to the next along the rim,
//!    and each piece takes the name of the wall below it.

use super::{Rim, WallBody};
use crate::Mesh;
use crate::builder::MeshBuilder;
use crate::geometry::{add, cross, dot, norm, scale, sub};
use std::collections::{BTreeMap, BTreeSet, HashMap};

type P3 = [f64; 3];
type P2 = [f64; 2];

/// A point of a top nearer to a rim than this part of its longest edge moves
/// onto it.
const SNAP: f64 = 0.35;
/// Corners of a rim that turn by more than this (sine, about 24°) get a
/// point of the cut of their own where one is near.
const CORNER: f64 = 0.4;
/// Lengths below this part of an edge are nothing.
const TINY: f64 = 1e-7;

fn distance(a: P2, b: P2) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn between(a: P2, b: P2, t: f64) -> P2 {
    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
}

/// Twice the area of the triangle `a`, `b`, `c`.
fn turn(a: P2, b: P2, c: P2) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// The place on the segment from `a` to `b` nearest to `x`, from 0 to 1.
fn nearest(a: P2, b: P2, x: P2) -> f64 {
    let (u, v) = ([b[0] - a[0], b[1] - a[1]], [x[0] - a[0], x[1] - a[1]]);
    let l = u[0] * u[0] + u[1] * u[1];
    if l > 0.0 {
        ((u[0] * v[0] + u[1] * v[1]) / l).clamp(0.0, 1.0)
    } else {
        0.0
    }
}

/// A rim in the plane of its wall.
struct Loop {
    /// A point of the plane, its normal and two directions in it.
    origin: P3,
    axes: [P3; 3],
    points: Vec<P2>,
    /// The way along the rim to each point, and its whole length.
    way: Vec<f64>,
    length: f64,
}

impl Loop {
    fn new(rim: &Rim) -> Option<Self> {
        let n = scale(rim.normal, 1.0 / norm(rim.normal));
        let a = if n[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let u = cross(n, a);
        let u = scale(u, 1.0 / norm(u));
        let mut r = Self {
            origin: *rim.points.first()?,
            axes: [u, cross(n, u), n],
            points: Vec::new(),
            way: vec![0.0],
            length: 0.0,
        };
        for &x in &rim.points {
            let p = r.flat(x);
            if r.points.last().is_none_or(|&q| distance(p, q) > 0.0) {
                r.points.push(p);
            }
        }
        let k = r.points.len();
        for i in 0..k {
            r.length += distance(r.points[i], r.points[(i + 1) % k]);
            r.way.push(r.length);
        }
        (k > 2 && r.length.is_finite()).then_some(r)
    }

    fn flat(&self, x: P3) -> P2 {
        let d = sub(x, self.origin);
        [dot(d, self.axes[0]), dot(d, self.axes[1])]
    }

    /// Height over the plane.
    fn height(&self, x: P3) -> f64 {
        dot(sub(x, self.origin), self.axes[2])
    }

    fn lift(&self, p: P2, h: f64) -> P3 {
        let d = add(scale(self.axes[0], p[0]), scale(self.axes[1], p[1]));
        add(self.origin, add(d, scale(self.axes[2], h)))
    }

    fn side(&self, i: usize) -> (P2, P2) {
        (self.points[i], self.points[(i + 1) % self.points.len()])
    }

    /// Distance of the nearest point of the rim, the way to it, and it.
    fn near(&self, x: P2) -> (f64, f64, P2) {
        let mut best = (f64::INFINITY, 0.0, x);
        for i in 0..self.points.len() {
            let (a, b) = self.side(i);
            let t = nearest(a, b, x);
            let y = between(a, b, t);
            let d = distance(x, y);
            if d < best.0 {
                best = (d, self.way[i] + t * distance(a, b), y);
            }
        }
        best
    }

    /// The point after the way `s` along the rim.
    fn at(&self, s: f64) -> P2 {
        let s = s.rem_euclid(self.length);
        let k = self.points.len();
        let i = (0..k).rfind(|&i| self.way[i] <= s).unwrap_or(0);
        let (a, b) = self.side(i);
        between(a, b, (s - self.way[i]) / distance(a, b))
    }

    /// The corners of the rim.
    fn corners(&self) -> impl Iterator<Item = P2> + '_ {
        let k = self.points.len();
        (0..k).filter_map(move |i| {
            let (a, b) = self.side((i + k - 1) % k);
            let (_, c) = self.side(i);
            (turn(a, b, c).abs() > CORNER * distance(a, b) * distance(b, c)).then_some(b)
        })
    }

    /// Where the edge from `a` to `b` crosses the rim, from 0 to 1.
    fn crossings(&self, a: P2, b: P2) -> Vec<f64> {
        let mut at: Vec<f64> = Vec::new();
        for i in 0..self.points.len() {
            let (c, d) = self.side(i);
            let (sa, sb) = (turn(c, d, a), turn(c, d, b));
            let (tc, td) = (turn(a, b, c), turn(a, b, d));
            if sa * sb < 0.0 && tc * td <= 0.0 {
                let t = sa / (sa - sb);
                if t > TINY && t < 1.0 - TINY && at.iter().all(|s| (s - t).abs() > TINY) {
                    at.push(t);
                }
            }
        }
        at.sort_by(f64::total_cmp);
        at
    }
}

/// Whether `x` lies inside the ring, farther than `tol` from its edges.
fn inside(ring: &[P2], x: P2, tol: f64) -> bool {
    let mut odd = false;
    for i in 0..ring.len() {
        let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
        if distance(x, between(a, b, nearest(a, b, x))) < tol {
            return false;
        }
        if (a[1] > x[1]) != (b[1] > x[1])
            && x[0] < a[0] + (x[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
        {
            odd = !odd;
        }
    }
    odd
}

/// The ring `r` from place `i` to place `j`.
fn chain(r: &[u32], i: usize, j: usize) -> Vec<u32> {
    let k = r.len();
    let len = (j + k - i) % k;
    (0..=len).map(|d| r[(i + d) % k]).collect()
}

/// `ring` with the points put into its edges (from the lower point of each).
fn with_points(ring: &[u32], into: &HashMap<(u32, u32), Vec<u32>>) -> Vec<u32> {
    let mut out = Vec::with_capacity(ring.len());
    for i in 0..ring.len() {
        let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
        out.push(a);
        if let Some(v) = into.get(&(a.min(b), a.max(b))) {
            if a < b {
                out.extend(v);
            } else {
                out.extend(v.iter().rev());
            }
        }
    }
    out
}

/// Which cells of `cells` a centre sees whole: every triangle of the fans of
/// their faces is turned away from the cell's centroid.
fn sound(mesh: &Mesh, points: &[P3], cells: &[usize]) -> Vec<bool> {
    let one = |&c: &usize| {
        let faces: Vec<(usize, bool)> = mesh.cell_face_iter(c).collect();
        let fan = |f: usize| {
            let r = mesh.face(f);
            let m = r.iter().fold([0.0; 3], |m, &i| add(m, points[i as usize]));
            (r, scale(m, 1.0 / r.len() as f64))
        };
        let tets = |apex: P3| {
            let mut v = Vec::new();
            for &(f, neighbour) in &faces {
                let (r, m) = fan(f);
                for i in 0..r.len() {
                    let (p, q) = (points[r[i] as usize], points[r[(i + 1) % r.len()] as usize]);
                    let s = dot(sub(m, apex), cross(sub(p, apex), sub(q, apex)));
                    let middle = scale(add(add(apex, m), add(p, q)), 0.25);
                    v.push((if neighbour { -s } else { s }, middle));
                }
            }
            v
        };
        let start = scale(
            faces.iter().fold([0.0; 3], |s, &(f, _)| add(s, fan(f).1)),
            1.0 / faces.len() as f64,
        );
        let (mut volume, mut centre) = (0.0, [0.0; 3]);
        for (v, x) in tets(start) {
            volume += v;
            centre = add(centre, scale(x, v));
        }
        volume > 0.0
            && tets(scale(centre, 1.0 / volume))
                .iter()
                .all(|t| t.0 > -1e-9 * volume)
    };
    cells.iter().map(one).collect()
}

/// Splits the wall faces of `mesh` (those of the boundaries from
/// `first_wall` on) along `rims`.
pub(super) fn split(
    mesh: &Mesh,
    body: &dyn WallBody,
    rims: &[Rim],
    first_wall: usize,
) -> Result<Mesh, String> {
    let start = mesh.boundaries[first_wall].start;
    let mut points = mesh.points.clone();
    let mut into: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    let mut parts: BTreeMap<usize, Vec<Vec<u32>>> = BTreeMap::new();
    // points on the sides of the mesh stay where they are
    let held: BTreeSet<u32> = (mesh.n_interior_faces()..start)
        .flat_map(|f| mesh.face(f).iter().copied())
        .collect();
    for rim in rims.iter().filter_map(Loop::new) {
        let tops = over(mesh, &points, body, &rim, start);
        settle(mesh, &mut points, &rim, &tops, &held);
        for &f in &tops {
            // a top under two rims is cut by the first and then by the next
            let pieces = parts
                .remove(&f)
                .unwrap_or_else(|| vec![mesh.face(f).to_vec()]);
            let mut out = Vec::new();
            for r in pieces {
                let r = with_points(&r, &into);
                for i in 0..r.len() {
                    let (a, b) = (r[i], r[(i + 1) % r.len()]);
                    let key = (a.min(b), a.max(b));
                    if into.contains_key(&key) {
                        continue;
                    }
                    let (xa, xb) = (points[key.0 as usize], points[key.1 as usize]);
                    let new: Vec<u32> = rim
                        .crossings(rim.flat(xa), rim.flat(xb))
                        .into_iter()
                        .map(|t| {
                            points.push(add(xa, scale(sub(xb, xa), t)));
                            points.len() as u32 - 1
                        })
                        .collect();
                    if !new.is_empty() {
                        into.insert(key, new);
                    }
                }
                cut(&rim, with_points(&r, &into), &mut points, &mut out);
            }
            parts.insert(f, out);
        }
    }
    let mut b = MeshBuilder::new(points.clone(), mesh.n_cells);
    b.allow_shared_pairs();
    b.set_zones(mesh.zones.clone(), mesh.cell_zone.clone());
    for bd in &mesh.boundaries {
        b.declare_boundary(&bd.name);
    }
    // (an edge may have been split twice)
    let full = |r: &[u32]| {
        let mut r = r.to_vec();
        loop {
            let s = with_points(&r, &into);
            if s.len() == r.len() {
                return r;
            }
            r = s;
        }
    };
    for f in 0..mesh.n_faces() {
        let ring = mesh.face(f);
        if f < mesh.n_interior_faces() {
            b.add_interior(&full(ring), mesh.owner[f], mesh.neighbour[f]);
            continue;
        }
        let k = mesh.boundary_of(f).ok_or("a face without a boundary")?;
        let name = &mesh.boundaries[k].name;
        match parts.get(&f) {
            Some(pieces) if pieces.len() > 1 => {
                for r in pieces {
                    let r = full(r);
                    let (_, c) = crate::geometry::polygon_area_centroid(&points, &r);
                    let wall = body.closest(c).map_or(c, |w| w.point);
                    let name = &mesh.boundaries[first_wall + body.patch(wall)].name;
                    b.add_boundary(&r, mesh.owner[f], name);
                }
            }
            _ => b.add_boundary(&full(ring), mesh.owner[f], name),
        }
    }
    b.finish()
}

/// The tops that lie over the wall of a rim and near it.
fn over(mesh: &Mesh, points: &[P3], body: &dyn WallBody, rim: &Loop, start: usize) -> Vec<usize> {
    (start..mesh.n_faces())
        .filter(|&f| {
            let r = mesh.face(f);
            let x = |i: usize| points[r[i] as usize];
            let size = (1..r.len())
                .map(|i| norm(sub(x(i), x(0))))
                .fold(0.0, f64::max);
            rim.near(rim.flat(x(0))).0 < 2.0 * size
                && (0..r.len()).all(|i| {
                    body.closest(x(i)).is_some_and(|w| {
                        dot(w.normal, rim.axes[2]) > 0.9999
                            && rim.height(w.point).abs() < 1e-5 * size
                    })
                })
        })
        .collect()
}

/// Moves the points of `tops` that are close to the rim onto it.
fn settle(mesh: &Mesh, points: &mut [P3], rim: &Loop, tops: &[usize], held: &BTreeSet<u32>) {
    let mut size: BTreeMap<u32, f64> = BTreeMap::new();
    for &f in tops {
        let r = mesh.face(f);
        for i in 0..r.len() {
            let (a, b) = (r[i], r[(i + 1) % r.len()]);
            let l = norm(sub(points[a as usize], points[b as usize]));
            for k in [a, b] {
                let e = size.entry(k).or_insert(0.0);
                *e = e.max(l);
            }
        }
    }
    size.retain(|k, _| !held.contains(k));
    let mut cells: HashMap<u32, Vec<usize>> = HashMap::new();
    for f in 0..mesh.n_faces() {
        for n in mesh.face(f) {
            if size.contains_key(n) {
                let c = cells.entry(*n).or_default();
                c.push(mesh.owner[f] as usize);
                c.extend(mesh.neighbour.get(f).map(|&n| n as usize));
            }
        }
    }
    let mut go = |k: u32, to: P2| {
        let mut near = cells.get(&k).cloned().unwrap_or_default();
        near.sort_unstable();
        near.dedup();
        let old = points[k as usize];
        let before = sound(mesh, points, &near);
        points[k as usize] = rim.lift(to, rim.height(old));
        let after = sound(mesh, points, &near);
        let worse = before.iter().zip(after).any(|(&b, a)| b && !a);
        if worse {
            points[k as usize] = old;
        }
        !worse
    };
    let mut done = BTreeSet::new();
    let flat: BTreeMap<u32, P2> = size
        .keys()
        .map(|&k| (k, rim.flat(mesh.points[k as usize])))
        .collect();
    for c in rim.corners() {
        let near = flat
            .iter()
            .filter(|(k, _)| !done.contains(*k))
            .min_by(|a, b| distance(*a.1, c).total_cmp(&distance(*b.1, c)));
        if let Some((&k, &p)) = near
            && distance(p, c) < 1.5 * SNAP * size[&k]
            && go(k, c)
        {
            done.insert(k);
        }
    }
    for (&k, &l) in &size {
        let (d, _, y) = rim.near(flat[&k]);
        if d < SNAP * l && !done.contains(&k) {
            go(k, y);
        }
    }
}

/// Cuts `ring` along the rim, from one of its points on the rim to the next,
/// until no part of the rim is left inside a piece.
fn cut(rim: &Loop, ring: Vec<u32>, points: &mut Vec<P3>, out: &mut Vec<Vec<u32>>) {
    let size = ring
        .iter()
        .map(|&i| norm(sub(points[i as usize], points[ring[0] as usize])))
        .fold(0.0, f64::max);
    let mut todo = vec![ring];
    while let Some(r) = todo.pop() {
        let p: Vec<P2> = r.iter().map(|&i| rim.flat(points[i as usize])).collect();
        // its points on the rim, in the order of the rim
        let mut hit: Vec<(f64, usize)> = p
            .iter()
            .enumerate()
            .filter_map(|(k, &x)| {
                let (d, s, _) = rim.near(x);
                (d < TINY * size).then_some((s, k))
            })
            .collect();
        hit.sort_by(|a, b| a.0.total_cmp(&b.0));
        let next = (0..hit.len()).filter(|_| hit.len() > 1).find_map(|i| {
            let (a, b) = (hit[i], hit[(i + 1) % hit.len()]);
            let d = (b.0 - a.0).rem_euclid(rim.length);
            (d > TINY * size && inside(&p, rim.at(a.0 + 0.5 * d), 1e-4 * size)).then_some((a, b, d))
        });
        let Some((a, b, d)) = next else {
            out.push(r);
            continue;
        };
        // the points of the rim on the way, at the height of the top
        let h = r
            .iter()
            .map(|&i| rim.height(points[i as usize]))
            .sum::<f64>()
            / r.len() as f64;
        let mut way: Vec<(f64, P2)> = rim
            .points
            .iter()
            .zip(&rim.way)
            .map(|(&q, s)| ((s - a.0).rem_euclid(rim.length), q))
            .filter(|(s, _)| *s > 1e-6 * size && *s < d - 1e-6 * size)
            .collect();
        way.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mid: Vec<u32> = way
            .into_iter()
            .map(|(_, q)| {
                points.push(rim.lift(q, h));
                points.len() as u32 - 1
            })
            .collect();
        let mut one = chain(&r, a.1, b.1);
        one.extend(mid.iter().rev());
        let mut two = chain(&r, b.1, a.1);
        two.extend(&mid);
        todo.push(one);
        todo.push(two);
    }
}
