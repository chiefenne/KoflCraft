//! Heal repairs: each a call of its own that returns the new soup and
//! maps from new to old points and triangles, so the caller keeps its
//! patches, colours and line marks (HEAL-03).
//!
//! Methods (`research/heal.md`): the weld joins points as the check does;
//! a hole is filled by ear clipping of its projection on the loop's
//! plane, made Delaunay by Lawson's edge flips, and for a smooth fill
//! refined and faired as in Liepa, "Filling holes in meshes" (SGP 2003):
//! centroid splits where a triangle is larger than the edge lengths
//! around it ask, edge flips, then the new points moved to a thin-plate
//! (bi-Laplacian) surface with the loop and one ring of the walls
//! around it fixed. A non-manifold edge is split by pairing the
//! triangles around it in angular order, each with a neighbour that runs
//! the edge the other way, and giving every fan of triangles around one
//! of its points its own copy of that point (the "cutting and stitching"
//! of Guéziec, Taubin, Lazarus and Horn, IEEE TVCG 2001).

use crate::heal::{Fill, HealError, HealOptions, check, loop_plane, topology, weld_points};
use crate::surface::{NONE, Point, add, cross, dot, norm, scale, sub};
use serde::{Deserialize, Serialize};
/// Gauss-Seidel sweeps of the fairing at most; it stops sooner when no
/// point moves more than 1e-7 of the loop's mean edge.
const FAIR_ITERS: usize = 2000;
use std::collections::HashMap;
use std::fmt;

/// The result of a repair: the new soup and where each part came from.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Repaired {
    pub points: Vec<Point>,
    pub triangles: Vec<[u32; 3]>,
    /// For every new point the old point it is (or was moved from), or
    /// [`NONE`] for a point the repair made.
    pub point_from: Vec<u32>,
    /// For every new triangle the old triangle it is, or [`NONE`] for a
    /// triangle the repair made (a cap).
    pub triangle_from: Vec<u32>,
}

impl Repaired {
    /// The soup unchanged.
    fn same(points: &[Point], triangles: &[[u32; 3]]) -> Self {
        Self {
            points: points.to_vec(),
            triangles: triangles.to_vec(),
            point_from: (0..points.len() as u32).collect(),
            triangle_from: (0..triangles.len() as u32).collect(),
        }
    }

    /// Drops points no triangle uses and numbers the rest in order.
    fn compact(mut self) -> Self {
        let mut used = vec![false; self.points.len()];
        for t in &self.triangles {
            for &v in t {
                used[v as usize] = true;
            }
        }
        if used.iter().all(|&u| u) {
            return self;
        }
        let mut new = vec![NONE; self.points.len()];
        let mut points = Vec::with_capacity(self.points.len());
        let mut from = Vec::with_capacity(self.points.len());
        for (p, &u) in used.iter().enumerate() {
            if u {
                new[p] = points.len() as u32;
                points.push(self.points[p]);
                from.push(self.point_from[p]);
            }
        }
        for t in &mut self.triangles {
            *t = t.map(|v| new[v as usize]);
        }
        self.points = points;
        self.point_from = from;
        self
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum RepairError {
    /// A triangle or point number is not in the input.
    Index { what: &'static str, number: u32 },
    /// The loop has fewer than three points or a gap between two of them.
    NotALoop,
    /// The loop's projection on its plane crosses itself: no flat fill.
    LoopCrossesItself,
    /// The check under the repair failed.
    Check(HealError),
}

impl fmt::Display for RepairError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Index { what, number } => write!(f, "{what} {number} is not in the input"),
            Self::NotALoop => write!(f, "the points do not form a closed loop of border edges"),
            Self::LoopCrossesItself => write!(
                f,
                "the hole's border crosses itself seen from its plane: fill it in parts or by hand"
            ),
            Self::Check(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for RepairError {}

fn check_triangles(triangles: &[[u32; 3]], list: &[u32]) -> Result<(), RepairError> {
    match list.iter().find(|&&t| t as usize >= triangles.len()) {
        Some(&number) => Err(RepairError::Index {
            what: "triangle",
            number,
        }),
        None => Ok(()),
    }
}

/// Joins points closer than `tol` (each group into its lowest-numbered
/// point, which keeps its place) and drops the triangles that collapse.
pub fn weld(points: &[Point], triangles: &[[u32; 3]], tol: f64) -> Repaired {
    let w = weld_points(points, tol.max(0.0));
    let mut out = Repaired::same(points, &[]);
    for (t, tri) in triangles.iter().enumerate() {
        let r = tri.map(|v| w.rep[v as usize]);
        if r[0] != r[1] && r[1] != r[2] && r[0] != r[2] {
            out.triangles.push(r);
            out.triangle_from.push(t as u32);
        }
    }
    out.compact()
}

/// Removes the given triangles (and the points only they used).
pub fn remove(
    points: &[Point],
    triangles: &[[u32; 3]],
    remove: &[u32],
) -> Result<Repaired, RepairError> {
    check_triangles(triangles, remove)?;
    let mut gone = vec![false; triangles.len()];
    for &t in remove {
        gone[t as usize] = true;
    }
    let mut out = Repaired::same(points, &[]);
    for (t, tri) in triangles.iter().enumerate() {
        if !gone[t] {
            out.triangles.push(*tri);
            out.triangle_from.push(t as u32);
        }
    }
    Ok(out.compact())
}

/// Takes triangles without area out of a surface without opening it.
/// One whose corners fell together is dropped. One that is flat (a corner
/// on its longest edge) gets that edge flipped: it and its neighbour
/// become two triangles with area in the neighbour's plane, as Botsch and
/// Kobbelt, "A robust procedure to eliminate degenerate faces from
/// triangle meshes" (VMV 2001), treat their caps. Returns how many are
/// left because a flip would fold the surface or no neighbour is there.
pub fn remove_flat(
    points: &[Point],
    triangles: &[[u32; 3]],
    flat: &[u32],
) -> Result<(Repaired, usize), RepairError> {
    check_triangles(triangles, flat)?;
    let key = |a: u32, b: u32| [a.min(b), a.max(b)];
    let mut tris = triangles.to_vec();
    let mut from: Vec<u32> = (0..triangles.len() as u32).collect();
    let collapsed = |t: &[u32; 3]| t[0] == t[1] || t[1] == t[2] || t[0] == t[2];
    let mut at: HashMap<[u32; 2], Vec<u32>> = HashMap::new();
    for (t, tri) in tris.iter().enumerate() {
        if !collapsed(tri) {
            for k in 0..3 {
                at.entry(key(tri[k], tri[(k + 1) % 3]))
                    .or_default()
                    .push(t as u32);
            }
        }
    }
    let height = |t: [u32; 3]| {
        let p = t.map(|v| points[v as usize]);
        let longest = (0..3)
            .map(|k| norm(sub(p[(k + 1) % 3], p[k])))
            .fold(0.0, f64::max);
        let twice = norm(cross(sub(p[1], p[0]), sub(p[2], p[0])));
        if longest > 0.0 {
            twice / (longest * longest)
        } else {
            0.0
        }
    };
    let mut left: Vec<u32> = flat
        .iter()
        .copied()
        .filter(|&t| !collapsed(&tris[t as usize]))
        .collect();
    left.sort_unstable();
    left.dedup();
    // a flat triangle beside another one waits until that one is flipped
    loop {
        let before = left.len();
        let mut later = Vec::new();
        for t in left {
            let tri = tris[t as usize];
            let long = (0..3)
                .max_by(|&i, &j| {
                    let l = |k: usize| {
                        norm(sub(
                            points[tri[(k + 1) % 3] as usize],
                            points[tri[k] as usize],
                        ))
                    };
                    l(i).total_cmp(&l(j)).then(j.cmp(&i))
                })
                .unwrap_or(0);
            let (a, b, c) = (tri[long], tri[(long + 1) % 3], tri[(long + 2) % 3]);
            let s = match at.get(&key(a, b)).map(Vec::as_slice) {
                Some(&[x, y]) => {
                    if x == t {
                        y
                    } else {
                        x
                    }
                }
                _ => {
                    later.push(t);
                    continue;
                }
            };
            let other = tris[s as usize];
            let d = other.into_iter().find(|&v| v != a && v != b);
            // the neighbour runs along the edge the other way
            let wound = (0..3).any(|k| other[k] == b && other[(k + 1) % 3] == a);
            let Some(d) = d.filter(|&d| {
                wound && d != c && at.get(&key(c, d)).is_none_or(Vec::is_empty) && {
                    let old = height(tri).min(height(other));
                    height([a, d, c]).min(height([d, b, c])) > old
                }
            }) else {
                later.push(t);
                continue;
            };
            for (n, was) in [(t, tri), (s, other)] {
                for k in 0..3 {
                    if let Some(l) = at.get_mut(&key(was[k], was[(k + 1) % 3])) {
                        l.retain(|&x| x != n);
                    }
                }
            }
            tris[t as usize] = [a, d, c];
            tris[s as usize] = [d, b, c];
            from[t as usize] = from[s as usize];
            for n in [t, s] {
                let now = tris[n as usize];
                for k in 0..3 {
                    at.entry(key(now[k], now[(k + 1) % 3])).or_default().push(n);
                }
            }
        }
        left = later;
        if left.is_empty() || left.len() == before {
            break;
        }
    }
    let mut out = Repaired::same(points, &[]);
    for (tri, f) in tris.into_iter().zip(from) {
        if !collapsed(&tri) {
            out.triangles.push(tri);
            out.triangle_from.push(f);
        }
    }
    Ok((out.compact(), left.len()))
}

/// Removes a fin (the triangles of a `Fin` item).
pub fn remove_fin(
    points: &[Point],
    triangles: &[[u32; 3]],
    fin: &[u32],
) -> Result<Repaired, RepairError> {
    remove(points, triangles, fin)
}

/// Removes loose pieces (the triangles of `LoosePiece` items).
pub fn remove_pieces(
    points: &[Point],
    triangles: &[[u32; 3]],
    pieces: &[u32],
) -> Result<Repaired, RepairError> {
    remove(points, triangles, pieces)
}

/// Turns the given triangles round.
pub fn flip(
    points: &[Point],
    triangles: &[[u32; 3]],
    flip: &[u32],
) -> Result<Repaired, RepairError> {
    check_triangles(triangles, flip)?;
    let mut out = Repaired::same(points, triangles);
    let mut done = vec![false; triangles.len()];
    for &t in flip {
        if !std::mem::replace(&mut done[t as usize], true) {
            out.triangles[t as usize].swap(1, 2);
        }
    }
    Ok(out)
}

/// Winds every piece consistently and every closed shell outward (a
/// cavity inward), as the check judges them with `options`.
pub fn orient_outward(
    points: &[Point],
    triangles: &[[u32; 3]],
    options: &HealOptions<'_>,
) -> Result<Repaired, RepairError> {
    let o = HealOptions {
        self_intersections: false,
        patches: None,
        ..*options
    };
    let report = check(points, triangles, &o).map_err(RepairError::Check)?;
    let mut turn = vec![false; triangles.len()];
    for item in report.winding.iter().chain(&report.inward_shells) {
        if item.default_option == crate::heal::Repair::ByHand {
            continue;
        }
        for &t in &item.triangles {
            turn[t as usize] ^= true;
        }
    }
    let list: Vec<u32> = (0..triangles.len() as u32)
        .filter(|&t| turn[t as usize])
        .collect();
    flip(points, triangles, &list)
}

/// Moves the points of the given triangles onto their least-squares
/// plane (an almost planar patch made flat). Triangles beside the patch
/// that share its points follow them.
pub fn flatten(
    points: &[Point],
    triangles: &[[u32; 3]],
    patch: &[u32],
) -> Result<Repaired, RepairError> {
    check_triangles(triangles, patch)?;
    let mut ids: Vec<u32> = patch.iter().flat_map(|&t| triangles[t as usize]).collect();
    ids.sort_unstable();
    ids.dedup();
    let (c, n, _) = crate::heal::best_plane(points, &ids);
    let mut out = Repaired::same(points, triangles);
    for &p in &ids {
        let q = points[p as usize];
        out.points[p as usize] = sub(q, scale(n, dot(sub(q, c), n)));
    }
    Ok(out)
}

// ------------------------------------------------------------ openings

/// A hole seen as an opening: its best plane and the flat cap that
/// closes it, on the loop's own points.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Opening {
    /// The loop's points in walking order, turned so the cap is wound
    /// like the walls around it.
    pub points: Vec<u32>,
    pub centre: Point,
    /// The cap's normal (pointing out of the body when the walls do).
    pub normal: Point,
    /// The largest distance of a loop point from the plane.
    pub off_plane: f64,
    pub area: f64,
    /// The cap triangles, on the loop's points.
    pub triangles: Vec<[u32; 3]>,
}

/// The loop as an opening: plane and flat cap (HEAL-04).
pub fn opening(
    points: &[Point],
    triangles: &[[u32; 3]],
    loop_points: &[u32],
) -> Result<Opening, RepairError> {
    if loop_points.len() < 3 {
        return Err(RepairError::NotALoop);
    }
    if let Some(&number) = loop_points.iter().find(|&&p| p as usize >= points.len()) {
        return Err(RepairError::Index {
            what: "point",
            number,
        });
    }
    // the walls use the loop's first edge in one direction: the cap uses
    // it the other way
    let mut ids = loop_points.to_vec();
    let (a, b) = (ids[0], ids[1]);
    let forward = triangles
        .iter()
        .any(|t| (0..3).any(|k| t[k] == a && t[(k + 1) % 3] == b));
    let backward = triangles
        .iter()
        .any(|t| (0..3).any(|k| t[k] == b && t[(k + 1) % 3] == a));
    if !forward && !backward {
        return Err(RepairError::NotALoop);
    }
    if forward {
        ids.reverse();
    }
    let (centre, mut normal, off_plane) = loop_plane(points, &ids);
    let cap = ear_clip(points, &ids, normal)?;
    let cap = delaunay_flips_2d(points, &ids, cap, normal);
    let area: f64 = cap
        .iter()
        .map(|t| {
            let [p, q, r] = t.map(|v| points[v as usize]);
            0.5 * norm(cross(sub(q, p), sub(r, p)))
        })
        .sum();
    // the cap's own normal, from its winding
    let mut sum = [0.0; 3];
    for t in &cap {
        let [p, q, r] = t.map(|v| points[v as usize]);
        sum = add(sum, cross(sub(q, p), sub(r, p)));
    }
    if dot(sum, normal) < 0.0 {
        normal = scale(normal, -1.0);
    }
    Ok(Opening {
        points: ids,
        centre,
        normal,
        off_plane,
        area,
        triangles: cap,
    })
}

/// 2D coordinates of a point in the plane with this normal.
fn frame(n: Point) -> (Point, Point) {
    let a = if n[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u = cross(n, a);
    let u = scale(u, 1.0 / norm(u));
    let v = cross(n, u);
    (u, v)
}

fn orient2(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// Ear clipping of the loop projected on the plane of `n`; the triangles
/// keep the loop's walking direction.
fn ear_clip(points: &[Point], ids: &[u32], n: Point) -> Result<Vec<[u32; 3]>, RepairError> {
    let (u, v) = frame(n);
    let p2: Vec<[f64; 2]> = ids
        .iter()
        .map(|&p| {
            let q = points[p as usize];
            [dot(q, u), dot(q, v)]
        })
        .collect();
    let m = ids.len();
    let area2: f64 = (0..m)
        .map(|i| {
            let (a, b) = (p2[i], p2[(i + 1) % m]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum();
    let s = if area2 >= 0.0 { 1.0 } else { -1.0 };
    let size: f64 = p2
        .iter()
        .map(|p| p[0].abs().max(p[1].abs()))
        .fold(0.0, f64::max);
    let eps = 1e-14 * size * size;
    let mut ring: Vec<usize> = (0..m).collect();
    let mut out = Vec::with_capacity(m.saturating_sub(2));
    let mut i = 0;
    let mut stall = 0;
    while ring.len() > 3 {
        let k = ring.len();
        let (ia, ib, ic) = (ring[(i + k - 1) % k], ring[i % k], ring[(i + 1) % k]);
        let (a, b, c) = (p2[ia], p2[ib], p2[ic]);
        let convex = s * orient2(a, b, c) > eps;
        let empty = convex
            && ring.iter().all(|&j| {
                if j == ia || j == ib || j == ic {
                    return true;
                }
                let q = p2[j];
                // a point on the ear's border blocks it too
                !(s * orient2(a, b, q) >= -eps
                    && s * orient2(b, c, q) >= -eps
                    && s * orient2(c, a, q) >= -eps)
            });
        if empty {
            out.push([ids[ia], ids[ib], ids[ic]]);
            ring.remove(i % k);
            stall = 0;
            i = i.saturating_sub(1);
        } else {
            i += 1;
            stall += 1;
            if stall > k {
                return Err(RepairError::LoopCrossesItself);
            }
        }
    }
    out.push([ids[ring[0]], ids[ring[1]], ids[ring[2]]]);
    Ok(out)
}

/// Lawson's flips in the plane of `n` until every inner edge of the cap
/// is Delaunay (the loop's edges stay).
fn delaunay_flips_2d(
    points: &[Point],
    ids: &[u32],
    tris: Vec<[u32; 3]>,
    n: Point,
) -> Vec<[u32; 3]> {
    let (u, v) = frame(n);
    let at = |p: u32| {
        let q = points[p as usize];
        [dot(q, u), dot(q, v)]
    };
    let border = border_keys(ids);
    lawson(tris, &border, |a, b, c, d| {
        let (pa, pb, pc, pd) = (at(a), at(b), at(c), at(d));
        let o = orient2(pa, pb, pc);
        let m = |p: [f64; 2]| {
            let (x, y) = (p[0] - pd[0], p[1] - pd[1]);
            (x, y, x * x + y * y)
        };
        let (ax, ay, aa) = m(pa);
        let (bx, by, bb) = m(pb);
        let (cx, cy, cc) = m(pc);
        let incircle =
            ax * (by * cc - bb * cy) - ay * (bx * cc - bb * cx) + aa * (bx * cy - by * cx);
        // d inside the circle of a, b, c, and both new triangles turned
        // like the old
        incircle * o.signum() > 1e-12 * incircle.abs().max(1e-300)
            && orient2(pc, pa, pd) * o > 0.0
            && orient2(pd, pb, pc) * o > 0.0
    })
}

fn border_keys(ids: &[u32]) -> Vec<[u32; 2]> {
    let mut border: Vec<[u32; 2]> = (0..ids.len())
        .map(|i| {
            let (a, b) = (ids[i], ids[(i + 1) % ids.len()]);
            [a.min(b), a.max(b)]
        })
        .collect();
    border.sort_unstable();
    border
}

/// [`lawson`] for the intersection cut.
pub(crate) fn lawson_pub(
    tris: Vec<[u32; 3]>,
    border: &[[u32; 2]],
    flip: impl Fn(u32, u32, u32, u32) -> bool,
) -> Vec<[u32; 3]> {
    lawson(tris, border, flip)
}

/// Edge flips driven by a queue: the inner edge a-b of triangles (a, b,
/// c) and (b, a, d) becomes c-d when `flip(a, b, c, d)` says so; the
/// four edges around are looked at again. Border edges never flip.
fn lawson(
    mut tris: Vec<[u32; 3]>,
    border: &[[u32; 2]],
    flip: impl Fn(u32, u32, u32, u32) -> bool,
) -> Vec<[u32; 3]> {
    let key = |a: u32, b: u32| [a.min(b), a.max(b)];
    let mut edges: HashMap<[u32; 2], [u32; 2]> = HashMap::with_capacity(3 * tris.len());
    for (t, tri) in tris.iter().enumerate() {
        for k in 0..3 {
            let e = edges
                .entry(key(tri[k], tri[(k + 1) % 3]))
                .or_insert([NONE; 2]);
            if e[0] == NONE {
                e[0] = t as u32;
            } else {
                e[1] = t as u32;
            }
        }
    }
    let mut queue: Vec<[u32; 2]> = edges.keys().copied().collect();
    queue.sort_unstable();
    queue.reverse();
    let mut budget = 50 * tris.len() + 100;
    while let Some(e) = queue.pop() {
        if budget == 0 {
            break;
        }
        if border.binary_search(&e).is_ok() {
            continue;
        }
        let Some(&[t0, t1]) = edges.get(&e) else {
            continue;
        };
        if t1 == NONE {
            continue;
        }
        // orient: t0 holds a->b
        let (t0, t1) = (t0 as usize, t1 as usize);
        let pos = |t: &[u32; 3], a: u32, b: u32| (0..3).find(|&k| t[k] == a && t[(k + 1) % 3] == b);
        let (a, b) = (e[0], e[1]);
        let (a, b) = if pos(&tris[t0], a, b).is_some() {
            (a, b)
        } else if pos(&tris[t0], b, a).is_some() {
            (b, a)
        } else {
            continue;
        };
        if pos(&tris[t1], b, a).is_none() {
            // wound against each other: not a cap edge to flip
            continue;
        }
        let c = tris[t0]
            .iter()
            .copied()
            .find(|&x| x != a && x != b)
            .unwrap_or(a);
        let d = tris[t1]
            .iter()
            .copied()
            .find(|&x| x != a && x != b)
            .unwrap_or(a);
        if c == d || edges.contains_key(&key(c, d)) || !flip(a, b, c, d) {
            continue;
        }
        budget -= 1;
        tris[t0] = [c, a, d];
        tris[t1] = [d, b, c];
        edges.remove(&e);
        edges.insert(key(c, d), [t0 as u32, t1 as u32]);
        // b-c moved from t0 to t1, a-d from t1 to t0
        for (k, from, to) in [(key(b, c), t0, t1), (key(a, d), t1, t0)] {
            if let Some(x) = edges.get_mut(&k) {
                for s in x.iter_mut() {
                    if *s == from as u32 {
                        *s = to as u32;
                    }
                }
            }
        }
        for k in [key(a, c), key(b, c), key(a, d), key(b, d)] {
            queue.push(k);
        }
    }
    tris
}

// ------------------------------------------------------------- filling

/// Fills a hole given by its loop of border points (a `Hole` item's
/// points, in walking order). `Flat` adds the opening's cap on the loop's
/// own points; `Smooth` adds new points inside, sized like the edges
/// around, and moves them so the cap continues the walls.
pub fn fill_hole(
    points: &[Point],
    triangles: &[[u32; 3]],
    loop_points: &[u32],
    fill: Fill,
) -> Result<Repaired, RepairError> {
    let open = opening(points, triangles, loop_points)?;
    let mut out = Repaired::same(points, triangles);
    if fill == Fill::Flat {
        for t in open.triangles {
            out.triangles.push(t);
            out.triangle_from.push(NONE);
        }
        return Ok(out);
    }
    // Liepa: the size each loop point asks for is the mean length of its
    // two border edges
    let ids = &open.points;
    let m = ids.len();
    let mut sigma: HashMap<u32, f64> = HashMap::new();
    for i in 0..m {
        let (a, b, c) = (ids[(i + m - 1) % m], ids[i], ids[(i + 1) % m]);
        let l = 0.5
            * (norm(sub(points[b as usize], points[a as usize]))
                + norm(sub(points[c as usize], points[b as usize])));
        sigma.insert(b, l);
    }
    // the cap's points are spaced at least 1/100 of the loop's length, so
    // a finely cut border does not ask for a huge cap (the mesher sizes
    // the wall again anyway)
    let around: f64 = (0..m)
        .map(|i| {
            norm(sub(
                points[ids[(i + 1) % m] as usize],
                points[ids[i] as usize],
            ))
        })
        .sum();
    let floor = around / 100.0;
    for s in sigma.values_mut() {
        *s = s.max(floor);
    }
    let mut pts = points.to_vec();
    let mut caps = open.triangles.clone();
    let border = border_keys(ids);
    let alpha = std::f64::consts::SQRT_2;
    for _round in 0..30 {
        let mut split = false;
        let mut next = Vec::with_capacity(caps.len() * 2);
        for t in caps {
            let [a, b, c] = t;
            let p = t.map(|v| pts[v as usize]);
            let centroid = scale(add(add(p[0], p[1]), p[2]), 1.0 / 3.0);
            let sc = (sigma[&a] + sigma[&b] + sigma[&c]) / 3.0;
            let big = (0..3).all(|k| {
                let d = alpha * norm(sub(centroid, p[k]));
                d > sc && d > sigma[&t[k]]
            });
            if big {
                let id = pts.len() as u32;
                pts.push(centroid);
                sigma.insert(id, sc);
                next.push([a, b, id]);
                next.push([b, c, id]);
                next.push([c, a, id]);
                split = true;
            } else {
                next.push(t);
            }
        }
        caps = flips_3d(&pts, next, &border);
        if !split {
            break;
        }
    }
    // fairing: the new points on a thin-plate surface; the loop and one
    // ring of walls around it hold
    let first_new = points.len() as u32;
    let mut neighbours: HashMap<u32, Vec<u32>> = HashMap::new();
    let mut link = |a: u32, b: u32| {
        neighbours.entry(a).or_default().push(b);
        neighbours.entry(b).or_default().push(a);
    };
    for t in caps.iter() {
        for k in 0..3 {
            link(t[k], t[(k + 1) % 3]);
        }
    }
    let on_loop: std::collections::HashSet<u32> = ids.iter().copied().collect();
    for t in triangles {
        if t.iter().any(|v| on_loop.contains(v)) {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if on_loop.contains(&a) || on_loop.contains(&b) {
                    link(a, b);
                }
            }
        }
    }
    for list in neighbours.values_mut() {
        list.sort_unstable();
        list.dedup();
    }
    // Liepa's scale-dependent umbrella: weights 1 / edge length, taken
    // once from the cap before fairing; local numbers for speed
    let mut local: HashMap<u32, usize> = HashMap::new();
    let mut keys: Vec<u32> = neighbours.keys().copied().collect();
    keys.sort_unstable();
    for (i, &v) in keys.iter().enumerate() {
        local.insert(v, i);
    }
    let nbr: Vec<Vec<(usize, f64)>> = keys
        .iter()
        .map(|&v| {
            neighbours[&v]
                .iter()
                .map(|&w| {
                    let k = 1.0 / norm(sub(pts[v as usize], pts[w as usize])).max(1e-300);
                    (local[&w], k)
                })
                .collect()
        })
        .collect();
    let total: Vec<f64> = nbr.iter().map(|l| l.iter().map(|x| x.1).sum()).collect();
    let mut x: Vec<Point> = keys.iter().map(|&v| pts[v as usize]).collect();
    let new_ids: Vec<u32> = (first_new..pts.len() as u32).collect();
    let free: Vec<usize> = new_ids.iter().map(|v| local[v]).collect();
    // the thin-plate energy sum_v K_v |L(x)_v|^2 with the umbrella L of
    // the 1/length weights K: its minimum over the new points solves
    // S D^-1 S x = 0 on their rows (S = W - D, symmetric, D = diag K), a
    // positive definite system that conjugate gradients solve per
    // coordinate (Gauss-Seidel on the umbrella bi-Laplacian needed up to
    // 2000 sweeps)
    let n = keys.len();
    let mut is_free = vec![false; n];
    for &i in &free {
        is_free[i] = true;
    }
    // the neighbours as one flat list (compressed rows), for speed
    let mut start = Vec::with_capacity(n + 1);
    let mut adj: Vec<(u32, f64)> = Vec::new();
    for list in &nbr {
        start.push(adj.len());
        adj.extend(list.iter().map(|&(j, k)| (j as u32, k)));
    }
    start.push(adj.len());
    let apply_s = |v: &[Point], out: &mut [Point]| {
        for (i, o) in out.iter_mut().enumerate() {
            let mut s = scale(v[i], -total[i]);
            for &(j, k) in &adj[start[i]..start[i + 1]] {
                let w = v[j as usize];
                s = [s[0] + k * w[0], s[1] + k * w[1], s[2] + k * w[2]];
            }
            *o = s;
        }
    };
    let mut y = vec![[0.0; 3]; n];
    let mut z = vec![[0.0; 3]; n];
    // A v for v zero outside the free points, kept on the free points
    let mut apply_a = |v: &[Point], out: &mut [Point]| {
        apply_s(v, &mut y);
        for i in 0..n {
            y[i] = scale(y[i], 1.0 / total[i].max(1e-300));
        }
        apply_s(&y, &mut z);
        for i in 0..n {
            out[i] = if is_free[i] { z[i] } else { [0.0; 3] };
        }
    };
    // Jacobi preconditioner: the cap grades from the loop's spacing to
    // its own, which the diagonal evens out
    let inv_diag: Vec<f64> = (0..n)
        .map(|i| {
            if !is_free[i] {
                return 0.0;
            }
            let d = total[i]
                + nbr[i]
                    .iter()
                    .map(|&(j, k)| k * k / total[j].max(1e-300))
                    .sum::<f64>();
            if d > 0.0 { 1.0 / d } else { 0.0 }
        })
        .collect();
    let dot3 = |a: &[Point], b: &[Point]| {
        let mut s = [0.0; 3];
        for (p, q) in a.iter().zip(b) {
            for c in 0..3 {
                s[c] += p[c] * q[c];
            }
        }
        s
    };
    // r = b - A u0 with b = -A x_fixed: r = -A x (x the whole cap as
    // refined, fixed points included), u0 = the refined free points
    let mut r = vec![[0.0; 3]; n];
    apply_a(&x, &mut r);
    for v in r.iter_mut() {
        *v = scale(*v, -1.0);
    }
    let mut q: Vec<Point> = (0..n).map(|i| scale(r[i], inv_diag[i])).collect();
    let mut p = q.clone();
    let mut rq = dot3(&r, &q);
    let first = dot3(&r, &r).map(|v| v.max(1e-300));
    let stop = 1e-6f64;
    let mut ap = vec![[0.0; 3]; n];
    let mut done = [false; 3];
    for _ in 0..FAIR_ITERS {
        let rr = dot3(&r, &r);
        for c in 0..3 {
            done[c] = done[c] || rr[c] <= stop * stop * first[c];
        }
        if done == [true; 3] {
            break;
        }
        apply_a(&p, &mut ap);
        let pap = dot3(&p, &ap);
        let alpha: [f64; 3] = std::array::from_fn(|c| {
            if done[c] || pap[c].abs() <= 1e-300 {
                0.0
            } else {
                rq[c] / pap[c]
            }
        });
        for i in 0..n {
            for c in 0..3 {
                x[i][c] += alpha[c] * p[i][c];
                r[i][c] -= alpha[c] * ap[i][c];
            }
            q[i] = scale(r[i], inv_diag[i]);
        }
        let next = dot3(&r, &q);
        for i in 0..n {
            for c in 0..3 {
                let beta = if rq[c] > 0.0 { next[c] / rq[c] } else { 0.0 };
                p[i][c] = q[i][c] + beta * p[i][c];
            }
        }
        rq = next;
    }
    for (&v, &i) in new_ids.iter().zip(&free) {
        pts[v as usize] = x[i];
    }
    out.points = pts;
    out.point_from
        .extend(std::iter::repeat_n(NONE, new_ids.len()));
    for t in caps {
        out.triangles.push(t);
        out.triangle_from.push(NONE);
    }
    Ok(out)
}

/// Flips inner edges of a cap where the two opposite angles sum to more
/// than pi (Delaunay in 3D), keeping the border edges.
fn flips_3d(pts: &[Point], tris: Vec<[u32; 3]>, border: &[[u32; 2]]) -> Vec<[u32; 3]> {
    let angle = |a: Point, b: Point, c: Point| {
        let (u, v) = (sub(a, c), sub(b, c));
        norm(cross(u, v)).atan2(dot(u, v))
    };
    lawson(tris, border, |a, b, c, d| {
        let p = |v: u32| pts[v as usize];
        if angle(p(a), p(b), p(c)) + angle(p(a), p(b), p(d)) <= std::f64::consts::PI + 1e-9 {
            return false;
        }
        let n_old = add(
            cross(sub(p(b), p(a)), sub(p(c), p(a))),
            cross(sub(p(a), p(b)), sub(p(d), p(b))),
        );
        let n0 = cross(sub(p(a), p(c)), sub(p(d), p(c)));
        let n1 = cross(sub(p(b), p(d)), sub(p(c), p(d)));
        dot(n0, n_old) > 0.0 && dot(n1, n_old) > 0.0
    })
}

// ---------------------------------------------------- non-manifold edges

/// Splits the given non-manifold edges (as their two points; all of
/// them when the list is empty): the triangles around each edge are
/// paired, and every fan of triangles around a point of such an edge
/// gets its own copy of the point. A fin comes off as an open sheet.
pub fn split_non_manifold(
    points: &[Point],
    triangles: &[[u32; 3]],
    edges: &[[u32; 2]],
) -> Repaired {
    let identity: Vec<u32> = (0..points.len() as u32).collect();
    let (topo, _) = topology(triangles, &identity);
    let uses = &topo.uses;
    let mut wanted: Vec<[u32; 2]> = edges
        .iter()
        .map(|e| [e[0].min(e[1]), e[0].max(e[1])])
        .collect();
    wanted.sort_unstable();
    // the edges to split and, per edge, the pairs of triangles that stay
    // joined across it
    let mut joined: HashMap<[u32; 2], Vec<(u32, u32)>> = HashMap::new();
    let mut split_points: Vec<u32> = Vec::new();
    let mut i = 0;
    while i < uses.len() {
        let mut j = i + 1;
        while j < uses.len() && uses[j].0 == uses[i].0 && uses[j].1 == uses[i].1 {
            j += 1;
        }
        let key = [uses[i].0, uses[i].1];
        if j - i > 2 && (wanted.is_empty() || wanted.binary_search(&key).is_ok()) {
            let (a, b) = (points[key[0] as usize], points[key[1] as usize]);
            let axis = sub(b, a);
            let axis = scale(axis, 1.0 / norm(axis).max(1e-300));
            let (u, v) = frame(axis);
            // triangles in angular order around the edge
            let mut fan: Vec<(f64, u32, bool)> = uses[i..j]
                .iter()
                .map(|&(_, _, t, forward)| {
                    let tri = triangles[t as usize];
                    let opp = tri
                        .iter()
                        .copied()
                        .find(|&x| x != key[0] && x != key[1])
                        .unwrap_or(key[0]);
                    let d = sub(points[opp as usize], a);
                    (dot(d, v).atan2(dot(d, u)), t, forward)
                })
                .collect();
            fan.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            // pair a triangle that runs the edge backward with the next
            // one round (counter-clockwise about a to b) that runs it
            // forward: the body lies between them, so each wedge of
            // solid stays whole and a fin or a touching body comes off
            let k = fan.len();
            let mut best: Vec<(u32, u32)> = Vec::new();
            for start in 0..k {
                let mut pairs = Vec::new();
                let mut used = vec![false; k];
                for s in 0..k {
                    let x = (start + s) % k;
                    let y = (x + 1) % k;
                    if !used[x] && !used[y] && !fan[x].2 && fan[y].2 {
                        used[x] = true;
                        used[y] = true;
                        pairs.push((fan[x].1, fan[y].1));
                    }
                }
                if pairs.len() > best.len() {
                    best = pairs;
                }
            }
            joined.insert(key, best);
            split_points.extend(key);
        }
        i = j;
    }
    let mut out = Repaired::same(points, triangles);
    if joined.is_empty() {
        return out;
    }
    split_points.sort_unstable();
    split_points.dedup();
    // triangles around each split point, joined across an edge from the
    // point when the edge is manifold or the pair stays joined
    let mut around: HashMap<u32, Vec<u32>> = HashMap::new();
    for (t, tri) in triangles.iter().enumerate() {
        if topo.live[t].is_none() {
            continue;
        }
        for &v in tri {
            if split_points.binary_search(&v).is_ok() {
                around.entry(v).or_default().push(t as u32);
            }
        }
    }
    let mut keys: Vec<u32> = around.keys().copied().collect();
    keys.sort_unstable();
    for p in keys {
        let fan = &around[&p];
        let mut parent: Vec<usize> = (0..fan.len()).collect();
        fn find(parent: &mut [usize], mut a: usize) -> usize {
            while parent[a] != a {
                parent[a] = parent[parent[a]];
                a = parent[a];
            }
            a
        }
        for x in 0..fan.len() {
            for y in x + 1..fan.len() {
                let (tx, ty) = (triangles[fan[x] as usize], triangles[fan[y] as usize]);
                // the other points they share besides p
                for &q in &tx {
                    if q == p || !ty.contains(&q) {
                        continue;
                    }
                    let key = [p.min(q), p.max(q)];
                    let join = match joined.get(&key) {
                        None => true,
                        Some(pairs) => pairs.iter().any(|&(s, t)| {
                            (s == fan[x] && t == fan[y]) || (s == fan[y] && t == fan[x])
                        }),
                    };
                    if join {
                        let (rx, ry) = (find(&mut parent, x), find(&mut parent, y));
                        parent[rx.max(ry)] = rx.min(ry);
                    }
                }
            }
        }
        // the fan with the lowest triangle keeps p, each other gets a copy
        let mut copy_of: HashMap<usize, u32> = HashMap::new();
        for (x, &tx) in fan.iter().enumerate() {
            let r = find(&mut parent, x);
            if r == find(&mut parent, 0) {
                continue;
            }
            let id = *copy_of.entry(r).or_insert_with(|| {
                out.points.push(points[p as usize]);
                out.point_from.push(p);
                (out.points.len() - 1) as u32
            });
            let t = &mut out.triangles[tx as usize];
            for v in t.iter_mut() {
                if *v == p {
                    *v = id;
                }
            }
        }
    }
    out
}
