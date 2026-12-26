//! Planar port caps meshed in their own plane before the wall remesh.
//!
//! The wall remesh (`remesh`) keeps the port caps as they are, with their
//! rim vertices and edges, so a cap is a fixed constraint of the wall and
//! of the tetrahedral scaffold. A cap that comes straight from an STL is
//! often a handful of large triangles (a unit-square port is two), and its
//! long rim edges then force wall slivers that the remesh cannot repair and
//! the scaffold recovery splits without end. This pass gives every planar
//! cap a mesh at the rim size first, in the cap's own plane:
//!
//! 1. every rim edge is cut into pieces of about the rim size; the wall
//!    triangle on the other side of the edge is split into a fan through
//!    the same points, so the surface stays closed and conforming;
//! 2. the cap is a constrained Delaunay triangulation of its rim pieces
//!    (`planar`: Bowyer–Watson with exact orientations, Chew 1989), its
//!    inside found by the winding number of the rim;
//! 3. Delaunay refinement inserts circumcentres of large or poorly shaped
//!    triangles that lie clear of the rim (Chew 1989; Ruppert 1995;
//!    Shewchuk 2002), graded by the caller's size.
//!
//! Caps whose rim edges are all within `COARSE_RIM` times the rim size
//! (the polygonal caps of tubes) are left as they are.
//!
//! All new points lie in the cap's plane (to rounding), and the cap keeps
//! its outline and area exactly, since the rim points lie on the rim
//! edges. Where the rim is known exactly (the curves of a CAD file) they
//! move onto it, and a rim edge that cuts a round rim too short is cut into
//! more pieces ([`RIM_TURN`]), whatever the rim size. A cap whose triangles are not planar within `PLANAR` of its size
//! is left as it was.

#![allow(clippy::needless_range_loop)] // parallel per-vertex arrays

use crate::delaunay::{HashMap, HashSet};
use crate::planar::{self, Cdt, P2, Refused};
use mesh_core::geometry::Vec3;
use std::collections::VecDeque;

/// Largest distance of a cap corner from the cap's plane, relative to the
/// cap's size, for the cap to be meshed in its plane.
pub const PLANAR: f64 = 1e-6;
/// A triangle is refined when its circumradius exceeds this share of the
/// size at its centroid, ...
const RADIUS_SHARE: f64 = 0.7;
/// ... or this multiple of its shortest edge (smallest angle about 19°).
const RADIUS_EDGE: f64 = 1.5;
/// A circumcentre closer to the rim than this share of the size is not
/// inserted (the rim already carries points at that spacing).
const CLEARANCE: f64 = 0.45;
/// A cap is meshed only when a rim edge is longer than this multiple of
/// the rim size; finer rims (the polygonal caps of tubes) stay as given.
pub const COARSE_RIM: f64 = 2.0;
/// The largest turn of an exact rim within one piece (radians): 64 pieces
/// round a circle, whose area is then 0.16 % too small.
pub(crate) const RIM_TURN: f64 = std::f64::consts::TAU / 64.0;
/// A rim point is moved onto the exact rim up to this share of its edge's
/// length; farther off there is another curve.
const RIM_REACH: f64 = 0.15;
/// Upper bound of points per cap.
const MAX_POINTS: usize = 2_000_000;

/// A rim piece longer than this many times the length the wall beyond it
/// asks for in a gap is halved. The even pieces of the rim size are up to
/// 1.5 times the rim size, and the wall follows such pieces.
const GAP_PIECE: f64 = 1.5;
/// Most halvings of one rim piece.
const GAP_DEPTH: usize = 24;

/// The shares, in order and strictly between `from` and `to`, at which the
/// piece of a rim edge of `length` from share `from` to share `to` is cut
/// so that no part is longer than [`GAP_PIECE`] times the length the wall
/// asks for (`asked`, at a share of the edge) at its ends or in its
/// middle: the piece is halved while it is.
///
/// The wall remesh keeps a cap's rim as it is and cannot split it. Where a
/// gap narrows towards the rim (the tip of a wedge of fluid, a rib beside
/// an opening) the wall is meshed at a share of the gap, and an even rim
/// piece of the rim size is then many wall edges long: wall vertices come
/// to lie beside it at a hundredth of its length, and no Delaunay
/// tetrahedralization of the wall's vertices holds such an edge (the
/// boundary recovery split it without end).
fn gap_cuts(length: f64, from: f64, to: f64, asked: &dyn Fn(f64) -> f64) -> Vec<f64> {
    let mut cuts = Vec::new();
    let mut stack = vec![(from, to, 0usize)];
    while let Some((a, b, depth)) = stack.pop() {
        let mid = 0.5 * (a + b);
        let wanted = asked(a).min(asked(mid)).min(asked(b));
        let long = (b - a) * length > GAP_PIECE * wanted;
        if long && wanted > 0.0 && depth < GAP_DEPTH {
            // the lower half is popped first, so the cuts come in order
            stack.push((mid, b, depth + 1));
            stack.push((a, mid, depth + 1));
        } else if b < to {
            cuts.push(b);
        }
    }
    cuts
}

/// The surface with its caps meshed (same meaning as the inputs).
#[derive(Debug)]
pub struct CapMesh {
    pub vertices: Vec<Vec3>,
    pub triangles: Vec<[usize; 3]>,
    pub keep: Vec<bool>,
    pub group: Vec<usize>,
    pub stats: CapStats,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CapStats {
    /// Caps meshed in their plane, and caps left as they were.
    pub caps: usize,
    pub not_planar: usize,
    /// Caps whose rims already fit the rim size (left as they were).
    pub fine: usize,
    pub rim_points: usize,
    /// Rim points added where the wall beyond the rim asks for shorter
    /// pieces in a gap (among `rim_points`).
    pub gap_rim_points: usize,
    pub interior_points: usize,
    pub cap_triangles: usize,
    /// Smallest angle of the cap triangles (degrees).
    pub min_angle_degrees: f64,
}

fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

fn segment_distance(p: P2, a: P2, b: P2) -> f64 {
    let d = [b[0] - a[0], b[1] - a[1]];
    let l2 = d[0] * d[0] + d[1] * d[1];
    let t = if l2 > 0.0 {
        (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    planar::distance(p, [a[0] + t * d[0], a[1] + t * d[1]])
}

/// Winding number of the closed directed edges `rim` around `p`.
fn winding(p: P2, rim: &[(P2, P2)]) -> f64 {
    let mut total = 0.0;
    for &(a, b) in rim {
        let (u, v) = ([a[0] - p[0], a[1] - p[1]], [b[0] - p[0], b[1] - p[1]]);
        total += (u[0] * v[1] - u[1] * v[0]).atan2(u[0] * v[0] + u[1] * v[1]);
    }
    total / std::f64::consts::TAU
}

/// `p` on a rim edge of length `length`, moved onto the exact rim.
fn on_exact(p: Vec3, length: f64, on_rim: Option<&dyn Fn(Vec3) -> Vec3>) -> Vec3 {
    on_rim
        .map(|f| f(p))
        .filter(|q| (*q - p).length() <= RIM_REACH * length)
        .unwrap_or(p)
}

/// How many pieces the rim edge from `a` to `b` needs for the exact rim to
/// turn by no more than [`RIM_TURN`] in each: an arc that turns by t stands
/// t / 8 of its chord's length off it.
fn pieces_of_turn(a: Vec3, b: Vec3, on_rim: Option<&dyn Fn(Vec3) -> Vec3>) -> usize {
    let length = (b - a).length();
    let mid = (a + b) * 0.5;
    let off = (on_exact(mid, length, on_rim) - mid).length();
    if length > 0.0 {
        ((8.0 * off / length / RIM_TURN - 0.01).ceil() as usize).max(1)
    } else {
        1
    }
}

fn smallest_angle(p: [Vec3; 3]) -> f64 {
    (0..3)
        .map(|i| {
            let (u, v) = (p[(i + 1) % 3] - p[i], p[(i + 2) % 3] - p[i]);
            u.cross(v).length().atan2(u.dot(v)).to_degrees()
        })
        .fold(180.0, f64::min)
}

/// A cap's plane: origin, two in-plane axes and the normal.
struct Plane {
    origin: Vec3,
    u: Vec3,
    v: Vec3,
}

impl Plane {
    fn uv(&self, p: Vec3) -> P2 {
        let d = p - self.origin;
        [d.dot(self.u), d.dot(self.v)]
    }
    fn point(&self, q: P2) -> Vec3 {
        self.origin + self.u * q[0] + self.v * q[1]
    }
}

/// Mesh every planar cap (an edge-connected set of `keep` triangles of one
/// group) of the closed surface in its plane: rim pieces of about `rim`,
/// inside the size grows from `rim` by `rate` per unit distance from the
/// rim, up to `size` (the background length at a point). Triangles that are not kept stay as they are,
/// except the fans along split rim edges. `on_rim`: the closest point of the
/// exact rims, where they are known.
#[allow(clippy::too_many_arguments)]
pub fn mesh_caps(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    keep: &[bool],
    group: &[usize],
    rim: f64,
    rate: f64,
    background: &dyn Fn(Vec3) -> f64,
    on_rim: Option<&dyn Fn(Vec3) -> Vec3>,
    gap: Option<&dyn Fn(Vec3, Vec3) -> f64>,
) -> Result<CapMesh, String> {
    if keep.len() != triangles.len() || group.len() != triangles.len() {
        return Err("cap mesh: one keep flag and one group per triangle".into());
    }
    if !(rim.is_finite() && rim > 0.0 && rate.is_finite() && rate >= 0.0) {
        return Err("cap mesh: the rim size must be positive and the rate not negative".into());
    }
    if triangles.iter().flatten().any(|&v| v >= vertices.len()) {
        return Err("cap mesh: a triangle names a missing vertex".into());
    }
    let mut stats = CapStats {
        min_angle_degrees: 180.0,
        ..Default::default()
    };
    // the triangles at every edge
    let mut at_edge: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
    for (t, tri) in triangles.iter().enumerate() {
        for i in 0..3 {
            at_edge
                .entry(key(tri[i], tri[(i + 1) % 3]))
                .or_default()
                .push(t);
        }
    }
    // the caps: kept triangles of one group joined across shared edges
    let mut parent: Vec<usize> = (0..triangles.len()).collect();
    for (t, tri) in triangles.iter().enumerate() {
        if !keep[t] {
            continue;
        }
        for i in 0..3 {
            for &n in &at_edge[&key(tri[i], tri[(i + 1) % 3])] {
                if n != t && keep[n] && group[n] == group[t] {
                    let (a, b) = (find(&mut parent, t), find(&mut parent, n));
                    if a != b {
                        parent[a.max(b)] = a.min(b);
                    }
                }
            }
        }
    }
    let mut caps: Vec<Vec<usize>> = Vec::new();
    let mut cap_of_root: HashMap<usize, usize> = HashMap::default();
    for t in 0..triangles.len() {
        if keep[t] {
            let r = find(&mut parent, t);
            let c = *cap_of_root.entry(r).or_insert_with(|| {
                caps.push(Vec::new());
                caps.len() - 1
            });
            caps[c].push(t);
        }
    }
    let mut out_v: Vec<Vec3> = vertices.to_vec();
    // rim points of every split edge, in order from its lower vertex id
    let mut rim_points: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
    let mut meshed = vec![false; triangles.len()];
    let mut out_t: Vec<[usize; 3]> = Vec::new();
    let mut out_keep: Vec<bool> = Vec::new();
    let mut out_group: Vec<usize> = Vec::new();
    for cap in &caps {
        let in_cap: HashSet<usize> = cap.iter().copied().collect();
        // plane: Newell normal (sum of the area vectors)
        let mut normal = Vec3::new(0.0, 0.0, 0.0);
        for &t in cap {
            let [a, b, c] = triangles[t].map(|v| vertices[v]);
            normal = normal + (b - a).cross(c - a);
        }
        let length = normal.length();
        if !(length.is_finite() && length > 0.0) {
            stats.not_planar += 1;
            continue;
        }
        let n = normal * (1.0 / length);
        let origin = vertices[triangles[cap[0]][0]];
        let corners: Vec<usize> = {
            let mut c: Vec<usize> = cap.iter().flat_map(|&t| triangles[t]).collect();
            c.sort_unstable();
            c.dedup();
            c
        };
        let extent = corners
            .iter()
            .map(|&v| (vertices[v] - origin).length())
            .fold(0.0, f64::max);
        let off_plane = corners
            .iter()
            .map(|&v| (vertices[v] - origin).dot(n).abs())
            .fold(0.0, f64::max);
        if off_plane > PLANAR * extent {
            stats.not_planar += 1;
            continue;
        }
        let helper = if n.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let u = n.cross(helper);
        let u = u * (1.0 / u.length());
        let plane = Plane {
            origin,
            u,
            v: n.cross(u),
        };
        // the rim: directed edges of the cap whose other triangle is not in it
        let mut rim_edges: Vec<(usize, usize)> = Vec::new();
        // the triangle on the other side of every rim edge
        let mut beyond: HashMap<(usize, usize), usize> = HashMap::default();
        for &t in cap {
            let tri = triangles[t];
            for i in 0..3 {
                let (a, b) = (tri[i], tri[(i + 1) % 3]);
                let others = &at_edge[&key(a, b)];
                if others.len() != 2 {
                    return Err("cap mesh: the surface is not closed and manifold".into());
                }
                if let Some(&o) = others.iter().find(|&&o| o != t && !in_cap.contains(&o)) {
                    rim_edges.push((a, b));
                    beyond.insert(key(a, b), o);
                }
            }
        }
        // a cap whose rim already fits the rim size stays as it is: the
        // remesh handles it, and its triangles may be matched elsewhere
        let longest = rim_edges
            .iter()
            .map(|&(a, b)| (vertices[a] - vertices[b]).length())
            .fold(0.0, f64::max);
        let turns = rim_edges
            .iter()
            .any(|&(a, b)| pieces_of_turn(vertices[a], vertices[b], on_rim) > 1);
        // the length the wall beyond a rim edge asks for in a gap, at
        // the share `s` of the edge from its lower vertex id
        let asked = |k: (usize, usize), s: f64| -> f64 {
            let (Some(gap), Some(&o)) = (gap, beyond.get(&k).filter(|&&o| !keep[o])) else {
                return f64::INFINITY;
            };
            let [a, b, c] = triangles[o].map(|v| vertices[v]);
            let normal = (b - a).cross(c - a);
            let length = normal.length();
            if !(length.is_finite() && length > 0.0) {
                return f64::INFINITY;
            }
            let (lo, hi) = (vertices[k.0], vertices[k.1]);
            gap(lo + (hi - lo) * s, normal * (1.0 / length))
        };
        let narrow = rim_edges.iter().any(|&(a, b)| {
            let k = key(a, b);
            let length = (vertices[a] - vertices[b]).length();
            !gap_cuts(length, 0.0, 1.0, &|s| asked(k, s)).is_empty()
        });
        if longest <= COARSE_RIM * rim && !turns && !narrow {
            stats.fine += 1;
            continue;
        }
        // rim pieces, shared with the triangle on the other side
        let mut pieces: Vec<Vec<usize>> = Vec::new();
        for &(a, b) in &rim_edges {
            let k = key(a, b);
            #[allow(clippy::map_entry)] // the new points also go into out_v
            if !rim_points.contains_key(&k) {
                let (lo, hi) = (out_v[k.0], out_v[k.1]);
                let length = (hi - lo).length();
                let count =
                    ((length / rim).round().max(1.0) as usize).max(pieces_of_turn(lo, hi, on_rim));
                // even pieces of the rim size, each cut again where the
                // wall beyond asks for less in a gap
                let mut shares: Vec<f64> = Vec::with_capacity(count.saturating_sub(1));
                for j in 0..count {
                    let (from, to) = (j as f64 / count as f64, (j + 1) as f64 / count as f64);
                    let cuts = gap_cuts(length, from, to, &|s| asked(k, s));
                    stats.gap_rim_points += cuts.len();
                    shares.extend(cuts);
                    if j + 1 < count {
                        shares.push(to);
                    }
                }
                let mut ids = Vec::with_capacity(shares.len());
                for s in shares {
                    ids.push(out_v.len());
                    let p = lo + (hi - lo) * s;
                    out_v.push(on_exact(p, length, on_rim));
                }
                stats.rim_points += ids.len();
                rim_points.insert(k, ids);
            }
            let inner = &rim_points[&k];
            let mut chain = vec![a];
            if a < b {
                chain.extend(inner.iter().copied());
            } else {
                chain.extend(inner.iter().rev().copied());
            }
            chain.push(b);
            pieces.push(chain);
        }
        // constrained Delaunay triangulation of the rim pieces
        let mut ids: Vec<usize> = pieces.iter().flatten().copied().collect();
        ids.sort_unstable();
        ids.dedup();
        let uv: Vec<P2> = ids.iter().map(|&v| plane.uv(out_v[v])).collect();
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for q in &uv {
            for d in 0..2 {
                lo[d] = lo[d].min(q[d]);
                hi[d] = hi[d].max(q[d]);
            }
        }
        let mut cdt = Cdt::new(lo, hi);
        let mut cdt_of: HashMap<usize, usize> = HashMap::default();
        // CDT id -> surface vertex id
        let mut vertex_of: HashMap<usize, usize> = HashMap::default();
        for (&v, &q) in ids.iter().zip(&uv) {
            let c = match cdt.insert(q) {
                Ok(c) => c,
                Err(Refused::Duplicate(c)) => c,
                Err(e) => return Err(format!("cap mesh: rim point not inserted: {e:?}")),
            };
            cdt_of.insert(v, c);
            vertex_of.entry(c).or_insert(v);
        }
        let mut rim_2d: Vec<(P2, P2)> = Vec::new();
        for chain in &pieces {
            for w in chain.windows(2) {
                let (a, b) = (cdt_of[&w[0]], cdt_of[&w[1]]);
                if a != b {
                    cdt.constrain(a, b)?;
                }
                rim_2d.push((cdt.points[a], cdt.points[b]));
            }
        }
        cdt.make_delaunay();
        let labels = cdt.label_regions();
        let mut inside = vec![false; labels];
        for r in 1..labels {
            let best = (0..cdt.tris.len())
                .filter(|&t| cdt.alive[t] && cdt.region[t] == r)
                .max_by(|&a, &b| area2(&cdt, a).total_cmp(&area2(&cdt, b)));
            if let Some(t) = best {
                let [a, b, c] = cdt.tris[t].map(|v| cdt.points[v]);
                let g = [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0];
                inside[r] = winding(g, &rim_2d) > 0.5;
            }
        }
        // refinement by circumcentres clear of the rim
        let clearance = |p: P2| {
            rim_2d
                .iter()
                .map(|&(a, b)| segment_distance(p, a, b))
                .fold(f64::INFINITY, f64::min)
        };
        let size = |q: P2| {
            background(plane.point(q))
                .min(rim + rate * clearance(q))
                .max(1e-12)
        };
        let mut queue: VecDeque<usize> = (0..cdt.tris.len())
            .filter(|&t| cdt.alive[t] && inside[cdt.region[t]])
            .collect();
        let mut tried: HashSet<[usize; 3]> = HashSet::default();
        let first_new = cdt.points.len();
        while let Some(t) = queue.pop_front() {
            if !cdt.alive[t] || !inside[cdt.region[t]] || cdt.points.len() > MAX_POINTS {
                continue;
            }
            let tri = cdt.tris[t];
            let p = tri.map(|v| cdt.points[v]);
            let Some((c, r)) = planar::circumcircle(p[0], p[1], p[2]) else {
                continue;
            };
            let shortest = (0..3)
                .map(|i| planar::distance(p[i], p[(i + 1) % 3]))
                .fold(f64::INFINITY, f64::min);
            let g = [
                (p[0][0] + p[1][0] + p[2][0]) / 3.0,
                (p[0][1] + p[1][1] + p[2][1]) / 3.0,
            ];
            let h = size(g);
            if r <= RADIUS_SHARE * h && r <= RADIUS_EDGE * shortest {
                continue;
            }
            let mut sorted = tri;
            sorted.sort_unstable();
            if !tried.insert(sorted) {
                continue;
            }
            let Some(home) = cdt.locate(c) else { continue };
            if !inside[cdt.region[home]] {
                continue;
            }
            if clearance(c) < CLEARANCE * h.min(size(c)) {
                continue;
            }
            if cdt.insert(c).is_ok() {
                queue.extend(cdt.created.iter().copied());
                queue.push_back(t);
            }
        }
        for c in first_new..cdt.points.len() {
            vertex_of.insert(c, out_v.len());
            out_v.push(plane.point(cdt.points[c]));
            stats.interior_points += 1;
        }
        let mut made = 0;
        for t in 0..cdt.tris.len() {
            if !cdt.alive[t] || !inside[cdt.region[t]] {
                continue;
            }
            let tri = cdt.tris[t].map(|c| vertex_of.get(&c).copied());
            let [Some(a), Some(b), Some(c)] = tri else {
                return Err("cap mesh: a cap triangle reaches the bounding box".into());
            };
            stats.min_angle_degrees = stats
                .min_angle_degrees
                .min(smallest_angle([a, b, c].map(|v| out_v[v])));
            out_t.push([a, b, c]);
            out_keep.push(true);
            out_group.push(group[cap[0]]);
            made += 1;
        }
        if made == 0 {
            return Err("cap mesh: a cap has no inside".into());
        }
        stats.cap_triangles += made;
        stats.caps += 1;
        for &t in cap {
            meshed[t] = true;
        }
    }
    // the other triangles, fanned along their split edges
    for (t, &tri) in triangles.iter().enumerate() {
        if meshed[t] {
            continue;
        }
        let mut parts: Vec<[usize; 3]> = vec![tri];
        for i in 0..3 {
            let (a, b) = (tri[i], tri[(i + 1) % 3]);
            let Some(inner) = rim_points.get(&key(a, b)) else {
                continue;
            };
            if inner.is_empty() {
                continue;
            }
            let chain: Vec<usize> = if a < b {
                inner.clone()
            } else {
                inner.iter().rev().copied().collect()
            };
            let Some((p, j)) = parts.iter().enumerate().find_map(|(p, part)| {
                (0..3)
                    .find(|&j| part[j] == a && part[(j + 1) % 3] == b)
                    .map(|j| (p, j))
            }) else {
                return Err("cap mesh: a split rim edge is missing from its wall triangle".into());
            };
            let apex = parts[p][(j + 2) % 3];
            let mut path = vec![a];
            path.extend(chain);
            path.push(b);
            let fan: Vec<[usize; 3]> = path.windows(2).map(|w| [w[0], w[1], apex]).collect();
            parts.splice(p..=p, fan);
        }
        for part in parts {
            out_t.push(part);
            out_keep.push(keep[t]);
            out_group.push(group[t]);
        }
    }
    // drop the vertices no triangle uses (the old cap interiors)
    let mut new_id = vec![usize::MAX; out_v.len()];
    let mut vertices_out = Vec::new();
    for tri in &mut out_t {
        for v in tri.iter_mut() {
            if new_id[*v] == usize::MAX {
                new_id[*v] = vertices_out.len();
                vertices_out.push(out_v[*v]);
            }
            *v = new_id[*v];
        }
    }
    Ok(CapMesh {
        vertices: vertices_out,
        triangles: out_t,
        keep: out_keep,
        group: out_group,
        stats,
    })
}

fn area2(cdt: &Cdt, t: usize) -> f64 {
    let [a, b, c] = cdt.tris[t].map(|v| cdt.points[v]);
    ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A unit cube, two triangles per side, outward.
    fn cube() -> (Vec<Vec3>, Vec<[usize; 3]>) {
        let v: Vec<Vec3> = (0..8)
            .map(|i| Vec3::new((i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64))
            .collect();
        let quads = [
            [0, 2, 3, 1], // z = 0
            [4, 5, 7, 6], // z = 1
            [0, 1, 5, 4], // y = 0
            [2, 6, 7, 3], // y = 1
            [0, 4, 6, 2], // x = 0
            [1, 3, 7, 5], // x = 1
        ];
        let t = quads
            .iter()
            .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
            .collect();
        (v, t)
    }

    fn signed_volume(v: &[Vec3], t: &[[usize; 3]]) -> f64 {
        t.iter()
            .map(|tri| v[tri[0]].dot(v[tri[1]].cross(v[tri[2]])) / 6.0)
            .sum()
    }

    // Invariant: a cap meshed in its plane keeps the surface closed and
    // conforming (every edge in exactly two triangles, opposite ways), the
    // enclosed volume and the cap area exact, every cap point in the cap's
    // plane, and the rim pieces about the rim size. A change that drops
    // the wall fans, flips the cap or leaves the old two triangles fails
    // here; the duct tests only see the end mesh.
    #[test]
    fn unit_square_cap_is_meshed_in_its_plane() {
        let (v, t) = cube();
        let keep: Vec<bool> = (0..t.len()).map(|i| i < 2).collect();
        let group: Vec<usize> = (0..t.len()).map(|i| usize::from(i < 2)).collect();
        let m = mesh_caps(&v, &t, &keep, &group, 0.1, 0.4, &|_| 0.1, None, None).unwrap();
        assert_eq!(m.stats.caps, 1);
        assert_eq!(m.stats.rim_points, 4 * 9);
        assert!(m.stats.interior_points > 50, "{:?}", m.stats);
        assert!(m.stats.min_angle_degrees > 25.0, "{:?}", m.stats);
        let mut directed: HashSet<(usize, usize)> = HashSet::default();
        for tri in &m.triangles {
            for i in 0..3 {
                assert!(directed.insert((tri[i], tri[(i + 1) % 3])));
            }
        }
        for &(a, b) in &directed {
            assert!(directed.contains(&(b, a)), "open edge {a}-{b}");
        }
        assert!((signed_volume(&m.vertices, &m.triangles) - 1.0).abs() < 1e-12);
        let mut area = 0.0;
        for (tri, &k) in m.triangles.iter().zip(&m.keep) {
            if k {
                let p = tri.map(|i| m.vertices[i]);
                assert!(p.iter().all(|q| q.z.abs() < 1e-15));
                let n = (p[1] - p[0]).cross(p[2] - p[0]);
                assert!(n.z < 0.0, "cap faces out of the cube (down)");
                area += 0.5 * n.length();
            }
        }
        assert!((area - 1.0).abs() < 1e-12);
    }

    /// Keep rule (SW-18). Invariant (PRI-02): where the wall beyond the
    /// rim of a cap asks for less than the rim size in a gap, the rim is
    /// cut that fine, piece by piece: no piece is longer than
    /// `GAP_PIECE` times what the wall asks at its ends, the rim away
    /// from the gap keeps its even pieces, and the size is asked with the
    /// normal of the wall, not of the cap. With even pieces alone a wall
    /// meshed down to the gap met one long rim piece at the tip of a
    /// sharp wedge, an edge no tetrahedron mesh of the wall's points
    /// holds: a duct whose walls meet at 40.01° to 45° ended in the wall
    /// recovery with "it needs more than 50000 extra points". The duct
    /// tests of the command line see that only as a whole, in a run of a
    /// quarter of a minute.
    #[test]
    fn the_rim_of_a_cap_is_cut_as_fine_as_the_wall_beyond_asks_in_a_gap() {
        let (v, t) = cube();
        let keep: Vec<bool> = (0..t.len()).map(|i| i < 2).collect();
        let group: Vec<usize> = (0..t.len()).map(|i| usize::from(i < 2)).collect();
        // a gap that closes towards the corner at the origin
        let asked = |p: Vec3| 0.01 + 0.5 * p.length();
        let gap = |p: Vec3, n: Vec3| {
            assert!(n.z.abs() < 1e-12, "the normal of the wall beyond: {n:?}");
            asked(p)
        };
        let even = mesh_caps(&v, &t, &keep, &group, 0.25, 0.4, &|_| 0.25, None, None).unwrap();
        assert_eq!((even.stats.rim_points, even.stats.gap_rim_points), (12, 0));
        let m = mesh_caps(
            &v,
            &t,
            &keep,
            &group,
            0.25,
            0.4,
            &|_| 0.25,
            None,
            Some(&gap),
        )
        .unwrap();
        assert!(m.stats.gap_rim_points >= 8, "{:?}", m.stats);
        assert_eq!(m.stats.rim_points, 12 + m.stats.gap_rim_points);
        let mut directed: HashSet<(usize, usize)> = HashSet::default();
        let mut of_cap: HashSet<(usize, usize)> = HashSet::default();
        for (tri, &k) in m.triangles.iter().zip(&m.keep) {
            for i in 0..3 {
                let e = (tri[i], tri[(i + 1) % 3]);
                assert!(directed.insert(e));
                if k {
                    of_cap.insert(e);
                }
            }
        }
        let (mut shortest, mut far) = (f64::INFINITY, 0);
        for &(a, b) in &of_cap {
            assert!(directed.contains(&(b, a)), "open edge {a}-{b}");
            if of_cap.contains(&(b, a)) {
                continue;
            }
            // a rim piece
            let (pa, pb) = (m.vertices[a], m.vertices[b]);
            let length = (pb - pa).length();
            assert!(
                length <= GAP_PIECE * asked(pa).min(asked(pb)) + 1e-12,
                "{pa:?} {pb:?}"
            );
            assert!(length <= 0.25 + 1e-12);
            shortest = shortest.min(length);
            // the two sides that do not touch the corner keep their pieces
            if pa.x.min(pb.x) > 1.0 - 1e-12 || pa.y.min(pb.y) > 1.0 - 1e-12 {
                far += 1;
                assert!((length - 0.25).abs() < 1e-12, "{pa:?} {pb:?}");
            }
        }
        assert_eq!(far, 8);
        assert!(shortest < 0.02, "{shortest}");
        assert!((signed_volume(&m.vertices, &m.triangles) - 1.0).abs() < 1e-12);
    }

    // Invariant: a cap that is not planar stays as it was.
    #[test]
    fn bent_cap_is_left_alone() {
        let (mut v, t) = cube();
        let keep: Vec<bool> = (0..t.len()).map(|i| i < 2).collect();
        let group = vec![0; t.len()];
        v[3].z = 0.01;
        let m = mesh_caps(&v, &t, &keep, &group, 0.1, 0.4, &|_| 0.1, None, None).unwrap();
        assert_eq!(m.stats.caps, 0);
        assert_eq!(m.stats.not_planar, 1);
        assert_eq!(m.triangles.len(), t.len());
    }

    // Invariant: a cap whose rim already fits the rim size (here edges of
    // 1 for a rim size of 0.6) keeps its triangles, so caps that other
    // code matches node for node (sweep cuts, tube caps) are not changed.
    #[test]
    fn cap_with_a_fine_rim_is_left_alone() {
        let (v, t) = cube();
        let keep: Vec<bool> = (0..t.len()).map(|i| i < 2).collect();
        let group: Vec<usize> = (0..t.len()).map(|i| usize::from(i < 2)).collect();
        let m = mesh_caps(&v, &t, &keep, &group, 0.6, 0.4, &|_| 0.6, None, None).unwrap();
        assert_eq!((m.stats.caps, m.stats.fine), (0, 1));
        let corners = |vs: &[Vec3], ts: &[[usize; 3]]| -> Vec<[[u64; 3]; 3]> {
            ts.iter()
                .map(|tri| tri.map(|i| [vs[i].x, vs[i].y, vs[i].z].map(f64::to_bits)))
                .collect()
        };
        assert_eq!(corners(&m.vertices, &m.triangles), corners(&v, &t));
    }
}
