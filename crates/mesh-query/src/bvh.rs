//! Bounding volume hierarchy over surface faces and the closest-point
//! query.
//!
//! A face is one triangle or several (the polygon of a volume mesh, split
//! by its owner): a query answers with the face.
//!
//! **Build**: top-down with the surface-area heuristic over binned
//! triangle centroids (MacDonald & Booth 1990; the binned form of Wald
//! 2007), 16 bins per axis, leaves of at most [`LEAF`] triangles. The
//! build orders with total orders only (bin of the centroid coordinate,
//! then triangle index), so the tree is the same on every machine. The
//! same build makes the hierarchy over cell boxes of
//! [`crate::BoxTree`].
//!
//! **Query**: depth-first with an explicit stack, the nearer child first,
//! a subtree skipped when its box is farther than the best distance so
//! far. The closest point on a triangle follows the Voronoi-region tests
//! of Ericson (*Real-Time Collision Detection*, 2005, section 5.1.5).
//! Among faces at the same distance the smallest global face id wins, and
//! boxes at exactly the best distance are still visited, so the answer does
//! not depend on the traversal order.

// coordinates indexed by axis read more clearly than zipped iterators
#![allow(clippy::needless_range_loop)]

use crate::parallel::{join, map, threads};
use crate::vector::{cross, dot, norm, scale, sub};

/// A triangle: its three corners.
pub type Triangle = [[f64; 3]; 3];

/// Most triangles in a leaf.
pub const LEAF: usize = 4;
/// Bins of the surface-area heuristic per axis.
const BINS: usize = 16;

/// The faces of a surface as triangles.
#[derive(Debug, Clone, Default)]
pub struct SurfaceFaces {
    /// Triangle corners.
    pub tris: Vec<Triangle>,
    /// Face (index into `global_id` and `normal`) of each triangle.
    pub tri_face: Vec<u32>,
    /// Global id of each face (ties are broken by the smallest).
    pub global_id: Vec<u64>,
    /// The number the owner of the surface gives each face.
    pub mesh_face: Vec<usize>,
    /// Unit normal of each face, into the domain.
    pub normal: Vec<[f64; 3]>,
}

impl SurfaceFaces {
    /// The triangles `tris` as faces of their own: face `i` is triangle
    /// `i`, its normal that of its corners (right-hand rule).
    pub fn of_triangles(tris: impl IntoIterator<Item = Triangle>) -> Self {
        let mut s = SurfaceFaces::default();
        for (i, t) in tris.into_iter().enumerate() {
            s.tris.push(t);
            s.tri_face.push(i as u32);
            s.global_id.push(i as u64);
            s.mesh_face.push(i);
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let a = norm(n);
            s.normal
                .push(if a > 0.0 { scale(n, 1.0 / a) } else { [0.0; 3] });
        }
        s
    }

    /// Number of faces.
    pub fn len(&self) -> usize {
        self.global_id.len()
    }

    /// No faces.
    pub fn is_empty(&self) -> bool {
        self.global_id.is_empty()
    }
}

/// An axis-aligned box.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Aabb {
    /// Lower corner.
    pub lo: [f64; 3],
    /// Upper corner.
    pub hi: [f64; 3],
}

impl Aabb {
    /// The box of nothing.
    pub const EMPTY: Aabb = Aabb {
        lo: [f64::INFINITY; 3],
        hi: [f64::NEG_INFINITY; 3],
    };

    /// Takes the point in.
    pub fn grow(&mut self, p: [f64; 3]) {
        for i in 0..3 {
            self.lo[i] = self.lo[i].min(p[i]);
            self.hi[i] = self.hi[i].max(p[i]);
        }
    }

    /// Takes the box in.
    pub fn merge(&mut self, o: &Aabb) {
        for i in 0..3 {
            self.lo[i] = self.lo[i].min(o.lo[i]);
            self.hi[i] = self.hi[i].max(o.hi[i]);
        }
    }

    /// The box of some points.
    pub fn of(points: impl IntoIterator<Item = [f64; 3]>) -> Self {
        let mut b = Aabb::EMPTY;
        for p in points {
            b.grow(p);
        }
        b
    }

    /// The two boxes share a point (touching counts).
    pub fn overlaps(&self, o: &Aabb) -> bool {
        (0..3).all(|k| self.lo[k] <= o.hi[k] && o.lo[k] <= self.hi[k])
    }

    fn area(&self) -> f64 {
        let d = sub(self.hi, self.lo);
        if d[0] < 0.0 {
            return 0.0;
        }
        2.0 * (d[0] * d[1] + d[1] * d[2] + d[2] * d[0])
    }

    /// Squared distance from `x` to the box (0 inside).
    fn dist2(&self, x: [f64; 3]) -> f64 {
        let mut s = 0.0;
        for i in 0..3 {
            let d = if x[i] < self.lo[i] {
                self.lo[i] - x[i]
            } else if x[i] > self.hi[i] {
                x[i] - self.hi[i]
            } else {
                0.0
            };
            s += d * d;
        }
        s
    }
}

/// A node: an inner node holds its two children, a leaf a range of the
/// item order.
#[derive(Debug, Clone, Copy)]
pub struct Node {
    /// The box of everything below the node.
    pub bx: Aabb,
    /// Inner: index of the left child (the right one follows it). Leaf:
    /// start in `order`.
    pub first: u32,
    /// 0 for an inner node, else the number of items of the leaf.
    pub count: u32,
}

/// Ranges at least this long split into two subtrees built in parallel.
const PARALLEL: usize = 1 << 14;
/// Depth below which no further parallel split is made (the serial build
/// below it needs no recursion, whatever the shape of the tree).
const PARALLEL_DEPTH: usize = 32;

/// Builds the nodes over items with centroids `cent` and boxes `bx`
/// (binned surface-area heuristic, at most [`LEAF`] items per leaf);
/// returns the nodes (root first, the two children of an inner node next to
/// each other) and the items in leaf order. Large ranges build their two
/// subtrees in parallel; where that happens depends only on the range
/// sizes, so the tree depends only on the input values and their order, not
/// on the threads. At most `threads` threads work (0: all).
pub fn build_nodes(cent: &[[f64; 3]], bx: &[Aabb], asked: usize) -> (Vec<Node>, Vec<u32>) {
    let n = cent.len();
    let mut order: Vec<u32> = (0..n as u32).collect();
    if n == 0 {
        return (Vec::new(), order);
    }
    let nodes = build_range(&mut order, 0, 0, cent, bx, threads(asked));
    (nodes, order)
}

/// The subtree over `order`, the items `start..start + order.len()` of the
/// leaf order, root first.
fn build_range(
    order: &mut [u32],
    start: usize,
    depth: usize,
    cent: &[[f64; 3]],
    bx: &[Aabb],
    threads: usize,
) -> Vec<Node> {
    let n = order.len();
    if n < PARALLEL || depth >= PARALLEL_DEPTH {
        return build_serial(order, start, cent, bx);
    }
    let mut b = Aabb::EMPTY;
    for &t in order.iter() {
        b.merge(&bx[t as usize]);
    }
    let Some(m) = split(order, cent, bx, &mut Vec::new(), threads) else {
        return build_serial(order, start, cent, bx);
    };
    let (lo, hi) = order.split_at_mut(m);
    // the threads go to the two halves by their share of the work
    let left = (threads * m / n).clamp(1, threads.max(2) - 1);
    let right = threads.saturating_sub(left).max(1);
    let (l, r) = join(
        threads,
        || build_range(lo, start, depth + 1, cent, bx, left),
        || build_range(hi, start + m, depth + 1, cent, bx, right),
    );
    // layout: root, left root, right root, rest of the left subtree, rest
    // of the right subtree; inner nodes point to their (adjacent) children
    let nl = l.len() as u32;
    let mut nodes = Vec::with_capacity(1 + l.len() + r.len());
    nodes.push(Node {
        bx: b,
        first: 1,
        count: 0,
    });
    let moved = |nd: &Node, shift: u32| {
        let mut nd = *nd;
        if nd.count == 0 {
            nd.first += shift;
        }
        nd
    };
    nodes.push(moved(&l[0], 2));
    nodes.push(moved(&r[0], nl + 1));
    nodes.extend(l[1..].iter().map(|nd| moved(nd, 2)));
    nodes.extend(r[1..].iter().map(|nd| moved(nd, nl + 1)));
    nodes
}

/// The subtree over `order` without recursion (an explicit list of the
/// ranges still to split), root first.
fn build_serial(order: &mut [u32], start: usize, cent: &[[f64; 3]], bx: &[Aabb]) -> Vec<Node> {
    let n = order.len();
    let mut nodes = Vec::with_capacity(2 * n.max(1));
    nodes.push(Node {
        bx: Aabb::EMPTY,
        first: 0,
        count: 0,
    });
    // (node, start, end) still to split
    let mut todo = vec![(0usize, 0usize, n)];
    let mut scratch = Vec::new();
    while let Some((id, s, e)) = todo.pop() {
        let mut b = Aabb::EMPTY;
        for &t in &order[s..e] {
            b.merge(&bx[t as usize]);
        }
        nodes[id].bx = b;
        let split = if e - s > LEAF {
            split(&mut order[s..e], cent, bx, &mut scratch, 1)
        } else {
            None
        };
        match split {
            Some(m) => {
                let left = nodes.len();
                for _ in 0..2 {
                    nodes.push(Node {
                        bx: Aabb::EMPTY,
                        first: 0,
                        count: 0,
                    });
                }
                nodes[id].first = left as u32;
                nodes[id].count = 0;
                todo.push((left + 1, s + m, e));
                todo.push((left, s, s + m));
            }
            None => {
                nodes[id].first = (start + s) as u32;
                nodes[id].count = (e - s) as u32;
            }
        }
    }
    nodes
}

/// The closest point of a surface to a query point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Closest {
    /// Euclidean distance (m).
    pub distance: f64,
    /// The closest point.
    pub point: [f64; 3],
    /// The face (index into the [`SurfaceFaces`]).
    pub face: usize,
    /// Global id of the face.
    pub global_id: u64,
    /// Unit normal of the face, into the domain.
    pub normal: [f64; 3],
}

/// Bounding volume hierarchy over the triangles of a [`SurfaceFaces`].
#[derive(Debug, Clone)]
pub struct Bvh {
    /// The faces and their triangles.
    pub faces: SurfaceFaces,
    /// The nodes, root first.
    pub nodes: Vec<Node>,
    /// Triangles in leaf order.
    pub order: Vec<u32>,
}

impl Bvh {
    /// Builds the hierarchy (surface-area heuristic, binned) on every
    /// thread of the machine.
    pub fn build(faces: SurfaceFaces) -> Self {
        Self::build_on(faces, 0)
    }

    /// [`Bvh::build`] on at most `threads` threads (0: all); the tree is
    /// the same for any number.
    pub fn build_on(faces: SurfaceFaces, threads: usize) -> Self {
        let cent: Vec<[f64; 3]> = faces
            .tris
            .iter()
            .map(|t| {
                [
                    (t[0][0] + t[1][0] + t[2][0]) / 3.0,
                    (t[0][1] + t[1][1] + t[2][1]) / 3.0,
                    (t[0][2] + t[1][2] + t[2][2]) / 3.0,
                ]
            })
            .collect();
        let tbox: Vec<Aabb> = faces
            .tris
            .iter()
            .map(|t| {
                let mut b = Aabb::EMPTY;
                for &p in t {
                    b.grow(p);
                }
                b
            })
            .collect();
        let (nodes, order) = build_nodes(&cent, &tbox, threads);
        Bvh {
            faces,
            nodes,
            order,
        }
    }

    /// Fits the hierarchy to its triangles after their corners moved: the
    /// boxes and normals are made again, the tree keeps its shape. For
    /// small moves only; [`build`](Self::build) is better after large ones.
    /// `tris` are all the triangles, in the order they were given, each a
    /// face of its own ([`SurfaceFaces::of_triangles`]).
    pub fn refit(&mut self, tris: impl IntoIterator<Item = Triangle>) {
        self.faces = SurfaceFaces::of_triangles(tris);
        // the children of a node come after it
        for i in (0..self.nodes.len()).rev() {
            let Node { first, count, .. } = self.nodes[i];
            let first = first as usize;
            let mut bx = Aabb::EMPTY;
            if count > 0 {
                for &t in &self.order[first..first + count as usize] {
                    for &p in &self.faces.tris[t as usize] {
                        bx.grow(p);
                    }
                }
            } else {
                bx.merge(&self.nodes[first].bx);
                bx.merge(&self.nodes[first + 1].bx);
            }
            self.nodes[i].bx = bx;
        }
    }

    /// The faces of the hierarchy.
    pub fn faces(&self) -> &SurfaceFaces {
        &self.faces
    }

    /// Number of nodes.
    pub fn n_nodes(&self) -> usize {
        self.nodes.len()
    }

    /// The closest point of the surface to `x`; `None` for an empty
    /// surface. Among faces at the same distance the one with the smallest
    /// global id.
    pub fn closest(&self, x: [f64; 3]) -> Option<Closest> {
        self.closest_within(x, f64::INFINITY)
    }

    /// The closest point of the surface to `x` at a distance of at most
    /// `radius`, or `None` when no point is that near (a capped query:
    /// boxes farther than the radius are never opened). With an infinite
    /// radius this is [`closest`](Self::closest).
    pub fn closest_within(&self, x: [f64; 3], radius: f64) -> Option<Closest> {
        if self.nodes.is_empty() {
            return None;
        }
        // best: (d², global id, triangle, point)
        let mut best_d2 = radius * radius;
        let mut best_id = u64::MAX;
        let mut best_tri = usize::MAX;
        let mut best_p = [0.0; 3];
        let mut stack: Vec<u32> = Vec::with_capacity(64);
        stack.push(0);
        while let Some(i) = stack.pop() {
            let nd = self.nodes[i as usize];
            if nd.bx.dist2(x) > best_d2 {
                continue;
            }
            if nd.count > 0 {
                let s = nd.first as usize;
                for &t in &self.order[s..s + nd.count as usize] {
                    let t = t as usize;
                    let p = closest_on_triangle(x, &self.faces.tris[t]);
                    let d = sub(x, p);
                    let d2 = dot(d, d);
                    let id = self.faces.global_id[self.faces.tri_face[t] as usize];
                    if d2 < best_d2 || (d2 == best_d2 && (id, t) < (best_id, best_tri)) {
                        best_d2 = d2;
                        best_id = id;
                        best_tri = t;
                        best_p = p;
                    }
                }
            } else {
                let (l, r) = (nd.first, nd.first + 1);
                let dl = self.nodes[l as usize].bx.dist2(x);
                let dr = self.nodes[r as usize].bx.dist2(x);
                // the nearer child is visited first (pushed last)
                if dl <= dr {
                    stack.push(r);
                    stack.push(l);
                } else {
                    stack.push(l);
                    stack.push(r);
                }
            }
        }
        if best_tri == usize::MAX {
            return None;
        }
        let face = self.faces.tri_face[best_tri] as usize;
        Some(Closest {
            distance: best_d2.sqrt(),
            point: best_p,
            face,
            global_id: best_id,
            normal: self.faces.normal[face],
        })
    }

    /// The closest point by testing every triangle (for the tests).
    pub fn brute_force(&self, x: [f64; 3]) -> Option<Closest> {
        let mut best: Option<(f64, u64, usize, [f64; 3])> = None;
        for (t, tri) in self.faces.tris.iter().enumerate() {
            let p = closest_on_triangle(x, tri);
            let d = sub(x, p);
            let d2 = dot(d, d);
            let id = self.faces.global_id[self.faces.tri_face[t] as usize];
            if best.is_none_or(|(bd, bid, bt, _)| d2 < bd || (d2 == bd && (id, t) < (bid, bt))) {
                best = Some((d2, id, t, p));
            }
        }
        best.map(|(d2, id, t, p)| {
            let face = self.faces.tri_face[t] as usize;
            Closest {
                distance: d2.sqrt(),
                point: p,
                face,
                global_id: id,
                normal: self.faces.normal[face],
            }
        })
    }
}

/// Orders `order` (a range of items, ascending on entry) by the best split
/// of the binned surface-area heuristic and returns the size of the left
/// part, or `None` when no split is cheaper than a leaf. Both parts stay
/// ascending: the split is a stable partition of an ascending range, the
/// same order as a sort by (side, index), in linear time.
fn split(
    order: &mut [u32],
    cent: &[[f64; 3]],
    tbox: &[Aabb],
    scratch: &mut Vec<u32>,
    threads: usize,
) -> Option<usize> {
    let n = order.len();
    // boxes of the centroids and of the items; min and max are exact, so
    // the chunked parallel form gives the same boxes as a serial loop
    let (cb, bx) = chunked(
        order,
        threads,
        || (Aabb::EMPTY, Aabb::EMPTY),
        |acc, t| {
            acc.0.grow(cent[t as usize]);
            acc.1.merge(&tbox[t as usize]);
        },
        |a, b| {
            a.0.merge(&b.0);
            a.1.merge(&b.1);
        },
    );
    // cost of a leaf (relative units: one triangle test = 1, one box = 1)
    let parent = bx.area().max(f64::MIN_POSITIVE);
    let mut best: Option<(f64, usize, usize)> = None; // (cost, axis, bin)
    for axis in 0..3 {
        let (lo, hi) = (cb.lo[axis], cb.hi[axis]);
        if hi <= lo {
            continue;
        }
        let w = (hi - lo) / BINS as f64;
        let bin_of = |c: f64| (((c - lo) / w) as usize).min(BINS - 1);
        // counts are integers and boxes min and max: exact in any order
        let (counts, boxes) = chunked(
            order,
            threads,
            || ([0usize; BINS], [Aabb::EMPTY; BINS]),
            |acc, t| {
                let b = bin_of(cent[t as usize][axis]);
                acc.0[b] += 1;
                acc.1[b].merge(&tbox[t as usize]);
            },
            |a, b| {
                for k in 0..BINS {
                    a.0[k] += b.0[k];
                    a.1[k].merge(&b.1[k]);
                }
            },
        );
        // sweep: area and count of the left part of each split position
        let mut left_a = [0.0; BINS];
        let mut left_n = [0usize; BINS];
        let (mut acc, mut cnt) = (Aabb::EMPTY, 0);
        for b in 0..BINS - 1 {
            acc.merge(&boxes[b]);
            cnt += counts[b];
            left_a[b] = acc.area();
            left_n[b] = cnt;
        }
        let (mut acc, mut cnt) = (Aabb::EMPTY, 0);
        for b in (1..BINS).rev() {
            acc.merge(&boxes[b]);
            cnt += counts[b];
            let nl = left_n[b - 1];
            if nl == 0 || cnt == 0 {
                continue;
            }
            let cost = 1.0 + (left_a[b - 1] * nl as f64 + acc.area() * cnt as f64) / parent;
            if best.is_none_or(|(c, _, _)| cost < c) {
                best = Some((cost, axis, b - 1));
            }
        }
    }
    let leaf_cost = n as f64;
    match best {
        Some((cost, axis, bin)) if cost < leaf_cost || n > 4 * LEAF => {
            let (lo, hi) = (cb.lo[axis], cb.hi[axis]);
            let w = (hi - lo) / BINS as f64;
            let bin_of = |c: f64| (((c - lo) / w) as usize).min(BINS - 1);
            // a stable total order: left bins first, then by index
            debug_assert!(order.windows(2).all(|w| w[0] < w[1]));
            scratch.clear();
            let mut m = 0;
            for i in 0..n {
                let t = order[i];
                if bin_of(cent[t as usize][axis]) <= bin {
                    order[m] = t;
                    m += 1;
                } else {
                    scratch.push(t);
                }
            }
            order[m..].copy_from_slice(scratch);
            Some(m)
        }
        Some(_) => None,
        None if n > 4 * LEAF => {
            // all centroids coincide: split the index range in halves
            order.sort_unstable();
            Some(n / 2)
        }
        None => None,
    }
}

/// Folds `items` with `add` into an accumulator from `init`, in parallel
/// chunks merged by `merge` for long slices. Only for exact (associative
/// and commutative) accumulations: integer counts, minima and maxima.
fn chunked<A: Send>(
    items: &[u32],
    threads: usize,
    init: impl Fn() -> A + Sync,
    add: impl Fn(&mut A, u32) + Sync,
    merge: impl Fn(&mut A, A) + Sync,
) -> A {
    const CHUNK: usize = 1 << 15;
    let fold = |ch: &[u32]| {
        let mut a = init();
        for &t in ch {
            add(&mut a, t);
        }
        a
    };
    if threads < 2 || items.len() < 2 * CHUNK {
        return fold(items);
    }
    let chunks: Vec<&[u32]> = items.chunks(CHUNK).collect();
    let parts = map(chunks.len(), 1, threads, |i| fold(chunks[i]));
    let mut all = init();
    for p in parts {
        merge(&mut all, p);
    }
    all
}

/// The closest point of triangle `t` to `x` (Ericson 2005, 5.1.5).
#[inline]
pub fn closest_on_triangle(x: [f64; 3], t: &[[f64; 3]; 3]) -> [f64; 3] {
    let (a, b, c) = (t[0], t[1], t[2]);
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(x, a);
    let d1 = dot(ab, ap);
    let d2 = dot(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = sub(x, b);
    let d3 = dot(ab, bp);
    let d4 = dot(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return add_scaled(a, ab, v);
    }
    let cp = sub(x, c);
    let d5 = dot(ab, cp);
    let d6 = dot(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return add_scaled(a, ac, w);
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return add_scaled(b, sub(c, b), w);
    }
    let den = va + vb + vc;
    if den == 0.0 {
        // a degenerate triangle (zero area): the nearest of its edges
        let cands = [seg(x, a, b), seg(x, b, c), seg(x, c, a)];
        let mut best = cands[0];
        let mut bd = dot(sub(x, best), sub(x, best));
        for &p in &cands[1..] {
            let d = dot(sub(x, p), sub(x, p));
            if d < bd {
                bd = d;
                best = p;
            }
        }
        return best;
    }
    // inside the face region: the projection onto the plane of the
    // triangle, x − n (n·(x − a))/|n|² (exact for a wall in a coordinate
    // plane, where the barycentric form rounds)
    let n = cross(ab, ac);
    let s = dot(n, ap) / dot(n, n);
    [x[0] - n[0] * s, x[1] - n[1] * s, x[2] - n[2] * s]
}

fn add_scaled(a: [f64; 3], d: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] + d[0] * s, a[1] + d[1] * s, a[2] + d[2] * s]
}

/// The closest point of segment a–b to x.
fn seg(x: [f64; 3], a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    let d = sub(b, a);
    let dd = dot(d, d);
    if dd == 0.0 {
        return a;
    }
    let s = (dot(sub(x, a), d) / dd).clamp(0.0, 1.0);
    add_scaled(a, d, s)
}
