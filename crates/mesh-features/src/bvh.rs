//! A bounding-volume tree over the triangles, for the rays of the gap
//! finder (median split on the longest axis; Möller and Trumbore's
//! ray-triangle test).

use crate::surface::{Point, Surface, cross, dot, sub};

struct Node {
    lo: Point,
    hi: Point,
    /// Leaf: first index and count into `order`; inner: the two children.
    a: u32,
    b: u32,
    leaf: bool,
}

pub(crate) struct Bvh {
    nodes: Vec<Node>,
    order: Vec<u32>,
}

const LEAF: usize = 4;

impl Bvh {
    pub(crate) fn new(surface: &Surface) -> Self {
        let n = surface.triangles.len();
        let centroids: Vec<Point> = (0..n).map(|t| surface.centroid(t)).collect();
        let mut order: Vec<u32> = (0..n as u32).collect();
        let mut nodes = Vec::with_capacity(2 * n / LEAF + 1);
        let mut stack = vec![(0usize, n, usize::MAX)];
        while let Some((first, count, parent)) = stack.pop() {
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for &t in &order[first..first + count] {
                for v in surface.triangles[t as usize] {
                    let p = surface.points[v as usize];
                    for k in 0..3 {
                        lo[k] = lo[k].min(p[k]);
                        hi[k] = hi[k].max(p[k]);
                    }
                }
            }
            let id = nodes.len();
            if parent != usize::MAX {
                // the right child is pushed first, so it is built last
                let node: &mut Node = &mut nodes[parent];
                if node.a == u32::MAX {
                    node.a = id as u32;
                } else {
                    node.b = id as u32;
                }
            }
            if count <= LEAF {
                nodes.push(Node {
                    lo,
                    hi,
                    a: first as u32,
                    b: count as u32,
                    leaf: true,
                });
                continue;
            }
            let axis = (0..3)
                .max_by(|&i, &j| (hi[i] - lo[i]).total_cmp(&(hi[j] - lo[j])))
                .unwrap_or(0);
            let half = count / 2;
            order[first..first + count].select_nth_unstable_by(half, |&s, &t| {
                centroids[s as usize][axis].total_cmp(&centroids[t as usize][axis])
            });
            nodes.push(Node {
                lo,
                hi,
                a: u32::MAX,
                b: u32::MAX,
                leaf: false,
            });
            stack.push((first + half, count - half, id));
            stack.push((first, half, id));
        }
        Self { nodes, order }
    }

    /// The nearest triangle a ray meets within `reach`, except `skip`:
    /// its distance and number.
    pub(crate) fn nearest(
        &self,
        surface: &Surface,
        origin: Point,
        direction: Point,
        reach: f64,
        skip: u32,
    ) -> Option<(f64, u32)> {
        if self.nodes.is_empty() {
            return None;
        }
        let inverse = direction.map(|d| 1.0 / d);
        let mut best: Option<(f64, u32)> = None;
        let mut limit = reach;
        let mut stack = vec![0u32];
        while let Some(i) = stack.pop() {
            let node = &self.nodes[i as usize];
            let (mut near, mut far) = (0.0f64, limit);
            for k in 0..3 {
                let (t0, t1) = (
                    (node.lo[k] - origin[k]) * inverse[k],
                    (node.hi[k] - origin[k]) * inverse[k],
                );
                // a ray along a slab face gives NaN: the box test then
                // keeps the node, which is the safe side
                near = near.max(t0.min(t1));
                far = far.min(t0.max(t1));
            }
            if near > far {
                continue;
            }
            if !node.leaf {
                stack.push(node.a);
                stack.push(node.b);
                continue;
            }
            for &t in &self.order[node.a as usize..(node.a + node.b) as usize] {
                if t == skip {
                    continue;
                }
                let [a, b, c] = surface.triangles[t as usize].map(|v| surface.points[v as usize]);
                let (e1, e2) = (sub(b, a), sub(c, a));
                let p = cross(direction, e2);
                let det = dot(e1, p);
                if det.abs() < 1e-300 {
                    continue;
                }
                let s = sub(origin, a);
                let u = dot(s, p) / det;
                let q = cross(s, e1);
                let v = dot(direction, q) / det;
                let d = dot(e2, q) / det;
                if u >= 0.0 && v >= 0.0 && u + v <= 1.0 && d > 0.0 && d < limit {
                    limit = d;
                    best = Some((d, t));
                }
            }
        }
        best
    }
}
