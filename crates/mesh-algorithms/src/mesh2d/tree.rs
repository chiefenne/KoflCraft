//! A search tree over boxes in the plane (segments, points), for the three
//! questions of the 2D mesher: what does a ray hit first, which items lie
//! near a box, and how small is a size field of sources here.

use super::{P2, cross, dist, sub};

#[derive(Clone, Copy, Debug)]
struct Node {
    min: P2,
    max: P2,
    /// Items `first..first + count` of the order (a leaf), or the two
    /// children `first`, `first + 1` (count 0).
    first: usize,
    count: usize,
    /// The smallest value of the items below.
    low: f64,
}

/// Segments (a point is a segment of no length), each with a value.
pub struct Tree {
    pub segments: Vec<[P2; 2]>,
    pub values: Vec<f64>,
    order: Vec<usize>,
    nodes: Vec<Node>,
}

const LEAF: usize = 6;

fn box_of(segments: &[[P2; 2]], items: &[usize]) -> (P2, P2) {
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    for &i in items {
        for p in segments[i] {
            for k in 0..2 {
                min[k] = min[k].min(p[k]);
                max[k] = max[k].max(p[k]);
            }
        }
    }
    (min, max)
}

/// The distance of p from a box (zero inside).
fn box_distance(p: P2, min: P2, max: P2) -> f64 {
    let dx = (min[0] - p[0]).max(p[0] - max[0]).max(0.0);
    let dy = (min[1] - p[1]).max(p[1] - max[1]).max(0.0);
    (dx * dx + dy * dy).sqrt()
}

/// Where the ray o + t d meets the segment a-b: t and the share along the
/// segment, for t > 0.
pub fn ray_segment(o: P2, d: P2, a: P2, b: P2) -> Option<(f64, f64)> {
    let e = sub(b, a);
    let den = cross(d, e);
    if den == 0.0 {
        return None;
    }
    let w = sub(a, o);
    let t = cross(w, e) / den;
    let u = cross(w, d) / den;
    (t > 0.0 && (0.0..=1.0).contains(&u)).then_some((t, u))
}

impl Tree {
    pub fn new(segments: Vec<[P2; 2]>, values: Vec<f64>) -> Self {
        let n = segments.len();
        let mut tree = Self {
            values: if values.len() == n {
                values
            } else {
                vec![0.0; n]
            },
            order: (0..n).collect(),
            nodes: Vec::with_capacity(2 * n / LEAF + 2),
            segments,
        };
        if n > 0 {
            tree.nodes.push(Node {
                min: [0.0; 2],
                max: [0.0; 2],
                first: 0,
                count: n,
                low: 0.0,
            });
            tree.split(0);
        }
        tree
    }

    pub fn points(points: &[P2], values: Vec<f64>) -> Self {
        Self::new(points.iter().map(|&p| [p, p]).collect(), values)
    }

    pub fn is_empty(&self) -> bool {
        self.segments.is_empty()
    }

    fn split(&mut self, at: usize) {
        // an explicit stack: the depth of a bad split must not be the
        // depth of the call stack
        let mut todo = vec![at];
        while let Some(at) = todo.pop() {
            let Node { first, count, .. } = self.nodes[at];
            let items = &self.order[first..first + count];
            let (min, max) = box_of(&self.segments, items);
            let low = items
                .iter()
                .map(|&i| self.values[i])
                .fold(f64::INFINITY, f64::min);
            self.nodes[at].min = min;
            self.nodes[at].max = max;
            self.nodes[at].low = low;
            if count <= LEAF {
                continue;
            }
            let axis = usize::from(max[1] - min[1] > max[0] - min[0]);
            let segments = &self.segments;
            let mid = |i: usize| segments[i][0][axis] + segments[i][1][axis];
            let half = count / 2;
            self.order[first..first + count]
                .select_nth_unstable_by(half, |&a, &b| mid(a).total_cmp(&mid(b)));
            let child = self.nodes.len();
            for (f, c) in [(first, half), (first + half, count - half)] {
                self.nodes.push(Node {
                    min: [0.0; 2],
                    max: [0.0; 2],
                    first: f,
                    count: c,
                    low: 0.0,
                });
            }
            self.nodes[at].first = child;
            self.nodes[at].count = 0;
            todo.push(child);
            todo.push(child + 1);
        }
    }

    /// Every item whose box touches the box `min`..`max`.
    pub fn near(&self, min: P2, max: P2, mut found: impl FnMut(usize)) {
        if self.nodes.is_empty() {
            return;
        }
        let mut stack = vec![0usize];
        while let Some(at) = stack.pop() {
            let n = self.nodes[at];
            if n.min[0] > max[0] || n.max[0] < min[0] || n.min[1] > max[1] || n.max[1] < min[1] {
                continue;
            }
            if n.count == 0 {
                stack.push(n.first);
                stack.push(n.first + 1);
            } else {
                for &i in &self.order[n.first..n.first + n.count] {
                    found(i);
                }
            }
        }
    }

    /// The first segment the ray o + t d (unit d) meets before `reach`,
    /// leaving out those `skip` names: (t, segment).
    pub fn ray(
        &self,
        o: P2,
        d: P2,
        reach: f64,
        skip: impl Fn(usize) -> bool,
    ) -> Option<(f64, usize)> {
        let mut best: Option<(f64, usize)> = None;
        let mut reach = reach;
        if self.nodes.is_empty() {
            return None;
        }
        let mut stack = vec![0usize];
        while let Some(at) = stack.pop() {
            let n = self.nodes[at];
            // the box of the ray up to its reach against the node's box,
            // then the slab test
            let mut t0 = 0.0f64;
            let mut t1 = reach;
            let mut miss = false;
            for k in 0..2 {
                if d[k] == 0.0 {
                    miss |= o[k] < n.min[k] || o[k] > n.max[k];
                } else {
                    let (a, b) = ((n.min[k] - o[k]) / d[k], (n.max[k] - o[k]) / d[k]);
                    t0 = t0.max(a.min(b));
                    t1 = t1.min(a.max(b));
                }
            }
            let slack = 1e-9 * (1.0 + reach.abs());
            if miss || t0 > t1 + slack {
                continue;
            }
            if n.count == 0 {
                stack.push(n.first);
                stack.push(n.first + 1);
                continue;
            }
            for &i in &self.order[n.first..n.first + n.count] {
                if skip(i) {
                    continue;
                }
                let [a, b] = self.segments[i];
                if let Some((t, _)) = ray_segment(o, d, a, b)
                    && t < reach
                {
                    reach = t;
                    best = Some((t, i));
                }
            }
        }
        best
    }

    /// The smallest of `value + rate * distance` over the items that are
    /// points, not above `cap`.
    pub fn field(&self, p: P2, rate: f64, cap: f64) -> f64 {
        let mut best = cap;
        if self.nodes.is_empty() {
            return best;
        }
        let mut stack = vec![0usize];
        while let Some(at) = stack.pop() {
            let n = self.nodes[at];
            if n.low + rate * box_distance(p, n.min, n.max) >= best {
                continue;
            }
            if n.count == 0 {
                // the nearer child last, so it is looked at first
                let (a, b) = (n.first, n.first + 1);
                let da = box_distance(p, self.nodes[a].min, self.nodes[a].max);
                let db = box_distance(p, self.nodes[b].min, self.nodes[b].max);
                if da < db {
                    stack.push(b);
                    stack.push(a);
                } else {
                    stack.push(a);
                    stack.push(b);
                }
                continue;
            }
            for &i in &self.order[n.first..n.first + n.count] {
                let v = self.values[i] + rate * dist(p, self.segments[i][0]);
                if v < best {
                    best = v;
                }
            }
        }
        best
    }
}

/// Whether the segments a-b and c-d cross or touch, by exact signs. Shared
/// end points do not count when `ends` is false.
pub fn segments_meet(a: P2, b: P2, c: P2, d: P2, ends: bool) -> bool {
    use crate::planar::orient;
    use std::cmp::Ordering::Equal;
    if !ends && (a == c || a == d || b == c || b == d) {
        // two segments from one point meet again only when they overlap
        let (p, q, r) = if a == c {
            (a, b, d)
        } else if a == d {
            (a, b, c)
        } else if b == c {
            (b, a, d)
        } else {
            (b, a, c)
        };
        if orient(p, q, r) != Equal {
            return false;
        }
        let (u, v) = (sub(q, p), sub(r, p));
        return u[0] * v[0] + u[1] * v[1] > 0.0;
    }
    let (o1, o2) = (orient(a, b, c), orient(a, b, d));
    let (o3, o4) = (orient(c, d, a), orient(c, d, b));
    if o1 != o2 && o3 != o4 && o1 != Equal && o2 != Equal && o3 != Equal && o4 != Equal {
        return true;
    }
    let within = |p: P2, q: P2, r: P2| {
        r[0] >= p[0].min(q[0])
            && r[0] <= p[0].max(q[0])
            && r[1] >= p[1].min(q[1])
            && r[1] <= p[1].max(q[1])
    };
    (o1 == Equal && within(a, b, c))
        || (o2 == Equal && within(a, b, d))
        || (o3 == Equal && within(c, d, a))
        || (o4 == Equal && within(c, d, b))
        || (o1 != o2 && o3 != o4)
}
