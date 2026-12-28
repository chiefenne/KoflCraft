//! The triangles of the inside (PL-09): a constrained Delaunay
//! triangulation of the loops the layers left, filled from the boundary
//! inwards and smoothed.
//!
//! Filling follows Rebay ("Efficient unstructured mesh generation by means
//! of Delaunay triangulation and Bowyer-Watson algorithm", J. Comput. Phys.
//! 106, 1993): a triangle is accepted when its circumradius is near the one
//! of an equilateral triangle of the size asked there; a triangle that is
//! too large and lies next to the boundary or to an accepted triangle gets
//! a new point on the line from the middle of that edge to its
//! circumcentre, placed so that the new triangle on the edge has the
//! circumradius asked. The point goes in by the Bowyer-Watson update of
//! `crate::planar`, which never crosses a constraint, so the boundary nodes
//! stay as the layers left them and the triangles join them node to node.

use std::cmp::{Ordering, Reverse};
use std::collections::{BinaryHeap, HashMap};

use super::layers::Layered;
use super::size::SizeField;
use super::{CellKind, Mesh2, Options, P2, Refusal, add, cross, dist, dot, left, scale, sub, unit};
use crate::planar::{CORNERS, Cdt, NONE, Refused, circumcircle, orient};

/// A triangle is accepted up to this multiple of the circumradius asked.
const ACCEPT: f64 = 1.3;
/// A new point keeps this share of the size from every node near it, and
/// from every constraint.
const CLEAR: f64 = 0.55;

#[derive(Clone, Copy, PartialEq)]
struct Radius(f64);
impl Eq for Radius {}
impl PartialOrd for Radius {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Radius {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.total_cmp(&other.0)
    }
}

/// The circumradius of the triangle on a front edge, in half edges, at
/// most.
const GROW: f64 = 1.5;

const OUT: u8 = 0;
const ACCEPTED: u8 = 1;
const WAITING: u8 = 2;

/// The shape of a triangle: 1 for an equilateral one, 0 for a flat one
/// (4 sqrt(3) area over the sum of the squared sides).
pub fn triangle_shape(a: P2, b: P2, c: P2) -> f64 {
    let area = 0.5 * cross(sub(b, a), sub(c, a));
    let sides = dot(sub(b, a), sub(b, a)) + dot(sub(c, b), sub(c, b)) + dot(sub(a, c), sub(a, c));
    if sides > 0.0 {
        4.0 * 3f64.sqrt() * area / sides
    } else {
        0.0
    }
}

struct Fill<'a> {
    cdt: Cdt,
    field: &'a SizeField,
    inside: Vec<bool>,
    status: Vec<u8>,
    radius: Vec<f64>,
    heap: BinaryHeap<(Reverse<Radius>, usize)>,
    placement: super::Placement,
}

impl Fill<'_> {
    fn is_inside(&self, t: usize) -> bool {
        t != NONE
            && self.cdt.alive[t]
            && self
                .inside
                .get(self.cdt.region[t])
                .copied()
                .unwrap_or(false)
    }

    fn classify(&mut self, t: usize) {
        if self.status.len() <= t {
            self.status.resize(t + 1, OUT);
            self.radius.resize(t + 1, 0.0);
        }
        if !self.is_inside(t) {
            self.status[t] = OUT;
            return;
        }
        let [a, b, c] = self.cdt.tris[t].map(|v| self.cdt.points[v]);
        let centre = scale(add(add(a, b), c), 1.0 / 3.0);
        let asked = self.field.at(centre) / 3f64.sqrt();
        let r = circumcircle(a, b, c).map_or(f64::INFINITY, |(_, r)| r);
        self.radius[t] = r;
        self.status[t] = if r > ACCEPT * asked {
            WAITING
        } else {
            ACCEPTED
        };
    }

    fn status_of(&self, t: usize) -> u8 {
        if t == NONE {
            OUT
        } else {
            self.status.get(t).copied().unwrap_or(OUT)
        }
    }

    /// The edge of a waiting triangle that lies on the front: a
    /// constraint, or the side of an accepted triangle. The shortest.
    fn front_edge(&self, t: usize) -> Option<usize> {
        let mut best: Option<(f64, usize)> = None;
        for i in 0..3 {
            let [a, b] = self.cdt.edge(t, i);
            let n = self.cdt.neighbour(t, i);
            if self.cdt.is_constrained(a, b) || self.status_of(n) != WAITING {
                let l = dist(self.cdt.points[a], self.cdt.points[b]);
                if best.is_none_or(|(m, _)| l < m) {
                    best = Some((l, i));
                }
            }
        }
        best.map(|(_, i)| i)
    }

    fn push_if_active(&mut self, t: usize) {
        if self.status_of(t) == WAITING && self.cdt.alive[t] && self.front_edge(t).is_some() {
            self.heap.push((Reverse(Radius(self.radius[t])), t));
        }
    }

    /// Whether a new point at x, in triangle `at`, keeps clear of the
    /// nodes and constraints around it.
    fn clear(&self, x: P2, at: usize) -> bool {
        let keep = CLEAR * self.field.at(x);
        let mut around = vec![at];
        for i in 0..3 {
            let n = self.cdt.neighbour(at, i);
            if n != NONE {
                around.push(n);
            }
        }
        for &t in &around {
            for i in 0..3 {
                let [a, b] = self.cdt.edge(t, i);
                let (pa, pb) = (self.cdt.points[a], self.cdt.points[b]);
                if dist(x, pa) < keep {
                    return false;
                }
                if self.cdt.is_constrained(a, b) && super::curve::segment_distance(x, pa, pb) < keep
                {
                    return false;
                }
            }
        }
        true
    }

    /// Rebay's point for the waiting triangle t on its front edge i.
    fn point(&self, t: usize, i: usize) -> Option<P2> {
        let [a, b] = self.cdt.edge(t, i);
        let (pa, pb) = (self.cdt.points[a], self.cdt.points[b]);
        let apex = self.cdt.points[self.cdt.tris[t][i]];
        let m = scale(add(pa, pb), 0.5);
        // into the triangle
        let n = left(unit(sub(pb, pa)));
        let (centre, _) = circumcircle(pa, pb, apex)?;
        if self.placement == super::Placement::Circumcentre {
            return Some(centre);
        }
        let p = 0.5 * dist(pa, pb);
        let q = dot(sub(centre, m), n);
        let asked = self.field.at(m) / 3f64.sqrt();
        // not more than half again the half edge: the triangle on a short
        // edge stays near equilateral (its apex angle above 40°) where the
        // size asked is larger than the edge, and the sizes grow from there
        let mut f = asked.max(p).min(GROW * p);
        if q > 0.0 {
            f = f.min((p * p + q * q) / (2.0 * q));
        }
        let d = f + (f * f - p * p).max(0.0).sqrt();
        Some(add(m, scale(n, d)))
    }

    fn refine(&mut self) {
        let mut guard = 0usize;
        while let Some((_, t)) = self.heap.pop() {
            guard += 1;
            if guard > 50_000_000 {
                break;
            }
            if !self.cdt.alive[t] || self.status_of(t) != WAITING {
                continue;
            }
            let Some(i) = self.front_edge(t) else {
                continue;
            };
            let give_up = |s: &mut Self| {
                s.status[t] = ACCEPTED;
                for k in 0..3 {
                    let n = s.cdt.neighbour(t, k);
                    if n != NONE {
                        s.push_if_active(n);
                    }
                }
            };
            let Some(x) = self.point(t, i) else {
                give_up(self);
                continue;
            };
            self.cdt.start_at(t);
            let ok = match self.cdt.locate(x) {
                Some(at) => self.is_inside(at) && self.clear(x, at),
                None => false,
            };
            if !ok {
                give_up(self);
                continue;
            }
            match self.cdt.insert(x) {
                Ok(_) => {
                    let created = self.cdt.created.clone();
                    for &c in &created {
                        self.classify(c);
                    }
                    for &c in &created {
                        self.push_if_active(c);
                        for k in 0..3 {
                            let n = self.cdt.neighbour(c, k);
                            if n != NONE {
                                self.push_if_active(n);
                            }
                        }
                    }
                }
                Err(Refused::Duplicate(_) | Refused::Outside | Refused::Constrained) => {
                    give_up(self);
                }
            }
        }
    }

    /// One pass of smoothing: each free node goes to the middle of its
    /// neighbours when that makes its worst triangle better.
    fn smooth(&mut self, free_from: usize) {
        for v in free_from..self.cdt.points.len() {
            let star = self.cdt.around(v);
            if star.is_empty() || !star.iter().all(|&t| self.is_inside(t)) {
                continue;
            }
            let mut sum = [0.0, 0.0];
            let mut count = 0.0;
            for &t in &star {
                for w in self.cdt.tris[t] {
                    if w != v {
                        sum = add(sum, self.cdt.points[w]);
                        count += 1.0;
                    }
                }
            }
            if count == 0.0 {
                continue;
            }
            let old = self.cdt.points[v];
            let new = scale(sum, 1.0 / count);
            let worst = |s: &Self, at: P2| -> Option<f64> {
                let mut worst = f64::INFINITY;
                for &t in &star {
                    let p = s.cdt.tris[t].map(|w| if w == v { at } else { s.cdt.points[w] });
                    if orient(p[0], p[1], p[2]) != Ordering::Greater {
                        return None;
                    }
                    worst = worst.min(triangle_shape(p[0], p[1], p[2]));
                }
                Some(worst)
            };
            let before = worst(self, old).unwrap_or(0.0);
            if let Some(after) = worst(self, new)
                && after > before
            {
                self.cdt.points[v] = new;
            }
        }
        self.cdt.make_delaunay();
    }
}

pub fn fill(layered: Layered, field: &SizeField, options: &Options) -> Result<Mesh2, Refusal> {
    let Layered {
        mut nodes,
        mut cells,
        boundary,
        core,
        squeezed,
        corners,
        ..
    } = layered;
    let mut kinds = vec![CellKind::Layer; cells.len()];
    if core.iter().all(|r| r.len() < 3) {
        return Err(Refusal::new(
            "nothing is left to fill inside the layers",
            None,
        ));
    }
    let mut front = Vec::new();
    for ring in &core {
        let n = ring.len();
        for i in 0..n {
            front.push([ring[i], ring[(i + 1) % n]]);
        }
    }
    let first_free = nodes.len();
    for triangle in triangles(&mut nodes, &front, field, options)? {
        cells.push(triangle.to_vec());
        kinds.push(CellKind::Fill);
    }
    Ok(Mesh2 {
        nodes,
        cells,
        kinds,
        boundary,
        free_from: first_free,
        squeezed,
        corners,
    })
}

/// Whether p lies inside the edges of closed loops (even-odd rule).
fn inside_edges(edges: &[[P2; 2]], p: P2) -> bool {
    let mut inside = false;
    for [a, b] in edges {
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if x > p[0] {
                inside = !inside;
            }
        }
    }
    inside
}

/// Fill what the edges of `front` enclose with triangles of the sizes of
/// `field`: the edges are kept as edges of the triangles, the new nodes
/// are added to `nodes`. The edges form closed loops, each node the start
/// of an edge; a point is inside when it lies within an odd number of
/// them.
pub(crate) fn triangles(
    nodes: &mut Vec<P2>,
    front: &[[usize; 2]],
    field: &SizeField,
    options: &Options,
) -> Result<Vec<[usize; 3]>, Refusal> {
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    for edge in front {
        for &v in edge {
            for k in 0..2 {
                min[k] = min[k].min(nodes[v][k]);
                max[k] = max[k].max(nodes[v][k]);
            }
        }
    }
    if front.len() < 3 {
        return Err(Refusal::new("nothing is left to fill", None));
    }
    let mut cdt = Cdt::new(min, max);
    // the node of the mesh at each vertex of the triangulation
    let mut node_of: Vec<usize> = vec![NONE; CORNERS];
    let mut vertex_of: HashMap<usize, usize> = HashMap::new();
    for &[v, _] in front {
        if vertex_of.contains_key(&v) {
            continue;
        }
        let id = match cdt.insert(nodes[v]) {
            Ok(id) => {
                node_of.push(v);
                id
            }
            Err(Refused::Duplicate(id)) => {
                return Err(Refusal::new(
                    "two nodes of the boundary of the inside fall on one point: the layers of two walls touch there",
                    Some(cdt.points[id]),
                ));
            }
            Err(_) => {
                return Err(Refusal::new(
                    "a node of the boundary could not be placed",
                    Some(nodes[v]),
                ));
            }
        };
        vertex_of.insert(v, id);
    }
    for &[a, b] in front {
        let (Some(&from), Some(&to)) = (vertex_of.get(&a), vertex_of.get(&b)) else {
            return Err(Refusal::new(
                "the boundary of the inside is not closed",
                Some(nodes[b]),
            ));
        };
        cdt.constrain(from, to).map_err(|e| {
            Refusal::new(
                format!(
                    "the boundary of the inside could not be kept as edges of the triangles ({e})"
                ),
                Some(cdt.points[from]),
            )
        })?;
    }
    cdt.make_delaunay();
    let regions = cdt.label_regions();
    let edges: Vec<[P2; 2]> = front.iter().map(|e| e.map(|v| nodes[v])).collect();
    let mut inside = vec![false; regions];
    let mut seen = vec![false; regions];
    for t in 0..cdt.tris.len() {
        let r = cdt.region[t];
        if !cdt.alive[t] || r >= regions || seen[r] {
            continue;
        }
        seen[r] = true;
        let [a, b, c] = cdt.tris[t].map(|v| cdt.points[v]);
        let centre = scale(add(add(a, b), c), 1.0 / 3.0);
        // in the material: inside an odd number of the loops
        inside[r] = inside_edges(&edges, centre);
    }
    let free_from = cdt.points.len();
    let mut fill = Fill {
        cdt,
        field,
        inside,
        status: Vec::new(),
        radius: Vec::new(),
        heap: BinaryHeap::new(),
        placement: options.placement,
    };
    for t in 0..fill.cdt.tris.len() {
        fill.classify(t);
    }
    for t in 0..fill.cdt.tris.len() {
        fill.push_if_active(t);
    }
    fill.refine();
    for _ in 0..options.smoothing {
        fill.smooth(free_from);
    }
    let cdt = &fill.cdt;
    node_of.resize(cdt.points.len(), NONE);
    for v in free_from..cdt.points.len() {
        node_of[v] = nodes.len();
        nodes.push(cdt.points[v]);
    }
    let mut out = Vec::new();
    for (t, corners) in cdt.tris.iter().enumerate() {
        if fill.is_inside(t) {
            let tri = corners.map(|v| node_of[v]);
            if tri.contains(&NONE) {
                return Err(Refusal::new(
                    "a triangle of the inside reaches outside its boundary",
                    None,
                ));
            }
            out.push(tri);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::super::Placement;
    use super::super::size::{SizeOptions, inside_polygon};
    use super::*;

    /// Keep: what closed chains of edges enclose is filled with triangles
    /// that keep every edge (PL-17: the place where a block fails is
    /// filled between the blocks that stay): an L and a square beside it,
    /// their edges given in no order, are covered exactly; every given
    /// edge is the side of one triangle that lies on its left, every other
    /// side has a triangle on either side, and the nodes that were there
    /// stay, the new ones come after them. A fill that took the hull of
    /// its nodes for the inside (the notch of the L, the gap between the
    /// two) or that numbered its nodes anew breaks it; the fill of a whole
    /// inside is given its rings in order and has no notch between two
    /// chains.
    #[test]
    fn what_chains_of_edges_enclose_is_filled_and_the_edges_kept() {
        // two nodes that are not part of the chains, then the L (2 x 2
        // less its upper right square) and the square, counter-clockwise
        let l = [
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [1.0, 1.0],
            [1.0, 2.0],
            [0.0, 2.0],
            [0.0, 1.0],
        ];
        let square = [[4.0, 0.0], [5.0, 0.0], [5.0, 1.0], [4.0, 1.0]];
        let mut nodes: Vec<P2> = vec![[-3.0, 7.0], [9.0, -2.0]];
        nodes.extend(l);
        nodes.extend(square);
        let given = nodes.clone();
        let mut front: Vec<[usize; 2]> = Vec::new();
        for k in 0..8 {
            // the edges of the two chains in turn
            front.push([2 + k, 2 + (k + 1) % 8]);
            if k < 4 {
                front.push([10 + k, 10 + (k + 1) % 4]);
            }
        }
        let options = Options {
            size: SizeOptions {
                max: 1.0,
                min: 0.1,
                per_circle: 32.0,
                across_gap: 8.0,
                growth: 1.2,
                zones: Vec::new(),
            },
            layers: Vec::new(),
            fan_above: 1.0,
            smoothing: 3,
            placement: Placement::Frontal,
        };
        let triangles =
            triangles(&mut nodes, &front, &SizeField::uniform(1.0), &options).expect("a fill");
        assert_eq!(&nodes[..given.len()], &given[..]);
        let mut sides: HashMap<(usize, usize), usize> = HashMap::new();
        let mut area = 0.0;
        for t in &triangles {
            let [a, b, c] = t.map(|v| nodes[v]);
            let twice = cross(sub(b, a), sub(c, a));
            assert!(twice > 0.0, "{t:?} is not counter-clockwise");
            area += 0.5 * twice;
            let centre = [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0];
            assert!(
                inside_polygon(&l, centre) || inside_polygon(&square, centre),
                "a triangle at {centre:?}"
            );
            for k in 0..3 {
                *sides.entry((t[k], t[(k + 1) % 3])).or_insert(0) += 1;
            }
        }
        assert!((area - 4.0).abs() < 1e-9, "area {area}");
        for &[a, b] in &front {
            assert_eq!(sides.get(&(a, b)), Some(&1), "edge {a} to {b}");
            assert_eq!(sides.get(&(b, a)), None, "edge {a} to {b}");
        }
        for (&(a, b), &count) in &sides {
            assert_eq!(count, 1, "side {a} to {b}");
            assert!(
                front.contains(&[a, b]) || sides.contains_key(&(b, a)),
                "side {a} to {b} has no triangle across"
            );
        }
    }
}
