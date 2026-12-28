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
use std::collections::BinaryHeap;

use super::layers::Layered;
use super::size::{SizeField, inside_polygon};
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
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    for ring in &core {
        for &v in ring {
            for k in 0..2 {
                min[k] = min[k].min(nodes[v][k]);
                max[k] = max[k].max(nodes[v][k]);
            }
        }
    }
    if core.iter().all(|r| r.len() < 3) {
        return Err(Refusal::new(
            "nothing is left to fill inside the layers",
            None,
        ));
    }
    let mut cdt = Cdt::new(min, max);
    // the node of the mesh at each vertex of the triangulation
    let mut node_of: Vec<usize> = vec![NONE; CORNERS];
    let mut vertex_of: Vec<Vec<usize>> = Vec::new();
    for ring in &core {
        let mut ids = Vec::with_capacity(ring.len());
        for &v in ring {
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
            ids.push(id);
        }
        vertex_of.push(ids);
    }
    for ids in &vertex_of {
        let n = ids.len();
        for i in 0..n {
            cdt.constrain(ids[i], ids[(i + 1) % n]).map_err(|e| {
                Refusal::new(
                    format!("the boundary of the inside could not be kept as edges of the triangles ({e})"),
                    Some(cdt.points[ids[i]]),
                )
            })?;
        }
    }
    cdt.make_delaunay();
    let regions = cdt.label_regions();
    let polygons: Vec<Vec<P2>> = core
        .iter()
        .map(|r| r.iter().map(|&v| nodes[v]).collect())
        .collect();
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
        inside[r] = polygons
            .iter()
            .filter(|p| inside_polygon(p, centre))
            .count()
            % 2
            == 1;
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
    let first_free = nodes.len();
    for v in free_from..cdt.points.len() {
        node_of[v] = nodes.len();
        nodes.push(cdt.points[v]);
    }
    for (t, corners) in cdt.tris.iter().enumerate() {
        if fill.is_inside(t) {
            let tri = corners.map(|v| node_of[v]);
            if tri.contains(&NONE) {
                return Err(Refusal::new(
                    "a triangle of the inside reaches outside its boundary",
                    None,
                ));
            }
            cells.push(tri.to_vec());
            kinds.push(CellKind::Fill);
        }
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
