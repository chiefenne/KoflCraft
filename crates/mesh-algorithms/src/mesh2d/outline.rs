//! An outline made ready for meshing (PL-06): its loops are closed, do not
//! cross, lie one inside the other as an outer loop with holes, and are
//! turned so that the material is on the left of every edge. A fine
//! sampling of the loops (the reference) answers what a ray hits.

use super::size::inside_polygon;
use super::tree::{Tree, segments_meet};
use super::{Loop, Outline, P2, Refusal, add, cross, dist, left, scale, sub, unit};

/// One piece of the fine sampling: its middle, the normal into the
/// material, and the curve it is a part of.
#[derive(Clone, Copy, Debug)]
pub struct Sample {
    pub point: P2,
    pub normal: P2,
    pub curvature: f64,
    /// The length of the whole edge the piece belongs to.
    pub edge_length: f64,
    pub loop_index: usize,
    pub edge: usize,
    /// The parameters of the edge's curve at the two ends of the piece.
    pub t: [f64; 2],
}

pub struct Prepared {
    /// The loops, the material on the left of each.
    pub loops: Vec<Loop>,
    /// The pieces of the fine sampling; item i belongs to `samples[i]`.
    pub tree: Tree,
    pub samples: Vec<Sample>,
    /// The fine sampling of each loop as a polygon.
    pub polygons: Vec<Vec<P2>>,
    pub min: P2,
    pub max: P2,
    pub diagonal: f64,
    /// The area of the material.
    pub area: f64,
}

fn area_of(polygon: &[P2]) -> f64 {
    let n = polygon.len();
    0.5 * (0..n)
        .map(|i| cross(polygon[i], polygon[(i + 1) % n]))
        .sum::<f64>()
}

/// The fine sampling of a loop: the points (the last of an edge left out,
/// it is the first of the next) and, for each, its edge and parameter.
fn sampled(l: &Loop, longest: f64) -> (Vec<P2>, Vec<(usize, f64)>) {
    let mut points = Vec::new();
    let mut from = Vec::new();
    for (e, edge) in l.edges.iter().enumerate() {
        let c = &edge.curve;
        let t = match c {
            // a piece of an arc turns by a 256th of a circle at most
            super::Curve::Arc { sweep, .. } => {
                let n = (sweep.abs() / (std::f64::consts::TAU / 256.0))
                    .ceil()
                    .max(2.0);
                let m = (c.length() / longest).ceil();
                let n = n.max(m) as usize;
                (0..=n).map(|k| k as f64 / n as f64).collect()
            }
            _ => c.sample(0.0, longest),
        };
        for &t in &t[..t.len().saturating_sub(1)] {
            points.push(c.point(t));
            from.push((e, t));
        }
    }
    (points, from)
}

impl Prepared {
    /// Whether p lies in the material (inside the outer loop, outside
    /// every hole), judged on the fine sampling.
    pub fn inside(&self, p: P2) -> bool {
        let mut loops = self.polygons.iter();
        let Some(outer) = loops.next() else {
            return false;
        };
        inside_polygon(outer, p) && loops.all(|hole| !inside_polygon(hole, p))
    }
}

/// Check and orient an outline.
pub fn prepare(outline: &Outline) -> Result<Prepared, Refusal> {
    if outline.loops.is_empty() {
        return Err(Refusal::new("the outline has no loop", None));
    }
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    for l in &outline.loops {
        if l.edges.is_empty() {
            return Err(Refusal::new("a loop of the outline has no edge", None));
        }
        for e in &l.edges {
            let length = e.curve.length();
            if !(length.is_finite() && length > 0.0) {
                return Err(Refusal::new(
                    "an edge of the outline has no length",
                    Some(e.curve.start()),
                ));
            }
            for t in e.curve.sample(0.0, length / 16.0) {
                let p = e.curve.point(t);
                for k in 0..2 {
                    min[k] = min[k].min(p[k]);
                    max[k] = max[k].max(p[k]);
                }
            }
        }
    }
    let diagonal = dist(min, max);
    if !(diagonal.is_finite() && diagonal > 0.0) {
        return Err(Refusal::new("the outline has no size", None));
    }
    // open gaps: the end of an edge is the start of the next
    let close = 1e-5 * diagonal;
    for l in &outline.loops {
        let n = l.edges.len();
        for i in 0..n {
            let (a, b) = (l.edges[i].curve.end(), l.edges[(i + 1) % n].curve.start());
            let gap = dist(a, b);
            if gap > close {
                return Err(Refusal::new(
                    format!(
                        "the outline is open: a gap of {gap:.6} between the end of one edge and the start of the next"
                    ),
                    Some(a),
                ));
            }
        }
    }
    let longest = diagonal / 400.0;
    // turn the loops: the outer one counter-clockwise, the holes clockwise
    let mut loops = outline.loops.clone();
    let mut areas = Vec::new();
    for (i, l) in loops.iter_mut().enumerate() {
        let (points, _) = sampled(l, longest);
        let a = area_of(&points);
        if a.abs() <= 1e-12 * diagonal * diagonal {
            return Err(Refusal::new(
                "a loop of the outline encloses no area",
                points.first().copied(),
            ));
        }
        if (a > 0.0) != (i == 0) {
            l.edges.reverse();
            for e in &mut l.edges {
                e.curve = e.curve.reversed();
            }
        }
        areas.push(a.abs());
    }
    let mut polygons = Vec::new();
    let mut from = Vec::new();
    for l in &loops {
        let (points, f) = sampled(l, longest);
        polygons.push(points);
        from.push(f);
    }
    for (i, hole) in polygons.iter().enumerate().skip(1) {
        if areas[i] >= areas[0] || !hole.iter().all(|&p| inside_polygon(&polygons[0], p)) {
            return Err(Refusal::new(
                "a loop of the outline does not lie inside the outer loop (the outer loop comes first, then its holes)",
                hole.first().copied(),
            ));
        }
        for (j, other) in polygons.iter().enumerate().skip(1) {
            if i != j && inside_polygon(other, hole[0]) {
                return Err(Refusal::new(
                    "a hole of the outline lies inside another hole",
                    hole.first().copied(),
                ));
            }
        }
    }
    let mut segments = Vec::new();
    let mut samples = Vec::new();
    for (li, polygon) in polygons.iter().enumerate() {
        let n = polygon.len();
        for i in 0..n {
            let (a, b) = (polygon[i], polygon[(i + 1) % n]);
            let (edge, t0) = from[li][i];
            let (next_edge, next_t) = from[li][(i + 1) % n];
            let t1 = if next_edge == edge && next_t > t0 {
                next_t
            } else {
                1.0
            };
            let curve = &loops[li].edges[edge].curve;
            segments.push([a, b]);
            samples.push(Sample {
                point: scale(add(a, b), 0.5),
                normal: left(unit(sub(b, a))),
                curvature: curve.curvature(0.5 * (t0 + t1)),
                edge_length: curve.length(),
                loop_index: li,
                edge,
                t: [t0, t1],
            });
        }
    }
    let tree = Tree::new(segments, Vec::new());
    // crossing lines: two pieces that are not neighbours in a loop meet
    let mut first = vec![0usize; polygons.len() + 1];
    for (li, p) in polygons.iter().enumerate() {
        first[li + 1] = first[li] + p.len();
    }
    for (i, s) in tree.segments.iter().enumerate() {
        let [a, b] = *s;
        let li = samples[i].loop_index;
        let n = polygons[li].len();
        let k = i - first[li];
        let (before, after) = (first[li] + (k + n - 1) % n, first[li] + (k + 1) % n);
        let lo = [a[0].min(b[0]), a[1].min(b[1])];
        let hi = [a[0].max(b[0]), a[1].max(b[1])];
        let mut hit = None;
        tree.near(lo, hi, |j| {
            if j > i && j != before && j != after && hit.is_none() {
                let [c, d] = tree.segments[j];
                if segments_meet(a, b, c, d, true) {
                    hit = Some(j);
                }
            }
        });
        if let Some(j) = hit {
            // where the two pieces meet, or the middle of this one when
            // they lie along each other
            let [c, d] = tree.segments[j];
            let (u, v) = (sub(b, a), sub(d, c));
            let det = cross(u, v);
            let at = if det.abs() > 1e-300 {
                let t = (cross(sub(c, a), v) / det).clamp(0.0, 1.0);
                add(a, scale(u, t))
            } else {
                samples[i].point
            };
            return Err(Refusal::new(
                "the outline crosses or touches itself",
                Some(at),
            ));
        }
    }
    let area = areas[0] - areas[1..].iter().sum::<f64>();
    Ok(Prepared {
        loops,
        tree,
        samples,
        polygons,
        min,
        max,
        diagonal,
        area,
    })
}
