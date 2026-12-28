//! The measures of a 2D mesh (PL-37 to PL-39).
//!
//! A quad has its scaled Jacobian: the smallest sine of its four corner
//! angles, 1 for a rectangle, 0 or less for a folded cell. A triangle has
//! its shape, 4 sqrt(3) area over the sum of its squared sides: 1 for an
//! equilateral triangle, 0 for a flat one. Both carry the limits of BS-31:
//! 0.4 and above is good, 0.2 to 0.4 is kept and flagged, below 0.2 is
//! poor. Across every inner edge the non-orthogonality, the skewness and
//! the growth are measured between the centroids of the two cells, as a
//! finite-volume solver measures them on the extruded cells.

use std::collections::HashMap;

use super::fill::triangle_shape;
use super::{CellKind, Mesh2, P2, add, cross, dist, dot, left, norm, scale, sub, unit};

pub const GOOD: f64 = 0.4;
pub const KEPT: f64 = 0.2;

/// The smallest sine of the corner angles of a counter-clockwise polygon.
pub fn scaled_jacobian(points: &[P2]) -> f64 {
    let n = points.len();
    (0..n)
        .map(|i| {
            let (a, b, c) = (points[(i + n - 1) % n], points[i], points[(i + 1) % n]);
            let (u, v) = (sub(c, b), sub(a, b));
            let d = norm(u) * norm(v);
            if d > 0.0 { cross(u, v) / d } else { -1.0 }
        })
        .fold(f64::INFINITY, f64::min)
}

/// Area and centroid of a polygon.
pub fn centroid(points: &[P2]) -> (f64, P2) {
    let n = points.len();
    let o = points[0];
    let mut area = 0.0;
    let mut c = [0.0, 0.0];
    for i in 1..n.saturating_sub(1) {
        let (u, v) = (sub(points[i], o), sub(points[i + 1], o));
        let a = 0.5 * cross(u, v);
        area += a;
        c = add(c, scale(add(u, v), a / 3.0));
    }
    if area != 0.0 {
        (area, add(o, scale(c, 1.0 / area)))
    } else {
        (0.0, o)
    }
}

/// How many cells of one kind are good, flagged and poor, and the worst.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Grades {
    pub cells: usize,
    pub good: usize,
    pub flagged: usize,
    pub poor: usize,
    /// At or below zero: refused.
    pub folded: usize,
    pub least: f64,
    pub least_at: Option<P2>,
    pub mean: f64,
}

impl Grades {
    fn add(&mut self, value: f64, at: P2) {
        if self.cells == 0 || value < self.least {
            self.least = value;
            self.least_at = Some(at);
        }
        self.cells += 1;
        self.mean += value;
        if value <= 0.0 {
            self.folded += 1;
        } else if value < KEPT {
            self.poor += 1;
        } else if value < GOOD {
            self.flagged += 1;
        } else {
            self.good += 1;
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Quality {
    pub nodes: usize,
    pub triangles: usize,
    pub quads: usize,
    pub layer_cells: usize,
    pub area: f64,
    /// The scaled Jacobian of the quads.
    pub quad: Grades,
    /// The shape of the triangles of the inside.
    pub triangle: Grades,
    /// The smallest corner angle of a triangle of the inside, in degrees.
    pub min_angle: f64,
    /// Largest non-orthogonality across an inner edge, in degrees.
    pub max_non_orthogonality: f64,
    pub max_non_orthogonality_at: Option<P2>,
    pub max_skewness: f64,
    pub max_skewness_at: Option<P2>,
    /// Largest angle between the normal of a boundary edge and the line
    /// from the centre of its layer cell to its middle, in degrees: the
    /// non-orthogonality a solver sees at a wall face. A square corner of
    /// a wall has 26.6° by its shape (the cell ends on the bisector).
    pub max_wall_non_orthogonality: f64,
    pub max_wall_non_orthogonality_at: Option<P2>,
    /// Largest ratio of the areas of two cells that share an edge.
    pub max_growth: f64,
    pub smallest_edge: f64,
    pub largest_edge: f64,
}

pub fn measure(mesh: &Mesh2) -> Quality {
    let mut q = Quality {
        nodes: mesh.nodes.len(),
        min_angle: 180.0,
        smallest_edge: f64::INFINITY,
        ..Quality::default()
    };
    let mut centres = Vec::with_capacity(mesh.cells.len());
    let mut across: HashMap<(usize, usize), usize> = HashMap::with_capacity(2 * mesh.cells.len());
    for (ci, cell) in mesh.cells.iter().enumerate() {
        let p: Vec<P2> = cell.iter().map(|&v| mesh.nodes[v]).collect();
        let (area, c) = centroid(&p);
        centres.push((area, c));
        q.area += area;
        if mesh.kinds[ci] == CellKind::Layer {
            q.layer_cells += 1;
        }
        if p.len() == 3 {
            q.triangles += 1;
            if mesh.kinds[ci] == CellKind::Fill {
                q.triangle.add(triangle_shape(p[0], p[1], p[2]), c);
                for i in 0..3 {
                    let (u, v) = (sub(p[(i + 1) % 3], p[i]), sub(p[(i + 2) % 3], p[i]));
                    let w = cross(u, v).atan2(dot(u, v)).to_degrees();
                    q.min_angle = q.min_angle.min(w);
                }
            } else if area <= 0.0 {
                q.quad.add(-1.0, c);
            }
        } else {
            q.quads += 1;
            q.quad.add(scaled_jacobian(&p), c);
        }
        let n = cell.len();
        for i in 0..n {
            let (a, b) = (cell[i], cell[(i + 1) % n]);
            let l = dist(mesh.nodes[a], mesh.nodes[b]);
            q.smallest_edge = q.smallest_edge.min(l);
            q.largest_edge = q.largest_edge.max(l);
            if let Some(&other) = across.get(&(b, a)) {
                let (a0, c0) = centres[other];
                let d = sub(c, c0);
                let (pa, pb) = (mesh.nodes[a], mesh.nodes[b]);
                let normal = left(unit(sub(pb, pa)));
                let along = dot(d, normal).abs();
                let angle = if norm(d) > 0.0 {
                    (along / norm(d)).clamp(-1.0, 1.0).acos().to_degrees()
                } else {
                    90.0
                };
                if angle > q.max_non_orthogonality {
                    q.max_non_orthogonality = angle;
                    q.max_non_orthogonality_at = Some(scale(add(pa, pb), 0.5));
                }
                // where the line between the centroids meets the edge's
                // line, against the middle of the edge
                let den = dot(d, normal);
                if den != 0.0 {
                    let t = dot(sub(pa, c0), normal) / den;
                    let crossing = add(c0, scale(d, t));
                    let skew = dist(crossing, scale(add(pa, pb), 0.5)) / norm(d);
                    if skew > q.max_skewness {
                        q.max_skewness = skew;
                        q.max_skewness_at = Some(scale(add(pa, pb), 0.5));
                    }
                }
                if a0 > 0.0 && area > 0.0 {
                    q.max_growth = q.max_growth.max((area / a0).max(a0 / area));
                }
            }
            across.insert((a, b), ci);
        }
    }
    // the edges only one cell has are the boundary
    for (ci, cell) in mesh.cells.iter().enumerate() {
        let n = cell.len();
        for i in 0..n {
            let (a, b) = (cell[i], cell[(i + 1) % n]);
            if across.contains_key(&(b, a)) || mesh.kinds[ci] != CellKind::Layer {
                continue;
            }
            let (pa, pb) = (mesh.nodes[a], mesh.nodes[b]);
            let middle = scale(add(pa, pb), 0.5);
            let d = sub(middle, centres[ci].1);
            let normal = left(unit(sub(pb, pa)));
            let angle = if norm(d) > 0.0 {
                (dot(d, normal).abs() / norm(d))
                    .clamp(-1.0, 1.0)
                    .acos()
                    .to_degrees()
            } else {
                90.0
            };
            if angle > q.max_wall_non_orthogonality {
                q.max_wall_non_orthogonality = angle;
                q.max_wall_non_orthogonality_at = Some(middle);
            }
        }
    }
    if q.quad.cells > 0 {
        q.quad.mean /= q.quad.cells as f64;
    }
    if q.triangle.cells > 0 {
        q.triangle.mean /= q.triangle.cells as f64;
    }
    q
}

/// The checks every mesh must pass: each cell counter-clockwise with a
/// positive area, every inner edge shared by exactly two cells, every
/// other edge a boundary edge. The first failure, with its place.
pub fn check(mesh: &Mesh2) -> Result<(), super::Refusal> {
    use super::Refusal;
    let mut sides: HashMap<(usize, usize), usize> = HashMap::new();
    for cell in &mesh.cells {
        let p: Vec<P2> = cell.iter().map(|&v| mesh.nodes[v]).collect();
        let (area, c) = centroid(&p);
        if !(area.is_finite() && area > 0.0) || scaled_jacobian(&p) <= 0.0 {
            return Err(Refusal::new("a cell is folded", Some(c)));
        }
        let n = cell.len();
        for i in 0..n {
            let key = (cell[i], cell[(i + 1) % n]);
            if sides.insert(key, 1).is_some() {
                return Err(Refusal::new(
                    "two cells lie on the same side of an edge",
                    Some(mesh.nodes[key.0]),
                ));
            }
        }
    }
    let mut on_boundary: HashMap<(usize, usize), usize> = HashMap::new();
    for e in &mesh.boundary {
        on_boundary.insert((e.nodes[0], e.nodes[1]), e.boundary);
    }
    for &(a, b) in sides.keys() {
        if !sides.contains_key(&(b, a)) && !on_boundary.contains_key(&(a, b)) {
            return Err(Refusal::new(
                "an edge with one cell is not on the boundary",
                Some(scale(add(mesh.nodes[a], mesh.nodes[b]), 0.5)),
            ));
        }
    }
    for &(a, b) in on_boundary.keys() {
        if !sides.contains_key(&(a, b)) || sides.contains_key(&(b, a)) {
            return Err(Refusal::new(
                "a boundary edge has no cell, or cells on both sides",
                Some(scale(add(mesh.nodes[a], mesh.nodes[b]), 0.5)),
            ));
        }
    }
    Ok(())
}
