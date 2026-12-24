//! Straight-channel honeycombs (PS-11, PS-12): square, rectangular,
//! hexagonal and triangular cells, given by cell density (cpsi) or pitch,
//! wall in mil or in file units, and a corner fillet in the channels.
//!
//! The channels run along the lattice z axis. Each channel is a convex
//! polygon (the cell shrunk by half a wall on every side) with rounded
//! corners: the polygon shrunk once more by the fillet radius `r`, grown
//! back by a disc of radius `r` (a Minkowski sum). Its signed distance is
//! exact: the distance to the shrunk polygon minus `r`. The solid field is
//! minus the distance to the nearest channel, so the wall between two
//! channels is solid. Folding a point into its own cell gives the nearest
//! channel, because the reflection across a shared cell edge maps one
//! channel onto the other.
//!
//! Open frontal area, hydraulic diameter and geometric surface area follow
//! in closed form from the Steiner formula for a polygon grown by a disc:
//! A = A_s + P_s r + π r², P = P_s + 2π r.

use serde::{Deserialize, Serialize};

/// The cell shape.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CellShape {
    Square,
    Rectangle,
    Hexagon,
    Triangle,
}

impl CellShape {
    pub const ALL: [Self; 4] = [Self::Square, Self::Rectangle, Self::Hexagon, Self::Triangle];

    pub fn name(self) -> &'static str {
        match self {
            Self::Square => "square",
            Self::Rectangle => "rectangle",
            Self::Hexagon => "hexagon",
            Self::Triangle => "triangle",
        }
    }
}

/// Square millimetres in a square inch.
pub const MM2_PER_IN2: f64 = 645.16;
/// Millimetres in a mil (a thousandth of an inch).
pub const MM_PER_MIL: f64 = 0.0254;

const SQRT3: f64 = 1.732_050_807_568_877_2;

/// A honeycomb in its own lattice frame (channels along z).
#[derive(Clone, Debug, PartialEq)]
pub struct Honeycomb {
    pub shape: CellShape,
    /// Pitch of the cell: side of a square, `[x, y]` sides of a rectangle,
    /// flat-to-flat width of a hexagon, side of a triangle (both entries
    /// equal except for rectangles).
    pub pitch: [f64; 2],
    /// Wall thickness, in file units.
    pub wall: f64,
    /// Corner radius of the channels, in file units (0 = sharp).
    pub fillet: f64,
}

/// One edge of a convex polygon: outward unit normal and distance of the
/// edge line from the polygon's centre.
type Edge = ([f64; 2], f64);

/// Closed-form properties of a honeycomb, per unit of channel length.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct HoneycombNumbers {
    /// Frontal area of one cell.
    pub cell_area: f64,
    /// Open area of one channel.
    pub channel_area: f64,
    /// Wetted perimeter of one channel.
    pub channel_perimeter: f64,
    /// Open frontal area, channel area over cell area.
    pub open_frontal_area: f64,
    /// Hydraulic diameter 4 A / P.
    pub hydraulic_diameter: f64,
    /// Geometric surface area, wetted perimeter over cell area (1/length).
    pub geometric_surface_area: f64,
    /// Cells per square inch.
    pub cpsi: f64,
}

impl Honeycomb {
    /// The cell area of a shape with pitch `p` (rectangles: `p[0] * p[1]`).
    pub fn cell_area_of(shape: CellShape, p: [f64; 2]) -> f64 {
        match shape {
            CellShape::Square | CellShape::Rectangle => p[0] * p[1],
            CellShape::Hexagon => 0.5 * SQRT3 * p[0] * p[0],
            CellShape::Triangle => 0.25 * SQRT3 * p[0] * p[0],
        }
    }

    /// The pitch that gives `cell_area` (for a rectangle with sides in the
    /// ratio `aspect` = x / y).
    pub fn pitch_for_area(shape: CellShape, cell_area: f64, aspect: f64) -> [f64; 2] {
        match shape {
            CellShape::Square => {
                let p = cell_area.sqrt();
                [p, p]
            }
            CellShape::Rectangle => {
                let y = (cell_area / aspect).sqrt();
                [aspect * y, y]
            }
            CellShape::Hexagon => {
                let p = (cell_area / (0.5 * SQRT3)).sqrt();
                [p, p]
            }
            CellShape::Triangle => {
                let p = (cell_area / (0.25 * SQRT3)).sqrt();
                [p, p]
            }
        }
    }

    /// The rectangular period of the lattice in x and y: the box a
    /// periodic unit cell spans.
    pub fn period(&self) -> [f64; 2] {
        let p = self.pitch;
        match self.shape {
            CellShape::Square | CellShape::Rectangle => p,
            CellShape::Hexagon => [p[0] * SQRT3, p[0]],
            CellShape::Triangle => [p[0], p[0] * SQRT3],
        }
    }

    /// The cell's edges (outward normals, distances from the centre) for
    /// an upright cell; a triangle pointing down uses the negated normals.
    fn cell_edges(&self) -> Vec<Edge> {
        let p = self.pitch;
        let h = 0.5 * SQRT3;
        match self.shape {
            CellShape::Square | CellShape::Rectangle => vec![
                ([1.0, 0.0], 0.5 * p[0]),
                ([0.0, 1.0], 0.5 * p[1]),
                ([-1.0, 0.0], 0.5 * p[0]),
                ([0.0, -1.0], 0.5 * p[1]),
            ],
            // Flat-to-flat width p, flats facing ±y, neighbours at 30° steps.
            CellShape::Hexagon => [30.0_f64, 90.0, 150.0, 210.0, 270.0, 330.0]
                .iter()
                .map(|a| {
                    let a = a.to_radians();
                    ([a.cos(), a.sin()], 0.5 * p[0])
                })
                .collect(),
            // Side p, pointing up: inradius p / (2√3).
            CellShape::Triangle => {
                let r = p[0] / (2.0 * SQRT3);
                vec![([h, 0.5], r), ([-h, 0.5], r), ([0.0, -1.0], r)]
            }
        }
    }

    /// The smallest distance from the cell centre to a cell edge.
    pub fn cell_apothem(&self) -> f64 {
        self.cell_edges()
            .iter()
            .map(|e| e.1)
            .fold(f64::INFINITY, f64::min)
    }

    /// The smallest distance from the channel centre to a channel edge.
    pub fn channel_apothem(&self) -> f64 {
        self.cell_apothem() - 0.5 * self.wall
    }

    /// The shrunk polygon whose Minkowski sum with the fillet disc is the
    /// channel.
    fn core_edges(&self) -> Vec<Edge> {
        let shrink = 0.5 * self.wall + self.fillet;
        self.cell_edges()
            .into_iter()
            .map(|(n, d)| (n, d - shrink))
            .collect()
    }

    /// The closed-form numbers (per unit channel length).
    pub fn numbers(&self, mm_per_unit: f64) -> HoneycombNumbers {
        let core = polygon(&self.core_edges());
        let (a_s, p_s) = area_perimeter(&core);
        let r = self.fillet;
        let area = a_s + p_s * r + std::f64::consts::PI * r * r;
        let perimeter = p_s + std::f64::consts::TAU * r;
        let cell_area = Self::cell_area_of(self.shape, self.pitch);
        let cell_mm2 = cell_area * mm_per_unit * mm_per_unit;
        HoneycombNumbers {
            cell_area,
            channel_area: area,
            channel_perimeter: perimeter,
            open_frontal_area: area / cell_area,
            hydraulic_diameter: 4.0 * area / perimeter,
            geometric_surface_area: perimeter / cell_area,
            cpsi: MM2_PER_IN2 / cell_mm2,
        }
    }

    /// The solid field at a point of the lattice frame: below zero in the
    /// walls, the exact distance to the nearest channel wall.
    pub fn solid(&self, p: [f64; 3]) -> f64 {
        let (local, down) = self.fold([p[0], p[1]]);
        self.channel(local, down, [1.0, 0.0, 1.0], self.wall).0
    }

    /// The solid field at `w` from the centre of its cell, in a cell that
    /// is stretched and sheared, with a wall of its own; and half the
    /// channel's width there. `w` is in the lattice's own lengths and
    /// `m = [a, b, c]` says how they lie in space: `w = [[a, 0], [b, c]] s`
    /// for the true offset `s`. Where the wall fills the cell all is solid;
    /// where the fillet does not fit, the largest that does is taken (the
    /// report names the place).
    pub(crate) fn channel(&self, w: [f64; 2], down: bool, m: [f64; 3], wall: f64) -> (f64, f64) {
        let turn = if down { -1.0 } else { 1.0 };
        let mut edges = self.cell_edges();
        let mut half = f64::INFINITY;
        for (n, d) in &mut edges {
            let to = [m[0] * n[0] + m[1] * n[1], m[2] * n[1]];
            let l = to[0].hypot(to[1]);
            *n = to.map(|x| turn * x / l);
            *d = *d / l - 0.5 * wall;
            half = half.min(*d);
        }
        if half <= 0.0 {
            return (-0.5 * wall, half);
        }
        let fillet = self.fillet.min(0.999 * half);
        for e in &mut edges {
            e.1 -= fillet;
        }
        let x = w[0] / m[0];
        let s = [x, (w[1] - m[1] * x) / m[2]];
        (fillet - polygon_distance(s, &edges), half)
    }

    /// The centre of the cell a point lies in (x and y of the lattice
    /// frame), and whether that cell belongs to passage b: of squares and
    /// rectangles every second one (a checkerboard), of triangles those
    /// pointing down, of hexagons every third (no two of them touch).
    pub fn cell_of(&self, q: [f64; 2]) -> ([f64; 2], bool) {
        let (l, down) = self.fold(q);
        let c = [q[0] - l[0], q[1] - l[1]];
        let p = self.pitch;
        let b = match self.shape {
            CellShape::Square | CellShape::Rectangle => {
                ((c[0] / p[0]).round() + (c[1] / p[1]).round()).rem_euclid(2.0) > 0.5
            }
            CellShape::Triangle => down,
            CellShape::Hexagon => {
                let m = (2.0 * c[0] / (SQRT3 * p[0])).round();
                let n = (c[1] / p[0] - 0.5 * m).round();
                (m - n).rem_euclid(3.0) < 0.5
            }
        };
        (c, b)
    }

    /// The point relative to the centre of its own cell, and whether that
    /// cell is a triangle pointing down.
    pub(crate) fn fold(&self, q: [f64; 2]) -> ([f64; 2], bool) {
        let p = self.pitch;
        match self.shape {
            CellShape::Square | CellShape::Rectangle => (
                [
                    q[0] - p[0] * (q[0] / p[0]).round(),
                    q[1] - p[1] * (q[1] / p[1]).round(),
                ],
                false,
            ),
            CellShape::Hexagon => {
                // Two rectangular sublattices of centres, period (p√3, p);
                // the second shifted by (p√3/2, p/2). The nearer centre wins.
                let (wx, wy) = (p[0] * SQRT3, p[0]);
                let a = [
                    q[0] - wx * (q[0] / wx).round(),
                    q[1] - wy * (q[1] / wy).round(),
                ];
                let s = [q[0] - 0.5 * wx, q[1] - 0.5 * wy];
                let b = [
                    s[0] - wx * (s[0] / wx).round(),
                    s[1] - wy * (s[1] / wy).round(),
                ];
                if a[0] * a[0] + a[1] * a[1] <= b[0] * b[0] + b[1] * b[1] {
                    (a, false)
                } else {
                    (b, false)
                }
            }
            CellShape::Triangle => {
                // Lattice e1 = (p, 0), e2 = (p/2, p√3/2); each rhombus holds
                // a triangle pointing up (fa + fb < 1) and one pointing down.
                let s = p[0];
                let b = q[1] / (0.5 * SQRT3 * s);
                let a = q[0] / s - 0.5 * b;
                let (ia, ib) = (a.floor(), b.floor());
                let (fa, fb) = (a - ia, b - ib);
                let base = [ia * s + 0.5 * ib * s, ib * 0.5 * SQRT3 * s];
                let up = fa + fb < 1.0;
                // Incentres: up (p/2, p/(2√3)), down (p, p/√3) from the base.
                let c = if up {
                    [base[0] + 0.5 * s, base[1] + s / (2.0 * SQRT3)]
                } else {
                    [base[0] + s, base[1] + s / SQRT3]
                };
                ([q[0] - c[0], q[1] - c[1]], !up)
            }
        }
    }
}

/// The corners of the convex polygon bounded by `edges`, which are in
/// counter-clockwise order of their normals.
fn polygon(edges: &[Edge]) -> Vec<[f64; 2]> {
    let n = edges.len();
    (0..n)
        .map(|i| {
            let (a, da) = edges[i];
            let (b, db) = edges[(i + 1) % n];
            let det = a[0] * b[1] - a[1] * b[0];
            [(da * b[1] - db * a[1]) / det, (a[0] * db - b[0] * da) / det]
        })
        .collect()
}

/// Shoelace area and perimeter of a polygon.
fn area_perimeter(v: &[[f64; 2]]) -> (f64, f64) {
    let n = v.len();
    let mut area = 0.0;
    let mut perimeter = 0.0;
    for i in 0..n {
        let (a, b) = (v[i], v[(i + 1) % n]);
        area += a[0] * b[1] - b[0] * a[1];
        perimeter += ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt();
    }
    (0.5 * area.abs(), perimeter)
}

/// Exact signed distance from `q` to the convex polygon bounded by
/// `edges` (negative inside).
fn polygon_distance(q: [f64; 2], edges: &[Edge]) -> f64 {
    let inside = edges
        .iter()
        .map(|(n, d)| n[0] * q[0] + n[1] * q[1] - d)
        .fold(f64::NEG_INFINITY, f64::max);
    if inside <= 0.0 {
        return inside;
    }
    let v = polygon(edges);
    let n = v.len();
    (0..n)
        .map(|i| segment_distance(q, v[i], v[(i + 1) % n]))
        .fold(f64::INFINITY, f64::min)
}

fn segment_distance(q: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let ab = [b[0] - a[0], b[1] - a[1]];
    let aq = [q[0] - a[0], q[1] - a[1]];
    let len2 = ab[0] * ab[0] + ab[1] * ab[1];
    let t = if len2 > 0.0 {
        ((aq[0] * ab[0] + aq[1] * ab[1]) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let d = [aq[0] - t * ab[0], aq[1] - t * ab[1]];
    (d[0] * d[0] + d[1] * d[1]).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn comb(shape: CellShape, pitch: [f64; 2], wall: f64, fillet: f64) -> Honeycomb {
        Honeycomb {
            shape,
            pitch,
            wall,
            fillet,
        }
    }

    /// Invariant: 400 cpsi with a 4 mil wall is the textbook square
    /// substrate: pitch 1.27 mm, wall 0.1016 mm, open frontal area
    /// 0.8464, hydraulic diameter 1.1684 mm. A wrong unit constant
    /// (cm² for in², 0.254 for 0.0254) breaks these; only this test
    /// checks the unit chain from cpsi and mil.
    #[test]
    fn four_hundred_cpsi_four_mil_is_the_textbook_substrate() {
        let pitch = Honeycomb::pitch_for_area(CellShape::Square, MM2_PER_IN2 / 400.0, 1.0);
        assert!((pitch[0] - 1.27).abs() < 1e-12);
        let h = comb(CellShape::Square, pitch, 4.0 * MM_PER_MIL, 0.0);
        let n = h.numbers(1.0);
        assert!((n.open_frontal_area - 0.8464).abs() < 1e-12, "{n:?}");
        assert!((n.hydraulic_diameter - 1.1684).abs() < 1e-12);
        assert!((n.cpsi - 400.0).abs() < 1e-9);
    }

    /// Invariant: the solid field is a distance (it never changes faster
    /// than the point moves), repeats with the lattice period, and equals
    /// the channel's half width at a channel centre, for every shape, with
    /// and without fillets. A fold into the wrong cell (the hexagon's
    /// second sublattice, the triangle pointing down) makes the field jump
    /// at cell edges, which the step check catches and no area check
    /// would.
    #[test]
    fn the_field_is_the_distance_to_the_nearest_channel() {
        for shape in CellShape::ALL {
            for fillet in [0.0, 0.1] {
                let pitch = if shape == CellShape::Rectangle {
                    [1.3, 0.9]
                } else {
                    [1.0, 1.0]
                };
                let h = comb(shape, pitch, 0.12, fillet);
                for i in 0..400 {
                    let t = i as f64;
                    let q = [(t * 0.7919) % 3.1 - 1.5, (t * 0.3571) % 2.9 - 1.4, 0.0];
                    let f = h.solid(q);
                    // Moving by the distance in any direction can not cross
                    // more than the field: |∇f| = 1 almost everywhere.
                    let eps = 1e-4;
                    for (dx, dy) in [(eps, 0.0), (0.0, eps), (-eps, 0.0), (0.0, -eps)] {
                        let g = h.solid([q[0] + dx, q[1] + dy, 0.0]);
                        assert!((g - f).abs() <= eps * (1.0 + 1e-6), "{shape:?} at {q:?}");
                    }
                    // Periodic in the lattice period.
                    let per = h.period();
                    let g = h.solid([q[0] + per[0], q[1] + per[1], 0.0]);
                    assert!((g - f).abs() < 1e-9, "{shape:?} not periodic at {q:?}");
                }
                // At a channel centre the field (above zero in the fluid)
                // is the channel's half width.
                let (c, _) = h.fold([0.0, 0.0]);
                let centre = [-c[0], -c[1], 0.0];
                let depth = h.solid(centre);
                assert!(
                    (depth - h.channel_apothem()).abs() < 1e-9,
                    "{shape:?}: depth {depth} vs {}",
                    h.channel_apothem()
                );
            }
        }
    }

    /// Invariant: the Steiner formula agrees with the plain shapes: a
    /// sharp square channel of side s has area s² and perimeter 4 s;
    /// a hexagon whose fillet equals its apothem is a circle. A wrong
    /// shrink (fillet subtracted twice, wall not halved) moves both.
    #[test]
    fn closed_forms_match_plain_shapes() {
        let n = comb(CellShape::Square, [2.0, 2.0], 0.2, 0.0).numbers(1.0);
        assert!((n.channel_area - 1.8 * 1.8).abs() < 1e-12);
        assert!((n.channel_perimeter - 7.2).abs() < 1e-12);
        let h = comb(CellShape::Hexagon, [2.0, 2.0], 0.2, 0.9 - 1e-12);
        let n = h.numbers(1.0);
        assert!(
            (n.channel_area - std::f64::consts::PI * 0.81).abs() < 1e-9,
            "{n:?}"
        );
        assert!((n.hydraulic_diameter - 1.8).abs() < 1e-9);
    }
}
