//! The size field of the 2D mesher (PL-14, PL-15): how long a cell edge
//! may be at a point.
//!
//! Sources sit on the outline: a full circle gets `per_circle` cells, a gap
//! `across_gap` cells across (the gap is measured by a ray along the normal
//! into the material), and an edge at least one cell. Away from a source
//! the size may grow by `growth` from one cell to the next, which is a
//! slope of `growth - 1` per length (the gradation rule of Borouchaki,
//! Hecht and Frey, IJNME 43, 1998). Zones of the settings are further
//! sources with a shape. The field is the smallest of them all and of
//! `max`, and never below `min`.

use super::outline::Prepared;
use super::tree::Tree;
use super::{P2, add, dist, scale, sub};

/// A zone with a size of its own (PL-15).
#[derive(Clone, Debug, PartialEq)]
pub enum Shape {
    Box {
        min: P2,
        max: P2,
    },
    Circle {
        centre: P2,
        radius: f64,
    },
    /// Everything within `width / 2` of the segment a-b.
    Line {
        a: P2,
        b: P2,
        width: f64,
    },
    /// A convex or star-shaped polygon (the wake behind a body).
    Polygon {
        points: Vec<P2>,
    },
}

impl Shape {
    /// The distance of p from the shape, zero inside.
    pub fn distance(&self, p: P2) -> f64 {
        match self {
            Self::Box { min, max } => {
                let dx = (min[0] - p[0]).max(p[0] - max[0]).max(0.0);
                let dy = (min[1] - p[1]).max(p[1] - max[1]).max(0.0);
                dx.hypot(dy)
            }
            Self::Circle { centre, radius } => (dist(p, *centre) - radius).max(0.0),
            Self::Line { a, b, width } => {
                (super::curve::segment_distance(p, *a, *b) - 0.5 * width).max(0.0)
            }
            Self::Polygon { points } => {
                if inside_polygon(points, p) {
                    return 0.0;
                }
                let n = points.len();
                (0..n)
                    .map(|i| super::curve::segment_distance(p, points[i], points[(i + 1) % n]))
                    .fold(f64::INFINITY, f64::min)
            }
        }
    }
}

/// Whether p lies inside the polygon (even-odd rule).
pub fn inside_polygon(points: &[P2], p: P2) -> bool {
    let n = points.len();
    let mut inside = false;
    for i in 0..n {
        let (a, b) = (points[i], points[(i + 1) % n]);
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if x > p[0] {
                inside = !inside;
            }
        }
    }
    inside
}

#[derive(Clone, Debug, PartialEq)]
pub struct Zone {
    pub shape: Shape,
    pub size: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SizeOptions {
    pub max: f64,
    pub min: f64,
    /// Cells on a full circle.
    pub per_circle: f64,
    /// Cells across a gap.
    pub across_gap: f64,
    /// The factor from one cell to the next, above 1.
    pub growth: f64,
    pub zones: Vec<Zone>,
}

pub struct SizeField {
    sources: Tree,
    zones: Vec<Zone>,
    /// The slope of the size away from a source.
    pub rate: f64,
    pub max: f64,
    pub min: f64,
}

impl SizeField {
    /// The field of an outline; `extra` are further point sources (a
    /// point and the size there).
    pub fn new(outline: &Prepared, options: &SizeOptions, extra: &[(P2, f64)]) -> Self {
        let max = options.max;
        let min = options.min.min(max);
        let rate = (options.growth - 1.0).max(0.01);
        let reach = 4.0 * outline.diagonal;
        let mut points = Vec::with_capacity(outline.samples.len());
        let mut values = Vec::with_capacity(outline.samples.len());
        for (i, s) in outline.samples.iter().enumerate() {
            let mut h = max;
            if s.curvature != 0.0 && options.per_circle > 0.0 {
                h = h.min(std::f64::consts::TAU / (s.curvature.abs() * options.per_circle));
            }
            if options.across_gap > 0.0
                && let Some((t, _)) = outline.tree.ray(s.point, s.normal, reach, |k| k == i)
            {
                h = h.min(t / options.across_gap);
            }
            // an edge is at least one cell long
            h = h.min(s.edge_length);
            points.push(s.point);
            values.push(h.max(min));
        }
        for &(p, h) in extra {
            points.push(p);
            values.push(h.clamp(min, max));
        }
        Self {
            sources: Tree::points(&points, values),
            zones: options.zones.clone(),
            rate,
            max,
            min,
        }
    }

    /// The field inside a front: the size at each of its points is the
    /// length of the edges there, and grows away from them at the rate of
    /// the options, up to their largest size and within their zones.
    ///
    /// The triangles are filled in with this field, not with the one the
    /// walls were divided by: the tops of the layers are as long as the
    /// wall edges below them, while the wall's field has grown over the
    /// height of the stack, and triangles of that size on edges of this
    /// one are flat.
    pub fn inside(front: &[(P2, f64)], options: &SizeOptions) -> Self {
        let max = options.max;
        // the front is as it is: where it is finer than the smallest
        // size (the open side of a thin stack), so are the triangles on it
        let min = front
            .iter()
            .map(|f| f.1)
            .fold(options.min.min(max), f64::min);
        let points: Vec<P2> = front.iter().map(|f| f.0).collect();
        let values = front.iter().map(|f| f.1.clamp(min, max)).collect();
        Self {
            sources: Tree::points(&points, values),
            zones: options.zones.clone(),
            rate: (options.growth - 1.0).max(0.01),
            max,
            min,
        }
    }

    /// A field of one size everywhere (for tests and plain fills).
    pub fn uniform(size: f64) -> Self {
        Self {
            sources: Tree::points(&[], Vec::new()),
            zones: Vec::new(),
            rate: 0.2,
            max: size,
            min: size,
        }
    }

    /// The size at p.
    pub fn at(&self, p: P2) -> f64 {
        let mut h = self.max;
        for z in &self.zones {
            h = h.min(z.size + self.rate * z.shape.distance(p));
        }
        self.sources.field(p, self.rate, h).max(self.min)
    }

    /// How many cells of this field's size lie between a and b on a
    /// straight line (the integral of 1/h, by Simpson's rule on pieces no
    /// longer than the size).
    pub fn cells_between(&self, a: P2, b: P2) -> f64 {
        let length = dist(a, b);
        if length <= 0.0 {
            return 0.0;
        }
        let d = scale(sub(b, a), 1.0 / length);
        let mut s = 0.0;
        let mut total = 0.0;
        let mut h0 = self.at(a);
        let mut guard = 0;
        while s < length && guard < 1_000_000 {
            guard += 1;
            let step = (0.5 * h0).min(length - s).max(1e-9 * length);
            let hm = self.at(add(a, scale(d, s + 0.5 * step)));
            let h1 = self.at(add(a, scale(d, s + step)));
            total += step / 6.0 * (1.0 / h0 + 4.0 / hm + 1.0 / h1);
            s += step;
            h0 = h1;
        }
        total
    }
}
