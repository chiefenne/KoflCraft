//! The triangulated surface with its edges and their turn angles.

use std::fmt;

pub type Point = [f64; 3];

/// "No triangle" or "no line" in an index field.
pub const NONE: u32 = u32::MAX;

#[derive(Clone, Debug, PartialEq)]
pub enum Error {
    /// A triangle names a point the surface does not have.
    PointIndex { triangle: usize },
    /// A coordinate is not a finite number.
    NotFinite { point: usize },
    /// More than two triangles share the edge between these points.
    NonManifold { points: [u32; 2] },
    /// More points or triangles than a `u32` counts.
    TooLarge,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::PointIndex { triangle } => {
                write!(
                    f,
                    "triangle {triangle} names a point the surface does not have"
                )
            }
            Self::NotFinite { point } => write!(f, "point {point} is not a finite number"),
            Self::NonManifold { points } => write!(
                f,
                "more than two triangles share the edge between points {} and {}",
                points[0], points[1]
            ),
            Self::TooLarge => write!(f, "the surface has more than 4 billion points or triangles"),
        }
    }
}

impl std::error::Error for Error {}

/// An edge of the surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edge {
    /// Its two points, the smaller number first.
    pub points: [u32; 2],
    /// Its triangles; the second is [`NONE`] on an open border.
    pub triangles: [u32; 2],
    /// The angle (radians, 0 to pi) between the normals of its triangles;
    /// pi on an open border.
    pub turn: f64,
    /// The surface folds away from its outward side (a ridge); false for
    /// a valley and for a border.
    pub convex: bool,
    pub length: f64,
}

impl Edge {
    pub fn is_border(&self) -> bool {
        self.triangles[1] == NONE
    }
}

/// A triangulated surface with unit normals, areas and edges.
#[derive(Clone, Debug)]
pub struct Surface {
    pub points: Vec<Point>,
    pub triangles: Vec<[u32; 3]>,
    /// Unit normal of every triangle; zero for a degenerate one.
    pub normals: Vec<Point>,
    pub areas: Vec<f64>,
    pub edges: Vec<Edge>,
    /// The three edges of every triangle (opposite order: edge `i` joins
    /// corners `i` and `i + 1`).
    pub triangle_edges: Vec<[u32; 3]>,
}

pub(crate) fn sub(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub(crate) fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(crate) fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub(crate) fn norm(a: Point) -> f64 {
    dot(a, a).sqrt()
}
pub(crate) fn scale(a: Point, s: f64) -> Point {
    [a[0] * s, a[1] * s, a[2] * s]
}
pub(crate) fn add(a: Point, b: Point) -> Point {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

impl Surface {
    /// Builds the edges of a surface. Open borders are allowed (their
    /// edges are features); an edge of more than two triangles is not.
    pub fn new(points: Vec<Point>, triangles: Vec<[u32; 3]>) -> Result<Self, Error> {
        if points.len() >= NONE as usize || triangles.len() >= NONE as usize / 3 {
            return Err(Error::TooLarge);
        }
        if let Some(point) = points.iter().position(|p| p.iter().any(|c| !c.is_finite())) {
            return Err(Error::NotFinite { point });
        }
        if let Some(triangle) = triangles
            .iter()
            .position(|t| t.iter().any(|&v| v as usize >= points.len()))
        {
            return Err(Error::PointIndex { triangle });
        }
        let mut normals = Vec::with_capacity(triangles.len());
        let mut areas = Vec::with_capacity(triangles.len());
        for t in &triangles {
            let [a, b, c] = t.map(|v| points[v as usize]);
            let n = cross(sub(b, a), sub(c, a));
            let l = norm(n);
            areas.push(0.5 * l);
            normals.push(if l > 0.0 { scale(n, 1.0 / l) } else { [0.0; 3] });
        }
        // every use of an edge: (smaller point, larger point, triangle, slot, forward)
        let mut uses: Vec<(u32, u32, u32, u8, bool)> = Vec::with_capacity(3 * triangles.len());
        for (t, tri) in triangles.iter().enumerate() {
            for i in 0..3 {
                let (a, b) = (tri[i], tri[(i + 1) % 3]);
                uses.push((a.min(b), a.max(b), t as u32, i as u8, a < b));
            }
        }
        uses.sort_unstable();
        let mut edges = Vec::with_capacity(uses.len() / 2 + 1);
        let mut triangle_edges = vec![[NONE; 3]; triangles.len()];
        let mut i = 0;
        while i < uses.len() {
            let (a, b, t0, s0, forward0) = uses[i];
            let mut j = i + 1;
            while j < uses.len() && uses[j].0 == a && uses[j].1 == b {
                j += 1;
            }
            if j - i > 2 {
                return Err(Error::NonManifold { points: [a, b] });
            }
            let id = edges.len() as u32;
            triangle_edges[t0 as usize][s0 as usize] = id;
            let length = norm(sub(points[b as usize], points[a as usize]));
            let edge = if j - i == 2 {
                let (_, _, t1, s1, forward1) = uses[i + 1];
                triangle_edges[t1 as usize][s1 as usize] = id;
                let n0 = normals[t0 as usize];
                // two triangles wound alike use their edge in opposite
                // directions; when they do not, one normal is turned
                let n1 = if forward0 == forward1 {
                    scale(normals[t1 as usize], -1.0)
                } else {
                    normals[t1 as usize]
                };
                let turn = norm(cross(n0, n1)).atan2(dot(n0, n1));
                let opposite = triangles[t1 as usize]
                    .iter()
                    .copied()
                    .find(|&v| v != a && v != b)
                    .unwrap_or(a);
                let convex = dot(sub(points[opposite as usize], points[a as usize]), n0) < 0.0;
                Edge {
                    points: [a, b],
                    triangles: [t0, t1],
                    turn,
                    convex,
                    length,
                }
            } else {
                Edge {
                    points: [a, b],
                    triangles: [t0, NONE],
                    turn: std::f64::consts::PI,
                    convex: false,
                    length,
                }
            };
            edges.push(edge);
            i = j;
        }
        Ok(Self {
            points,
            triangles,
            normals,
            areas,
            edges,
            triangle_edges,
        })
    }

    /// The edge between two points, if they share one.
    pub fn edge_between(&self, a: u32, b: u32) -> Option<usize> {
        let key = [a.min(b), a.max(b)];
        self.edges.binary_search_by(|e| e.points.cmp(&key)).ok()
    }

    pub fn centroid(&self, triangle: usize) -> Point {
        let [a, b, c] = self.triangles[triangle].map(|v| self.points[v as usize]);
        scale(add(add(a, b), c), 1.0 / 3.0)
    }

    /// The enclosed volume, positive when the normals point outward
    /// (meaningful for a closed surface).
    pub fn signed_volume(&self) -> f64 {
        self.triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| self.points[v as usize]);
                dot(a, cross(b, c)) / 6.0
            })
            .sum()
    }
}

/// The cell size the mesh will have on the surface: one size everywhere,
/// or one per point of the surface.
#[derive(Clone, Copy, Debug)]
pub enum CellSize<'a> {
    Uniform(f64),
    AtPoints(&'a [f64]),
}

impl CellSize<'_> {
    /// The size at a point of the surface (infinite for a point the
    /// list does not have).
    pub fn at(&self, point: u32) -> f64 {
        match self {
            Self::Uniform(h) => *h,
            Self::AtPoints(h) => h.get(point as usize).copied().unwrap_or(f64::INFINITY),
        }
    }

    /// The size at a triangle: the mean of its corners.
    pub fn at_triangle(&self, triangle: [u32; 3]) -> f64 {
        triangle.iter().map(|&p| self.at(p)).sum::<f64>() / 3.0
    }
}
