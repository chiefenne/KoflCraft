//! The 2D mesher (PL-01 to PL-42 of the requirements, section 4h): an
//! outline of lines, arcs and smooth curves with any number of holes is
//! meshed with quad layers at its walls and triangles in the rest, joined
//! node to node.
//!
//! The steps, each a module:
//!
//! 1. [`outline`]: the loops are checked (closed, not crossing), turned so
//!    that the material lies on the left, and sampled finely.
//! 2. [`size`]: a size field from the curvature of the outline, the width
//!    of its gaps and the zones of the settings, limited in how fast it
//!    grows.
//! 3. [`layers`]: the outline is divided by the size field, and columns of
//!    quads grow from the walls along their normals; in a narrow gap all
//!    layers of a column are squeezed evenly (PL-11), a sharp convex corner
//!    gets a fan (PL-12), and a stack ends on the open edge it meets
//!    (PL-13).
//! 4. [`fill`]: the rest is triangulated, constrained to the top of the
//!    layers (constrained Delaunay, `crate::planar`), filled from the
//!    boundary inwards with points placed for equilateral triangles of the
//!    size asked (Rebay 1993), and smoothed.
//! 5. [`quality`]: the measures of the report.
//!
//! All quads without blocks are made from the same steps ([`quads`]): the
//! mesh is built at twice the size, its triangles are joined in pairs, and
//! every cell is split once; [`relax`] then smooths the inside without
//! folding a cell.
//!
//! Methods and sources: `research/mesher-2d.md`.

pub mod block_quads;
pub mod blocks;
pub mod centreline;
pub mod curve;
pub mod field;
pub mod fill;
pub mod given;
pub mod layers;
pub mod outline;
pub mod patch_grid;
pub mod patches;
pub mod proposal;
pub mod quads;
pub mod quality;
pub mod recognise;
pub mod relax;
pub mod size;
pub mod svg;
pub mod tree;

pub use crate::planar::P2;
pub use curve::Curve;

pub(crate) fn add(a: P2, b: P2) -> P2 {
    [a[0] + b[0], a[1] + b[1]]
}
pub(crate) fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}
pub(crate) fn scale(a: P2, s: f64) -> P2 {
    [a[0] * s, a[1] * s]
}
pub(crate) fn dot(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
pub(crate) fn cross(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
pub(crate) fn norm(a: P2) -> f64 {
    a[0].hypot(a[1])
}
pub(crate) fn dist(a: P2, b: P2) -> f64 {
    norm(sub(a, b))
}
/// The unit vector along a; zero for a zero vector.
pub(crate) fn unit(a: P2) -> P2 {
    let n = norm(a);
    if n > 0.0 {
        scale(a, 1.0 / n)
    } else {
        [0.0, 0.0]
    }
}
/// a turned a quarter turn to the left.
pub(crate) fn left(a: P2) -> P2 {
    [-a[1], a[0]]
}
/// a turned by the angle w.
pub(crate) fn turned(a: P2, w: f64) -> P2 {
    let (s, c) = w.sin_cos();
    [a[0] * c - a[1] * s, a[0] * s + a[1] * c]
}

/// One curve of a loop and the boundary it belongs to (an index into the
/// caller's list of boundaries: a wall, an inlet, one vane).
#[derive(Clone, Debug, PartialEq)]
pub struct Edge {
    pub curve: Curve,
    pub boundary: usize,
}

/// A closed chain of edges: the end of each is the start of the next.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Loop {
    pub edges: Vec<Edge>,
}

/// One region of one material: its outer loop first, then its holes.
/// [`outline::prepare`] turns the loops so that the material is on their
/// left.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Outline {
    pub loops: Vec<Loop>,
}

/// Why an outline is not meshed, with the place.
#[derive(Clone, Debug, PartialEq)]
pub struct Refusal {
    pub message: String,
    pub at: Option<P2>,
}

impl Refusal {
    pub(crate) fn new(message: impl Into<String>, at: Option<P2>) -> Self {
        Self {
            message: message.into(),
            at,
        }
    }
}

impl std::fmt::Display for Refusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.at {
            Some(p) => write!(f, "{} (at x {:.6}, y {:.6})", self.message, p[0], p[1]),
            None => f.write_str(&self.message),
        }
    }
}

/// The layers of one boundary: the height of the first, the factor from
/// one to the next, and how many.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LayerSpec {
    pub first: f64,
    pub growth: f64,
    pub count: usize,
}

impl LayerSpec {
    /// The height of the whole stack.
    pub fn total(&self) -> f64 {
        self.height(self.count)
    }

    /// The height of the first k layers.
    pub fn height(&self, k: usize) -> f64 {
        if (self.growth - 1.0).abs() < 1e-12 {
            self.first * k as f64
        } else {
            self.first * (self.growth.powi(k as i32) - 1.0) / (self.growth - 1.0)
        }
    }
}

/// What a cell was made as.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CellKind {
    /// A quad or, at the tip of a fan, a triangle of a wall layer.
    Layer,
    /// A triangle of the inside or, in an all-quad mesh, a quad of it.
    Fill,
}

/// A boundary edge of the mesh: two nodes, the material on the left, and
/// the boundary of the outline it lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BoundaryEdge {
    pub nodes: [usize; 2],
    pub boundary: usize,
}

/// A 2D mesh: counter-clockwise triangles and quads over shared nodes.
#[derive(Clone, Debug, Default)]
pub struct Mesh2 {
    pub nodes: Vec<P2>,
    /// Three or four nodes, counter-clockwise.
    pub cells: Vec<Vec<usize>>,
    pub kinds: Vec<CellKind>,
    pub boundary: Vec<BoundaryEdge>,
    /// The nodes from this one on are the free nodes of the inside; those
    /// before lie on the outline or in the layers.
    pub free_from: usize,
    /// Where layers were squeezed (PL-11).
    pub squeezed: Vec<layers::Squeezed>,
    /// Sharp convex corners and what they got (PL-12).
    pub corners: Vec<layers::Corner>,
}

/// Everything the mesher is told.
#[derive(Clone, Debug)]
pub struct Options {
    pub size: size::SizeOptions,
    /// The layers of each boundary (by its index), none for an open edge
    /// or a wall without layers.
    pub layers: Vec<Option<LayerSpec>>,
    /// A convex corner sharper than this turn (radians) gets a fan.
    pub fan_above: f64,
    /// Smoothing passes over the triangles.
    pub smoothing: usize,
    /// Where the new point of a triangle goes.
    pub placement: Placement,
}

/// Where the fill puts the point that replaces a triangle too large.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Placement {
    /// On the Voronoi edge of a front edge, at the size asked for (Rebay
    /// 1993): rows of near-equilateral triangles from the boundaries
    /// inwards. The method in use.
    #[default]
    Frontal,
    /// At the circumcentre (Delaunay refinement as Chew 1989 and Ruppert
    /// 1995): the classical method the frontal one was measured against
    /// (ALG-16, research/mesher-2d.md).
    Circumcentre,
}

/// Mesh an outline: quad layers at the boundaries that have a layer
/// specification, triangles in the rest.
pub fn mesh(outline: &Outline, options: &Options) -> Result<Mesh2, Refusal> {
    let prepared = outline::prepare(outline)?;
    let firsts: Vec<Option<f64>> = options.layers.iter().map(|s| s.map(|s| s.first)).collect();
    let (layered, inside) = rings(&prepared, options, &firsts, 1.0, layers::FAN)?;
    fill::fill(layered, &inside, options)
}

/// The layers of an outline and the size field of what they leave.
///
/// `firsts` is the height of the first layer of each boundary and
/// `longest` a factor on the wall edge it allows on a curved wall; the
/// all-quad mesh builds its layers two at a time and splits them, so its
/// wall edges may be twice as long here.
pub(crate) fn rings(
    prepared: &outline::Prepared,
    options: &Options,
    firsts: &[Option<f64>],
    longest: f64,
    fan: layers::Fan,
) -> Result<(layers::Layered, size::SizeField), Refusal> {
    let mut sources = layers::corner_sizes(prepared, options);
    // A curved wall under thin layers gets short edges. A wall cell is
    // straight where the wall is bent; when its edge cuts the bend by more
    // than a quarter of the first layer's height, the line between the
    // centres of two neighbouring wall cells no longer passes through the
    // face between them, and a flow solver extrapolates across the layer
    // there. An edge of length L on a radius R cuts L L / (8 R).
    for s in &prepared.samples {
        let boundary = prepared.loops[s.loop_index].edges[s.edge].boundary;
        let layered = matches!(options.layers.get(boundary), Some(Some(_)));
        if let Some(Some(first)) = firsts.get(boundary)
            && layered
            && s.curvature != 0.0
        {
            sources.push((s.point, longest * (2.0 * first / s.curvature.abs()).sqrt()));
        }
    }
    let field = size::SizeField::new(prepared, &options.size, &sources);
    let layered = layers::build_with(prepared, &field, options, fan)?;
    // the triangles follow the edges they start from
    let mut front = Vec::new();
    for ring in &layered.core {
        let n = ring.len();
        for i in 0..n {
            let (a, p, b) = (
                layered.nodes[ring[(i + n - 1) % n]],
                layered.nodes[ring[i]],
                layered.nodes[ring[(i + 1) % n]],
            );
            front.push((p, 0.5 * (dist(a, p) + dist(p, b))));
        }
    }
    let inside = size::SizeField::inside(&front, &options.size);
    Ok((layered, inside))
}
