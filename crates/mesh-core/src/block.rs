//! Data model of the block-structured variant (BS-01, BS-02): a block
//! topology of vertices, curved edges with node distributions, hexahedral
//! blocks with cell counts, and named boundary patches made of block faces.
//!
//! The file format `koflcraft.block-topology` (SW-20) is read and written by
//! `mesh-engine`; this module holds only the in-memory model.
//!
//! Local block frame (as in the classic multi-block literature): the eight
//! vertices of a block are the corners (i, j, k) ∈ {0, 1}³ in the order
//! (0,0,0), (1,0,0), (1,1,0), (0,1,0), (0,0,1), (1,0,1), (1,1,1), (0,1,1).
//! A block must be right-handed: (e_i × e_j) · e_k > 0 at every corner.

use std::sync::Arc;

use crate::geometry::Vec3;

/// The shape of a block edge between its two vertices.
#[derive(Clone, Debug, PartialEq)]
pub enum Curve {
    Line,
    /// The circular arc from the first vertex through `through` to the second.
    Arc {
        through: Vec3,
    },
    /// The natural cubic spline (chord-length parameter) from the first
    /// vertex through the points `through`, in order, to the second.
    Spline {
        through: Vec<Vec3>,
    },
}

/// Where a one-sided spacing is prescribed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeEnd {
    /// At the first vertex of the edge as listed.
    Start,
    /// At the second vertex.
    End,
}

/// The node distribution along an edge (BS-06).
#[derive(Clone, Debug, PartialEq)]
pub enum Distribution {
    Uniform,
    /// Geometric growth from the first cell of length `spacing` at `at`.
    Geometric {
        spacing: f64,
        at: EdgeEnd,
    },
    /// Two-sided hyperbolic tangent (Vinokur 1983) with the first and last
    /// cell lengths given (the cells themselves, not Vinokur's end slopes).
    Tanh {
        first: f64,
        last: f64,
    },
    /// Cells that grow from each end by its own ratio, from its own first
    /// cell, up to the largest cell, with even cells between (BS-06). An
    /// end without a cell is free. Where the settings cannot all hold, the
    /// ratios are lowered (or raised, or the largest cell exceeded) and the
    /// report says so; see `mesh_algorithms::block::distribution`.
    Growth {
        first: Option<f64>,
        first_ratio: f64,
        last: Option<f64>,
        last_ratio: f64,
        largest: Option<f64>,
    },
    /// Node positions given as fractions 0 = s₀ < s₁ < … < s_n = 1 of the
    /// edge length (BS-06); the edge has as many cells as the table has
    /// steps. For meshes imported from other systems.
    Tabulated {
        fractions: Arc<[f64]>,
    },
}

impl Distribution {
    /// The same law seen from the other end of the edge.
    pub fn reversed(&self) -> Distribution {
        match self {
            Distribution::Uniform => Distribution::Uniform,
            Distribution::Geometric { spacing, at } => Distribution::Geometric {
                spacing: *spacing,
                at: match at {
                    EdgeEnd::Start => EdgeEnd::End,
                    EdgeEnd::End => EdgeEnd::Start,
                },
            },
            Distribution::Tanh { first, last } => Distribution::Tanh {
                first: *last,
                last: *first,
            },
            Distribution::Growth {
                first,
                first_ratio,
                last,
                last_ratio,
                largest,
            } => Distribution::Growth {
                first: *last,
                first_ratio: *last_ratio,
                last: *first,
                last_ratio: *first_ratio,
                largest: *largest,
            },
            Distribution::Tabulated { fractions } => Distribution::Tabulated {
                fractions: fractions.iter().rev().map(|s| 1.0 - s).collect(),
            },
        }
    }
}

/// An edge given explicitly; every other block edge is a uniform line.
#[derive(Clone, Debug, PartialEq)]
pub struct EdgeSpec {
    pub vertices: [usize; 2],
    pub curve: Curve,
    pub distribution: Distribution,
}

#[derive(Clone, Debug, PartialEq)]
pub struct BlockSpec {
    pub vertices: [usize; 8],
    /// Cells along the local i, j and k axes.
    pub cells: [usize; 3],
    pub domain: String,
}

#[derive(Clone, Debug, PartialEq)]
pub struct PatchSpec {
    pub name: String,
    /// Block faces by their four vertices (any order of the four).
    pub faces: Vec<[usize; 4]>,
}

/// An analytic surface that boundary block faces are projected onto.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Surface {
    /// The cylinder of `radius` about the line through `point` along `axis`.
    Cylinder {
        point: Vec3,
        axis: Vec3,
        radius: f64,
    },
    /// The torus about the axis through `centre` along `axis`: the circle
    /// of radius `major` in the plane normal to `axis`, swept by a circle of
    /// radius `minor`.
    Torus {
        centre: Vec3,
        axis: Vec3,
        major: f64,
        minor: f64,
    },
    /// The triangles of an STL (or surface file) patch set: entry `index`
    /// of [`BlockTopology::meshes`]. Closest points on it are computed in
    /// `mesh-algorithms` (`block::attach`); [`Surface::project`] cannot and
    /// returns the point unchanged.
    Mesh { index: usize },
}

/// An exact curve of a CAD model (an edge of a STEP B-rep), as the
/// smoothers and the grid builder need it.
pub trait ExactCurve: Send + Sync + std::fmt::Debug {
    /// The parameter domain.
    fn domain(&self) -> (f64, f64);
    /// The point and the first derivative at `t`.
    fn eval(&self, t: f64) -> (Vec3, Vec3);
    /// The parameter of the closest point to `p`.
    fn closest(&self, p: Vec3) -> f64;
}

/// A chain of exact curves: each with `true` where the chain runs it from
/// the start of its domain to its end; and whether the chain is closed.
pub type ExactChain = (Vec<(Arc<dyn ExactCurve>, bool)>, bool);

/// An edge where two faces of an exact surface set meet, with what its
/// keep-or-relax class is decided from (virtual topology, BS-07).
#[derive(Clone, Debug, PartialEq)]
pub struct CadEdge {
    /// The file's number of the edge (reading order).
    pub id: usize,
    /// The file's numbers of its two faces.
    pub faces: [usize; 2],
    /// The largest angle between the two faces' outward normals along it
    /// (degrees): 0 where they meet tangentially.
    pub angle_deg: f64,
    /// Its length.
    pub length: f64,
    /// Both faces lie on one surface (a split line of a cylinder).
    pub same_surface: bool,
    /// The width of each face, 2 × area / perimeter (the width of a strip).
    pub widths: [f64; 2],
    /// Its ends and its midpoint.
    pub ends: [Vec3; 2],
    pub mid: Vec3,
}

/// A chain of edges by number: each with `true` where the chain runs it
/// from the start of its domain; and whether the chain is closed.
pub type EdgeChain = (Vec<(usize, bool)>, bool);

/// The exact geometry a [`Surface::Mesh`] can stand for instead of
/// triangles: the trimmed faces of a CAD model (B2, STEP faces).
pub trait ExactSurface: Send + Sync + std::fmt::Debug {
    /// The closest point and the unit outward normal there.
    fn closest(&self, p: Vec3) -> Option<(Vec3, Vec3)>;
    /// A hint for closest points within about `reach` of `p`
    /// ([`Self::closest_near`]); none where it would not help.
    fn hint(&self, p: Vec3, reach: f64) -> Option<NearHint> {
        let _ = (p, reach);
        None
    }
    /// [`Self::closest`] of a point near the point of `hint`: the same
    /// point, found with less work where no other piece can be nearer.
    fn closest_near(&self, p: Vec3, hint: &NearHint) -> Option<(Vec3, Vec3)> {
        let _ = hint;
        self.closest(p)
    }
    /// The edges where two faces of the set meet.
    fn edges(&self) -> Vec<CadEdge>;
    /// The edges numbered `ids` chained through the vertices where exactly
    /// two of them meet; other vertices end a chain (corners).
    fn chains(&self, ids: &[usize]) -> Vec<EdgeChain>;
    /// The curve of the edge numbered `id`.
    fn curve(&self, id: usize) -> Option<Arc<dyn ExactCurve>>;
    /// The chains of the edges `ids` as curves (feature curves).
    fn curve_chains(&self, ids: &[usize]) -> Vec<ExactChain> {
        self.chains(ids)
            .into_iter()
            .filter_map(|(edges, closed)| {
                let curves: Option<Vec<_>> = edges
                    .iter()
                    .map(|&(id, fw)| self.curve(id).map(|c| (c, fw)))
                    .collect();
                curves.map(|c| (c, closed))
            })
            .collect()
    }
}

/// Where the closest point of an [`ExactSurface`] to a point lies, for
/// queries near that point: a smoother projects a node again and again
/// close to where it was.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NearHint {
    /// The point the hint was taken at.
    pub at: Vec3,
    /// The pieces (faces of a STEP surface) nearest to `at`, the first
    /// `count` of them: the one its closest point lies on, and those
    /// within the reach (a point on an edge between faces).
    pub pieces: [usize; NEAR_PIECES],
    pub count: usize,
    /// No other piece comes nearer to `at` than this.
    pub clearance: f64,
}

/// The most pieces a [`NearHint`] holds.
pub const NEAR_PIECES: usize = 4;

/// A shared handle on exact geometry; equal when it is the same geometry.
#[derive(Clone, Debug)]
pub struct Exact(pub Arc<dyn ExactSurface>);

impl PartialEq for Exact {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

/// The faces of a STEP file a [`MeshSurface`] stands for: those of the
/// named bodies (all bodies when empty), and of them the faces numbered
/// `faces` in the file's reading order (all when empty).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct CadSelection {
    pub bodies: Vec<String>,
    pub faces: Vec<usize>,
}

/// The triangles of the facets of an STL or surface file that a
/// [`Surface::Mesh`] stands for, and where they came from (B2, BS-07);
/// or, with `cad`, the exact faces of a STEP file.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct MeshSurface {
    /// The file as the topology names it.
    pub file: String,
    /// A patch map for the file, as the topology names it (patch names
    /// from STL solids or the surface file when absent).
    pub patch_map: Option<String>,
    /// The patches whose facets the surface is; empty: every facet.
    pub patches: Vec<String>,
    /// The facets read from the file; empty until a loader has read it.
    pub vertices: Vec<Vec3>,
    pub triangles: Vec<[usize; 3]>,
    /// The STEP faces it stands for; `None` for an STL or surface file.
    pub cad: Option<CadSelection>,
    /// The exact geometry read for `cad` (then `vertices` are samples of
    /// it and `triangles` are empty); `None` until a loader has read it.
    pub exact: Option<Exact>,
    /// The engineer's keep-or-relax choices (virtual topology): edges by
    /// number (STEP) or creases by number (STL, as `block.check` lists
    /// them); every other edge has its automatic class.
    pub keep: Vec<usize>,
    pub relax: Vec<usize>,
}

impl MeshSurface {
    /// The length of the diagonal of the triangles' bounding box.
    pub fn diagonal(&self) -> f64 {
        let Some(&first) = self.vertices.first() else {
            return 0.0;
        };
        let (mut lo, mut hi) = (first, first);
        for v in &self.vertices {
            lo = Vec3::new(lo.x.min(v.x), lo.y.min(v.y), lo.z.min(v.z));
            hi = Vec3::new(hi.x.max(v.x), hi.y.max(v.y), hi.z.max(v.z));
        }
        (hi - lo).length()
    }
}

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

impl Surface {
    /// Why the surface is unusable, if it is.
    pub fn problem(&self) -> Option<&'static str> {
        let ok = |v: f64| v.is_finite() && v > 0.0;
        match *self {
            Self::Cylinder {
                point,
                axis,
                radius,
            } => {
                if !point.is_finite() || unit(axis).is_none() || !ok(radius) {
                    return Some(
                        "a cylinder needs a finite point, a non-zero axis and a positive radius",
                    );
                }
            }
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                if !centre.is_finite() || unit(axis).is_none() || !ok(major) || !ok(minor) {
                    return Some(
                        "a torus needs a finite centre, a non-zero axis and positive radii",
                    );
                }
                if minor >= major {
                    return Some("a torus needs its minor radius below its major radius");
                }
            }
            Self::Mesh { .. } => {}
        }
        None
    }

    /// The length scale of the surface (its smallest radius).
    pub fn scale(&self) -> f64 {
        match *self {
            Self::Cylinder { radius, .. } => radius,
            Self::Torus { minor, .. } => minor,
            Self::Mesh { .. } => f64::INFINITY,
        }
    }

    /// The closest point of the surface; a point on the axis (cylinder) or
    /// on the core circle (torus) has no unique one and is returned as is.
    pub fn project(&self, p: Vec3) -> Vec3 {
        match *self {
            Self::Cylinder {
                point,
                axis,
                radius,
            } => {
                let Some(a) = unit(axis) else { return p };
                let d = p - point;
                let foot = point + a * d.dot(a);
                match unit(p - foot) {
                    Some(r) => foot + r * radius,
                    None => p,
                }
            }
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let Some(a) = unit(axis) else { return p };
                let d = p - centre;
                let Some(radial) = unit(d - a * d.dot(a)) else {
                    return p;
                };
                let ring = centre + radial * major;
                match unit(p - ring) {
                    Some(r) => ring + r * minor,
                    None => p,
                }
            }
            Self::Mesh { .. } => p,
        }
    }
}

/// A named surface and the boundary block faces whose nodes are projected
/// onto it (BS-07).
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceSpec {
    pub name: String,
    pub surface: Surface,
    /// Block faces by their four vertices (any order of the four).
    pub faces: Vec<[usize; 4]>,
}

/// A T-junction (BS-21): the block edge `edge` passes through the
/// vertices `through`, in order from `edge[0]` to `edge[1]`. The blocks on
/// one side carry the whole edge; on the other side the pieces between the
/// vertices are edges of smaller blocks. Its cell count is the sum of the
/// pieces' counts, and the grids still match node for node.
#[derive(Clone, Debug, PartialEq)]
pub struct JunctionSpec {
    pub edge: [usize; 2],
    pub through: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq, Default)]
pub struct BlockTopology {
    pub vertices: Vec<Vec3>,
    pub edges: Vec<EdgeSpec>,
    pub blocks: Vec<BlockSpec>,
    pub patches: Vec<PatchSpec>,
    pub surfaces: Vec<SurfaceSpec>,
    /// T-junctions on block edges; empty for a topology whose blocks share
    /// faces whole.
    pub junctions: Vec<JunctionSpec>,
    /// The triangle surfaces that [`Surface::Mesh`] entries refer to.
    pub meshes: Vec<MeshSurface>,
}

/// The corner (i, j, k) ∈ {0, 1}³ of the local block frame as a vertex slot.
pub const fn corner_slot(i: usize, j: usize, k: usize) -> usize {
    // (0,0)→0, (1,0)→1, (1,1)→2, (0,1)→3 in the i-j plane
    let base = match (i, j) {
        (0, 0) => 0,
        (1, 0) => 1,
        (1, 1) => 2,
        _ => 3,
    };
    base + 4 * k
}

/// The twelve block edges as (axis, the corner of the edge's start). The
/// start corner has 0 on `axis`.
pub fn block_edges() -> [(usize, [usize; 3]); 12] {
    let mut out = [(0, [0; 3]); 12];
    let mut n = 0;
    for axis in 0..3 {
        let (a, b) = ((axis + 1) % 3, (axis + 2) % 3);
        for cb in 0..2 {
            for ca in 0..2 {
                let mut c = [0; 3];
                c[a] = ca;
                c[b] = cb;
                out[n] = (axis, c);
                n += 1;
            }
        }
    }
    out
}

/// The six block faces as (fixed axis, side, first free axis, second free
/// axis); the free axes are in increasing order.
pub const BLOCK_FACES: [(usize, usize, usize, usize); 6] = [
    (0, 0, 1, 2),
    (0, 1, 1, 2),
    (1, 0, 0, 2),
    (1, 1, 0, 2),
    (2, 0, 0, 1),
    (2, 1, 0, 1),
];

/// The vertex slot of a corner given by the fixed axis and side of a face
/// and the corner's coordinates on its two free axes.
pub fn face_corner_slot(face: (usize, usize, usize, usize), ca: usize, cb: usize) -> usize {
    let (fixed, side, a, b) = face;
    let mut c = [0; 3];
    c[fixed] = side;
    c[a] = ca;
    c[b] = cb;
    corner_slot(c[0], c[1], c[2])
}

/// The key of a block face: its four vertices sorted.
pub fn face_key(mut vertices: [usize; 4]) -> [usize; 4] {
    vertices.sort_unstable();
    vertices
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn corners_follow_the_local_frame() {
        assert_eq!(corner_slot(0, 0, 0), 0);
        assert_eq!(corner_slot(1, 1, 0), 2);
        assert_eq!(corner_slot(0, 1, 1), 7);
        let edges = block_edges();
        assert_eq!(edges.len(), 12);
        assert_eq!(edges.iter().filter(|e| e.0 == 1).count(), 4);
    }

    #[test]
    fn projections_land_on_their_surface() {
        let torus = Surface::Torus {
            centre: Vec3::new(1.0, 2.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 2.0),
            major: 3.0,
            minor: 0.5,
        };
        let p = torus.project(Vec3::new(4.3, 2.1, 0.2));
        let rho = ((p.x - 1.0).powi(2) + (p.y - 2.0).powi(2)).sqrt();
        assert!((((rho - 3.0).powi(2) + p.z * p.z).sqrt() - 0.5).abs() < 1e-14);
        let cyl = Surface::Cylinder {
            point: Vec3::ZERO,
            axis: Vec3::new(1.0, 0.0, 0.0),
            radius: 2.0,
        };
        let q = cyl.project(Vec3::new(5.0, 0.3, -0.4));
        assert!((q.x - 5.0).abs() < 1e-15 && ((q.y * q.y + q.z * q.z).sqrt() - 2.0).abs() < 1e-15);
        assert!(torus.problem().is_none() && cyl.problem().is_none());
    }
}
