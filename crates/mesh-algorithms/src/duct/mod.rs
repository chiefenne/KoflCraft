//! Boundary-fitted tetrahedra on an explicitly partitioned shell, with optional
//! isoparametric wedge layers. Region interfaces follow existing STL edges.
mod columns;
mod convex;
mod front;
mod growth;
mod hex_join;
mod intersection;
mod merge;
pub mod opening_slab;
mod polyhedral;
pub(crate) mod shell;
pub mod swept;
mod symbolic;
mod verify;
mod volume_dual;
mod voronoi_core;
mod wall_seeds;
mod yield_layers;
pub use growth::LayerGrowth;
pub use merge::{MAX_PARTS as MAX_MERGED_PARTS, MergeStats};
pub use volume_dual::{
    CrackStats, Scaffold, WallLift, build_volume_dual, build_volume_dual_hex, crack_shells,
    prism_sectors,
};
pub use voronoi_core::{
    DEFAULT_LLOYD_ITERATIONS, VoronoiOptions, VoronoiStats, WallJoin, build_voronoi_core,
};

use mesh_core::geometry::Vec3;
use mesh_geometry::ClosedSurface;
use std::collections::{BTreeMap, BTreeSet};

pub use polyhedral::{Face, Faces, MOST_POINTS, Polyhedron};
pub use shell::{PlanarShell, ShellStats, imprint_planar_shell};
pub use verify::{Angles, FaceKey, KeyHasher, KeyMap, KeySet, LayerFaces, Measurements};
pub use yield_layers::{YieldPlane, extrude as extrude_yielding, shorten as shorten_yielding};

#[derive(Clone)]
pub enum Element {
    Tet([usize; 4]),
    Wedge([usize; 6]),
    Polyhedron(Box<Polyhedron>),
}

impl Element {
    pub fn nodes(&self) -> &[usize] {
        match self {
            Self::Tet(n) => n,
            Self::Wedge(n) => n,
            Self::Polyhedron(p) => &p.nodes,
        }
    }

    pub(crate) fn faces(&self) -> Vec<Vec<usize>> {
        match *self {
            Self::Polyhedron(ref p) => p.faces.to_vecs(),
            Self::Tet([a, b, c, d]) => {
                vec![vec![a, c, b], vec![a, b, d], vec![b, c, d], vec![c, a, d]]
            }
            Self::Wedge([a, b, c, d, e, f]) => vec![
                vec![a, c, b],
                vec![d, e, f],
                vec![a, b, e, d],
                vec![b, c, f, e],
                vec![c, a, d, f],
            ],
        }
    }
}

#[derive(Clone)]
pub struct Cell {
    pub element: Element,
    pub layer: usize,
    pub region: usize,
}

#[derive(Clone)]
pub struct BoundaryFace {
    pub nodes: Vec<usize>,
    /// 1 inlet, 2 outlet (port caps), 3 and above: wall layers (see
    /// [`is_wall`]).
    pub patch: usize,
    pub owner: usize,
}
#[derive(Clone)]
pub struct DuctMesh {
    pub points: Vec<Vec3>,
    pub cells: Vec<Cell>,
    pub boundary: Vec<BoundaryFace>,
    pub measurements: Measurements,
    /// Name and role (`inlet`, `outlet` or `wall`) of every patch id,
    /// indexed by id - 1; the builders set [`classic_patches`].
    pub patches: Vec<(String, String)>,
}

impl DuctMesh {
    /// Every position times `factor`: the points, and the point inside
    /// each polyhedral cell, which the Gmsh file adds to them. The
    /// measurements stay as they are.
    pub fn scale(&mut self, factor: f64) {
        for p in &mut self.points {
            *p = *p * factor;
        }
        for cell in &mut self.cells {
            if let Element::Polyhedron(p) = &mut cell.element {
                p.interior = p.interior * factor;
            }
        }
    }
}

/// The patches of a duct with an inlet cap, an outlet cap and one wall.
pub fn classic_patches() -> Vec<(String, String)> {
    [("inlet", "inlet"), ("outlet", "outlet"), ("walls", "wall")]
        .map(|(n, r)| (n.to_string(), r.to_string()))
        .to_vec()
}
type Edge = (usize, usize);

/// The patch id of the first wall patch. Ids 1 and 2 are the inlet and
/// outlet caps, which contract in their planes; every id from 3 up is a
/// patch the wall layers grow from (walls, and openings flush with a wall),
/// each a named boundary of its own.
pub const WALL: usize = 3;

/// Added to the id of a wall patch that grows no layers (`no_layers` in
/// the partition). Such a patch must be planar: where layered walls meet
/// it, their layers run straight into it, sliding along its plane, and its
/// own facets move in its plane to make room (as an inlet cap contracts).
pub const SLIP: usize = 1 << 16;

/// Whether a patch id grows wall layers (3 and above, below [`SLIP`]).
pub fn is_wall(patch: usize) -> bool {
    (WALL..SLIP).contains(&patch)
}

/// Whether a patch id is a wall patch without layers (see [`SLIP`]).
pub fn is_slip(patch: usize) -> bool {
    (SLIP..HEX).contains(&patch)
}

/// Scaffold boundary tag of the shell of a hex core ([`crate::hexcore`]):
/// an inner boundary of the scaffold that the cubes replace, no patch.
pub const HEX: usize = crate::hexcore::HEX;

/// Whether a scaffold boundary tag is the shell of a hex core.
pub fn is_hex(patch: usize) -> bool {
    patch == HEX
}

/// Whether a patch id is an inlet or outlet cap (1 or 2).
pub fn is_cap(patch: usize) -> bool {
    patch < WALL
}

/// The patch id without the [`SLIP`] mark: the index of its name.
pub fn patch_index(patch: usize) -> usize {
    if is_slip(patch) { patch - SLIP } else { patch }
}

fn edges([a, b, c]: [usize; 3]) -> [Edge; 3] {
    [(a, b), (b, c), (c, a)]
}

pub(super) fn mean(points: &[Vec3], ids: &[usize]) -> Vec3 {
    let origin = points[ids[0]];
    origin
        + ids
            .iter()
            .fold(Vec3::ZERO, |s, &i| s + (points[i] - origin))
            / ids.len() as f64
}
