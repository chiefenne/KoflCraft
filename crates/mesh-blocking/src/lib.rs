//! Block topologies of the block-structured mesher (section 4c of
//! `docs/requirements.md`): the model, the file `koflcraft.block-topology`,
//! its check, the templates and the edits.
//!
//! The crate is shared by KoflCraft (the mesher) and MurmelCraft (the
//! blocking editor), so a check and an edit behave the same in `kofl`, in
//! the window and for an agent (SW-21). It reads and writes no file and
//! registers no tool: a topology comes in and goes out as a
//! [`TopologyFile`] in memory, and the bytes of the files it names are the
//! caller's to read. Of the workspace it uses `mesh-core` and
//! `mesh-algorithms`; outside it `serde` and `serde_json` alone.
//!
//! - [`model`]: the in-memory topology the grid algorithms work on;
//! - [`file`]: the file as serde types, and its way to the model and back;
//! - [`check()`]: the counts, chains and faces of a topology, or every
//!   issue found;
//! - [`template()`]: complete topologies of standard cases;
//! - [`recipe`]: what format 1.3 adds for the blocking editor: the tie
//!   of each corner, the way and must-pass points of each edge, block
//!   names;
//! - [`periodic`]: the pairs of patches that repeat under a motion;
//! - [`edit`]: the edits, each a pure function from one file to the next;
//! - [`build`]: the blocking editor's ways to build blocks (from eight
//!   corners, grown from a face by a pull, a sweep or straight, a front
//!   extruded, a chain split) and to connect them (a bridge, a corner
//!   fill, a closed gap filled, two faces welded), each as the edits that
//!   do it;
//! - [`triangle`], [`tet`], [`insert`]: the triangle, tet and prism splits
//!   behind the edits;
//! - [`wall`]: one STL or STEP surface as the wall corners are tied to:
//!   snapping with the kind of tie, the pointer's ray, the normal, the tie
//!   check and the sections of a duct, each down the triangle tree;
//! - [`section`]: the 2D blocks of a section (`koflcraft.section-blocks`),
//!   their mesh and their changes by hand;
//! - [`algo`]: the grid algorithms the check and the edits build on
//!   (curves, node distributions, the transfinite grid).
//!
//! The facets of STL surfaces and the faces of STEP surfaces are not read
//! here: `mesh_engine::block::load_meshes` fills
//! [`TopologyFile::meshes`] and [`TopologyFile::exact`] from the files'
//! bytes, and a topology with such surfaces is refused by the check until
//! they are filled.
#![forbid(unsafe_code)]

pub mod build;
pub mod check;
pub mod edit;
mod error;
pub mod file;
#[cfg(any(test, feature = "fixtures"))]
pub mod fixtures;
pub mod insert;
pub mod periodic;
pub mod recipe;
pub mod section;
pub mod template;
pub mod tet;
pub mod triangle;
pub mod wall;

/// The grid algorithms of block topologies (`mesh-algorithms`).
pub use mesh_algorithms::block as algo;
/// The in-memory block topology (`mesh-core`).
pub use mesh_core::block as model;
pub use mesh_core::geometry::Vec3;
pub use mesh_core::patch::{Motion, Pairing, PatchRole, ZoneKind, ZoneTag};

pub use check::{
    cell_count, check, has_wall, role_patches, surface_edges_json, wall_patches, zones_json,
};
pub use error::{BlockError, ErrorCode, issues_error};
pub use file::{
    BlockFile, CurveFile, DistributionFile, EdgeChoices, EdgeFile, InterfaceFile, JunctionFile,
    PatchFile, ProposalState, Reference, RevolutionFile, SurfaceFile, SurfaceShape,
    TOPOLOGY_FORMAT, TOPOLOGY_FORMAT_VERSION, TOPOLOGY_FORMAT_VERSIONS, TOPOLOGY_PAIR_VERSION,
    TOPOLOGY_PLAIN_VERSION, TOPOLOGY_RECIPE_VERSION, TOPOLOGY_ZONE_VERSION, TopologyFile, ZoneFile,
    core_distribution, distribution_file, revolution_nodes,
};
pub use recipe::{FixedPoint, Tie, Way, has_recipes};
pub use template::{
    AirBoxInput, ElementInput, EqualFins, FINNED_PIPE_TEMPLATE, FinInput, FinnedPipeInput,
    FinnedPipeMaterials, FinsInput, SectionInput, TemplateConfig, template, template_with,
};
pub use wall::{
    March, MarchStop, Section, Snap, TieIssue, TieKind, TieProblem, Wall, WallHit, WallLine,
    WallPoint, Walls, check_ties,
};
