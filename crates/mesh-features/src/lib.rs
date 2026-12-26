//! Feature lines of a triangulated surface (FE-01 to FE-06 of
//! `docs/requirements.md`): which edges of an STL are real edges the mesh
//! must follow, which are only the facets of a curved face, and what is
//! too small for the mesh.
//!
//! The crate is shared by KoflCraft (the mesher) and MurmelCraft (the
//! viewer), so both show and mesh the same lines (FE-13). Of the workspace
//! it depends only on `mesh-query`, the geometry queries FoehnCraft uses
//! too.
//!
//! Three steps, each a plain function of the one before:
//!
//! 1. [`detect`]: the feature lines, as chains of edges with their
//!    corners and loose ends, and the evidence of each;
//! 2. [`propose`]: `keep` or `relax` per line, with the reason;
//! 3. [`small_features`]: short lines, narrow faces, thin gaps and thin
//!    walls, each with an action;
//! 4. [`cap_gaps`]: a dead-end thin gap closed at its mouth.
//!
//! Before them, [`heal::check`] lists what is broken in a triangle soup
//! (holes, non-manifold edges, inward shells, ...) and [`Healing`] repairs
//! it, step by step with a log.
//!
//! Method notes and sources: `research/feature-lines.md`.
#![forbid(unsafe_code)]

mod arrange;
mod cap;
mod detect;
pub mod fixtures;
mod gaps;
pub mod heal;
#[cfg(feature = "step")]
pub mod heal_step;
mod healing;
mod intersect;
mod propose;
mod rays;
pub mod repair;
mod small;
pub mod stored;
mod surface;

pub use arrange::{IntersectionFix, PlaceRepair, repair_intersections};
pub use cap::{Cap, CapOptions, Capped, Capping, NotCapped, apply_caps, cap_gaps};
pub use detect::{
    DetectOptions, Detection, EDGE_FIXED, EDGE_NONE, EDGE_STRONG, EDGE_WEAK, End, Line, detect,
    edge_lines,
};
pub use gaps::{Funnel, FunnelOptions, GapOptions, GapWidth, funnels, ring_points};
pub use heal::{
    Control, Fill, HealError, HealItem, HealKind, HealOptions, HealReport, Repair, check,
};
pub use healing::{Healing, HealingError, TriangleSource};
pub use propose::{
    Class, Mark, NarrowFace, Proposal, ProposeOptions, Reason, hand_marks, proposal_edge_lines,
    propose,
};
pub use repair::{
    Opening, RepairError, Repaired, fill_hole, flatten, flip, opening, orient_outward, remove,
    remove_fin, remove_flat, remove_pieces, split_non_manifold, weld,
};
pub use small::{Action, Kind, SizeZone, SmallFeature, SmallOptions, ZoneShape, small_features};
pub use stored::{FeatureSettings, HealLog, HealLogEntry, StoredCap, StoredSmall};
pub use surface::{CellSize, Edge, Error, NONE, Point, Surface};
