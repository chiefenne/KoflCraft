//! The motion bundle (`docs/motion-bundle.md`, requirements section 16a):
//! the meshes of one cycle of a flow with bodies on a prescribed periodic
//! path, the weight of every node for every body, and the hand-over
//! between meshes, as a directory of files for FoehnCraft (FC-10).
//!
//! [`build`] writes a bundle of one of the generated test geometries of
//! stage KE0 (a cylinder with a piston, a valve in a pipe), [`check`]
//! replays any bundle from its files alone.

mod build;
mod cases;
mod check;
mod general;
pub mod law;
mod measure;
mod plan;
mod seal;
mod stl;
mod transfer;
mod weights;

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use serde_json::Value;

pub use build::{build, cell_count};
pub use cases::{
    Alternate, ClosedRange, CylinderPiston, Layers, MotionConfig, TransferKind, ValveInPipe,
};
pub use check::check;
pub use general::{MeshAt, MeshBody, MeshCase, build_mesh, mesh_cell_count};
pub use law::{Interpolation, MotionInput, MotionLaw};
pub use plan::{EpochMesh, Placement, PlanOptions, StlCase, build_stl};
pub use stl::StlMotion;
pub use transfer::{
    TRANSFER_BACK_FILE, TRANSFER_FILE, TRANSFER_REPORT_FILE, TRANSFER_REPORT_FORMAT,
    TRANSFER_REPORT_VERSION, TransferOptions, transfer, transfer_cells,
};
pub use weights::{
    ASPECT_ALLOWANCE, AXIS_IN_WALL, FACE_ALLOWANCE_DEG, FACE_CAP_DEG, MovedMesh, Quality,
    WeightMethod, WorstFace,
};

use crate::{EngineError, ErrorCode};

pub const BUNDLE_FORMAT: &str = "koflcraft.motion-bundle";
/// 0.4 (2026-12-26, stage KE3): valves that close, as seals and regions.
/// 0.3 (2026-12-05, stage KE2b): the overlap volume of a pair can be
/// negative, where a moved cell is tangled. 0.2 (2026-12-04, stage KE0):
/// the first version KoflCraft writes; 0.1 was the draft the two programs
/// started from.
pub const BUNDLE_FORMAT_VERSION: &str = "0.4";
/// The versions [`check`] reads: 0.3 is 0.4 without seals and regions, 0.2
/// is 0.3 with positive pair volumes.
pub const READ_FORMAT_VERSIONS: [&str; 3] = ["0.2", "0.3", "0.4"];
/// The index of a bundle.
pub const INDEX_FILE: &str = "motion.json";
/// Where the certificate numbers are defined.
pub const DEFINITIONS: &str = "docs/motion-bundle.md, section 7";
/// The kind of an event whose transfer holds exact overlaps of cell layers.
pub const EVENT_LAYERS: &str = "layers";
/// The kind of an event whose transfer holds overlaps of general polyhedra
/// (stage KE1, [`transfer`]).
pub const EVENT_POLYHEDRAL: &str = "polyhedral";

/// The root attributes of an epoch file.
pub const ATTRIBUTE_FORMAT: &str = "koflcraft_motion_format";
pub const ATTRIBUTE_VERSION: &str = "koflcraft_motion_format_version";
pub const ATTRIBUTE_EPOCH: &str = "koflcraft_motion_epoch";

/// The name of epoch file `k`.
pub fn epoch_file(k: usize) -> String {
    format!("epoch_{k:03}.vtkhdf")
}

/// The name of transfer file `k`.
pub fn transfer_file(k: usize) -> String {
    format!("transfer_{k:03}.h5")
}

/// The name of the point array of a body's weights.
pub fn weight_array(body: &str) -> String {
    format!("weight_{body}")
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Generator {
    pub program: String,
    pub version: String,
    pub tool: String,
    pub case: String,
    pub config: Value,
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Parameter {
    pub name: String,
    pub unit: String,
    pub period: f64,
}

/// Values of a law at some angles, for the reader to compare with.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct LawCheck {
    pub theta: Vec<f64>,
    pub s: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Body {
    pub name: String,
    pub patches: Vec<String>,
    pub sliding_patches: Vec<String>,
    pub axis: [f64; 3],
    pub motion: MotionLaw,
    pub check: LawCheck,
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Epoch {
    pub index: usize,
    pub mesh: String,
    pub rest: f64,
    pub start: f64,
    pub end: f64,
    pub valid_from: f64,
    pub valid_to: f64,
    pub cells: usize,
    pub points: usize,
    pub weights: BTreeMap<String, String>,
    /// The seals that are closed in this epoch, by name (0.4).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub closed_seals: Vec<String>,
}

/// The two sides of the cut that closes a valve (0.4): walls that are on
/// the mesh of an epoch only where the seal is closed.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Seal {
    pub name: String,
    /// The body whose motion opens and closes the gap.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub body: Option<String>,
    pub patches: Vec<String>,
}

/// The connected part of a mesh that holds a patch (0.4).
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Region {
    pub name: String,
    /// A patch that is on every mesh and lies in this region alone.
    pub patch: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct EventCells {
    pub identity: usize,
    pub rows: usize,
    pub pairs: usize,
}

/// The four closure measures of a transfer (section 6 of the format page).
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Closure {
    pub rows: f64,
    pub columns: f64,
    pub moments: f64,
    pub identity: f64,
}

impl Closure {
    /// The largest of the four.
    pub fn worst(&self) -> f64 {
        [self.rows, self.columns, self.moments, self.identity]
            .into_iter()
            .fold(0.0, |a, b| if b > a || b.is_nan() { b } else { a })
    }
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Event {
    pub index: usize,
    pub theta: f64,
    pub from: usize,
    pub to: usize,
    pub kind: String,
    pub transfer: String,
    pub cells: EventCells,
    pub closure: Closure,
    pub seals_opened: Vec<String>,
    pub seals_closed: Vec<String>,
    /// Pairs of regions that become one, and that one parts into.
    pub regions_joined: Vec<[String; 2]>,
    pub regions_split: Vec<[String; 2]>,
}

/// The limits a bundle is certified against.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields, default)]
pub struct Limits {
    pub min_volume_ratio: f64,
    pub max_non_orthogonality_deg: f64,
    pub max_aspect_ratio: f64,
    pub max_boundary_deviation: f64,
    pub closure: f64,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            min_volume_ratio: 0.2,
            max_non_orthogonality_deg: 75.0,
            max_aspect_ratio: 200.0,
            max_boundary_deviation: 1e-12,
            closure: 1e-10,
        }
    }
}

/// The certificate rows of one epoch: one entry per checked angle.
#[derive(Clone, Debug, Default, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct CertificateEpoch {
    pub index: usize,
    pub theta: Vec<f64>,
    pub domain_volume: Vec<f64>,
    pub min_volume_ratio: Vec<f64>,
    pub max_non_orthogonality_deg: Vec<f64>,
    pub max_aspect_ratio: Vec<f64>,
    /// `null` where the mesh has no rigid body node or no wall to meet.
    pub min_clearance: Vec<Option<f64>>,
    pub max_boundary_deviation: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Certificate {
    pub limits: Limits,
    pub definitions: String,
    pub epochs: Vec<CertificateEpoch>,
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ExpectedVolume {
    pub theta: Vec<f64>,
    pub epoch: Vec<usize>,
    pub value: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Expected {
    pub domain_volume: ExpectedVolume,
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FileDigest {
    pub path: String,
    pub blake3: String,
}

/// `motion.json`.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BundleIndex {
    pub format: String,
    pub format_version: String,
    pub generator: Generator,
    pub parameter: Parameter,
    pub bodies: Vec<Body>,
    pub sliding_patches: Vec<String>,
    pub fixed_patches: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub seals: Vec<Seal>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub regions: Vec<Region>,
    pub epochs: Vec<Epoch>,
    pub events: Vec<Event>,
    pub certificate: Certificate,
    pub expected: Expected,
    pub files: Vec<FileDigest>,
    pub limitations: Vec<String>,
}

/// A configuration that cannot be built (`MOT001`).
pub(crate) fn config_error(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidMotionConfig, message)
}

/// A bundle that cannot be read (`MOT002`).
pub(crate) fn bundle_error(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidMotionBundle, message)
}
