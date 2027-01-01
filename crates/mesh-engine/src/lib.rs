mod artifact;
mod assembly;
pub mod block;
pub mod block_periodic;
pub mod block_propose;
pub mod bodies;
pub mod connect;
mod connect_imprint;
pub mod domain_table;
pub mod domains;
mod export;
pub mod features;
pub mod fill;
pub mod flow_space;
pub mod handoff;
pub mod heal;
mod hex_cut;
pub mod icem;
mod icem_curves;
mod icem_repair;
mod join;
pub mod mesh2d;
pub mod motion;
pub mod patches;
pub mod porous_housing;
pub mod ports;
pub mod progress;
pub mod proposals;
pub mod regions;
mod report;
mod run_report;
pub mod settings;
pub mod sizing;
pub mod skeleton;
pub mod step_input;
pub mod surface;
mod swept_cells;
pub mod thin;
pub mod zones;

use std::fmt;

use serde::Serialize;

pub use artifact::{
    ALGORITHM, BoxBounds, BuildEvidence, MeshArtifact, MeshConfig, SCHEMA_VERSION, build_mesh,
};
pub use assembly::{GeneratedMesh, GenerationError, RELATIVE_WELD_TOLERANCE, generate_mesh};
pub use export::{Export, ExportData, ExportFormat, Written, export_mesh, prepare_export};
pub use mesh_core::units::Units;
// The edits of a block topology and the splits behind them live in
// `mesh-blocking`, the crate MurmelCraft uses too (SW-21); they keep the
// names they had as modules of the engine.
pub use mesh_blocking::edit as block_edit;
pub use mesh_blocking::insert as block_insert;
pub use mesh_blocking::tet as block_tet;
pub use mesh_blocking::triangle as block_triangle;
/// The flow space of a CAD part (FS-09 to FS-14, FS-18): the shared crate
/// `mesh-flow`.
pub use mesh_flow as flow;
pub use mesh_geometry::resolution::{Preset, Resolution};
pub use mesh_io::{FILE_HASH, GmshVersion, MeshDirectory, file_digest};
/// Porous structures (PS-01 to PS-56): the shared crate `mesh-porous`;
/// the porous tools reach it through the engine like every other part.
pub use mesh_porous as porous;
pub use report::{
    CellReport, DomainReport, FaceReport, MeshCheck, MeshReport, check_mesh, inspect_domain,
    mesh_report,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ErrorCode {
    UnsupportedSchema,
    InvalidDomain,
    InvalidSites,
    GenerationFailed,
    InvalidConnectivity,
    DigestMismatch,
    ValidationFailed,
    InvalidSizeField,
    InvalidArguments,
    InvalidPatchMap,
    InvalidBlockTopology,
    UnknownPatch,
    InvalidPatchName,
    EmptySelection,
    UnsupportedFormat,
    ExportFailed,
    IoError,
    SerializationFailed,
    /// A motion bundle configuration that cannot be built (`MOT001`).
    InvalidMotionConfig,
    /// A motion bundle that cannot be read (`MOT002`).
    InvalidMotionBundle,
    /// A motion bundle that fails a check of its replay (`MOT003`).
    MotionCheckFailed,
    /// Two meshes whose overlap operator does not close (`MOT004`).
    MotionTransferOpen,
}

#[derive(Debug, Serialize)]
pub struct EngineError {
    pub code: ErrorCode,
    pub message: String,
}

impl EngineError {
    fn new(code: ErrorCode, message: impl fmt::Display) -> Self {
        Self {
            code,
            message: message.to_string(),
        }
    }
}

impl fmt::Display for EngineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for EngineError {}

/// A refusal of the shared block crate, under the engine's code of the
/// same name.
impl From<mesh_blocking::BlockError> for EngineError {
    fn from(error: mesh_blocking::BlockError) -> Self {
        use mesh_blocking::ErrorCode as Block;
        let code = match error.code {
            Block::UnsupportedSchema => ErrorCode::UnsupportedSchema,
            Block::InvalidBlockTopology => ErrorCode::InvalidBlockTopology,
            Block::InvalidArguments => ErrorCode::InvalidArguments,
            Block::UnknownPatch => ErrorCode::UnknownPatch,
            Block::SerializationFailed => ErrorCode::SerializationFailed,
            Block::GenerationFailed => ErrorCode::GenerationFailed,
            Block::ValidationFailed => ErrorCode::ValidationFailed,
        };
        Self {
            code,
            message: error.message,
        }
    }
}

pub mod duct;
