//! Why a topology, a template or an edit is refused.

use std::fmt;

use mesh_algorithms::block::Issue;
use serde::Serialize;

/// The kind of a [`BlockError`]. `mesh-engine` has a code of the same name
/// for each, so a refusal reads the same from `kofl` as from this crate.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ErrorCode {
    /// The file's format version is not the one this crate reads.
    UnsupportedSchema,
    /// The topology is not valid; the message lists every issue.
    InvalidBlockTopology,
    /// An edit or a setting that this topology cannot take.
    InvalidArguments,
    /// A patch or a surface the topology does not have.
    UnknownPatch,
    /// A value that could not be written as JSON.
    SerializationFailed,
    /// The 2D mesh of the blocks could not be made.
    GenerationFailed,
    /// The 2D mesh was made and did not pass its check.
    ValidationFailed,
}

#[derive(Debug, Serialize)]
pub struct BlockError {
    pub code: ErrorCode,
    pub message: String,
}

impl BlockError {
    pub fn new(code: ErrorCode, message: impl fmt::Display) -> Self {
        Self {
            code,
            message: message.to_string(),
        }
    }
}

impl fmt::Display for BlockError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for BlockError {}

pub(crate) fn invalid(message: impl fmt::Display) -> BlockError {
    BlockError::new(ErrorCode::InvalidBlockTopology, message)
}

/// The issues of a topology's check as one refusal.
pub fn issues_error(issues: Vec<Issue>) -> BlockError {
    let text: Vec<String> = issues
        .iter()
        .map(|i| format!("[{}] {}", i.kind, i.message))
        .collect();
    invalid(text.join("; "))
}
