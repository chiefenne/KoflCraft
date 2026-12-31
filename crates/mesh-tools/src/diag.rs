//! The registry of diagnostic codes (AG-18). A code names one meaning
//! forever; it is never reused. `name` is the snake-case code KoflCraft
//! reported before the registry (kept in error objects for scripts that
//! read it).

use serde::Serialize;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Severity {
    Error,
    Warning,
    Note,
}

/// One registered code.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct Code {
    pub code: &'static str,
    pub name: &'static str,
    pub severity: Severity,
    pub meaning: &'static str,
    /// A suggested fix, where one can be given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fix: Option<&'static str>,
}

const fn code(
    code: &'static str,
    name: &'static str,
    severity: Severity,
    meaning: &'static str,
    fix: Option<&'static str>,
) -> Code {
    Code {
        code,
        name,
        severity,
        meaning,
        fix,
    }
}

use Severity::{Error, Warning};

/// Every code, in the order of `diag.codes` and `docs/tools.md`.
pub const CODES: &[Code] = &[
    code(
        "TOOL001",
        "unknown_tool",
        Error,
        "No tool has this id.",
        Some("Run `kofl commands` for the ids."),
    ),
    code(
        "TOOL002",
        "invalid_arguments",
        Error,
        "The input does not match the tool's input schema.",
        Some("Compare the input with the schema in `kofl commands`."),
    ),
    code(
        "TOOL003",
        "journal_failed",
        Warning,
        "The journal could not be written: the call ran, but the journal misses it.",
        Some("Check that the journal path is writable."),
    ),
    code(
        "TOOL004",
        "invalid_script",
        Error,
        "A replay script is not JSON lines of journal calls, or has no calls.",
        None,
    ),
    code(
        "TOOL005",
        "replay_differs",
        Error,
        "A replayed call ended differently from its record (status, exit code or result digest).",
        None,
    ),
    code(
        "TOOL006",
        "invalid_path",
        Error,
        "A path is outside the read or write roots, or not a plain file name where one is needed.",
        Some("Use a path inside the roots given to `kofl mcp`."),
    ),
    code(
        "TOOL007",
        "usage",
        Error,
        "The command line is not one of the documented forms.",
        Some("Run `kofl --help`."),
    ),
    code(
        "TOOL008",
        "limit_exceeded",
        Error,
        "The input exceeds a limit of this front end (sites, facets, layers, cells, file size).",
        Some("Run the tool from the command line, which has no limits, or reduce the input."),
    ),
    code(
        "TOOL009",
        "approval_required",
        Error,
        "The build needs approval under the MCP policy (`ask`), but the MCP client cannot ask (it has no elicitation capability).",
        Some(
            "Use an MCP client with elicitation, set the rule to `allow` in the policy file, or run the build from the command line.",
        ),
    ),
    code(
        "TOOL010",
        "approval_declined",
        Error,
        "The person declined or cancelled the approval of this build.",
        None,
    ),
    code(
        "TOOL011",
        "policy_refused",
        Error,
        "The MCP policy refuses this action (`refuse`).",
        Some(
            "Change the rule in the policy file given with `--policy`, or run the build from the command line.",
        ),
    ),
    code(
        "IN001",
        "unsupported_schema",
        Error,
        "The `schema_version` of an input or artifact is not supported.",
        Some("Set `schema_version` to 1."),
    ),
    code(
        "IN002",
        "invalid_json",
        Error,
        "An input file is not valid JSON of the expected shape.",
        None,
    ),
    code(
        "MESH001",
        "invalid_domain",
        Error,
        "The domain (box, STL surface, patch map or partition) is invalid.",
        None,
    ),
    code(
        "MESH002",
        "invalid_sites",
        Error,
        "A site is outside the domain, not finite, or repeated.",
        Some("Keep every site strictly inside the domain and distinct."),
    ),
    code(
        "MESH003",
        "generation_failed",
        Error,
        "Mesh generation failed.",
        None,
    ),
    code(
        "MESH004",
        "invalid_connectivity",
        Error,
        "The mesh connectivity is inconsistent (artifact or hand-off mesh).",
        None,
    ),
    code(
        "MESH005",
        "digest_mismatch",
        Error,
        "An artifact's stored digest does not match its content: it was changed after it was built.",
        Some("Generate the artifact again."),
    ),
    code(
        "MESH006",
        "validation_failed",
        Error,
        "The mesh failed validation (closure, orientation, volume or area conservation, layer collision, tangled cells).",
        None,
    ),
    code(
        "MESH007",
        "invalid_size_field",
        Error,
        "The size field is invalid (sizes, gradation, frames, shapes) or asks for more seeds than allowed.",
        Some(
            "Keep min_size <= every source size <= max_size and gradation > 1; raise the sizes to need fewer seeds.",
        ),
    ),
    code(
        "MESH008",
        "broken_surface",
        Error,
        "The input surface is broken (holes, crossings, fins, several pieces) and the safe repairs do not make it one closed shell. Nothing was meshed; the result lists every item.",
        Some(
            "Run `kofl heal SURFACE` for the list and `kofl heal SURFACE NEW.vtkhdf --all` to repair it, then mesh the new file.",
        ),
    ),
    code(
        "PATCH001",
        "invalid_patch_map",
        Error,
        "A patch map does not belong to its STL or does not give every facet exactly one patch (BC-06): another file's digest, another facet count, a bad index, an empty or repeated patch, or facet_patches and a map together.",
        Some("Start again from `patch.init` on this STL, or pass the map that was written for it."),
    ),
    code(
        "PATCH002",
        "unknown_patch",
        Error,
        "The patch map has no patch of this name.",
        Some("Run `patch.list` for the names."),
    ),
    code(
        "PATCH003",
        "invalid_patch_name",
        Error,
        "A patch name is not 1 to 64 ASCII letters, digits, `_` or `-` (a FoehnCraft boundary name), or is taken.",
        Some("Pick a free name of letters, digits, `_` and `-`; join patches with `patch.merge`."),
    ),
    code(
        "PATCH004",
        "empty_selection",
        Error,
        "The operation selects no facets or changes nothing, so no map is written.",
        Some(
            "Widen the selection (tolerance, angle, box, `within`) or check the patches with `patch.list`.",
        ),
    ),
    code(
        "BLOCK001",
        "invalid_block_topology",
        Error,
        "A block topology is not consistent (BS-05): a bad index, a left-handed or collapsed block, an edge curve or law that cannot be built, a chain of opposite edges with two cell counts, a face shared by more than two blocks, or a boundary face in no patch or two.",
        Some(
            "Read the issues in the message; each names the blocks, edge or face. Start again from `block.template` for a standard case.",
        ),
    ),
    code(
        "BLOCK002",
        "blocking_not_confirmed",
        Error,
        "The topology is a proposed blocking (BS-30) that the engineer has not confirmed, or one that blocks only part of the domain: it is not gridded.",
        Some(
            "Open the picture named in the message. If the blocking is right, run `kofl mesh PLAN_DIR/blocks.json MESH_DIR --confirm`; an assistant asks the person first.",
        ),
    ),
    code(
        "POR001",
        "invalid_porous_structure",
        Error,
        "A porous structure file (`koflcraft.porous`) cannot be used: not TOML, an unknown or missing field, a value out of range (a wall that fills the cell, a fillet wider than the channel), or a formula that does not parse or does not repeat after 2π.",
        Some(
            "Read `issues` in the message: each names its place in the file (`zone[0].generator.wall`). `porous.new` writes a starter file.",
        ),
    ),
    code(
        "POR002",
        "porous_cell_open",
        Error,
        "The extracted unit cell or solid is not a closed, consistently oriented surface, so its volume and the numbers that follow from it are not trustworthy. Nothing was written.",
        Some(
            "Report it with the structure file; a different resolution usually avoids it until it is fixed.",
        ),
    ),
    code(
        "POR003",
        "invalid_porous_housing",
        Error,
        "The housing of a porous structure cannot be used: its file is not a readable STL or STEP file, its surface is not closed, a port does not lie on it, or its inside leaks through an opening that is not given as a port.",
        Some(
            "`porous.house` lists every opening it finds: add the missing one as a `[[housing.port]]` with its `at`, `out` and `radius`. If the file is the space inside the housing and not its metal, set kind = \"flow\".",
        ),
    ),
    code(
        "FLOW001",
        "invalid_flow_space",
        Error,
        "A flow space file (`koflcraft.flow-space`, NAME.flow.toml) cannot be used: not TOML, an unknown or missing field, a name used twice, or the STEP file beside it is not the one it was made from.",
        Some(
            "The message names the line or the field. `flow.propose` writes a file; for a changed STEP file write it again.",
        ),
    ),
    code(
        "IO001",
        "unsupported_format",
        Error,
        "The export format is not one of vtu, gmsh, gmsh-2.2, foehncraft, openfoam.",
        None,
    ),
    code(
        "IO002",
        "export_failed",
        Error,
        "A file could not be produced from a valid mesh.",
        None,
    ),
    code(
        "IO003",
        "io_error",
        Error,
        "A file could not be read or written (missing, exists already, permission, too large).",
        Some("Check the path, the permissions and the free space."),
    ),
    code(
        "IO004",
        "serialization_failed",
        Error,
        "A result could not be serialized.",
        None,
    ),
    code(
        "IO005",
        "output_exists",
        Error,
        "The output is there already. It was looked for before the work began, so nothing was computed and nothing was changed.",
        Some("Choose another name, or delete the old one."),
    ),
    code(
        "MOT001",
        "invalid_motion_config",
        Error,
        "The configuration of a motion bundle cannot be built: a value is out of range, the body reaches a wall, or a mesh breaks a limit of the certificate during the cycle.",
        Some(
            "Follow the message: it names the value, the epoch and the angle. `layers` renews the mesh during the cycle.",
        ),
    ),
    code(
        "MOT002",
        "invalid_motion_bundle",
        Error,
        "A motion bundle cannot be read: a file is missing, a digest differs, the format version is unknown or a reserved field is in use.",
        Some("Build the bundle again with `motion.build` of this version; do not edit its files."),
    ),
    code(
        "MOT003",
        "motion_check_failed",
        Error,
        "A motion bundle reads, but a check of its replay failed: a law, a weight, a certificate number, an expected volume or the closure of a transfer. The result holds the full report.",
        Some(
            "Read `failures` in the report: every failed check is one sentence with the epoch and the angle. Do not run a flow on this bundle; build it again with `motion.build`.",
        ),
    ),
    code(
        "MOT004",
        "motion_transfer_open",
        Error,
        "The overlap operator between two meshes does not close: a cell of the new mesh meets no cell of the old one, or the overlaps do not fill the cells of both meshes to the limit. The two meshes do not fill the same domain.",
        Some(
            "The message holds the measures. Two meshes close to round-off only when they bound the same polyhedral domain: the same triangulation of every wall. Nothing was written; `closure` of `motion.transfer` sets the limit.",
        ),
    ),
];

/// The code of a snake-case name, or `MESH003` for an unknown engine code.
pub fn by_name(name: &str) -> &'static Code {
    CODES
        .iter()
        .find(|c| c.name == name)
        .or_else(|| CODES.iter().find(|c| c.code == "MESH003"))
        .unwrap_or(&CODES[0])
}

/// A diagnostic as it appears in a result envelope.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Diagnostic {
    pub code: &'static str,
    pub name: &'static str,
    pub severity: Severity,
    pub message: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fix: Option<&'static str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub path: Option<String>,
    /// A result that goes with the error (a replay report); `call` moves
    /// it into the envelope's `result`.
    #[serde(skip)]
    pub report: Option<Box<serde_json::Value>>,
}

impl Diagnostic {
    /// A diagnostic of the code with this snake-case `name`.
    pub fn new(name: &str, message: impl std::fmt::Display) -> Self {
        let c = by_name(name);
        Self {
            code: c.code,
            name: c.name,
            severity: c.severity,
            message: message.to_string(),
            fix: c.fix,
            path: None,
            report: None,
        }
    }

    /// A refusal of the file system in plain words, with the way out for
    /// the common ones.
    pub fn io(error: std::io::Error) -> Self {
        use std::io::ErrorKind;
        let (message, fix) = match error.kind() {
            ErrorKind::AlreadyExists => (
                "a file or folder of this name exists already",
                "KoflCraft never writes over it: choose another name, or delete the old one.",
            ),
            ErrorKind::NotFound => (
                "there is no such file or folder",
                "Check the path. The folder an output goes into must exist.",
            ),
            ErrorKind::PermissionDenied => (
                "access is not permitted",
                "Check who may read and write there.",
            ),
            _ => return Self::new("io_error", error),
        };
        Self {
            fix: Some(fix),
            ..Self::new("io_error", message)
        }
    }

    /// A way out that fits this case better than the one of the code.
    pub fn with_fix(mut self, fix: &'static str) -> Self {
        self.fix = Some(fix);
        self
    }

    pub fn with_path(mut self, path: impl std::fmt::Display) -> Self {
        self.path = Some(path.to_string());
        self
    }

    pub fn with_report(mut self, report: serde_json::Value) -> Self {
        self.report = Some(Box::new(report));
        self
    }
}

impl From<mesh_engine::EngineError> for Diagnostic {
    fn from(error: mesh_engine::EngineError) -> Self {
        let name = serde_json::to_value(error.code)
            .ok()
            .and_then(|v| v.as_str().map(str::to_string))
            .unwrap_or_else(|| "generation_failed".to_string());
        Self::new(&name, error.message)
    }
}

/// A refusal of the shared block crate, as the engine's refusal of the
/// same code.
impl From<mesh_engine::block::BlockError> for Diagnostic {
    fn from(error: mesh_engine::block::BlockError) -> Self {
        mesh_engine::EngineError::from(error).into()
    }
}

impl std::fmt::Display for Diagnostic {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} {}: {}", self.code, self.name, self.message)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: codes and names are unique, so no code has two meanings
    /// (AG-18). Adding a duplicate row breaks it.
    #[test]
    fn codes_and_names_are_unique() {
        let mut codes: Vec<_> = CODES.iter().map(|c| c.code).collect();
        let mut names: Vec<_> = CODES.iter().map(|c| c.name).collect();
        codes.sort_unstable();
        names.sort_unstable();
        codes.dedup();
        names.dedup();
        assert_eq!(codes.len(), CODES.len());
        assert_eq!(names.len(), CODES.len());
    }

    /// Invariant: every engine error code has a registered code. A new
    /// `ErrorCode` variant without a row would fall back to MESH003.
    #[test]
    fn every_engine_code_is_registered() {
        use mesh_engine::ErrorCode::*;
        for e in [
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
            UnknownPatch,
            InvalidPatchName,
            EmptySelection,
            UnsupportedFormat,
            ExportFailed,
            IoError,
            SerializationFailed,
            InvalidMotionConfig,
            InvalidMotionBundle,
            MotionCheckFailed,
            MotionTransferOpen,
        ] {
            let name = serde_json::to_value(e).unwrap();
            let name = name.as_str().unwrap();
            assert_eq!(by_name(name).name, name);
        }
    }
}
