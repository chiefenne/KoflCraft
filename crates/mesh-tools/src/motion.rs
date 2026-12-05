//! The motion bundle tools (`motion.*`, requirements section 16a,
//! `docs/motion-bundle.md`): `motion.build` writes the meshes of one cycle
//! of a generated test geometry with the weight of every node and the
//! hand-over between meshes into a new directory, `motion.check` replays
//! a bundle from its files alone, and `motion.transfer` writes the overlap
//! operator between two mesh files of one domain.

use mesh_engine::motion::{self, MotionConfig, TransferOptions};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode};

pub const MOTION_RESULT_FORMAT: &str = "koflcraft.motion-result";

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BuildInput {
    pub config: MotionConfig,
    pub output: String,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct CheckInput {
    pub bundle: String,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct TransferInput {
    /// The mesh the solution lives on.
    pub old: String,
    /// The mesh it is handed to.
    pub new: String,
    pub output: String,
    #[serde(flatten)]
    pub options: TransferOptions,
}

/// The cells `motion.transfer` would give a row or an identity: the cells
/// of the new mesh, read from its file.
pub(crate) fn transfer_cells(input: Value, ctx: &Context) -> Result<usize, Diagnostic> {
    let i: TransferInput = decode(input)?;
    let new = ctx.read(&i.new)?;
    motion::transfer_cells(&new).map_err(|e| Diagnostic::from(e).with_path(&i.new))
}

pub(crate) fn transfer(input: Value, ctx: &Context) -> Run {
    let i: TransferInput = decode(input)?;
    let (old, new) = (ctx.read(&i.old)?, ctx.read(&i.new)?);
    let cells = motion::transfer_cells(&new).map_err(|e| Diagnostic::from(e).with_path(&i.new))?;
    ctx.limit("cells", cells, |l| l.max_build_cells)?;
    let (dir, name) = ctx.target(&i.output)?;
    let mut result = motion::transfer(&old, &new, &i.options, &dir, &name).map_err(|e| {
        // a mesh that cannot be read names itself in the message
        let path = if e.message.starts_with("the old mesh") {
            &i.old
        } else if e.message.starts_with("the new mesh") {
            &i.new
        } else {
            &i.output
        };
        Diagnostic::from(e).with_path(path)
    })?;
    let out = i.output.trim_end_matches('/');
    if let Some(files) = result["files"].as_array_mut() {
        for file in files {
            if let Some(path) = file["path"].as_str() {
                file["path"] = json!(format!("{out}/{path}"));
            }
        }
    }
    result["report_format"] = result["format"].take();
    result["report_format_version"] = result["format_version"].take();
    result["format"] = json!(MOTION_RESULT_FORMAT);
    result["format_version"] = json!(crate::FORMAT_VERSION);
    result["old"]["path"] = json!(i.old);
    result["new"]["path"] = json!(i.new);
    result["output"] = json!(i.output);
    result["next"] = json!(format!(
        "{out}/{} holds the operator (docs/motion-bundle.md, section 6): a solver hands a solution from the old mesh to the new one with it. The four closure measures are in `closure`.",
        motion::TRANSFER_FILE
    ));
    Ok(result)
}

/// The mesh files of a mesh case, read in order.
fn mesh_files(case: &motion::MeshCase, ctx: &Context) -> Result<Vec<Vec<u8>>, Diagnostic> {
    case.meshes.iter().map(|m| ctx.read(&m.mesh)).collect()
}

/// The cells of every epoch `motion.build` would write, for the estimate.
pub(crate) fn cells(input: Value, ctx: &Context) -> Result<usize, Diagnostic> {
    let i: BuildInput = decode(input)?;
    if let MotionConfig::Mesh(case) = &i.config {
        return Ok(motion::mesh_cell_count(case, &mesh_files(case, ctx)?)?);
    }
    Ok(motion::cell_count(&i.config)?)
}

pub(crate) fn build(input: Value, ctx: &Context) -> Run {
    let i: BuildInput = decode(input)?;
    let mut result = if let MotionConfig::Mesh(case) = &i.config {
        let files = mesh_files(case, ctx)?;
        let cells = motion::mesh_cell_count(case, &files)?;
        ctx.limit("cells", cells, |l| l.max_build_cells)?;
        let (dir, name) = ctx.target(&i.output)?;
        motion::build_mesh(case, &files, &dir, &name)
            .map_err(|e| Diagnostic::from(e).with_path(&i.output))?
    } else {
        let cells = motion::cell_count(&i.config)?;
        ctx.limit("cells", cells, |l| l.max_build_cells)?;
        let (dir, name) = ctx.target(&i.output)?;
        motion::build(&i.config, &dir, &name)
            .map_err(|e| Diagnostic::from(e).with_path(&i.output))?
    };
    let out = i.output.trim_end_matches('/');
    if let Some(files) = result["files"].as_array_mut() {
        for file in files {
            if let Some(path) = file["path"].as_str() {
                file["path"] = json!(format!("{out}/{path}"));
            }
        }
    }
    result["format"] = json!(MOTION_RESULT_FORMAT);
    result["format_version"] = json!(crate::FORMAT_VERSION);
    result["output"] = json!(i.output);
    result["next"] = json!(format!(
        "Replay the bundle with kofl motion check {out} (motion.check); hand {out} to FoehnCraft as [mesh_motion] bundle. docs/motion-bundle.md is the format."
    ));
    Ok(result)
}

pub(crate) fn check(input: Value, ctx: &Context) -> Run {
    let i: CheckInput = decode(input)?;
    let dir = i.bundle.trim_end_matches('/');
    let mut read = |name: &str| ctx.read(&format!("{dir}/{name}")).map_err(|d| d.message);
    let mut report =
        motion::check(&mut read).map_err(|e| Diagnostic::from(e).with_path(&i.bundle))?;
    report["format"] = json!(MOTION_RESULT_FORMAT);
    report["format_version"] = json!(crate::FORMAT_VERSION);
    report["bundle"] = json!(i.bundle);
    if report["passed"] == json!(true) {
        return Ok(report);
    }
    let failures = report["failures"].as_array().map_or(0, Vec::len);
    let first = report["failures"][0].as_str().unwrap_or("").to_string();
    let noun = if failures == 1 { "check" } else { "checks" };
    Err(Diagnostic::new(
        "motion_check_failed",
        format!(
            "{failures} {noun} of the replay failed; the first: {first} (kofl call motion.check prints the full report)"
        ),
    )
    .with_path(&i.bundle)
    .with_report(report))
}
