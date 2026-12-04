//! The motion bundle tools (`motion.*`, requirements section 16a,
//! `docs/motion-bundle.md`): `motion.build` writes the meshes of one cycle
//! of a generated test geometry with the weight of every node and the
//! hand-over between meshes into a new directory, and `motion.check`
//! replays a bundle from its files alone.

use mesh_engine::motion::{self, MotionConfig};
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

/// The cells of every epoch `motion.build` would write, for the estimate.
pub(crate) fn cells(input: Value) -> Result<usize, Diagnostic> {
    let i: BuildInput = decode(input)?;
    Ok(motion::cell_count(&i.config)?)
}

pub(crate) fn build(input: Value, ctx: &Context) -> Run {
    let i: BuildInput = decode(input)?;
    let cells = motion::cell_count(&i.config)?;
    ctx.limit("cells", cells, |l| l.max_build_cells)?;
    let (dir, name) = ctx.target(&i.output)?;
    let mut result = motion::build(&i.config, &dir, &name)
        .map_err(|e| Diagnostic::from(e).with_path(&i.output))?;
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
