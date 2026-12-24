//! The flow space tools (`flow.*`, FS-09 to FS-16, FS-18): find the
//! openings of a CAD part or of several parts joined, write a flow space
//! file with the likely ones, check such a file. `kofl mesh PART.flow.toml` meshes it: [`read_geometry`] gives the
//! file and the STEP file beside it to the engine as one input.

use std::path::Path;

use mesh_engine::Resolution;
use mesh_engine::flow::file::SUFFIX;
use mesh_engine::flow::{FlowFile, GapState};
use mesh_engine::flow_space::{self, At, Parts};
use mesh_engine::step_input::flow_input;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode};

pub const FLOW_RESULT_FORMAT: &str = "koflcraft.flow-result";

fn result(kind: &str, extra: Value) -> Value {
    let mut r = json!({
        "format": FLOW_RESULT_FORMAT,
        "format_version": crate::FORMAT_VERSION,
        "kind": kind,
    });
    if let (Some(r), Value::Object(e)) = (r.as_object_mut(), extra) {
        r.extend(e);
    }
    r
}

/// Whether `path` is named as a flow space file.
pub(crate) fn is_flow_file(path: &str) -> bool {
    path.to_ascii_lowercase().ends_with(SUFFIX)
}

/// A flow space file and the STEP file beside it.
fn read_pair(ctx: &Context, path: &str) -> Result<(String, Vec<u8>), Diagnostic> {
    let refused = |e: String| Diagnostic::new("invalid_flow_space", e).with_path(path);
    let text = String::from_utf8(ctx.read(path)?)
        .map_err(|_| refused("the file is not UTF-8 text".into()))?;
    let file = FlowFile::read(&text).map_err(refused)?;
    let beside = Path::new(path).with_file_name(&file.source.file);
    let step = ctx.read(&beside.to_string_lossy())?;
    file.source.check(&step).map_err(refused)?;
    Ok((text, step))
}

/// Read a geometry: any file as it is, a flow space file together with the
/// STEP file it names, and the one flow space `space` of it.
pub(crate) fn read_geometry(
    ctx: &Context,
    path: &str,
    space: Option<&str>,
) -> Result<Vec<u8>, Diagnostic> {
    if !is_flow_file(path) {
        if let Some(space) = space {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!(
                    "the space {space:?} is one of a flow space file (NAME{SUFFIX}), and this is another kind of file"
                ),
            )
            .with_path(path));
        }
        return ctx.read(path);
    }
    let (text, step) = read_pair(ctx, path)?;
    Ok(flow_input(&text, space, &step))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FindInput {
    pub step: String,
    /// The solids taken together; none for all the file shows.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub parts: Vec<String>,
    /// The widest gap between parts that is listed (metres).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap_limit: Option<f64>,
    /// What is done with every gap.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gaps: Option<GapState>,
    /// A CAD edge of the opening, or a CAD face with it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub edge: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub face: Option<usize>,
    /// Which piece of that edge or face, where another part cuts it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub near: Option<[f64; 3]>,
}

pub(crate) fn find(input: Value, ctx: &Context) -> Run {
    let i: FindInput = decode(input)?;
    let at = match (i.edge, i.face) {
        (Some(_), Some(_)) => {
            return Err(Diagnostic::new(
                "invalid_arguments",
                "give an edge or a face, not both",
            ));
        }
        (Some(e), None) => Some(At::Edge(e)),
        (None, Some(f)) => Some(At::Face(f)),
        (None, None) => None,
    };
    let step = ctx.read(&i.step)?;
    let parts = Parts {
        names: i.parts,
        gap_limit: i.gap_limit,
        gaps: i.gaps.unwrap_or_default(),
    };
    let found = flow_space::find(&step, &parts, at, i.near)?;
    Ok(result("find", found))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ProposeInput {
    pub step: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub parts: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap_limit: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gaps: Option<GapState>,
    pub output: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<Resolution>,
    /// Whether the solid rows of the file say `meshed = true`.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub solids: bool,
}

pub(crate) fn propose(input: Value, ctx: &Context) -> Run {
    let i: ProposeInput = decode(input)?;
    let wrong = |e: String| Diagnostic::new("invalid_arguments", e).with_path(&i.output);
    if !is_flow_file(&i.output) {
        return Err(wrong(format!(
            "a flow space file is named NAME{SUFFIX}: kofl mesh knows it by that"
        )));
    }
    let folder = |p: &str| {
        let full = ctx.resolve(p);
        full.parent().and_then(|d| d.canonicalize().ok())
    };
    if folder(&i.step) != folder(&i.output) {
        return Err(wrong(
            "a flow space file lies beside the STEP file it names: give an output in the same folder".into(),
        ));
    }
    let step = ctx.read(&i.step)?;
    let name = Path::new(&i.step)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let parts = Parts {
        names: i.parts,
        gap_limit: i.gap_limit,
        gaps: i.gaps.unwrap_or_default(),
    };
    let (text, report) = flow_space::propose_file(&name, &step, &parts, i.resolution, i.solids)?;
    let (dir, entry) = ctx.target(&i.output)?;
    dir.write_new(&entry, text.as_bytes())
        .map_err(|e| Diagnostic::new("io_error", e).with_path(&i.output))?;
    let mut r = result("propose", report);
    r["output"] = json!(i.output);
    r["files"] = json!([{
        "path": i.output,
        "blake3": mesh_engine::file_digest(text.as_bytes()),
    }]);
    r["next"] = json!(
        "read the file, correct the names and roles and decide each gap, set `meshed = true` on the solid rows that shall be meshed with the fluid, then flow.check it and give it to mesh.build as the geometry, with `space` where it holds several and no solid is meshed"
    );
    Ok(r)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct CheckInput {
    pub flow: String,
}

pub(crate) fn check(input: Value, ctx: &Context) -> Run {
    let i: CheckInput = decode(input)?;
    if !is_flow_file(&i.flow) {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!("expected a flow space file (NAME{SUFFIX})"),
        )
        .with_path(&i.flow));
    }
    let (text, step) = read_pair(ctx, &i.flow)?;
    Ok(result("check", flow_space::check_file(&text, &step)?))
}
