//! Domain tools (MD-15): what a multi-region mesh starts from. The first
//! lists the bodies of a STEP assembly, where they touch and the closed
//! spaces between them (the fluids).

use mesh_engine::Resolution;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode};

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BodiesInput {
    /// The STEP file.
    pub file: String,
    /// How finely areas and volumes are measured; default: normal.
    #[serde(default)]
    pub resolution: Option<Resolution>,
}

/// List the bodies of a STEP file, their contacts and the spaces between
/// them.
pub(crate) fn bodies(input: Value, ctx: &Context) -> Run {
    let i: BodiesInput = decode(input)?;
    let bytes = ctx.read(&i.file)?;
    let mut out = mesh_engine::bodies::list(&bytes, i.resolution)
        .map_err(|e| Diagnostic::from(e).with_path(&i.file))?;
    out["format"] = json!("koflcraft.domain-result");
    out["format_version"] = json!(crate::FORMAT_VERSION);
    out["file"] = json!(i.file);
    Ok(out)
}
