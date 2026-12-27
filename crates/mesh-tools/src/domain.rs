//! Domain tools (MD-15, MD-26): what a multi-region mesh starts from. The
//! first lists the bodies of a STEP assembly, where they touch and the
//! closed spaces between them (the fluids); the second is the table of
//! its regions with the mesher suggested for each.

use mesh_engine::Resolution;
use mesh_engine::domain_table::Ask;
use mesh_engine::domains::Region;
use mesh_engine::settings::Level;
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

/// The cell sizes of a proposal, as `size` of the mesh settings.
#[derive(Default, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SizeInput {
    #[serde(default)]
    pub level: Option<Level>,
    #[serde(default)]
    pub min: Option<f64>,
    #[serde(default)]
    pub max: Option<f64>,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ProposeInput {
    /// The STEP file.
    pub file: String,
    /// How finely areas and volumes are measured; default: normal.
    #[serde(default)]
    pub resolution: Option<Resolution>,
    /// The cell sizes the mesh is to have; default: as `kofl mesh`.
    #[serde(default)]
    pub size: SizeInput,
    /// The rows the engineer changed: kind and material by region name.
    #[serde(default)]
    pub regions: Vec<Region>,
}

/// The table of regions of a STEP assembly: kind, material, suggested
/// mesher and the reason for each.
pub(crate) fn propose(input: Value, ctx: &Context) -> Run {
    let i: ProposeInput = decode(input)?;
    let bytes = ctx.read(&i.file)?;
    let ask = Ask {
        resolution: i.resolution,
        level: i.size.level.unwrap_or_default(),
        min: i.size.min,
        max: i.size.max,
        regions: i.regions,
    };
    let mut out = mesh_engine::domain_table::propose(&bytes, &ask)
        .map_err(|e| Diagnostic::from(e).with_path(&i.file))?;
    out["format"] = json!("koflcraft.domain-proposal");
    out["format_version"] = json!(crate::FORMAT_VERSION);
    out["file"] = json!(i.file);
    Ok(out)
}
