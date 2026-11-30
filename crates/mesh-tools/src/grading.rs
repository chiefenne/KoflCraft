//! Grading tools (GRD-02, GRD-03, GRD-08): add, list and remove the datum
//! objects and coordinate regions of a mesh's settings (`size.sources`,
//! `size.frames`) by name, so an agent refines a region of a mesh without
//! editing JSON. Each call reads a settings file (none: all automatic) and
//! writes a new one for `kofl mesh --settings` (the journal is the
//! history, AG-13).

use mesh_engine::settings::MeshSettings;
use mesh_engine::sizing::{FrameConfig, SourceConfig};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::mesh::{Run, decode};
use crate::shell::{read_settings, write_settings};

fn listing(s: &MeshSettings) -> Value {
    json!({
        "sources": s.size.sources,
        "frames": s.size.frames,
    })
}

fn write(ctx: &Context, output: &str, settings: &MeshSettings) -> Run {
    let files = write_settings(ctx, output, settings)?;
    Ok(json!({
        "format": "koflcraft.grading-result",
        "format_version": crate::FORMAT_VERSION,
        "output": output,
        "files": files,
        "grading": listing(settings),
    }))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct AddInput {
    /// The settings to start from; default: none (all automatic).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub settings: Option<String>,
    pub output: String,
    pub source: SourceConfig,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frame: Option<FrameConfig>,
}

pub(crate) fn add(input: Value, ctx: &Context) -> Run {
    let i: AddInput = decode(input)?;
    let mut s = read_settings(ctx, i.settings.as_deref())?;
    s.add_source(i.source, i.frame)?;
    write(ctx, &i.output, &s)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RemoveInput {
    pub settings: String,
    pub output: String,
    pub name: String,
}

pub(crate) fn remove(input: Value, ctx: &Context) -> Run {
    let i: RemoveInput = decode(input)?;
    let mut s = read_settings(ctx, Some(&i.settings))?;
    s.remove_source(&i.name)?;
    write(ctx, &i.output, &s)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ListInput {
    pub settings: String,
}

pub(crate) fn list(input: Value, ctx: &Context) -> Run {
    let i: ListInput = decode(input)?;
    Ok(listing(&read_settings(ctx, Some(&i.settings))?))
}
