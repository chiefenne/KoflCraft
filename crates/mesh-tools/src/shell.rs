//! Shell tools (SHL-01): add, list and remove the zero-thickness shells
//! (baffles, plates, fins) of a mesh's settings (`shells`) by name, so an
//! agent places a shell without editing JSON. Each call reads a settings
//! file (none: all automatic) and writes a new one for `kofl mesh
//! --settings` (the journal is the history, AG-13).

use mesh_engine::duct;
use mesh_engine::duct::ShellConfig;
use mesh_engine::settings::{MeshSettings, SETTINGS_FORMAT, SETTINGS_VERSION};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::build::{BuildInput, prepare};
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode, json_file};

/// The settings at `path`; none: `{}`, all automatic.
pub(crate) fn read_settings(ctx: &Context, path: Option<&str>) -> Result<MeshSettings, Diagnostic> {
    match path {
        Some(path) => json_file(ctx, path),
        None => Ok(MeshSettings::default()),
    }
}

/// Write `settings` as the new file `output`, with its format named; the
/// file entry of the result.
pub(crate) fn write_settings(
    ctx: &Context,
    output: &str,
    settings: &MeshSettings,
) -> Result<Value, Diagnostic> {
    let mut s = settings.clone();
    s.format.get_or_insert_with(|| SETTINGS_FORMAT.to_string());
    s.format_version.get_or_insert(SETTINGS_VERSION);
    let mut bytes =
        serde_json::to_vec_pretty(&s).map_err(|e| Diagnostic::new("serialization_failed", e))?;
    bytes.push(b'\n');
    let (dir, name) = ctx.target(output)?;
    dir.write_new(&name, &bytes)
        .map_err(|e| Diagnostic::io(e).with_path(output))?;
    Ok(json!([{ "path": output, "blake3": mesh_engine::file_digest(&bytes) }]))
}

fn write(ctx: &Context, output: &str, settings: &MeshSettings) -> Run {
    let files = write_settings(ctx, output, settings)?;
    let listing = duct::list_shells(&settings.shells, vec![None; settings.shells.len()]);
    Ok(json!({
        "format": "koflcraft.shell-result",
        "format_version": crate::FORMAT_VERSION,
        "output": output,
        "files": files,
        "shells": listing["shells"],
    }))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct AddInput {
    /// The settings to start from; default: none (all automatic).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub settings: Option<String>,
    pub output: String,
    pub shell: ShellConfig,
}

pub(crate) fn add(input: Value, ctx: &Context) -> Run {
    let i: AddInput = decode(input)?;
    let mut s = read_settings(ctx, i.settings.as_deref())?;
    s.add_shell(i.shell)?;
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
    s.remove_shell(&i.name)?;
    write(ctx, &i.output, &s)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ListInput {
    pub settings: String,
    /// The STL the settings mesh: the default sizes are filled in as
    /// `kofl mesh` would choose them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub geometry: Option<String>,
    /// The patch map of `geometry`, as `kofl mesh --patches` takes it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
}

pub(crate) fn list(input: Value, ctx: &Context) -> Run {
    let i: ListInput = decode(input)?;
    let Some(geometry) = i.geometry else {
        if i.patches.is_some() {
            return Err(Diagnostic::new(
                "invalid_arguments",
                "patches name the patches of `geometry`; give the geometry too",
            ));
        }
        let s = read_settings(ctx, Some(&i.settings))?;
        return Ok(duct::list_shells(&s.shells, vec![None; s.shells.len()]));
    };
    let build = BuildInput {
        space: None,
        geometry,
        output: String::new(),
        patches: i.patches,
        settings: Some(i.settings),
        level: None,
        mesher: None,
        min_size: None,
        max_size: None,
        units: None,
        handoff: None,
        paraview: None,
        gmsh: None,
        plan: None,
        confirm: None,
        resolution: None,
        dimension: None,
        cells: None,
        overwrite: None,
    };
    let p = prepare(&build, ctx)?;
    Ok(p.resolved.partition.shell_listing(Some(&p.stl))?)
}
