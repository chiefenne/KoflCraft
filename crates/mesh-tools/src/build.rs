//! `mesh.build`: the one meshing command (`kofl mesh`). The geometry file
//! says what it is, the settings (`koflcraft.mesh-settings`, every key
//! optional) say how to mesh it; the bundle gets the settings with every
//! choice written out, so a rerun with them builds the same mesh.
//!
//! This first step builds closed STL surfaces with the polyhedral mesher
//! (median-dual core and wall layers); the surface file, the sweep fill
//! (`mesher.default: auto`) and block topologies join the same tool.

use std::path::Path;

use mesh_engine::duct::{self, Mode, PatchMap};
use mesh_engine::handoff::HandoffFormat;
use mesh_engine::patches::{PatchRole, PatchSurface};
use mesh_engine::settings::{self, Level, MeshSettings, Resolved};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode, json_file};

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BuildInput {
    /// A closed STL.
    pub geometry: String,
    /// The new bundle directory.
    pub output: String,
    /// The patch map; default: `<name>.patches.json` or `patches.json`
    /// beside the geometry when it belongs to it, else the STL solid names.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    /// A settings file (`koflcraft.mesh-settings`); default: all automatic.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub settings: Option<String>,
    /// Overrides `size.level` of the settings.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub level: Option<Level>,
    /// Overrides `size.min`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_size: Option<f64>,
    /// Overrides `size.max`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_size: Option<f64>,
    /// Overrides `output.handoff`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub handoff: Option<HandoffFormat>,
    /// Overrides `output.paraview`: also write the ParaView files.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paraview: Option<bool>,
    /// Overrides `output.gmsh`: also write `mesh.msh`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gmsh: Option<bool>,
}

/// What a build runs on.
pub(crate) struct Prepared {
    pub stl: Vec<u8>,
    pub map: PatchMap,
    /// Where the patch map came from.
    pub patches_from: String,
    pub resolved: Resolved,
}

fn is_stl(path: &str) -> bool {
    Path::new(path)
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("stl"))
}

/// The patch map beside the geometry that belongs to it, if any.
fn sibling_map(ctx: &Context, geometry: &str, digest: &str) -> Option<(String, PatchMap)> {
    let path = Path::new(geometry);
    let stem = path.file_stem()?.to_string_lossy().into_owned();
    for name in [format!("{stem}.patches.json"), "patches.json".to_string()] {
        let candidate = path.with_file_name(&name).to_string_lossy().into_owned();
        let Ok(bytes) = ctx.read(&candidate) else {
            continue;
        };
        let Ok(value) = serde_json::from_slice::<Value>(&bytes) else {
            continue;
        };
        if value["source_sha256"].as_str() != Some(digest) {
            continue;
        }
        if let Ok(map) = serde_json::from_value::<PatchMap>(value) {
            return Some((candidate, map));
        }
    }
    None
}

/// Patches whose role a duct cannot mesh yet, refused with the fix.
fn check_roles(map: &PatchMap, from: &str) -> Result<(), Diagnostic> {
    let PatchMap::Map(m) = map else {
        return Ok(());
    };
    let open: Vec<&str> = m
        .patches
        .iter()
        .filter(|p| p.role == PatchRole::Unspecified)
        .map(|p| p.name.as_str())
        .collect();
    if open.is_empty() {
        return Ok(());
    }
    Err(Diagnostic::new(
        "invalid_patch_map",
        format!(
            "{} from {from} {} no role: set it with `kofl call patch.set_role` (inlet, outlet or wall), or find the openings with `kofl call patch.propose`; a closed domain has walls only",
            open.join(", "),
            if open.len() == 1 { "has" } else { "have" }
        ),
    ))
}

pub(crate) fn prepare(i: &BuildInput, ctx: &Context) -> Result<Prepared, Diagnostic> {
    if !is_stl(&i.geometry) {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "{}: kofl mesh reads a closed STL for now; MurmelCraft surface files and block topologies follow",
                i.geometry
            ),
        )
        .with_path(&i.geometry));
    }
    let stl = ctx.read(&i.geometry)?;
    let digest = settings::source_digest(&stl);
    let (patches_from, map) = match &i.patches {
        Some(path) => (path.clone(), json_file::<PatchMap>(ctx, path)?),
        None => match sibling_map(ctx, &i.geometry, &digest) {
            Some(found) => found,
            None => {
                let surface = PatchSurface::import(&stl, None)?;
                let map = serde_json::to_value(surface.initial_map())
                    .and_then(serde_json::from_value::<PatchMap>)
                    .map_err(|e| Diagnostic::new("serialization_failed", e))?;
                ("the STL solid names".to_string(), map)
            }
        },
    };
    check_roles(&map, &patches_from)?;
    ctx.limit("source facets", map.facet_count(), |l| l.max_duct_facets)?;
    let mut s: MeshSettings = match &i.settings {
        Some(path) => json_file(ctx, path)?,
        None => MeshSettings::default(),
    };
    if i.level.is_some() {
        s.size.level = i.level;
    }
    if i.min_size.is_some() {
        s.size.min = i.min_size;
    }
    if i.max_size.is_some() {
        s.size.max = i.max_size;
    }
    if i.handoff.is_some() {
        s.output.handoff = i.handoff;
    }
    if i.paraview.is_some() {
        s.output.paraview = i.paraview;
    }
    if i.gmsh.is_some() {
        s.output.gmsh = i.gmsh;
    }
    let resolved = settings::resolve(&stl, &map, &s)?;
    ctx.limit("layers", resolved.partition.layers, |l| l.max_duct_layers)?;
    Ok(Prepared {
        stl,
        map,
        patches_from,
        resolved,
    })
}

pub(crate) fn build(input: Value, ctx: &Context) -> Run {
    let i: BuildInput = decode(input)?;
    let p = prepare(&i, ctx)?;
    let (dir, name) = ctx.target(&i.output)?;
    let report = duct::generate_with(
        &p.stl,
        &p.map,
        &p.resolved.partition,
        Mode::Polyhedral,
        None,
        &dir,
        &name,
        p.resolved.handoff,
        p.resolved.extra,
    )?;
    let mut bytes = serde_json::to_vec_pretty(&p.resolved.settings)
        .map_err(|e| Diagnostic::new("serialization_failed", e))?;
    bytes.push(b'\n');
    let settings_path = format!("{}/settings.json", i.output.trim_end_matches('/'));
    let (bundle, file) = ctx.target(&settings_path)?;
    bundle
        .write_new(&file, &bytes)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(&settings_path))?;
    Ok(json!({
        "schema_version": mesh_engine::SCHEMA_VERSION,
        "output": i.output,
        "mesher": "polyhedral",
        "patches": p.patches_from,
        "size_basis": p.resolved.size_basis,
        "settings": { "path": settings_path, "blake3": mesh_engine::file_digest(&bytes) },
        "report": report,
        "next": format!(
            "Open {}/{} in MurmelCraft or hand it to FoehnCraft. To change the mesh, edit {settings_path} and run kofl mesh again with --settings; output.paraview and output.gmsh (or --paraview, --gmsh) add the viewer files.",
            i.output.trim_end_matches('/'),
            p.resolved.handoff.file_name()
        ),
    }))
}
