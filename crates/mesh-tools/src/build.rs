//! `mesh.build`: the one meshing command (`kofl mesh`). The geometry file
//! says what it is, the settings (`koflcraft.mesh-settings`, every key
//! optional) say how to mesh it; the bundle gets the settings with every
//! choice written out, so a rerun with them builds the same mesh.
//!
//! It builds closed STL surfaces with the polyhedral mesher (median-dual
//! core and wall layers) or, with `mesher.default: auto`, with hexahedra
//! where a sweep fits and polyhedra in the rest, and block topologies
//! (`koflcraft.block-topology`) with the block mesher; the surface file
//! joins the same tool.

use std::path::Path;

use mesh_engine::block::{self, TOPOLOGY_FORMAT, TopologyFile, VolumeAlgorithm};
use mesh_engine::duct::{self, PatchMap};
use mesh_engine::{ErrorCode, Resolution};
use std::collections::BTreeMap;

use mesh_engine::Units;
use mesh_engine::fill::{self, RegionMesher};
use mesh_engine::handoff::HandoffFormat;
use mesh_engine::patches::{PatchRole, PatchSurface};
use mesh_engine::settings::{self, BlockResolved, Level, MeshSettings, MesherKind, Resolved};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode, json_file};

#[derive(Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BuildInput {
    /// A closed STL or a block topology (`koflcraft.block-topology`).
    pub geometry: String,
    /// The new bundle directory.
    pub output: String,
    /// The one space of a flow space file that holds several.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub space: Option<String>,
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
    /// Overrides `mesher.default`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesher: Option<MesherKind>,
    /// Overrides `size.min`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_size: Option<f64>,
    /// Overrides `size.max`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_size: Option<f64>,
    /// Overrides `units`: the unit of an STL's numbers and of the lengths
    /// of the settings, `min_size` and `max_size`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub units: Option<Units>,
    /// Overrides `output.handoff`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub handoff: Option<HandoffFormat>,
    /// Overrides `output.paraview`: also write the ParaView files.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paraview: Option<bool>,
    /// Overrides `output.gmsh`: also write `mesh.msh`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gmsh: Option<bool>,
    /// Only the plan, no mesh. With `auto`: which region gets hexahedra,
    /// which polyhedra (`plan.svg`, `plan.json`, `settings.json`). With
    /// `block` on a surface: the proposed blocking (`blocks.json`,
    /// `blocks.svg`, `proposal.json`; `block.propose`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plan: Option<bool>,
    /// Overrides `resolution` of the settings: how finely the faces of a
    /// STEP file are cut into the start mesh.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<Resolution>,
    /// A proposed blocking as the geometry: the person has looked at its
    /// picture and confirms it, so it is gridded (BS-30).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub confirm: Option<bool>,
    /// Overrides `dimension` of the settings: `2d` or `3d` (PL-04).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dimension: Option<mesh_engine::mesh2d::settings::Dimension>,
    /// Overrides `mesh2d.cells` of the settings: `triangles` or `quads`
    /// (PL-17). Of a 2D part only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells: Option<mesh_engine::mesh2d::settings::Cells>,
    /// Replace the output directory of an earlier build, once this one is
    /// done. Command line only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub overwrite: Option<bool>,
}

/// What a build runs on.
pub(crate) struct Prepared {
    pub stl: Vec<u8>,
    pub map: PatchMap,
    /// Where the patch map came from.
    pub patches_from: String,
    pub resolved: Resolved,
    /// The repairs without which the surface could not be meshed; `stl` is
    /// then the healed surface file.
    pub healed: Option<Value>,
}

pub(crate) fn has_extension(path: &str, extension: &str) -> bool {
    Path::new(path)
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case(extension))
}

/// A closed STL, a MurmelCraft surface file (`.vtkhdf`, facets and patches
/// in one file), a STEP file or the flow space of a part in one
/// (`.flow.toml`).
pub(crate) fn is_surface(path: &str) -> bool {
    has_extension(path, "stl")
        || has_extension(path, "vtkhdf")
        || has_extension(path, "step")
        || has_extension(path, "stp")
        || crate::flow::is_flow_file(path)
}

/// A `.json` geometry is a block topology (or refused as one).
pub(crate) fn is_topology(path: &str) -> bool {
    has_extension(path, "json")
}

/// A block topology and its settings: the topology holds the blocks, the
/// cell counts and the patches, so what sizes or names a surface mesh is
/// refused here, naming the tool that sets it in the topology.
pub(crate) struct PreparedBlock {
    pub file: TopologyFile,
    pub resolved: BlockResolved,
}

pub(crate) fn prepare_block(i: &BuildInput, ctx: &Context) -> Result<PreparedBlock, Diagnostic> {
    let value: Value = json_file(ctx, &i.geometry)?;
    let format = value["format"].as_str().unwrap_or("");
    if format != TOPOLOGY_FORMAT {
        let what = if format.is_empty() {
            "has no format".to_string()
        } else {
            format!("is {format}")
        };
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "{}: kofl mesh reads a closed STL or a block topology ({TOPOLOGY_FORMAT}, written by block.template), and this file {what}",
                i.geometry
            ),
        )
        .with_path(&i.geometry));
    }
    let mut file: TopologyFile = serde_json::from_value(value)
        .map_err(|e| Diagnostic::new("invalid_json", e).with_path(&i.geometry))?;
    crate::block::load_meshes(ctx, &i.geometry, &mut file)?;
    let counts = "its cell counts and spacings are set in the topology (kofl call block.set_count, block.set_distribution)";
    for (flag, given, why) in [
        (
            "--patches",
            i.patches.is_some(),
            "its patches and their roles are set in the topology (kofl call block.set_patch)",
        ),
        (
            "--space",
            i.space.is_some(),
            "it names one space of a flow space file (.flow.toml)",
        ),
        (
            "--resolution",
            i.resolution.is_some(),
            "it belongs to a STEP file as the geometry",
        ),
        ("--level", i.level.is_some(), counts),
        ("--min-size", i.min_size.is_some(), counts),
        ("--max-size", i.max_size.is_some(), counts),
        (
            "--plan",
            i.plan == Some(true),
            "its blocks are the plan (kofl call block.list); --plan with --mesher block proposes the blocks of a surface",
        ),
    ] {
        if given {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!("{flag} does not apply to a block topology: {why}"),
            ));
        }
    }
    if let Some(m) = i.mesher
        && m != MesherKind::Block
    {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "--mesher {}: a block topology is meshed by the block mesher (--mesher block, or leave it out)",
                serde_json::to_value(m)
                    .unwrap_or_default()
                    .as_str()
                    .unwrap_or("")
            ),
        ));
    }
    let mut s: MeshSettings = match &i.settings {
        Some(path) => json_file(ctx, path)?,
        None => MeshSettings::default(),
    };
    if let Some(m) = i.mesher {
        s.mesher.default = Some(m);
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
    if i.units.is_some() {
        s.units = i.units;
    }
    let resolved = settings::resolve_block(&s, file.units)?;
    Ok(PreparedBlock { file, resolved })
}

pub(crate) fn block_cells(i: &BuildInput, file: &TopologyFile) -> Result<usize, Diagnostic> {
    block::cell_count(file).map_err(|e| Diagnostic::from(e).with_path(&i.geometry))
}

/// The folder of a file as it is named to the person (`.` for none).
/// The way out of settings that do not fit: the message says what is
/// wrong with which key.
const SETTINGS_FIX: &str =
    "Change these keys in the settings file. docs/mesh.md explains each of them.";

fn folder_of(path: &str) -> String {
    match Path::new(path).parent() {
        Some(p) if !p.as_os_str().is_empty() => p.to_string_lossy().into_owned(),
        _ => ".".to_string(),
    }
}

/// The confirm step of a proposed blocking (BS-30): an unconfirmed
/// proposal is refused, naming its picture and the command that confirms
/// it; `confirm` grids a complete one and is refused for one that blocks
/// only part of the domain. Returns what the result says about it.
fn confirmed(i: &BuildInput, file: &TopologyFile) -> Result<Option<Value>, Diagnostic> {
    let asked = i.confirm == Some(true);
    let Some(state) = &file.proposal else {
        if asked {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!(
                    "--confirm confirms a proposed blocking (kofl mesh PART DIR --mesher block --plan writes one); {} is not a proposal, so leave --confirm out",
                    i.geometry
                ),
            )
            .with_path(&i.geometry));
        }
        return Ok(None);
    };
    let folder = folder_of(&i.geometry);
    if state.confirmed {
        let mut c = json!({
            "by": "block.confirm, recorded in the topology",
            "picture": format!("{folder}/{}", state.picture),
            "report": format!("{folder}/{}", state.report),
            "complete": state.complete,
        });
        if !state.complete {
            // never a part of the domain presented as the whole (AG-08)
            c["note"] = json!(
                "the proposal blocked only part of the domain: unless the missing blocks were added by hand, this mesh holds the blocked regions alone, open at the cut patches"
            );
        }
        return Ok(Some(c));
    }
    if !asked {
        return Err(Diagnostic::new(
            "blocking_not_confirmed",
            format!(
                "{} is a proposed blocking that nobody has confirmed yet. Open {folder}/{} (the block edges on the part; {folder}/{} has the numbers). If the blocking is right, confirm and grid it: kofl mesh {} {} --confirm",
                i.geometry, state.picture, state.report, i.geometry, i.output
            ),
        )
        .with_path(&i.geometry));
    }
    if !state.complete {
        return Err(Diagnostic::new(
            "blocking_not_confirmed",
            format!(
                "the proposal {} blocks only part of the domain ({folder}/{} lists the regions that are not blocked and why), so its grid would be a mesh with holes and --confirm does not grid it. Mesh the part with kofl mesh PART DIR --mesher auto (hexahedra in the pipes, polyhedra in the rest). To grid the blocked regions alone, or after adding the missing blocks by hand (kofl call block.add_block), confirm it with kofl call block.confirm and `incomplete`: true",
                i.geometry, state.report
            ),
        )
        .with_path(&i.geometry));
    }
    Ok(Some(json!({
        "by": "confirm of this call",
        "picture": format!("{folder}/{}", state.picture),
        "report": format!("{folder}/{}", state.report),
        "complete": true,
    })))
}

/// `kofl mesh TOPOLOGY OUT`: the block grid in the settings' algorithm.
fn build_block(i: &BuildInput, ctx: &Context) -> Run {
    let p = prepare_block(i, ctx)?;
    let confirmed = confirmed(i, &p.file)?;
    ctx.limit("block cells", block_cells(i, &p.file)?, |l| {
        l.max_build_cells
    })?;
    let (dir, name) = ctx.target(&i.output)?;
    let r = &p.resolved;
    let mut settings = r.settings.clone();
    let mut why = None;
    let mut algorithm = r.algorithm.clone();
    if r.defaulted && block::laid_out_for_tfi(&p.file) {
        algorithm = VolumeAlgorithm::Tfi;
        settings.mesher.block = Some(algorithm.clone());
        why = Some(
            "the template lays its lines out for the interpolated grid (TFI), so the grid is not smoothed; name an algorithm in mesher.block for another".to_string(),
        );
    } else if r.defaulted && !block::has_wall(&p.file) {
        // Without a wall the default grid has no wall spacing to keep:
        // smoothing only.
        algorithm = VolumeAlgorithm::Variational {
            wall_orthogonality: Some(false),
            wall_sliding: None,
            volume_weight: None,
            wall_weight: None,
            max_iterations: None,
        };
        settings.mesher.block = Some(algorithm.clone());
        why = Some(
            "the topology has no wall patch, so the variational grid has no wall orthogonality or wall spacing terms".to_string(),
        );
    }
    let report = match block::generate_with(
        &p.file,
        &algorithm,
        r.handoff,
        r.extra,
        r.full_part,
        &dir,
        &name,
    ) {
        // The default grid cannot be built (a folded cell): TFI, said why, and the settings
        // written with TFI so that they rebuild this mesh. An algorithm
        // the settings name is never replaced.
        Err(e)
            if r.defaulted
                && matches!(
                    e.code,
                    ErrorCode::GenerationFailed | ErrorCode::ValidationFailed
                ) =>
        {
            let tfi = VolumeAlgorithm::Tfi;
            let report =
                block::generate_with(&p.file, &tfi, r.handoff, r.extra, r.full_part, &dir, &name)?;
            settings.mesher.block = Some(tfi);
            why = Some(format!(
                "the default variational grid could not be built ({}), so the grid is TFI",
                e.message
            ));
            report
        }
        other => other?,
    };
    let settings_file = write_into(ctx, &i.output, "settings.json", &pretty(&settings)?)?;
    let out = i.output.trim_end_matches('/');
    let made = if p.file.interfaces.is_empty() {
        "block-structured hexahedra"
    } else {
        "block-structured hexahedra, joined into polyhedra at the non-conformal interfaces"
    };
    let mut mesher = json!({"default": "block", "made": made});
    if let Some(why) = why {
        mesher["why"] = json!(why);
    }
    if let Some(c) = confirmed {
        mesher["confirmed"] = c;
    }
    Ok(json!({
        "schema_version": mesh_engine::SCHEMA_VERSION,
        "output": i.output,
        "mesher": mesher,
        "patches": "the topology",
        "units": {"geometry": r.units.name(), "from": if p.file.units.is_some() { "the topology" } else { "the settings, else metres" }, "mesh": "m"},
        "size_basis": {"from": "the topology: its cell counts and spacings (block.set_count, block.set_distribution)"},
        "settings": settings_file,
        "report": report,
        "next": format!(
            "Open {out}/{} in MurmelCraft or hand it to FoehnCraft. To change the grid, edit the topology (kofl call block.set_count, block.set_distribution, block.move_vertex) or mesher.block in {out}/settings.json, and run kofl mesh again with --settings; output.paraview and output.gmsh (or --paraview, --gmsh) add the viewer files.",
            p.resolved.handoff.file_name()
        ),
    }))
}

/// The patch map beside the geometry that belongs to it, if any.
pub(crate) fn sibling_map(
    ctx: &Context,
    geometry: &str,
    digest: &str,
) -> Option<(String, PatchMap)> {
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

/// Patches whose role the mesher cannot mesh yet, refused with the fix.
/// `block`: the map goes to the block proposal, whose grid repeats node
/// for node across a periodic pair.
fn check_roles(map: &PatchMap, from: &str, block: bool) -> Result<(), Diagnostic> {
    let PatchMap::Map(m) = map else {
        return Ok(());
    };
    // a periodic pair needs faces that match node for node under its
    // motion, which only block grids make (BS-26, FC-13)
    let paired: Vec<&str> = m
        .patches
        .iter()
        .filter(|p| p.role == PatchRole::Periodic)
        .map(|p| p.name.as_str())
        .collect();
    if !block && !paired.is_empty() {
        return Err(Diagnostic::new(
            "invalid_patch_map",
            format!(
                "{} from {from} {} the role periodic, and only block grids mesh periodic pairs: propose the blocks with --mesher block --plan, or give {} the role symmetry with `kofl call patch.set_role` to mesh with mirror planes",
                paired.join(", "),
                if paired.len() == 1 { "has" } else { "have" },
                if paired.len() == 1 { "it" } else { "them" }
            ),
        ));
    }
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

/// The patch map of a surface and where it came from: `patches`, else the
/// map beside the geometry that belongs to it, else the patches of the
/// surface file or the STL solid names. Every patch needs a role, and the
/// facets keep to the limit; a periodic pair only for the block proposal
/// (`block`). `resolution` is that of a STEP file: a map made at another
/// one is refused, because it counts other facets.
pub(crate) fn find_map(
    ctx: &Context,
    geometry: &str,
    patches: Option<&str>,
    stl: &[u8],
    block: bool,
    resolution: Option<Resolution>,
) -> Result<(String, PatchMap), Diagnostic> {
    mesh_engine::step_input::resolution_for(stl, resolution)?;
    let digest = settings::source_digest(stl)?;
    let (patches_from, map) = match patches {
        Some(path) => (path.to_string(), json_file::<PatchMap>(ctx, path)?),
        None => match sibling_map(ctx, geometry, &digest) {
            Some(found) => found,
            None => match mesh_engine::surface::embedded_patch_map_at(stl, resolution)? {
                Some(map) => (
                    if crate::flow::is_flow_file(geometry) {
                        "the openings of the flow space file".to_string()
                    } else {
                        "the patches of the surface file".to_string()
                    },
                    PatchMap::Map(map),
                ),
                None => {
                    let surface = PatchSurface::import_at(stl, resolution, None)?;
                    let map = serde_json::to_value(surface.initial_map())
                        .and_then(serde_json::from_value::<PatchMap>)
                        .map_err(|e| Diagnostic::new("serialization_failed", e))?;
                    ("the STL solid names".to_string(), map)
                }
            },
        },
    };
    if let Some(asked) = resolution
        && let made = map.resolution().unwrap_or_default()
        && made != asked
    {
        return Err(Diagnostic::new(
            "invalid_patch_map",
            format!(
                "{patches_from} counts the triangles of {geometry} at the resolution {}, and {} is asked for: make the patch map again at that resolution (`resolution` of kofl call patch.init, patch.propose or patch.detect_ports), or leave the resolution out",
                made.words(),
                asked.words()
            ),
        ));
    }
    check_roles(&map, &patches_from, block)?;
    ctx.limit("source facets", map.facet_count(), |l| l.max_duct_facets)?;
    Ok((patches_from, map))
}

pub(crate) fn prepare(i: &BuildInput, ctx: &Context) -> Result<Prepared, Diagnostic> {
    if !is_surface(&i.geometry) {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "{}: kofl mesh reads a closed STL, a MurmelCraft surface file (.vtkhdf), a STEP file (.step, .stp), the flow space of a CAD part (.flow.toml, written by flow.propose) or a block topology (.json, written by block.template)",
                i.geometry
            ),
        )
        .with_path(&i.geometry));
    }
    let mut stl = crate::flow::read_geometry(ctx, &i.geometry, i.space.as_deref())?;
    // a broken surface: healed with its patches, or refused with the list
    let mut healed = None;
    if mesh_engine::heal::takes(&stl) {
        let named = match &i.patches {
            Some(path) => Some((path.clone(), json_file::<PatchMap>(ctx, path)?)),
            None => sibling_map(ctx, &i.geometry, &settings::source_digest(&stl)?),
        };
        let map = match &named {
            Some((_, PatchMap::Map(m))) => Some(m),
            _ => None,
        };
        if let Some(h) = crate::heal::before_meshing(&i.geometry, &stl, map)? {
            if let Some((path, PatchMap::Ports(_))) = &named {
                return Err(Diagnostic::new(
                    "invalid_patch_map",
                    format!(
                        "{} had to be repaired, and the port file {path} counts the triangles it had before: repair it first (kofl heal {} NEW.vtkhdf) and find the ports of the new file",
                        i.geometry, i.geometry
                    ),
                )
                .with_path(path));
            }
            stl = h.file;
            healed = Some((h.log, named.map(|(path, _)| path)));
        }
    }
    let mut s: MeshSettings = match &i.settings {
        Some(path) => json_file(ctx, path)?,
        None => MeshSettings::default(),
    };
    let (mut patches_from, map) = find_map(
        ctx,
        &i.geometry,
        // the healed surface has the patches of its map in it
        i.patches.as_deref().filter(|_| healed.is_none()),
        &stl,
        false,
        i.resolution.or(s.resolution),
    )
    .map_err(|e| match &healed {
        // the patch tools refuse the broken file, so the way to a role
        // goes through the healed one
        Some(_) if e.name == "invalid_patch_map" => Diagnostic::new(
            e.name,
            format!(
                "{} needed the safe repairs, and {}. Save the repaired surface first: kofl heal {} NEW.vtkhdf; then set the roles on NEW.vtkhdf and mesh it",
                i.geometry, e.message, i.geometry
            ),
        ),
        _ => e,
    })?;
    let healed = healed.map(|(log, path)| {
        patches_from = path.unwrap_or_else(|| "the patches of the surface".to_string());
        log
    });
    // written out: a STEP file has one, whoever chose it
    s.resolution =
        mesh_engine::step_input::is_step(&stl).then(|| map.resolution().unwrap_or_default());
    let map = match map {
        PatchMap::Map(m) => {
            let better = mesh_engine::step_input::map_for_meshing(&stl, &m)?;
            PatchMap::Map(better.unwrap_or(m))
        }
        ports => ports,
    };
    if i.level.is_some() {
        s.size.level = i.level;
    }
    if let Some(m) = i.mesher {
        s.mesher.default = Some(m);
    }
    if i.plan == Some(true) {
        if let Some(m) = i.mesher
            && m != MesherKind::Auto
        {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!(
                    "--plan shows the regions of --mesher auto or the proposed blocks of --mesher block; --mesher {} has none",
                    serde_json::to_value(m)
                        .unwrap_or_default()
                        .as_str()
                        .unwrap_or("")
                ),
            ));
        }
        s.mesher.default = Some(MesherKind::Auto);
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
    if i.units.is_some() {
        s.units = i.units;
    }
    let resolved = settings::resolve(&stl, &map, &s).map_err(|e| {
        let d = Diagnostic::from(e);
        if d.name == "invalid_arguments" {
            d.with_fix(SETTINGS_FIX)
        } else {
            d
        }
    })?;
    ctx.limit("layers", resolved.partition.layers, |l| l.max_duct_layers)?;
    Ok(Prepared {
        stl,
        map,
        patches_from,
        resolved,
        healed,
    })
}

/// The unit a build took for the geometry and how large the part is with
/// it, in words: a part that is 1000 times too large shows here.
fn units_json(p: &Prepared) -> Result<Value, Diagnostic> {
    let (units, from) = (p.resolved.units, p.resolved.units_from);
    let (surface, _) = mesh_engine::surface::import_closed_at(&p.stl, p.map.resolution(), None)?;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in surface.vertices() {
        for (k, x) in [v.x, v.y, v.z].into_iter().enumerate() {
            lo[k] = lo[k].min(x);
            hi[k] = hi[k].max(x);
        }
    }
    let size = [0, 1, 2].map(|k| (hi[k] - lo[k]) * units.metres());
    let mut json = json!({
        "geometry": units.name(),
        "from": from,
        "mesh": "m",
        "size": size,
    });
    if units != Units::Metres || from != "the file" {
        json["note"] = json!(format!(
            "The numbers of the geometry and the lengths of the settings are taken as {} ({from}), so the part is {:.4} x {:.4} x {:.4} m; the mesh for FoehnCraft is in metres. If that is not its size, name the unit: kofl mesh ... --units mm, cm, m or in (units in the settings).",
            units.name(),
            size[0],
            size[1],
            size[2]
        ));
    }
    Ok(json)
}

/// What a build made: the mesher's report, which mesher made the mesh
/// and, when auto meshed the domain polyhedral, why; with auto, the plan
/// (a row per region) and the mesher of every region for settings.json.
struct Built {
    report: Value,
    mesher: Value,
    plan: Option<Plan>,
}

/// The plan of an auto build.
struct Plan {
    rows: Vec<Value>,
    svg: String,
    /// `plan.vtu`, with the ParaView files.
    vtu: Option<Vec<u8>>,
    regions: BTreeMap<usize, RegionMesher>,
}

impl Plan {
    fn of(
        f: &fill::Filled,
        geometry: &str,
        note: &str,
        paraview: bool,
    ) -> Result<Self, Diagnostic> {
        let rows = fill::plan(&f.report);
        let regions = rows
            .iter()
            .filter_map(|r| {
                let id = r["region"].as_u64()? as usize;
                let m = if r["mesher"] == "sweep" {
                    RegionMesher::Sweep
                } else {
                    RegionMesher::Polyhedral
                };
                Some((id, m))
            })
            .collect();
        let svg = fill::plan_picture(
            &f.view,
            &rows,
            &format!("Plan of {geometry}: hexahedra (blue) and polyhedra (orange)"),
            note,
        );
        let vtu = if paraview {
            Some(fill::plan_vtu(&f.view, &rows)?)
        } else {
            None
        };
        Ok(Self {
            rows,
            svg,
            vtu,
            regions,
        })
    }
}

/// The polyhedral mesh of the whole domain.
fn polyhedral(
    p: &Prepared,
    dir: &mesh_engine::MeshDirectory,
    name: &std::ffi::OsStr,
) -> Result<Value, Diagnostic> {
    Ok(duct::generate_with(
        &p.stl,
        &p.map,
        &p.resolved.partition,
        dir,
        name,
        p.resolved.handoff,
        p.resolved.extra,
    )?)
}

/// A sentence that names the groups of regions that touch nowhere
/// (`domains.groups` of the report), or `None` where all regions hang
/// together.
fn apart(report: &Value) -> Option<String> {
    let groups = report.pointer("/domains/groups")?.as_array()?;
    if groups.len() < 2 {
        return None;
    }
    let names: Vec<String> = (groups.iter())
        .map(|g| {
            let of: Vec<&str> = (g.as_array().into_iter().flatten())
                .filter_map(Value::as_str)
                .collect();
            format!("({})", of.join(", "))
        })
        .collect();
    Some(format!(
        "The mesh holds {} groups of regions that touch nowhere: {}. If two of them should touch, a part between them is left out or there is a gap between their bodies (kofl call domain.bodies lists the bodies and how they touch).",
        names.len(),
        names.join(", ")
    ))
}

/// The wall tolerance a build tightened (the scaffold of a polyhedral
/// mesh, or of the polyhedra behind the cuts of an auto mesh; of several
/// shells there, the tightest), if it did.
fn wall_tolerance(report: &Value) -> Option<&Value> {
    let surfaces = &report["remainder"]["surface"];
    let behind_cuts = match surfaces.as_array() {
        Some(all) => all.iter().collect(),
        None => vec![surfaces],
    };
    std::iter::once(&report["scaffold"]["build"]["wall_tolerance"])
        .chain(
            behind_cuts
                .into_iter()
                .map(|s| &s["scaffold"]["wall_tolerance"]),
        )
        .filter(|w| w["used"].is_f64())
        .min_by(|a, b| {
            a["used"]
                .as_f64()
                .partial_cmp(&b["used"].as_f64())
                .unwrap_or(std::cmp::Ordering::Equal)
        })
}

/// Whether the domain has an inlet and an outlet, which the flow potential
/// of the sweeps runs between.
fn flows(map: &PatchMap) -> bool {
    match map {
        PatchMap::Ports(_) => true,
        PatchMap::Map(m) => [PatchRole::Inlet, PatchRole::Outlet]
            .iter()
            .all(|r| m.patches.iter().any(|p| p.role == *r)),
    }
}

/// `auto`: the sweep fill with the polyhedra behind the cuts sized from
/// the settings; the whole domain polyhedral when the fill is not a whole
/// mesh, with the reason (maintainer, 2026-11-30).
fn auto(
    p: &Prepared,
    opts: fill::FillOptions,
    geometry: &str,
    dir: &mesh_engine::MeshDirectory,
    name: &std::ffi::OsStr,
) -> Result<Built, Diagnostic> {
    let filled = fill_regions(p, opts)?;
    let reason = match &filled {
        Ok(f) => fill::incomplete(f),
        Err(e) => Some(e.clone()),
    };
    match (filled, reason) {
        (Ok(f), None) => {
            let mesh = f
                .mesh
                .as_ref()
                .ok_or_else(|| Diagnostic::new("generation_failed", "no mesh"))?;
            fill::write(
                mesh,
                &f.report,
                p.resolved.handoff,
                p.resolved.extra,
                dir,
                name,
            )?;
            let sweeps = f.report["sweeps"].as_array().map_or(0, Vec::len);
            let hexahedra: u64 = f.report["sweeps"]
                .as_array()
                .map_or(0, |a| a.iter().filter_map(|s| s["cells"].as_u64()).sum());
            let polyhedra = f.report["remainder"]["cells"].as_u64().unwrap_or(0);
            let plan = Plan::of(&f, geometry, "", p.resolved.extra.paraview)?;
            Ok(Built {
                mesher: json!({
                    "default": "auto",
                    "made": if polyhedra > 0 { "hexahedra in the sweeps, polyhedra in the rest, joined at the cuts" } else { "hexahedra from port to port" },
                    "sweeps": sweeps,
                    "hexahedra": hexahedra,
                    "polyhedra": polyhedra,
                }),
                report: f.report,
                plan: Some(plan),
            })
        }
        (filled, reason) => {
            let reason = reason.unwrap_or_default();
            let note = format!("The whole domain was meshed polyhedral: {reason}");
            let plan = filled
                .ok()
                .map(|f| Plan::of(&f, geometry, &note, p.resolved.extra.paraview))
                .transpose()?;
            let report = polyhedral(p, dir, name)?;
            Ok(Built {
                mesher: json!({
                    "default": "auto",
                    "made": "polyhedral everywhere",
                    "why": reason,
                }),
                report,
                plan,
            })
        }
    }
}

/// The sweep fill of `auto` with the settings' sizes and region choice;
/// `Err` holds why the domain cannot be filled (a wrong `mesher.regions`
/// is refused instead: it is the engineer's to fix).
fn fill_regions(
    p: &Prepared,
    opts: fill::FillOptions,
) -> Result<Result<fill::Filled, String>, Diagnostic> {
    let map =
        serde_json::to_value(&p.map).map_err(|e| Diagnostic::new("serialization_failed", e))?;
    let filled = if flows(&p.map) {
        match fill::fill_with(
            &p.stl,
            &map,
            opts,
            p.resolved.partition.volume_scaffold.as_ref(),
            &p.resolved.regions,
        ) {
            // a wrong mesher.regions is the engineer's to fix, not a reason
            // to mesh polyhedral
            Err(e) if e.code == ErrorCode::InvalidArguments => return Err(e.into()),
            other => other.map_err(|e| e.message),
        }
    } else {
        Err("a sweep follows the flow from an inlet to an outlet, and this domain has no inlet or no outlet".into())
    };
    Ok(filled)
}

/// Write a small file into the bundle directory `output`.
pub(crate) fn write_into(
    ctx: &Context,
    output: &str,
    file: &str,
    bytes: &[u8],
) -> Result<Value, Diagnostic> {
    let path = format!("{}/{file}", output.trim_end_matches('/'));
    let (bundle, name) = ctx.target(&path)?;
    bundle
        .write_new(&name, bytes)
        .map_err(|e| Diagnostic::io(e).with_path(&path))?;
    Ok(json!({ "path": path, "blake3": mesh_engine::file_digest(bytes) }))
}

pub(crate) fn pretty(v: &impl Serialize) -> Result<Vec<u8>, Diagnostic> {
    let mut bytes =
        serde_json::to_vec_pretty(v).map_err(|e| Diagnostic::new("serialization_failed", e))?;
    bytes.push(b'\n');
    Ok(bytes)
}

/// `--plan`: the regions of auto and the mesher each gets, no mesh. The
/// remainder is not meshed (the join is checked when meshing).
fn plan_only(
    p: &Prepared,
    opts: fill::FillOptions,
    geometry: &str,
) -> Result<(Value, Option<Plan>), Diagnostic> {
    let preview = fill::FillOptions {
        join: false,
        ..opts
    };
    Ok(match fill_regions(p, preview)? {
        Ok(f) => {
            let plan = Plan::of(
                &f,
                geometry,
                "To change it, edit mesher.regions in settings.json (a pipe region sweep or polyhedral) and run kofl mesh with --settings.",
                p.resolved.extra.paraview,
            )?;
            (
                json!({"default": "auto", "made": "plan only, no mesh"}),
                Some(plan),
            )
        }
        Err(why) => (
            json!({"default": "auto", "made": "plan only, no mesh", "why": format!("auto would mesh the whole domain polyhedral: {why}")}),
            None,
        ),
    })
}

/// Whether a surface is to get a proposed blocking: `--mesher block`, or
/// `mesher.default: block` in the settings when no mesher is named. The
/// proposal comes with `plan`; without it the call is refused with the
/// steps, and `confirm` belongs to the proposal, not the surface.
pub(crate) fn proposes(i: &BuildInput, ctx: &Context) -> Result<bool, Diagnostic> {
    if i.confirm == Some(true) {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "--confirm confirms a proposed blocking, so it goes with the proposal: kofl mesh PLAN_DIR/blocks.json MESH_DIR --confirm (kofl mesh {} PLAN_DIR --mesher block --plan writes the proposal)",
                i.geometry
            ),
        ));
    }
    let block = match i.mesher {
        Some(m) => m == MesherKind::Block,
        None => match &i.settings {
            Some(path) => {
                json_file::<MeshSettings>(ctx, path)?.mesher.default == Some(MesherKind::Block)
            }
            None => false,
        },
    };
    if block && i.plan != Some(true) {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "--mesher block on a surface proposes the blocking first, for you to look at: run kofl mesh {} {} --mesher block --plan, open {}/blocks.svg, then confirm and grid it with kofl mesh {}/blocks.json MESH_DIR --confirm",
                i.geometry,
                i.output,
                i.output.trim_end_matches('/'),
                i.output.trim_end_matches('/')
            ),
        ));
    }
    Ok(block)
}

/// A failed mesh of a surface that crosses itself says so, with the
/// repair: that is the likely reason.
fn crossed(e: Diagnostic, p: &Prepared, geometry: &str) -> Diagnostic {
    // layers asked for that the part has no room for
    if e.name == "invalid_arguments" {
        return e.with_fix(SETTINGS_FIX);
    }
    match mesh_engine::heal::crossings(&p.stl) {
        Some(where_) => {
            let message = format!(
                "{}. One reason can be that {where_}: kofl heal {geometry} NEW.vtkhdf --all cuts it there",
                e.message.trim_end_matches('.')
            );
            Diagnostic { message, ..e }
        }
        None => e,
    }
}

pub(crate) fn build(input: Value, ctx: &Context) -> Run {
    let i: BuildInput = decode(input)?;
    // looked at first: a mesh takes minutes, and an output that is there
    // already would refuse it at the end
    match crate::output::plan(&i, ctx)? {
        None => build_into(i, ctx),
        Some(replace) => replace.run(i, ctx, build_into),
    }
}

/// The build into a directory that is not there yet.
fn build_into(i: BuildInput, ctx: &Context) -> Run {
    // a 2D part: a section file, or a part that is one thin section
    if let Some(p) = crate::section::prepare(&i, ctx)? {
        return crate::section::run(&i, p, ctx);
    }
    if is_topology(&i.geometry) {
        return build_block(&i, ctx);
    }
    if is_surface(&i.geometry) && proposes(&i, ctx)? {
        return crate::propose::plan(&i, ctx);
    }
    let p = prepare(&i, ctx)?;
    let only_plan = i.plan == Some(true);
    let (dir, name) = ctx.target(&i.output)?;
    let built = match p.resolved.fill {
        Some(opts) if only_plan => {
            let (mesher, plan) = plan_only(&p, opts, &i.geometry)?;
            dir.bundle(&name)
                .map_err(|e| Diagnostic::io(e).with_path(&i.output))?
                .finish();
            Built {
                report: Value::Null,
                mesher,
                plan,
            }
        }
        Some(opts) => {
            auto(&p, opts, &i.geometry, &dir, &name).map_err(|e| crossed(e, &p, &i.geometry))?
        }
        None => Built {
            report: polyhedral(&p, &dir, &name).map_err(|e| crossed(e, &p, &i.geometry))?,
            mesher: json!({"default": "polyhedral", "made": "polyhedral everywhere"}),
            plan: None,
        },
    };
    let mut settings = p.resolved.settings.clone();
    let mut size_basis = p.resolved.size_basis.clone();
    // a wall remeshed with a tighter tolerance: settings.json keeps the
    // tolerance used, so building with it gives the same mesh
    // (of an assembly, where only the faces of single zones and patches
    // were tightened: their tolerances by name)
    if let Some(w) = wall_tolerance(&built.report) {
        match serde_json::from_value(w["finer"].clone()) {
            Ok(Some(finer)) => settings.advanced.tolerance_of = Some(finer),
            _ => settings.advanced.tolerance = w["used"].as_f64(),
        }
        size_basis["wall_tolerance"] = w.clone();
    }
    let mut files = Vec::new();
    if let Some(plan) = &built.plan {
        settings.mesher.regions = plan.regions.clone();
        files.push(write_into(ctx, &i.output, "plan.svg", plan.svg.as_bytes())?);
        if let Some(vtu) = &plan.vtu {
            files.push(write_into(ctx, &i.output, "plan.vtu", vtu)?);
        }
        let doc = json!({
            "format": "koflcraft.mesh-plan",
            "format_version": 1,
            "geometry": i.geometry,
            "mesher": built.mesher,
            "regions": plan.rows,
        });
        files.push(write_into(ctx, &i.output, "plan.json", &pretty(&doc)?)?);
    }
    let bytes = pretty(&settings)?;
    let settings_file = write_into(ctx, &i.output, "settings.json", &bytes)?;
    let out = i.output.trim_end_matches('/');
    let next = if only_plan {
        format!(
            "Open {out}/plan.svg: blue regions get hexahedra, orange ones polyhedra. To change a region, edit mesher.regions in {out}/settings.json; then run kofl mesh {} NEW_OUTPUT_DIR --settings {out}/settings.json.",
            i.geometry
        )
    } else {
        format!(
            "Open {out}/{} in MurmelCraft or hand it to FoehnCraft. To change the mesh, edit {out}/settings.json and run kofl mesh again with --settings; output.paraview and output.gmsh (or --paraview, --gmsh) add the viewer files.",
            p.resolved.handoff.file_name()
        )
    };
    // regions in groups that touch nowhere are named, so that a gap
    // between two bodies that was not meant shows
    let next = match apart(&built.report) {
        Some(note) => format!("{note} {next}"),
        None => next,
    };
    let mut result = json!({
        "schema_version": mesh_engine::SCHEMA_VERSION,
        "output": i.output,
        "mesher": built.mesher,
        "patches": p.patches_from,
        "size_basis": size_basis,
        "units": units_json(&p)?,
        "settings": settings_file,
        "report": built.report,
        "next": next,
    });
    if !p.resolved.notes.is_empty() {
        result["notes"] = json!(p.resolved.notes);
    }
    if let Some(where_) = mesh_engine::heal::crossings(&p.stl) {
        result["surface_note"] = json!(format!(
            "{where_}. The mesh was made and passed its checks; kofl heal {} lists the places, and with NEW.vtkhdf --all cuts them.",
            i.geometry
        ));
    }
    // a surface that had to be healed: what was done, and the surface that
    // was meshed beside its mesh
    if let Some(repairs) = p.healed {
        result["healed"] = json!({
            "repairs": repairs,
            "surface": write_into(ctx, &i.output, "healed.vtkhdf", &p.stl)?,
            "note": format!("{} was not one closed shell; the safe repairs made it one and the mesh is of healed.vtkhdf. The file itself is as it was.", i.geometry),
        });
    }
    if let Some(plan) = built.plan {
        result["plan"] = json!({ "regions": plan.rows, "files": files });
    }
    Ok(result)
}
