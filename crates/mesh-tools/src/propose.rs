//! `block.propose` and `block.confirm` (B4; BS-22, BS-30): the proposed
//! blocking of a surface and the engineer's confirm.
//!
//! `block.propose` (and `kofl mesh PART DIR --mesher block --plan`, which
//! runs the same code through `mesh.build`) writes a plan folder: the
//! topology `blocks.json` with the state "proposal, not confirmed", the
//! picture `blocks.svg` (the block edges on the part), the report
//! `proposal.json`, a copy of the surface under its own name with
//! `patches.json` (the topology's wall surface reads both from its own
//! folder), and `settings.json` with every choice written out. Nothing is
//! meshed. `kofl mesh DIR/blocks.json MESH_DIR` refuses the proposal until
//! it is confirmed: with `--confirm` on that command, or with
//! `block.confirm`, which writes a confirmed copy beside it.

use std::collections::BTreeMap;
use std::path::Path;

use mesh_engine::Units;
use mesh_engine::block_propose::{self, Proposed};
use mesh_engine::settings::{
    self, AxisSettings, Level, MeshSettings, MesherKind, ProposalResolved,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::build::{self, BuildInput};
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode, json_file};

const TOPOLOGY_FILE: &str = "blocks.json";
const PICTURE_FILE: &str = "blocks.svg";
const REPORT_FILE: &str = "proposal.json";
const PATCH_MAP_FILE: &str = "patches.json";
const SETTINGS_FILE: &str = "settings.json";

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ProposeInput {
    /// A closed STL or a MurmelCraft surface file (`.vtkhdf`).
    pub surface: String,
    /// The new plan folder.
    pub output: String,
    /// The patch map; default as `mesh.build` finds it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    /// A settings file (`koflcraft.mesh-settings`); default: all automatic.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub settings: Option<String>,
    /// Overrides `size.level`: 16, 24 or 32 cells around a section.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub level: Option<Level>,
    /// Overrides `units` of the settings: the unit of the surface, which
    /// the topology says.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub units: Option<Units>,
    /// Sets the layout of regions over `mesher.layouts` of the settings:
    /// region number, one of its `alternatives` (BS-30: one call switches
    /// a region to another layout).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub layouts: BTreeMap<usize, String>,
    /// Sets `mesher.axis` of the settings: the axis of a half model or a
    /// whole part of revolution, named by hand.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis: Option<AxisSettings>,
}

/// What a proposal runs on.
pub(crate) struct Prepared {
    stl: Vec<u8>,
    map: Value,
    patches_from: String,
    resolved: ProposalResolved,
    /// The file name of the surface, as the plan folder keeps it.
    surface_file: String,
}

/// Read and check the input of a proposal: the surface, its patch map and
/// the settings.
pub(crate) fn prepare(ctx: &Context, i: &ProposeInput) -> Result<Prepared, Diagnostic> {
    let surface = i.surface.as_str();
    if !(build::has_extension(surface, "stl") || build::has_extension(surface, "vtkhdf")) {
        let why = if build::is_surface(surface) {
            "a STEP file is not proposed yet: export its surface as STL first"
        } else {
            "a blocking is proposed for a closed STL or a MurmelCraft surface file (.vtkhdf)"
        };
        return Err(
            Diagnostic::new("invalid_arguments", format!("{surface}: {why}")).with_path(surface),
        );
    }
    let surface_file = Path::new(surface)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    if [
        TOPOLOGY_FILE,
        PICTURE_FILE,
        REPORT_FILE,
        PATCH_MAP_FILE,
        SETTINGS_FILE,
    ]
    .contains(&surface_file.as_str())
        || surface_file.is_empty()
    {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "{surface}: the plan folder needs this file name for itself; rename the surface"
            ),
        )
        .with_path(surface));
    }
    let stl = crate::flow::read_geometry(ctx, surface, None)?;
    let mut s: MeshSettings = match i.settings.as_deref() {
        Some(path) => json_file(ctx, path)?,
        None => MeshSettings::default(),
    };
    let (patches_from, map) =
        build::find_map(ctx, surface, i.patches.as_deref(), &stl, true, s.resolution)?;
    let map = serde_json::to_value(&map).map_err(|e| Diagnostic::new("serialization_failed", e))?;
    if i.level.is_some() {
        s.size.level = i.level;
    }
    if i.units.is_some() {
        s.units = i.units;
    }
    s.mesher.default = Some(MesherKind::Block);
    s.mesher
        .layouts
        .extend(i.layouts.iter().map(|(r, l)| (*r, l.clone())));
    if i.axis.is_some() {
        s.mesher.axis = i.axis;
    }
    let (units, _) = settings::units_of(&stl, &s)?;
    let mut resolved = settings::resolve_proposal(&s, units)?;
    resolved.options.surface_file = surface_file.clone();
    resolved.options.patch_map_file = PATCH_MAP_FILE.into();
    resolved.options.picture_file = PICTURE_FILE.into();
    resolved.options.report_file = REPORT_FILE.into();
    Ok(Prepared {
        stl,
        map,
        patches_from,
        resolved,
        surface_file,
    })
}

/// A written plan folder.
struct Planned {
    report: Value,
    files: Vec<Value>,
    settings_file: Value,
    patches_from: String,
    next: String,
    /// A line on what was made, and why it is not a whole blocking.
    made: &'static str,
    why: Option<String>,
}

/// The layouts the proposal kept, by region: what `mesher.layouts` of the
/// written settings holds, so a rerun with them proposes the same blocks.
fn kept_layouts(report: &Value) -> BTreeMap<usize, String> {
    report["regions"]
        .as_array()
        .map(|rows| {
            rows.iter()
                .filter_map(|r| {
                    Some((
                        r["region"].as_u64()? as usize,
                        r["layout"].as_str()?.to_string(),
                    ))
                })
                .collect()
        })
        .unwrap_or_default()
}

/// Propose the blocking and write the plan folder `output`.
fn write_plan(
    ctx: &Context,
    surface: &str,
    output: &str,
    p: Prepared,
) -> Result<Planned, Diagnostic> {
    let (dir, name) = ctx.target(output)?;
    let mut proposed: Proposed =
        block_propose::propose(&p.stl, &p.map, &p.resolved.options, &p.resolved.layouts)?;
    // the blocks have the numbers of the surface; metres need no word
    if let Some(topology) = proposed.topology.as_mut()
        && p.resolved.units != Units::Metres
    {
        topology.units = Some(p.resolved.units);
        topology.settle_version();
    }
    let mut report = proposed.report.clone();
    let topology = &proposed.topology;
    let out = output.trim_end_matches('/');
    let blocked = report["blocked"]["regions"].as_u64().unwrap_or(0);
    let of = report["blocked"]["of_regions"].as_u64().unwrap_or(0);
    let complete = report["complete"] == true;
    let share = 100.0 * report["blocked"]["volume_share"].as_f64().unwrap_or(0.0);
    let (made, why, note, next) = if complete {
        (
            "proposed blocking, no mesh",
            None,
            format!(
                "A proposal, not confirmed yet. If it is right: kofl mesh {out}/{TOPOLOGY_FILE} NEW_MESH_DIR --confirm"
            ),
            format!(
                "Open {out}/{PICTURE_FILE}: the block edges on the part, a line per region with its layout and quality ({out}/{REPORT_FILE} has every number). To try another layout of a region, set mesher.layouts in {out}/{SETTINGS_FILE} (region number: one of its alternatives) and run kofl mesh {surface} NEW_PLAN_DIR --mesher block --plan --settings {out}/{SETTINGS_FILE}. When the blocking is right, confirm and grid it: kofl mesh {out}/{TOPOLOGY_FILE} NEW_MESH_DIR --confirm. An assistant asks you before it confirms."
            ),
        )
    } else if topology.is_some() {
        let why = format!(
            "{blocked} of {of} regions are blocked ({share:.0} % of the volume); the others have no block route yet, each with its reason in the report"
        );
        (
            "proposed blocking of a part of the domain, no mesh",
            Some(why.clone()),
            format!(
                "Not a whole blocking: {why}. For a whole mesh: kofl mesh {surface} NEW_DIR --mesher auto"
            ),
            format!(
                "Open {out}/{PICTURE_FILE}: blue regions are blocked, orange ones are not, each with its reason ({out}/{REPORT_FILE} has every number). {why}, so this proposal cannot be gridded as a whole mesh. For a mesh of the whole part run kofl mesh {surface} NEW_DIR --mesher auto (hexahedra in the pipes, polyhedra in the rest)."
            ),
        )
    } else {
        let why =
            format!("none of the {of} regions could be blocked; each has its reason in the report");
        (
            "no blocking: no region could be blocked",
            Some(why.clone()),
            format!("No blocking: {why}. For a mesh: kofl mesh {surface} NEW_DIR --mesher auto"),
            format!(
                "Open {out}/{PICTURE_FILE} and {out}/{REPORT_FILE}: {why}. For a mesh of the part run kofl mesh {surface} NEW_DIR --mesher auto (hexahedra where a sweep fits, polyhedra in the rest)."
            ),
        )
    };
    let svg = block_propose::picture(
        &proposed,
        &format!(
            "Proposed blocks of {surface}: blocked (blue), flagged (yellow), not blocked (orange)"
        ),
        &[note],
    );
    dir.bundle(&name)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(output))?
        .finish();
    let mut files = Vec::new();
    let mut names = json!({
        "picture": PICTURE_FILE,
        "report": REPORT_FILE,
        "settings": SETTINGS_FILE,
    });
    if let Some(topology) = &proposed.topology {
        files.push(build::write_into(
            ctx,
            output,
            TOPOLOGY_FILE,
            &build::pretty(topology)?,
        )?);
        files.push(build::write_into(ctx, output, &p.surface_file, &p.stl)?);
        files.push(build::write_into(
            ctx,
            output,
            PATCH_MAP_FILE,
            &build::pretty(&proposed.patch_map)?,
        )?);
        names["topology"] = json!(TOPOLOGY_FILE);
        names["surface"] = json!(p.surface_file);
        names["patch_map"] = json!(PATCH_MAP_FILE);
    }
    files.push(build::write_into(
        ctx,
        output,
        PICTURE_FILE,
        svg.as_bytes(),
    )?);
    report["surface"] = json!(surface);
    report["patches"] = json!(p.patches_from);
    report["confirmed"] = json!(false);
    report["plan_files"] = names;
    files.push(build::write_into(
        ctx,
        output,
        REPORT_FILE,
        &build::pretty(&report)?,
    )?);
    let mut written = p.resolved.settings.clone();
    written.mesher.layouts = kept_layouts(&report);
    let settings_file = build::write_into(ctx, output, SETTINGS_FILE, &build::pretty(&written)?)?;
    Ok(Planned {
        report,
        files,
        settings_file,
        patches_from: p.patches_from,
        next,
        made,
        why,
    })
}

/// `block.propose`.
pub(crate) fn propose(input: Value, ctx: &Context) -> Run {
    let i: ProposeInput = decode(input)?;
    let p = prepare(ctx, &i)?;
    let planned = write_plan(ctx, &i.surface, &i.output, p)?;
    let mut result = planned.report;
    files_last(&mut result, &i.output, planned.files, planned.settings_file);
    result["made"] = json!(planned.made);
    if let Some(why) = planned.why {
        result["why"] = json!(why);
    }
    result["next"] = json!(planned.next);
    Ok(result)
}

fn files_last(result: &mut Value, output: &str, mut files: Vec<Value>, settings: Value) {
    files.push(settings);
    result["output"] = json!(output);
    result["files"] = json!(files);
}

/// The flags of `kofl mesh` that belong to a mesh and not to a proposal,
/// refused with where they go.
fn only_proposal(i: &BuildInput) -> Result<(), Diagnostic> {
    let grid = "it belongs to the grid: pass it when gridding the confirmed proposal (kofl mesh PLAN_DIR/blocks.json MESH_DIR --confirm)";
    let size = "the proposal takes its cell size from --level (16, 24 or 32 cells around a section) or mesher.sweep.cells_around in the settings";
    for (flag, given, why) in [
        ("--min-size", i.min_size.is_some(), size),
        ("--max-size", i.max_size.is_some(), size),
        ("--handoff", i.handoff.is_some(), grid),
        ("--paraview", i.paraview.is_some(), grid),
        ("--gmsh", i.gmsh.is_some(), grid),
    ] {
        if given {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!(
                    "{flag} does not apply to a proposed blocking (--mesher block --plan): {why}"
                ),
            ));
        }
    }
    Ok(())
}

/// The input of a proposal that came through `mesh.build`.
pub(crate) fn prepare_build(i: &BuildInput, ctx: &Context) -> Result<Prepared, Diagnostic> {
    only_proposal(i)?;
    prepare(
        ctx,
        &ProposeInput {
            surface: i.geometry.clone(),
            output: i.output.clone(),
            patches: i.patches.clone(),
            settings: i.settings.clone(),
            level: i.level,
            units: i.units,
            layouts: BTreeMap::new(),
            axis: None,
        },
    )
}

/// `kofl mesh PART DIR --mesher block --plan` (`mesh.build`): the proposal
/// in the shape of a build result.
pub(crate) fn plan(i: &BuildInput, ctx: &Context) -> Run {
    let p = prepare_build(i, ctx)?;
    let planned = write_plan(ctx, &i.geometry, &i.output, p)?;
    let mut mesher = json!({"default": "block", "made": planned.made});
    if let Some(why) = &planned.why {
        mesher["why"] = json!(why);
    }
    let cells_around = planned.report["settings"]["cells_around"].clone();
    Ok(json!({
        "schema_version": mesh_engine::SCHEMA_VERSION,
        "output": i.output,
        "mesher": mesher,
        "patches": planned.patches_from,
        "size_basis": {
            "from": "the first section of each pipe: its perimeter over the cells around it",
            "cells_around": cells_around,
        },
        "settings": planned.settings_file,
        "report": Value::Null,
        "next": planned.next,
        "plan": {
            "regions": planned.report["regions"],
            "files": planned.files,
            "complete": planned.report["complete"],
            "blocked": planned.report["blocked"],
            "gate": planned.report["gate"],
            "topology": planned.report["topology"],
            "confirmed": false,
        },
    }))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ConfirmInput {
    /// The proposal (`blocks.json` of a plan folder).
    pub topology: String,
    /// The confirmed topology, a new file in the same folder.
    pub output: String,
    /// Confirm a proposal that blocks only part of the domain.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub incomplete: Option<bool>,
}

/// `block.confirm`: the engineer's confirm of a proposal, written as a
/// confirmed copy that `kofl mesh` grids.
pub(crate) fn confirm(input: Value, ctx: &Context) -> Run {
    let i: ConfirmInput = decode(input)?;
    let file = crate::block::topology(ctx, &i.topology)?;
    let confirmed = block_propose::confirm(&file, i.incomplete == Some(true)).map_err(|e| {
        // a proposal that cannot be confirmed as it is, or no proposal
        let code = if file.proposal.as_ref().is_some_and(|s| !s.confirmed) {
            "blocking_not_confirmed"
        } else {
            "invalid_arguments"
        };
        Diagnostic::new(code, e.message).with_path(&i.topology)
    })?;
    crate::block::beside(&i.topology, &i.output, &confirmed)?;
    let mut result = crate::block::write_topology(ctx, &i.output, &confirmed)?;
    result["proposal"] = json!(confirmed.proposal);
    result["next"] = json!(format!(
        "The blocking is confirmed. Grid it: kofl mesh {} NEW_MESH_DIR",
        i.output
    ));
    Ok(result)
}
