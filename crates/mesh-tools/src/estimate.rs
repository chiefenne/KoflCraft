//! `mesh.estimate` and `--check` (AG-15): what a build would make, before
//! it runs. The cell count is exact where it can be: the box from its
//! sites, a block topology from its counts, a polyhedral mesh from the
//! surface and the scaffold without building the volume mesh. The
//! exceptions are labelled in `cells_basis`: a polyhedral mesh splits or
//! adds a few cells at reentrant wall edges, which only the built wall
//! layers decide, the wall columns under a Voronoi core follow the built
//! core, and `auto` counts the polyhedral mesh of the whole domain. Memory and
//! output bytes are rough per-cell figures, labelled as such.

use mesh_engine::duct;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::diag::Diagnostic;
use crate::mesh::{GenerateInput, decode};
use crate::{Action, Context, FORMAT_VERSION, find};

pub const ESTIMATE_FORMAT: &str = "koflcraft.estimate";

/// Bytes per cell, measured on the fixtures on 2026-11-22 and rounded up:
/// written files 0.3 to 1.9 kB per cell (box artifacts are the largest),
/// working memory a few kB per cell.
const OUTPUT_BYTES_PER_CELL: u64 = 2_048;
const MEMORY_BYTES_PER_CELL: u64 = 4_096;

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct EstimateInput {
    /// The id of a build tool.
    pub tool: String,
    /// That tool's input.
    pub input: Value,
}

/// `cells_basis` of a count that is exact.
const EXACT: &str = "exact";
/// `cells_basis` of a polyhedral mesh.
const SPLIT_BASIS: &str = "exact before cells are split at reentrant wall edges or where they \
    break the solver rules, which needs the built layers (median dual: 38 on the elbow at the \
    default level)";

/// `cells_basis` of `kofl mesh --mesher auto`.
const AUTO_BASIS: &str = "the polyhedral mesh of the whole domain, which auto builds when no sweep \
    fits; where the pipes are swept the count differs either way (coarse: elbow 5,281 polyhedral, \
    19,200 swept; Manifold 59,580 polyhedral, 37,094 swept and polyhedral)";

/// `cells_basis` of a proposed blocking (`--mesher block --plan`).
const PROPOSAL_BASIS: &str = "a proposed blocking writes its plan folder (topology, picture, \
    report) and no mesh; the cells of its grid are estimated from the proposal \
    (kofl --check mesh PLAN_DIR/blocks.json MESH_DIR --confirm)";

/// `cells_basis` of the proposed blocks of a 2D part (`--cells quads
/// --plan`).
const PLAN_2D_BASIS: &str = "the plan of a 2D part writes the proposal of its blocks \
    (blocks.svg, blocks.json, section.json, settings.json) and no mesh; the answer gives the \
    cells the mesh would have (would_mesh), and the same call without plan estimates them";

/// `cells_basis` of a Voronoi core with wall columns.
const COLUMN_BASIS: &str = "approximate: the wall-layer columns follow the built Voronoi core, \
    counted as two cells per wall triangle and layer (built: 0.76 on the elbow fixture, 2.08 on \
    Manifold); cells are also added at reentrant wall edges";

/// `cells_basis` of a motion bundle built from an STL (`case` `stl`).
const PLAN_BASIS: &str = "the cells of one mesh of the STL at its rest angle, as kofl mesh \
    estimates it; the plan decides how many meshes the bundle holds (flat valve chamber: 7 to 9 \
    meshes per valve cycle) and the moved STL meshes to a few hundred cells more or fewer";

/// The cell count of one build call and its basis.
pub(crate) fn cells(
    id: &str,
    input: Value,
    ctx: &Context,
) -> Result<(usize, &'static str), Diagnostic> {
    let tool = find(id).ok_or_else(|| Diagnostic::new("unknown_tool", format!("no tool {id}")))?;
    if tool.action != Action::StartBuild {
        return Err(Diagnostic::new(
            "invalid_arguments",
            format!(
                "{} is not a build tool; only start-build tools have an estimate",
                tool.id
            ),
        ));
    }
    let mut basis = EXACT;
    let n = match tool.id {
        "mesh.generate" => decode::<GenerateInput>(input)?.config.sites.len(),
        "mesh.build" => {
            let i: crate::build::BuildInput = decode(input)?;
            if let Some(p) = crate::section::prepare(&i, ctx)? {
                if p.plan_only {
                    // the proposal of the blocks: no mesh
                    return Ok((0, PLAN_2D_BASIS));
                }
                return Ok((crate::section::cells(&p)?, EXACT));
            }
            if crate::build::is_topology(&i.geometry) {
                let p = crate::build::prepare_block(&i, ctx)?;
                return Ok((crate::build::block_cells(&i, &p.file)?, EXACT));
            }
            if crate::build::is_surface(&i.geometry) && crate::build::proposes(&i, ctx)? {
                // a proposed blocking: checked as the call checks it, no mesh
                crate::propose::prepare_build(&i, ctx)?;
                return Ok((0, PROPOSAL_BASIS));
            }
            let p = crate::build::prepare(&i, ctx)?;
            basis = if p.resolved.fill.is_some() {
                AUTO_BASIS
            } else if p.resolved.partition.wall_columns() {
                COLUMN_BASIS
            } else {
                SPLIT_BASIS
            };
            duct::cell_count(&p.stl, &p.map, &p.resolved.partition)?
        }
        "motion.build" => {
            if input["config"]["case"] == "stl" {
                basis = PLAN_BASIS;
            }
            crate::motion::cells(input, ctx)?
        }
        "motion.transfer" => crate::motion::transfer_cells(input, ctx)?,
        "journal.replay" => {
            let (n, b) = replay_cells(input, ctx)?;
            basis = b;
            n
        }
        other => {
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!("no estimate for {other}"),
            ));
        }
    };
    Ok((n, basis))
}

/// The cells of every build call a journal would replay.
fn replay_cells(input: Value, ctx: &Context) -> Result<(usize, &'static str), Diagnostic> {
    let i: crate::ReplayInput = decode(input)?;
    let rows = crate::journal::calls(ctx, &i.script)?;
    let mut total = 0usize;
    let mut basis = EXACT;
    for row in rows {
        if crate::journal::skipped(&row) {
            continue;
        }
        if find(&row.tool).is_some_and(|t| t.action == Action::StartBuild) {
            let (n, b) = cells(&row.tool, row.input, ctx)?;
            total = total.saturating_add(n);
            if b != EXACT {
                basis = b;
            }
        }
    }
    Ok((total, basis))
}

/// `mesh.estimate`.
pub(crate) fn estimate(input: Value, ctx: &Context) -> Result<Value, Diagnostic> {
    let i: EstimateInput = decode(input)?;
    let tool = find(&i.tool)
        .ok_or_else(|| Diagnostic::new("unknown_tool", format!("no tool {}", i.tool)))?;
    let files = tool.effects(&i.input);
    let (n, basis) = cells(tool.id, i.input, ctx)?;
    let n64 = n as u64;
    Ok(json!({
        "format": ESTIMATE_FORMAT,
        "format_version": FORMAT_VERSION,
        "tool": tool.id,
        "cells": n,
        "cells_basis": basis,
        "memory_bytes": n64.saturating_mul(MEMORY_BYTES_PER_CELL),
        "output_bytes": n64.saturating_mul(OUTPUT_BYTES_PER_CELL),
        "bytes_basis": "rough: per-cell figures measured on the fixtures",
        "files": files,
    }))
}
