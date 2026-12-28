//! The proposal of the blocks of a 2D mesh of quads (PL-22): the file
//! `blocks.json` (`koflcraft.section-blocks`) and its picture
//! `blocks.svg`.
//!
//! The blocks are those the mesher lays and keeps
//! (`mesh_algorithms::mesh2d::block_quads`): they are tried on the mesh
//! itself, so the proposal shows what `kofl mesh` makes with the same
//! settings, the places that get free quads included. The file lists the
//! corners, the edges between them with their cells and what lies across,
//! every block with its corners, its sides and its quality, the wall
//! layers and the places with free quads. Lengths are in the unit of the
//! section, x and y in its plane.

use mesh_algorithms::mesh2d::proposal::{Across, Proposal};
use mesh_algorithms::mesh2d::quads::{self, Part, Pattern};
use mesh_algorithms::mesh2d::{Mesh2, quality};
use serde_json::{Value, json};

use super::Section;

pub const BLOCKS_FORMAT: &str = "koflcraft.section-blocks";
pub const BLOCKS_FORMAT_VERSION: u32 = 1;
/// The name of the layout of the blocks along the centre lines.
pub const CENTRE_LINES: &str = "centre_lines";

/// The proposal of the blocks of a mesh: the file and the picture.
pub struct Proposed {
    pub file: Value,
    pub picture: String,
    /// The proposal in a few numbers, for the answer of a tool.
    pub summary: Value,
}

fn plural(count: usize, one: &str, many: &str) -> String {
    if count == 1 {
        format!("1 {one}")
    } else {
        format!("{count} {many}")
    }
}

/// The proposal of the blocks `made` reports for `mesh`, with the layers
/// as `report` (the report of the mesh) lists them; none when the mesh
/// has no blocks.
pub fn proposed(
    section: &Section,
    mesh: &Mesh2,
    made: &quads::Report,
    report: &Value,
) -> Option<Proposed> {
    let blocks = made.blocks.as_ref()?;
    let proposal = Proposal::of(mesh, made);
    let at = |node: usize| mesh.nodes[node];
    let corners: Vec<Value> = proposal
        .corners
        .iter()
        .map(|c| {
            json!({
                "at": at(c.node),
                "cells": c.cells,
                "on_boundary": c.on_boundary,
            })
        })
        .collect();
    let edges: Vec<Value> = proposal
        .edges
        .iter()
        .map(|e| {
            json!({
                "corners": e.corners,
                "cells": e.cells(),
                "across": match e.across {
                    Across::Block => "block",
                    Across::Layers => "wall layers",
                    Across::FreeQuads => "free quads",
                    Across::Boundary => "boundary",
                },
                "blocks": e.blocks,
                "points": e.nodes.iter().map(|&v| at(v)).collect::<Vec<_>>(),
            })
        })
        .collect();
    let flagged = blocks
        .laid
        .iter()
        .filter(|b| b.least < quality::GOOD)
        .count();
    let listed: Vec<Value> = blocks
        .laid
        .iter()
        .zip(proposal.block_corners.iter().zip(&proposal.block_edges))
        .map(|(block, (corners, edges))| {
            json!({
                "corners": corners,
                "sides": edges
                    .iter()
                    .map(|side| side.iter().map(|e| e.0).collect::<Vec<_>>())
                    .collect::<Vec<_>>(),
                "cells": block.cells,
                "pattern": match block.pattern {
                    Pattern::Along => "along",
                    Pattern::Across => "across",
                    Pattern::Patch => "along the lines of the cross field",
                },
                "part": match block.part {
                    Part::WallA | Part::WallB => "beside a wall",
                    Part::Kite => "kite",
                    Part::Patch => "patch",
                },
                "stretch": block.stretch,
                "least_scaled_jacobian": block.least,
                "grade": if block.least < quality::GOOD { "flagged" } else { "good" },
            })
        })
        .collect();
    let in_blocks: usize = blocks.laid.iter().map(|b| b.quads.len()).sum();
    let in_free: usize = made.regions.iter().map(|r| r.cells.len()).sum();
    let in_layers = mesh.cells.len() - in_blocks - in_free;
    // an empty sum of floats is -0.0
    let share = made.regions.iter().map(|r| r.share).sum::<f64>() + 0.0;
    let free: Vec<Value> = made
        .regions
        .iter()
        .enumerate()
        .map(|(k, r)| {
            json!({
                "number": k + 1,
                "why": r.why.message,
                "at": r.why.at,
                "also": r.also.iter().map(|w| json!({
                    "why": w.message,
                    "at": w.at,
                })).collect::<Vec<_>>(),
                "from": r.min,
                "to": r.max,
                "cells": r.cells.len(),
                "area": r.area,
                "share_of_area": r.share,
                "least_scaled_jacobian": r.least,
            })
        })
        .collect();
    let layers: Vec<Value> = report["section"]["boundaries"]
        .as_array()
        .map(|all| {
            all.iter()
                .filter(|b| !b["layers"].is_null())
                .map(|b| {
                    let mut ring = b["layers"].clone();
                    ring["boundary"] = b["name"].clone();
                    ring
                })
                .collect()
        })
        .unwrap_or_default();
    let least = report["quality"]["quad_scaled_jacobian"]["least"].clone();
    let irregular = json!({
        "total": made.irregular.total(),
        "three_cells": made.irregular.three,
        "five_cells": made.irregular.five,
        "other": made.irregular.other,
        "fewest_possible": made.least_irregular,
    });
    let summary = json!({
        "layout": CENTRE_LINES,
        "blocks": blocks.laid.len(),
        "flagged_blocks": flagged,
        "corners": corners.len(),
        "edges": edges.len(),
        "cells": mesh.cells.len(),
        "cells_in_blocks": in_blocks,
        "cells_in_wall_layers": in_layers,
        "cells_in_free_quads": in_free,
        "free_quads": {
            "places": made.regions.len(),
            "share_of_area": share,
        },
        "irregular_nodes": irregular,
        "least_scaled_jacobian": least,
    });
    let file = json!({
        "format": BLOCKS_FORMAT,
        "format_version": BLOCKS_FORMAT_VERSION,
        "state": "proposal",
        "units": section.units.name(),
        "source": section.source,
        "layout": CENTRE_LINES,
        "alternatives": [],
        "summary": summary,
        "corners": corners,
        "edges": edges,
        "blocks": listed,
        "wall_layers": layers,
        "free_quads": free,
    });

    // the lines below the picture
    let mut notes = vec![format!(
        "{} along the centre lines of the inside; {} cells in the section: {} in the blocks, {} in the wall layers{}.",
        plural(blocks.laid.len(), "block", "blocks"),
        mesh.cells.len(),
        in_blocks,
        in_layers,
        if in_free > 0 {
            format!(", {in_free} free quads")
        } else {
            String::new()
        }
    )];
    notes.push(format!(
        "At {} three or five cells meet; a mesh of quads of this section needs {} at least. Least scaled Jacobian: {}.",
        plural(made.irregular.total(), "inner node", "inner nodes"),
        made.least_irregular,
        least
            .as_f64()
            .map_or_else(|| "none".to_owned(), |x| format!("{x:.2}")),
    ));
    if flagged > 0 {
        notes.push(format!(
            "{} a cell with a scaled Jacobian between {} and {}.",
            if flagged == 1 {
                "1 block has".to_owned()
            } else {
                format!("{flagged} blocks have")
            },
            quality::KEPT,
            quality::GOOD
        ));
    }
    for (k, r) in made.regions.iter().enumerate() {
        notes.push(format!(
            "Place {}: free quads on {:.1} % of the area, {} cells: {}.",
            k + 1,
            100.0 * r.share,
            r.cells.len(),
            r.why
        ));
    }
    let names: Vec<String> = section.boundaries.iter().map(|b| b.name.clone()).collect();
    let picture =
        mesh_algorithms::mesh2d::proposal::svg(mesh, made, &proposal, &names, &notes, 1600.0);
    Some(Proposed {
        file,
        picture,
        summary,
    })
}
