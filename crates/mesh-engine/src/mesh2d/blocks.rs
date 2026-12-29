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
//!
//! The file can be given back (PL-23, [`read`]): it holds the section, and
//! under `start` where the corners, the edges and the nodes of the blocks
//! were laid before the mesh was smoothed, at twice the size of its cells
//! (`mesh_algorithms::mesh2d::given`).

use mesh_algorithms::mesh2d::given::{self, Given};
use mesh_algorithms::mesh2d::proposal::{Across, Proposal};
use mesh_algorithms::mesh2d::quads::{self, Part, Pattern};
use mesh_algorithms::mesh2d::{Mesh2, P2, quality};
use serde::Deserialize;
use serde_json::{Value, json};

use super::settings::BlockLayout;
use super::{Section, invalid};
use crate::EngineError;

pub const BLOCKS_FORMAT: &str = "koflcraft.section-blocks";
/// 2: the section, and where the blocks start from.
pub const BLOCKS_FORMAT_VERSION: u32 = 2;
/// How much better the worst cell of a layout must be (scaled Jacobian)
/// to decide between two layouts; within it the blocks are counted. The
/// margin of the layouts of `block.propose`.
pub const LAYOUT_MARGIN: f64 = crate::block_propose::LAYOUT_MARGIN;
/// The least difference of the area with free quads that decides between
/// two layouts, as a share of the section.
const FREE_MARGIN: f64 = 1e-3;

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
/// has no blocks. `size` is the size of the cells the blocks were laid
/// with, and `from` the blocks when they were given: what was asked for by
/// hand stays with them. With `numbered` the picture has the numbers of
/// the blocks and of their corners, and a ruler.
pub fn proposed(
    section: &Section,
    mesh: &Mesh2,
    made: &quads::Report,
    report: &Value,
    size: &dyn Fn(P2) -> f64,
    from: Option<&Given>,
    numbered: bool,
) -> Option<Proposed> {
    let blocks = made.blocks.as_ref()?;
    let proposal = Proposal::of(mesh, made);
    let mut start = Given::of(mesh, made, &proposal, size);
    if let Some(from) = from {
        for (block, laid) in start.blocks.iter_mut().zip(&blocks.laid) {
            block.by_hand = from.blocks[laid.stretch].by_hand;
        }
    }
    let at = |node: usize| mesh.nodes[node];
    let corners: Vec<Value> = proposal
        .corners
        .iter()
        .zip(&start.corners)
        .enumerate()
        .map(|(k, (c, start))| {
            json!({
                "number": k + 1,
                "held": start.held,
                "start": start.at,
                "on_wall": start.on_wall,
                "at": at(c.node),
                "cells": c.cells,
                "on_boundary": c.on_boundary,
            })
        })
        .collect();
    let edges: Vec<Value> = proposal
        .edges
        .iter()
        .zip(&start.edges)
        .map(|(e, start)| {
            json!({
                "start": start.points,
                "asked": start.asked,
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
        .zip(&start.blocks)
        .enumerate()
        .map(|(k, ((block, (corners, edges)), start))| {
            json!({
                "number": k + 1,
                "by_hand": start.by_hand,
                "start": start.rows,
                "corners": corners,
                "sides": edges
                    .iter()
                    .map(|side| side.iter().map(|e| e.0).collect::<Vec<_>>())
                    .collect::<Vec<_>>(),
                "cells": block.cells,
                "pattern": pattern_name(block.pattern),
                "part": part_name(block.part),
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
    let quality_of_quads = &report["quality"]["quad_scaled_jacobian"];
    let least = quality_of_quads["least"].clone();
    let count = |key: &str| quality_of_quads[key].as_u64().unwrap_or(0);
    let layout = super::build::layout_of(made)?;
    let irregular = json!({
        "total": made.irregular.total(),
        "three_cells": made.irregular.three,
        "five_cells": made.irregular.five,
        "other": made.irregular.other,
        "fewest_possible": made.least_irregular,
    });
    let summary = json!({
        "layout": layout.name(),
        "blocks": blocks.laid.len(),
        "flagged_blocks": flagged,
        "flagged_cells": count("flagged") + count("poor"),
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
        "state": if from.is_some() { "changed" } else { "proposal" },
        "units": section.units.name(),
        "source": section.source,
        "section": section,
        "layout": layout.name(),
        "better": null,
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
        "{} {} of the inside; {} cells in the section: {} in the blocks, {} in the wall layers{}.",
        plural(blocks.laid.len(), "block", "blocks"),
        match layout {
            _ if from.is_some() => "from the blocks file",
            BlockLayout::CentreLines => "along the centre lines",
            BlockLayout::CrossField => "along the lines of the cross field",
        },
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
    let picture = mesh_algorithms::mesh2d::proposal::svg(
        mesh,
        made,
        &proposal,
        &names,
        &notes,
        1600.0,
        numbered.then(|| section.units.name()),
    );
    Some(Proposed {
        file,
        picture,
        summary,
    })
}

#[derive(Deserialize)]
struct FileCorner {
    start: P2,
    at: P2,
    on_wall: bool,
    /// An inner corner moved by hand; files without the key have none.
    #[serde(default)]
    held: bool,
}

#[derive(Deserialize)]
struct FileEdge {
    corners: [usize; 2],
    across: String,
    asked: f64,
    start: Vec<P2>,
}

#[derive(Deserialize)]
struct FileBlock {
    corners: [usize; 4],
    sides: [Vec<usize>; 4],
    pattern: String,
    part: String,
    by_hand: [Option<usize>; 2],
    start: Vec<Vec<P2>>,
}

#[derive(Deserialize)]
struct File {
    section: Section,
    corners: Vec<FileCorner>,
    edges: Vec<FileEdge>,
    blocks: Vec<FileBlock>,
}

/// The section and the blocks of a file `koflcraft.section-blocks`, to
/// mesh them or to change them.
pub fn read(file: Value) -> Result<(Section, Given), EngineError> {
    if file["format_version"] != BLOCKS_FORMAT_VERSION {
        return Err(invalid(format!(
            "this blocks file has version {} and version {BLOCKS_FORMAT_VERSION} is read; write it again with kofl mesh PART PLAN --cells quads --plan",
            file["format_version"]
        )));
    }
    let file: File = serde_json::from_value(file)
        .map_err(|e| invalid(format!("the blocks file cannot be read: {e}")))?;
    file.section.check()?;
    let edges: Vec<given::Edge> = file
        .edges
        .into_iter()
        .map(|e| given::Edge {
            corners: e.corners,
            points: e.start,
            on_wall: e.across == "wall layers" || e.across == "boundary",
            asked: e.asked,
        })
        .collect();
    let mut blocks = Vec::with_capacity(file.blocks.len());
    for (k, b) in file.blocks.into_iter().enumerate() {
        let odd = |what: &str| invalid(format!("the blocks file: block {} {what}", k + 1));
        // each side from its corner on, the edges one after the other
        let mut sides: [Vec<(usize, bool)>; 4] = Default::default();
        for (s, side) in b.sides.iter().enumerate() {
            let mut at = b.corners[s];
            for &e in side {
                let edge = edges
                    .get(e)
                    .ok_or_else(|| odd("names an edge that is not there"))?;
                let forward = edge.corners[0] == at;
                if !forward && edge.corners[1] != at {
                    return Err(odd("has a side whose edges do not follow each other"));
                }
                at = edge.corners[usize::from(forward)];
                sides[s].push((e, forward));
            }
        }
        blocks.push(given::Block {
            sides,
            pattern: pattern_of(&b.pattern).ok_or_else(|| odd("has an unknown pattern"))?,
            part: part_of(&b.part).ok_or_else(|| odd("has an unknown part"))?,
            by_hand: b.by_hand,
            rows: b.start,
        });
    }
    let given = Given {
        corners: file
            .corners
            .into_iter()
            .map(|c| given::Corner {
                at: c.start,
                on_wall: c.on_wall,
                seen: c.at,
                held: c.held,
            })
            .collect(),
        edges,
        blocks,
    };
    given
        .check()
        .map_err(|why| invalid(format!("the blocks file: {why}")))?;
    Ok((file.section, given))
}

fn pattern_name(pattern: Pattern) -> &'static str {
    match pattern {
        Pattern::Along => "along",
        Pattern::Across => "across",
        Pattern::Patch => "along the lines of the cross field",
    }
}

fn pattern_of(name: &str) -> Option<Pattern> {
    [Pattern::Along, Pattern::Across, Pattern::Patch]
        .into_iter()
        .find(|&p| pattern_name(p) == name)
}

fn part_name(part: Part) -> &'static str {
    match part {
        Part::WallA | Part::WallB => "beside a wall",
        Part::Kite => "kite",
        Part::Patch => "patch",
    }
}

fn part_of(name: &str) -> Option<Part> {
    [Part::WallA, Part::Kite, Part::Patch]
        .into_iter()
        .find(|&p| part_name(p) == name)
}

/// What two layouts of one section are judged by (PL-20).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Judged {
    /// The least scaled Jacobian of the whole mesh.
    pub least: f64,
    /// The share of the area with free quads, where the blocks fail.
    pub free: f64,
    pub blocks: u64,
    /// The inner nodes where not four cells meet.
    pub irregular: u64,
}

impl Judged {
    fn of(summary: &Value) -> Self {
        Self {
            least: summary["least_scaled_jacobian"].as_f64().unwrap_or(0.0),
            free: summary["free_quads"]["share_of_area"]
                .as_f64()
                .unwrap_or(0.0),
            blocks: summary["blocks"].as_u64().unwrap_or(0),
            irregular: summary["irregular_nodes"]["total"].as_u64().unwrap_or(0),
        }
    }

    fn grade(self) -> u8 {
        u8::from(self.least >= quality::KEPT) + u8::from(self.least >= quality::GOOD)
    }
}

/// Whether the cross field is better than the centre lines, and why the
/// better one is (PL-20): the quality of the cells first, by the grade of
/// the worst cell (good, flagged, poor) and then by its scaled Jacobian
/// when that differs by more than [`LAYOUT_MARGIN`]; then less area with
/// free quads (a layout that gives up most of the part has few blocks,
/// which is no merit); then fewer blocks;
/// then fewer irregular nodes. The centre lines on a tie.
pub fn field_is_better(centre: Judged, field: Judged) -> (bool, String) {
    let apart = (field.least - centre.least).abs() > LAYOUT_MARGIN;
    if apart || field.grade() != centre.grade() {
        let better = field.least > centre.least;
        let (won, lost) = if better {
            (field, centre)
        } else {
            (centre, field)
        };
        return (
            better,
            format!(
                "its worst cell is better, a scaled Jacobian of {:.2} against {:.2}",
                won.least, lost.least
            ),
        );
    }
    let alike = format!(
        "the worst cells are about as good ({:.2} and {:.2})",
        centre.least, field.least
    );
    if (field.free - centre.free).abs() > FREE_MARGIN {
        return (
            field.free < centre.free,
            format!(
                "{alike}, and its blocks leave less of the area to free quads, {:.1} % against {:.1} %",
                100.0 * field.free.min(centre.free),
                100.0 * field.free.max(centre.free)
            ),
        );
    }
    if field.blocks != centre.blocks {
        return (
            field.blocks < centre.blocks,
            format!(
                "{alike}, and it has fewer blocks, {} against {}",
                field.blocks.min(centre.blocks),
                field.blocks.max(centre.blocks)
            ),
        );
    }
    if field.irregular != centre.irregular {
        return (
            field.irregular < centre.irregular,
            format!(
                "{alike}, the blocks are as many, and it has fewer inner nodes where not four cells meet, {} against {}",
                field.irregular.min(centre.irregular),
                field.irregular.max(centre.irregular)
            ),
        );
    }
    (
        false,
        format!(
            "{alike}, with as many blocks and irregular nodes, and the centre lines are the default"
        ),
    )
}

impl Proposed {
    /// Set the other layout beside this one, which `chosen` names: the
    /// file and the picture get both, and the better one is named. `other`
    /// is the other layout as a proposal, or why there is none. Returns
    /// what the file got, for the answer of a tool.
    pub fn compare(&mut self, chosen: BlockLayout, other: &Result<Self, String>) -> Value {
        let rival = chosen.other();
        let (better, why, alternative) = match other {
            Ok(o) => {
                let (this, that) = (Judged::of(&self.summary), Judged::of(&o.summary));
                let (field, why) = match chosen {
                    BlockLayout::CentreLines => field_is_better(this, that),
                    BlockLayout::CrossField => field_is_better(that, this),
                };
                let better = if field {
                    BlockLayout::CrossField
                } else {
                    BlockLayout::CentreLines
                };
                let entry = json!({
                    "layout": rival.name(),
                    "laid": true,
                    "why_not": null,
                    "summary": o.summary,
                });
                (better, why, entry)
            }
            Err(why) => (
                chosen,
                format!("the {} cannot be laid here", rival.words()),
                json!({
                    "layout": rival.name(),
                    "laid": false,
                    "why_not": why,
                    "summary": null,
                }),
            ),
        };
        let mark = |layout: BlockLayout| {
            if layout == better && other.is_ok() {
                format!(" The better one: {why}.")
            } else {
                String::new()
            }
        };
        let title = |number: usize, layout: BlockLayout, text: &str| {
            format!(
                "{number}. Blocks from the {}: {text}{}",
                layout.words(),
                mark(layout)
            )
        };
        let first = title(1, chosen, "what these settings mesh.");
        let (second, picture) = match other {
            Ok(o) => (
                title(
                    2,
                    rival,
                    &format!(
                        "the alternative, picked with mesh2d.layout = \"{}\" in settings.json.",
                        rival.name()
                    ),
                ),
                o.picture.as_str(),
            ),
            Err(why) => (
                title(2, rival, &format!("no layout for this part: {why}.")),
                "",
            ),
        };
        self.picture = mesh_algorithms::mesh2d::proposal::stacked(&[
            (&first, &self.picture),
            (&second, picture),
        ]);
        let comparison = json!({
            "better": {"layout": better.name(), "why": why},
            "alternatives": [alternative],
        });
        self.file["better"] = comparison["better"].clone();
        self.file["alternatives"] = comparison["alternatives"].clone();
        comparison
    }
}
