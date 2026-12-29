//! The 2D mesh of a section, extruded (PL-09 to PL-15, PL-34 to PL-40).
//!
//! The section is meshed in its plane and in its own unit: quad layers at
//! the walls, and triangles in the rest (`mesh_algorithms::mesh2d`) or,
//! when `mesh2d.cells` asks for quads, quads only
//! (`mesh_algorithms::mesh2d::quads`). Pushed
//! through the thickness, a triangle becomes a prism and a quad a
//! hexahedron; the boundaries of the section become the patches of the
//! mesh, and its two sides the patches `front` (the plane of the section)
//! and `back`.

use std::collections::HashMap;

use mesh_algorithms::mesh2d::given::Given;
use mesh_algorithms::mesh2d::quality::{self, Grades, Quality};
use mesh_algorithms::mesh2d::{
    Edge, Loop, Mesh2, Options, Outline, P2, Refusal, block_quads, quads,
};
use mesh_core::geometry::Vec3;
use mesh_core::units::Units;
use mesh_io::handoff::{CellFaces, HandoffMesh, Patch, patches_from_names};
use serde_json::{Value, json};

use super::settings::{BlockLayout, Cells, Plan, Quads, Sides};
use super::{Section, invalid};
use crate::patches::PatchRole;
use crate::{EngineError, ErrorCode};

/// The name of the method in the mesh's evidence.
pub const MESH2D_ALGORITHM: &str = "mesh2d_layers_frontal_delaunay_v1";
/// The same for quads only, the inside filled with free quads.
pub const MESH2D_QUADS_ALGORITHM: &str = "mesh2d_layers_free_quads_v1";
/// The same for quads only, the inside in blocks along its centre lines.
pub const MESH2D_BLOCK_QUADS_ALGORITHM: &str = "mesh2d_layers_centre_line_blocks_v1";
/// The same for quads only, the inside in blocks with free quads in the
/// places where the blocks fail.
pub const MESH2D_BLOCK_AND_FREE_QUADS_ALGORITHM: &str =
    "mesh2d_layers_centre_line_blocks_free_quads_v1";
/// The two of a mesh whose blocks lie between the lines of the cross
/// field of the inside.
pub const MESH2D_FIELD_BLOCK_QUADS_ALGORITHM: &str = "mesh2d_layers_cross_field_blocks_v1";
pub const MESH2D_FIELD_BLOCK_AND_FREE_QUADS_ALGORITHM: &str =
    "mesh2d_layers_cross_field_blocks_free_quads_v1";

/// The two of a mesh whose blocks were given, changed by hand (PL-23).
pub const MESH2D_GIVEN_BLOCK_QUADS_ALGORITHM: &str = "mesh2d_layers_given_blocks_v1";
pub const MESH2D_GIVEN_BLOCK_AND_FREE_QUADS_ALGORITHM: &str =
    "mesh2d_layers_given_blocks_free_quads_v1";

/// What the picture and the report call the free quads in a mesh of
/// blocks.
const FREE_IN_BLOCKS: &str = "free quads where the blocks fail";

/// The name of the method a mesh was made with: `made` is what the quads
/// were made of, none for a mesh of triangles.
pub fn algorithm(made: Option<&quads::Report>) -> &'static str {
    match made {
        None => MESH2D_ALGORITHM,
        Some(made) if made.blocks.as_ref().is_some_and(|b| b.given) => {
            if made.regions.is_empty() {
                MESH2D_GIVEN_BLOCK_QUADS_ALGORITHM
            } else {
                MESH2D_GIVEN_BLOCK_AND_FREE_QUADS_ALGORITHM
            }
        }
        Some(made) => match (layout_of(made), made.regions.is_empty()) {
            (Some(BlockLayout::CentreLines), true) => MESH2D_BLOCK_QUADS_ALGORITHM,
            (Some(BlockLayout::CentreLines), false) => MESH2D_BLOCK_AND_FREE_QUADS_ALGORITHM,
            (Some(BlockLayout::CrossField), true) => MESH2D_FIELD_BLOCK_QUADS_ALGORITHM,
            (Some(BlockLayout::CrossField), false) => MESH2D_FIELD_BLOCK_AND_FREE_QUADS_ALGORITHM,
            (None, _) => MESH2D_QUADS_ALGORITHM,
        },
    }
}

/// The layout of the blocks a mesh of quads really has; none without
/// blocks.
pub fn layout_of(made: &quads::Report) -> Option<BlockLayout> {
    let blocks = made.blocks.as_ref()?;
    let field = |b: &quads::Block| b.pattern == quads::Pattern::Patch;
    Some(if blocks.laid.iter().any(field) {
        BlockLayout::CrossField
    } else {
        BlockLayout::CentreLines
    })
}

/// A cross field that was picked and cannot be laid: the reason, and the
/// centre lines as the way out where they give a mesh.
fn no_field_layout(outline: &Outline, options: &Options, why: &Refusal) -> EngineError {
    match block_quads::mesh(outline, options) {
        Ok((_, made)) => EngineError::new(
            ErrorCode::GenerationFailed,
            format!(
                "the cross field gives no block layout for this part: {why}. {}: set mesh2d.layout to \"centre_lines\" in the settings, or leave the key out",
                if made.blocks.is_some() {
                    "The centre lines can be laid"
                } else {
                    "Without it the part is meshed with free quads"
                }
            ),
        ),
        // not the layout: the part has no mesh of quads at all
        Err(why) => refused(why),
    }
}

fn refused(why: Refusal) -> EngineError {
    EngineError::new(
        ErrorCode::GenerationFailed,
        format!("the 2D mesh was not built: {why}"),
    )
}

/// The cells of the free quads in a mesh of blocks.
fn free_in_blocks(made: Option<&quads::Report>) -> Vec<usize> {
    made.map_or_else(Vec::new, |m| {
        m.regions
            .iter()
            .flat_map(|r| r.cells.iter().copied())
            .collect()
    })
}

/// Smoothing passes over the triangles; more change nothing.
const SMOOTHING: usize = 3;

/// The outline of a section for the mesher: every edge with the number of
/// its boundary.
pub fn outline(section: &Section) -> Result<Outline, EngineError> {
    let of = section.boundary_of()?;
    let curves = section.curves()?;
    Ok(Outline {
        loops: curves
            .into_iter()
            .zip(of)
            .map(|(l, b)| Loop {
                edges: l
                    .into_iter()
                    .zip(b)
                    .map(|(curve, boundary)| Edge { curve, boundary })
                    .collect(),
            })
            .collect(),
    })
}

/// The options of the core for a plan.
fn options(plan: &Plan) -> Options {
    Options {
        size: plan.size.clone(),
        layers: plan.layers.clone(),
        fan_above: plan.fan_above,
        smoothing: SMOOTHING,
        placement: mesh_algorithms::mesh2d::Placement::Frontal,
    }
}

/// The 2D mesh of a section. A place where no valid mesh can be built is
/// an error that names it (PL-06); a folded cell never leaves here.
pub fn mesh(section: &Section, plan: &Plan) -> Result<(Mesh2, Quality), EngineError> {
    let (mesh, measured, _) = mesh_reported(section, plan)?;
    Ok((mesh, measured))
}

/// [`mesh`], and what the quads were made of when the plan asks for quads
/// only.
pub fn mesh_reported(
    section: &Section,
    plan: &Plan,
) -> Result<(Mesh2, Quality, Option<quads::Report>), EngineError> {
    let options = options(plan);
    let outline = outline(section)?;
    let (mesh, made) = match plan.cells {
        Cells::Triangles => (
            mesh_algorithms::mesh2d::mesh(&outline, &options).map_err(refused)?,
            None,
        ),
        Cells::Quads => {
            let (mesh, made) = match (plan.quads, plan.layout) {
                (Quads::Blocks, _) if plan.given.is_some() => {
                    laid_as_given(&outline, &options, plan)?
                }
                (Quads::Blocks, None) => laid_by_default(&outline, &options)?,
                (Quads::Blocks, Some(BlockLayout::CentreLines)) => {
                    block_quads::mesh(&outline, &options).map_err(refused)?
                }
                (Quads::Blocks, Some(BlockLayout::CrossField)) => {
                    block_quads::mesh_from_patches(&outline, &options)
                        .map_err(|why| no_field_layout(&outline, &options, &why))?
                }
                (Quads::Free, _) => quads::mesh(&outline, &options).map_err(refused)?,
            };
            (mesh, Some(made))
        }
    };
    if made.is_some() {
        only_quads(&mesh)?;
    }
    let measured = checked(&mesh)?;
    Ok((mesh, measured, made))
}

/// The mesh in blocks when no layout was picked: the blocks along the
/// centre lines, and the blocks from the cross field only where the centre
/// lines give no block at all, as on a disc (maintainer card, 2026-12-29).
/// Free quads are left for a part that has blocks from neither.
fn laid_by_default(
    outline: &Outline,
    options: &Options,
) -> Result<(Mesh2, quads::Report), EngineError> {
    let centre = block_quads::mesh(outline, options);
    if matches!(&centre, Ok((_, made)) if made.blocks.is_some()) {
        return centre.map_err(refused);
    }
    match block_quads::mesh_from_patches(outline, options) {
        Ok((mesh, made))
            if made.blocks.is_some() && only_quads(&mesh).is_ok() && checked(&mesh).is_ok() =>
        {
            Ok((mesh, made))
        }
        _ => centre.map_err(refused),
    }
}

/// The mesh in the blocks the plan gives.
fn laid_as_given(
    outline: &Outline,
    options: &Options,
    plan: &Plan,
) -> Result<(Mesh2, quads::Report), EngineError> {
    let given = plan
        .given
        .as_ref()
        .ok_or_else(|| invalid("no blocks are given"))?;
    block_quads::mesh_from_given(outline, options, given).map_err(|why| {
        EngineError::new(
            ErrorCode::GenerationFailed,
            format!("the blocks of the file cannot be laid: {why}"),
        )
    })
}

/// The size the blocks of a plan are laid with, and what the wall layers
/// leave for them.
fn inside(
    section: &Section,
    plan: &Plan,
) -> Result<
    (
        block_quads::Inside,
        mesh_algorithms::mesh2d::size::SizeField,
    ),
    EngineError,
> {
    block_quads::inside_with_size(&outline(section)?, &options(plan)).map_err(refused)
}

/// The proposal of the blocks of a mesh, with what the blocks are laid
/// from when they are given back.
fn proposed(
    section: &Section,
    plan: &Plan,
    flat: &Mesh2,
    made: &quads::Report,
    report: &Value,
    numbered: bool,
) -> Result<Option<super::blocks::Proposed>, EngineError> {
    if made.blocks.is_none() {
        return Ok(None);
    }
    let (_, size) = inside(section, plan)?;
    Ok(super::blocks::proposed(
        section,
        flat,
        made,
        report,
        &|p| size.at(p),
        plan.given.as_ref(),
        numbered,
    ))
}

/// Move corners of blocks by hand (PL-23) in the blocks the plan gives:
/// `moves` are a corner (its number from 0) and how far it goes from
/// where it lies in the picture, in the unit of the section. A corner on
/// a wall slides along it, one inside is held where it is put. Comes back
/// with what the engineer is told.
pub fn move_corners(
    section: &Section,
    plan: &mut Plan,
    moves: &[(usize, P2)],
) -> Result<Vec<String>, EngineError> {
    let (inside, size) = inside(section, plan)?;
    let given = plan
        .given
        .as_mut()
        .ok_or_else(|| invalid("no blocks are given"))?;
    let mut wanted: Vec<(usize, P2)> = Vec::with_capacity(moves.len());
    for &(c, by) in moves {
        let corner = given.corners.get(c).ok_or_else(|| {
            invalid(format!(
                "there is no corner {}; the corners have the numbers 1 to {}",
                c + 1,
                given.corners.len()
            ))
        })?;
        if wanted.iter().any(|w| w.0 == c) {
            return Err(invalid(format!(
                "corner {} is moved twice; give one move for each corner",
                c + 1
            )));
        }
        wanted.push((c, [corner.seen[0] + by[0], corner.seen[1] + by[1]]));
    }
    let got =
        mesh_algorithms::mesh2d::given::move_corners(given, &wanted, &inside, &|p| size.at(p))
            .map_err(|why| {
                EngineError::new(
                    ErrorCode::GenerationFailed,
                    format!("the change is not made: {why}. Nothing was written"),
                )
            })?;
    let mut notes = Vec::new();
    for (&(c, by), at) in moves.iter().zip(got) {
        let corner = &given.corners[c];
        if !corner.on_wall {
            continue;
        }
        let went = (at[0] - corner.seen[0]).hypot(at[1] - corner.seen[1]);
        notes.push(if went < 0.02 * by[0].hypot(by[1]) {
            format!(
                "Corner {} lies on a wall and slides along it only; the move points away from the wall, so it stays",
                c + 1
            )
        } else {
            format!("Corner {} lies on a wall and slid along it", c + 1)
        });
    }
    Ok(notes)
}

/// A cut of a block in two by hand (PL-23).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Split {
    /// Its number from 0.
    pub block: usize,
    /// The direction whose cells the two parts share.
    pub direction: usize,
    /// How far along that direction, between 0 and 1.
    pub share: f64,
    /// Whether the cut runs on through the blocks beside it.
    pub row: bool,
}

/// Split and delete blocks by hand (PL-23) in the blocks the plan gives.
/// The second part of a split block gets the next number after all
/// others; deleted blocks leave their place to free quads, and the blocks
/// after them move up. Comes back with the block every block is or was a
/// part of, by the numbers before.
pub fn split_and_delete(
    section: &Section,
    plan: &mut Plan,
    splits: &[Split],
    deleted: &[usize],
) -> Result<Vec<usize>, EngineError> {
    let (_, size) = inside(section, plan)?;
    let given = plan
        .given
        .as_mut()
        .ok_or_else(|| invalid("no blocks are given"))?;
    let count = given.blocks.len();
    let mut named: Vec<usize> = Vec::new();
    for b in splits
        .iter()
        .map(|s| s.block)
        .chain(deleted.iter().copied())
    {
        if b >= count {
            return Err(invalid(format!(
                "there is no block {}; the blocks have the numbers 1 to {count}",
                b + 1
            )));
        }
        if named.contains(&b) {
            return Err(invalid(format!(
                "block {} is split or deleted twice; one of the two at a time, then look at the new picture",
                b + 1
            )));
        }
        named.push(b);
    }
    if deleted.len() == count {
        return Err(invalid(
            "no block would be left; mesh2d.quads = \"free\" in the settings gives free quads without blocks",
        ));
    }
    let mut of: Vec<usize> = (0..count).collect();
    for s in splits {
        if !(s.share > 0.0 && s.share < 1.0) {
            return Err(invalid(format!(
                "block {} is split at a share between 0 and 1 of its length, not {}",
                s.block + 1,
                s.share
            )));
        }
        if of[count..].contains(&s.block) {
            return Err(invalid(format!(
                "block {} is cut already by the split of a row in this command; split it in a next one, from the new picture",
                s.block + 1
            )));
        }
        let cell = |p| size.at(p);
        let cut = if s.row {
            given.split_row(s.block, s.direction, s.share, &cell)
        } else {
            given
                .split(s.block, s.direction, s.share, &cell)
                .map(|()| vec![s.block])
        };
        let cut = cut.map_err(|why| {
            EngineError::new(
                ErrorCode::GenerationFailed,
                format!("the change is not made: {why}. Nothing was written"),
            )
        })?;
        for b in cut {
            of.push(of[b]);
        }
    }
    // with every part of them, when a row was cut through one
    let gone: Vec<usize> = (0..of.len())
        .filter(|&b| deleted.contains(&of[b]))
        .collect();
    given.delete(&gone);
    of.retain(|b| !deleted.contains(b));
    Ok(of)
}

/// Set the cells of blocks by hand (PL-23) in the blocks the plan gives:
/// `changes` are a block (its number from 0) and its cells along its two
/// directions, the later one first where two do not go together. An odd
/// number gets one cell more. Comes back with what the engineer is told.
pub fn set_cells(
    section: &Section,
    plan: &mut Plan,
    changes: &[(usize, [usize; 2])],
) -> Result<Vec<String>, EngineError> {
    let (inside, size) = inside(section, plan)?;
    let given = plan
        .given
        .as_mut()
        .ok_or_else(|| invalid("no blocks are given"))?;
    let mut now: Vec<(usize, usize)> = Vec::new();
    let mut notes = Vec::new();
    for &(b, asked) in changes {
        if b >= given.blocks.len() {
            return Err(invalid(format!(
                "there is no block {}; the blocks have the numbers 1 to {}",
                b + 1,
                given.blocks.len()
            )));
        }
        let has = given.cells(b);
        for d in 0..2 {
            if asked[d] == 0 {
                return Err(invalid(format!(
                    "block {} needs a cell at least in each direction",
                    b + 1
                )));
            }
            // a block named with the cells it has keeps them; with one new
            // number the other one is not held
            if asked[d] == has[d] && asked != has {
                continue;
            }
            let cells = asked[d].next_multiple_of(2);
            if cells != asked[d] {
                notes.push(format!(
                    "Block {} gets {cells} cells in place of {}: the numbers are even, as every cell of the blocks is split once",
                    b + 1,
                    asked[d]
                ));
            }
            given.blocks[b].by_hand[d] = Some(cells);
            now.push((b, d));
        }
    }
    let gone = mesh_algorithms::mesh2d::given::settle(given, &now, &inside, &|p| size.at(p))
        .map_err(|why| EngineError::new(ErrorCode::GenerationFailed, why))?;
    for (b, _) in gone {
        notes.push(format!(
            "The cells set before for block {} do not go together with this change and are no longer held",
            b + 1
        ));
    }
    Ok(notes)
}

/// Refuses a mesh of quads with another cell in it.
fn only_quads(mesh: &Mesh2) -> Result<(), EngineError> {
    if let Some(cell) = mesh.cells.iter().find(|c| c.len() != 4) {
        let at = cell.first().map_or([0.0, 0.0], |&v| mesh.nodes[v]);
        return Err(EngineError::new(
            ErrorCode::ValidationFailed,
            format!(
                "the mesh of quads has a cell with {} corners at x {:.6}, y {:.6}; no mesh is written",
                cell.len(),
                at[0],
                at[1]
            ),
        ));
    }
    Ok(())
}

/// The quality of a mesh that covers its section with no cell folded.
fn checked(mesh: &Mesh2) -> Result<Quality, EngineError> {
    quality::check(mesh).map_err(refused)?;
    let measured = quality::measure(mesh);
    if measured.quad.folded + measured.triangle.folded > 0 {
        let at = measured
            .quad
            .least_at
            .filter(|_| measured.quad.folded > 0)
            .or(measured.triangle.least_at)
            .unwrap_or([0.0, 0.0]);
        return Err(EngineError::new(
            ErrorCode::ValidationFailed,
            format!(
                "the 2D mesh has {} folded cells, the worst at x {:.6}, y {:.6}; no mesh is written",
                measured.quad.folded + measured.triangle.folded,
                at[0],
                at[1]
            ),
        ));
    }
    Ok(measured)
}

/// The 2D mesh pushed through the thickness, in the unit of the section:
/// the patches are the boundaries of the section in their order, then
/// `front` and `back`.
pub fn extrude(section: &Section, plan: &Plan, mesh: &Mesh2) -> Result<HandoffMesh, EngineError> {
    let n = mesh.nodes.len();
    let layers = plan.levels.len() - 1;
    let mut points = Vec::with_capacity(n * plan.levels.len());
    for &h in &plan.levels {
        for &p in &mesh.nodes {
            let q = section.plane.global(p, h);
            points.push(Vec3::new(q[0], q[1], q[2]));
        }
    }
    let at = |node: usize, level: usize| level * n + node;
    let mut cells = Vec::with_capacity(mesh.cells.len() * layers);
    // which way round its cell a boundary edge runs
    let mut directed: HashMap<(usize, usize), ()> = HashMap::with_capacity(4 * mesh.cells.len());
    for cell in &mesh.cells {
        for i in 0..cell.len() {
            directed.insert((cell[i], cell[(i + 1) % cell.len()]), ());
        }
    }
    let front = section.boundaries.len();
    let back = front + 1;
    let mut boundary: Vec<(Vec<usize>, usize)> = Vec::new();
    for k in 0..layers {
        for cell in &mesh.cells {
            let m = cell.len();
            let mut faces = Vec::with_capacity(m + 2);
            let below: Vec<usize> = cell.iter().rev().map(|&v| at(v, k)).collect();
            let above: Vec<usize> = cell.iter().map(|&v| at(v, k + 1)).collect();
            if k == 0 {
                boundary.push((below.clone(), front));
            }
            if k + 1 == layers {
                boundary.push((above.clone(), back));
            }
            faces.push(below);
            faces.push(above);
            for i in 0..m {
                let (a, b) = (cell[i], cell[(i + 1) % m]);
                faces.push(vec![at(a, k), at(b, k), at(b, k + 1), at(a, k + 1)]);
            }
            cells.push(CellFaces { faces, zone: 0 });
        }
        for e in &mesh.boundary {
            let [a, b] = e.nodes;
            let (a, b) = if directed.contains_key(&(a, b)) {
                (a, b)
            } else {
                (b, a)
            };
            boundary.push((
                vec![at(a, k), at(b, k), at(b, k + 1), at(a, k + 1)],
                e.boundary,
            ));
        }
    }
    let mut names: Vec<&str> = section.boundaries.iter().map(|b| b.name.as_str()).collect();
    names.push("front");
    names.push("back");
    let mut patches: Vec<Patch> = patches_from_names(&names);
    for (p, b) in patches.iter_mut().zip(&section.boundaries) {
        p.role = b.role;
    }
    let side = match plan.sides {
        Sides::Symmetry => PatchRole::Symmetry,
        Sides::Walls => PatchRole::Wall,
    };
    patches[front].role = side;
    patches[back].role = side;
    HandoffMesh::from_cells(points, cells, vec!["fluid".to_owned()], &boundary, patches)
        .map_err(|e| EngineError::new(ErrorCode::InvalidConnectivity, e))
}

fn grades(g: &Grades) -> Value {
    json!({
        "cells": g.cells,
        "good": g.good,
        "flagged": g.flagged,
        "poor": g.poor,
        "least": if g.cells > 0 { json!(g.least) } else { Value::Null },
        "least_at": g.least_at,
        "mean": if g.cells > 0 { json!(g.mean) } else { Value::Null },
    })
}

/// The report of a 2D mesh: lengths in the unit of the section.
pub fn report(
    section: &Section,
    plan: &Plan,
    mesh: &Mesh2,
    q: &Quality,
    cells: usize,
    made: Option<&quads::Report>,
) -> Value {
    let curves = section.curves().unwrap_or_default();
    // the layers as they were built
    let changed =
        |boundary: usize| made.and_then(|m| m.layers.iter().find(|c| c.boundary == boundary));
    let boundaries: Vec<Value> = section
        .boundaries
        .iter()
        .zip(&plan.layers)
        .enumerate()
        .map(|(index, (b, layers))| {
            let asked = changed(index).map(|c| {
                json!({
                    "count": c.asked.count,
                    "growth": c.asked.growth,
                    "height": c.asked.total(),
                })
            });
            let layers = changed(index).map(|c| c.built).or(*layers);
            let length: f64 = b
                .edges
                .iter()
                .filter_map(|&[l, e]| curves.get(l).and_then(|c| c.get(e)))
                .map(|c| c.length())
                .sum();
            json!({
                "name": b.name,
                "role": b.role,
                "moving": b.moving,
                "edges": b.edges.len(),
                "length": length,
                "layers": layers.as_ref().map(|l| {
                    let mut value = json!({
                        "count": l.count,
                        "first_height": l.first,
                        "growth": l.growth,
                        "height": l.total(),
                    });
                    if let Some(asked) = &asked {
                        value["asked"] = asked.clone();
                    }
                    value
                }),
                "why": b.why,
            })
        })
        .collect();
    let name = |b: usize| section.boundaries.get(b).map(|b| b.name.clone());
    let squeezed: Vec<Value> = mesh
        .squeezed
        .iter()
        .map(|s| {
            json!({
                "boundary": name(s.boundary),
                "at": s.at,
                "share": s.factor,
                "first_height": s.first_height,
                "length": s.length,
            })
        })
        .collect();
    let corners: Vec<Value> = mesh
        .corners
        .iter()
        .map(|c| {
            json!({
                "boundary": name(c.boundary),
                "at": c.at,
                "turn_deg": c.turn_degrees,
                "fan_sectors": c.fan_sectors,
            })
        })
        .collect();
    let poor = q.quad.poor + q.triangle.poor;
    let flagged = q.quad.flagged + q.triangle.flagged;
    let mut notes = plan.notes.clone();
    if !section.confirmed {
        notes.push(
            "the names of the boundaries were proposed by the tool and not confirmed (section.set changes and confirms them)"
                .to_owned(),
        );
    }
    if !squeezed.is_empty() {
        notes.push(format!(
            "the wall layers are squeezed at {} places where the walls are close; every layer is kept (see squeezed)",
            squeezed.len()
        ));
    }
    if let Some(made) = made {
        // one note for all boundaries with the same change
        let mut changes: Vec<(&quads::LayerChange, Vec<String>)> = Vec::new();
        for c in &made.layers {
            let who = name(c.boundary).unwrap_or_default();
            match changes
                .iter_mut()
                .find(|(other, _)| other.asked == c.asked && other.built == c.built)
            {
                Some((_, names)) => names.push(who),
                None => changes.push((c, vec![who])),
            }
        }
        for (c, names) in changes {
            notes.push(format!(
                "{}: {} layers at a growth of {:.4} in place of {} at {}: quads are built two layers at a time, so an odd count gets one layer more, at the same first height{}",
                names.join(", "),
                c.built.count,
                c.built.growth,
                c.asked.count,
                c.asked.growth,
                if (c.built.total() - c.asked.total()).abs() <= 1e-9 * c.asked.total() {
                    " and the same thickness"
                } else {
                    ""
                }
            ));
        }
    }
    if let Some(why) = made.and_then(|m| m.backup.as_ref()) {
        notes.push(format!(
            "the inside has free quads, not blocks: {why}. The blocks were tried first (mesh2d.quads = \"free\" asks for free quads at once)"
        ));
    }
    if plan.layout.is_none() && made.and_then(layout_of) == Some(BlockLayout::CrossField) {
        notes.push(
            "the centre lines give no block for this part, so its blocks are from the cross field (mesh2d.layout = \"centre_lines\" gives free quads instead)"
                .to_owned(),
        );
    }
    if let Some(m) = made
        && let Some(first) = m.regions.first()
    {
        let share: f64 = m.regions.iter().map(|r| r.share).sum();
        notes.push(format!(
            "the inside is meshed in blocks but for {} with free quads, {:.1} % of the area (see quads.free_quads and the tinted cells in mesh.svg): {}{}",
            if m.regions.len() == 1 {
                "1 place".to_owned()
            } else {
                format!("{} places", m.regions.len())
            },
            100.0 * share,
            first.why,
            if m.regions.len() == 1 {
                ""
            } else {
                ", the largest of them"
            }
        ));
    }
    if let Some(blocks) = made.and_then(|m| m.blocks.as_ref())
        && !blocks.flagged.is_empty()
    {
        notes.push(format!(
            "{} {} have cells with a scaled Jacobian between {} and {} (see quads.blocks.flagged); mesh2d.quads = \"free\" fills the inside with free quads instead",
            blocks.flagged.len(),
            match made.and_then(layout_of) {
                Some(BlockLayout::CrossField) => "blocks",
                _ => "stretches of blocks",
            },
            quality::KEPT,
            quality::GOOD
        ));
    }
    let quads = made.map(|m| {
        json!({
            "method": match (&m.blocks, m.regions.is_empty()) {
                (Some(_), true) => "blocks",
                (Some(_), false) => "blocks and free quads",
                (None, _) => "free quads",
            },
            "layout": layout_of(m).map(BlockLayout::name),
            "blocks": m.blocks.as_ref().map(|b| json!({
                "count": b.blocks,
                "stretches": {
                    "along": b.along,
                    "across": b.across,
                    "stems": b.stems,
                },
                "flagged": b.flagged.iter().map(|f| json!({
                    "at": f.at,
                    "least_scaled_jacobian": f.least,
                    "cells": f.cells,
                })).collect::<Vec<_>>(),
            })),
            "free_quads": (!m.regions.is_empty()).then(|| json!({
                "share_of_area": m.regions.iter().map(|r| r.share).sum::<f64>(),
                "cells": m.regions.iter().map(|r| r.cells.len()).sum::<usize>(),
                "regions": m.regions.iter().map(|r| json!({
                    "why": r.why.message,
                    "at": r.why.at,
                    "also": r.also.iter().map(|w| json!({
                        "why": w.message,
                        "at": w.at,
                    })).collect::<Vec<_>>(),
                    "stretches_taken_out": r.stretches,
                    "cells": r.cells.len(),
                    "area": r.area,
                    "share_of_area": r.share,
                    "least_scaled_jacobian": r.least,
                    "from": r.min,
                    "to": r.max,
                })).collect::<Vec<_>>(),
            })),
            "backup": m.backup.as_ref().map(|why| json!({
                "why": why.message,
                "at": why.at,
            })),
            "triangle_pairs": m.pairs,
            "single_triangles": m.singles,
            "irregular_nodes": {
                "total": m.irregular.total(),
                "three_cells": m.irregular.three,
                "five_cells": m.irregular.five,
                "other": m.irregular.other,
                "fewest_possible": m.least_irregular,
            },
            "smoothing": {
                "steps": m.smoothing.iterations,
                "kept": m.smoothing.kept,
                "least_before": m.smoothing.least_before,
                "least_after": m.smoothing.least_after,
            },
        })
    });
    let layers = plan.levels.len() - 1;
    json!({
        "mesher": "2d",
        "algorithm": algorithm(made),
        "cells": plan.cells,
        "quads": quads,
        "units": section.units.name(),
        "section": {
            "source": section.source,
            "plane": section.plane,
            "thickness": section.thickness,
            "confirmed": section.confirmed,
            "loops": section.loops.len(),
            "boundaries": boundaries,
        },
        "sizes": {
            "basis": plan.basis,
            "largest_cell": plan.size.max,
            "smallest_cell": plan.size.min,
            "cells_per_circle": plan.size.per_circle,
            "cells_across_gap": plan.size.across_gap,
            "growth": plan.size.growth,
            "zones": plan.size.zones.len(),
        },
        "y_plus": plan.y_plus,
        "mesh": {
            "cells": cells,
            "cells_in_section": mesh.cells.len(),
            "triangles": q.triangles,
            "quads": q.quads,
            "layer_cells": q.layer_cells,
            "nodes_in_section": q.nodes,
            "area": q.area,
        },
        "extrude": {
            "thickness": plan.levels[layers],
            "layers": layers,
            "sides": plan.sides,
            "patches": ["front", "back"],
        },
        "quality": {
            "gate": if poor > 0 { "poor cells" } else if flagged > 0 { "passed with flagged cells" } else { "passed" },
            "good_from": quality::GOOD,
            "kept_from": quality::KEPT,
            "quad_scaled_jacobian": grades(&q.quad),
            "triangle_shape": grades(&q.triangle),
            "min_triangle_angle_deg": q.min_angle,
            "max_non_orthogonality_deg": q.max_non_orthogonality,
            "max_non_orthogonality_at": q.max_non_orthogonality_at,
            "max_wall_non_orthogonality_deg": q.max_wall_non_orthogonality,
            "max_wall_non_orthogonality_at": q.max_wall_non_orthogonality_at,
            "max_skewness": q.max_skewness,
            "max_skewness_at": q.max_skewness_at,
            "max_area_ratio": q.max_growth,
            "smallest_edge": q.smallest_edge,
            "largest_edge": q.largest_edge,
        },
        "squeezed": squeezed,
        "corners": corners,
        "notes": notes,
    })
}

/// What a 2D build wrote, for the answer of the tool.
pub struct Written {
    pub report: Value,
    pub files: Vec<String>,
    /// The blocks of a mesh of quads in a few numbers, when it has blocks
    /// (`blocks.json` and `blocks.svg` are among the files then).
    pub blocks: Option<Value>,
    /// The layout these blocks have, also when the plan names none.
    pub layout: Option<BlockLayout>,
    /// Of a proposal: which layout of the blocks is the better one and why
    /// (`better`), and the layouts not chosen with their numbers
    /// (`alternatives`), as in `blocks.json`.
    pub comparison: Option<Value>,
}

/// Everything a 2D build is given beside the section.
pub struct Output<'a> {
    pub handoff: crate::handoff::HandoffFormat,
    pub paraview: bool,
    pub gmsh: bool,
    pub dir: &'a crate::MeshDirectory,
    pub name: &'a std::ffi::OsStr,
    /// Of a proposal from given blocks: refuse it when one of them cannot
    /// be kept.
    pub keep_blocks: bool,
}

/// Mesh a section and write the bundle: the solver mesh in metres,
/// `report.json`, `mesh-evidence.json`, the section with its names
/// (`section.json`) and the picture `mesh.svg`.
pub fn generate(section: &Section, plan: &Plan, out: &Output<'_>) -> Result<Written, EngineError> {
    section.check()?;
    let (flat, q, made) = mesh_reported(section, plan)?;
    let mut solid = extrude(section, plan, &flat)?;
    let inverted = solid.inverted_faces();
    if inverted > 0 {
        return Err(EngineError::new(
            ErrorCode::ValidationFailed,
            format!(
                "the extruded mesh has {inverted} faces that point the wrong way; no mesh is written"
            ),
        ));
    }
    let cells = solid.cell_zone.len();
    let report = report(section, plan, &flat, &q, cells, made.as_ref());
    let blocks = match &made {
        Some(m) => proposed(section, plan, &flat, m, &report, true)?,
        None => None,
    };
    if section.units != Units::Metres {
        solid.scale(section.units.metres());
    }
    let names: Vec<String> = section.boundaries.iter().map(|b| b.name.clone()).collect();
    let picture = mesh_algorithms::mesh2d::svg::svg_with(
        &flat,
        &names,
        1600.0,
        None,
        &free_in_blocks(made.as_ref()),
        FREE_IN_BLOCKS,
    );
    let fail = crate::handoff::stream_error;
    let serial = |e: serde_json::Error| EngineError::new(ErrorCode::SerializationFailed, e);
    let json_report = serde_json::to_vec_pretty(&report).map_err(serial)?;
    let json_section = serde_json::to_vec_pretty(section).map_err(serial)?;
    let mut bundle = out
        .dir
        .bundle(out.name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    let method = algorithm(made.as_ref());
    let algorithm = [("koflcraft_algorithm", method.to_string())];
    if out.paraview {
        bundle
            .stream("volume.vtu", |w| {
                crate::handoff::HandoffFormat::Vtu.write(&solid, &algorithm, w)
            })
            .map_err(fail)?;
    }
    if out.gmsh {
        bundle
            .stream("mesh.msh", |w| {
                mesh_io::viewer::write_gmsh(&solid, mesh_io::GmshVersion::V4_1, w)
            })
            .map_err(fail)?;
    }
    bundle
        .stream("report.json", |w| w.write_all(&json_report))
        .map_err(fail)?;
    bundle
        .stream("section.json", |w| w.write_all(&json_section))
        .map_err(fail)?;
    bundle
        .stream("mesh.svg", |w| w.write_all(picture.as_bytes()))
        .map_err(fail)?;
    if let Some(blocks) = &blocks {
        let json_blocks = serde_json::to_vec_pretty(&blocks.file).map_err(serial)?;
        bundle
            .stream("blocks.json", |w| w.write_all(&json_blocks))
            .map_err(fail)?;
        bundle
            .stream("blocks.svg", |w| w.write_all(blocks.picture.as_bytes()))
            .map_err(fail)?;
    }
    bundle
        .stream(out.handoff.file_name(), |w| {
            out.handoff.write(&solid, &algorithm, w)
        })
        .map_err(fail)?;
    let evidence = crate::handoff::evidence(&solid, method, bundle.files())?;
    bundle
        .stream(crate::handoff::MESH_EVIDENCE, |w| w.write_all(&evidence))
        .map_err(fail)?;
    let files = bundle.finish().into_iter().map(|f| f.0).collect();
    Ok(Written {
        report,
        files,
        blocks: blocks.map(|b| b.summary),
        layout: made.as_ref().and_then(layout_of),
        comparison: None,
    })
}

/// The blocks of a mesh of quads as a proposal, and no mesh (PL-22): the
/// section is meshed as [`generate`] meshes it, so the proposal is what
/// that makes with the same plan, and only `blocks.json`, `blocks.svg`
/// and the section with its names (`section.json`) are written. The
/// report of the mesh that was tried is returned and not written. The
/// other layout of the blocks is laid in the same way and set beside the
/// chosen one, with the better of the two named (PL-19, PL-20). A part
/// that keeps no block has no proposal: an error says why.
pub fn propose(section: &Section, plan: &Plan, out: &Output<'_>) -> Result<Written, EngineError> {
    section.check()?;
    let (flat, q, made) = mesh_reported(section, plan)?;
    if out.keep_blocks
        && let (Some(given), Some(made)) = (&plan.given, &made)
    {
        every_block_kept(given, made)?;
    }
    let cells = flat.cells.len() * (plan.levels.len() - 1);
    let report = report(section, plan, &flat, &q, cells, made.as_ref());
    let blocks = match &made {
        Some(m) => proposed(section, plan, &flat, m, &report, true)?,
        None => None,
    };
    let Some(mut blocks) = blocks else {
        let failed = made.as_ref().and_then(|m| m.backup.as_ref());
        let why = match failed {
            Some(why) => format!("no block of this part can be kept: {why}"),
            None => "the inside is not meshed in blocks".to_owned(),
        };
        return Err(EngineError::new(
            ErrorCode::GenerationFailed,
            // blocks were asked for and failed: the way out is the other
            // layout where it has some
            if failed.is_some()
                && plan.layout == Some(BlockLayout::CentreLines)
                && other_layout(section, plan, BlockLayout::CrossField).is_ok()
            {
                "the centre lines give no blocks for this part, the cross field does: leave mesh2d.layout out of the settings, or set it to \"cross_field\"".to_owned()
            } else {
                format!(
                    "there are no blocks to propose: {why}. kofl mesh without --plan meshes the part with free quads in the inside"
                )
            },
        ));
    };
    // the layout that was laid, which the plan need not name
    let layout = made.as_ref().and_then(layout_of).unwrap_or_default();
    // blocks that are given have no rival
    let comparison = plan
        .given
        .is_none()
        .then(|| blocks.compare(layout, &other_layout(section, plan, layout.other())));
    let fail = crate::handoff::stream_error;
    let serial = |e: serde_json::Error| EngineError::new(ErrorCode::SerializationFailed, e);
    let json_section = serde_json::to_vec_pretty(section).map_err(serial)?;
    let json_blocks = serde_json::to_vec_pretty(&blocks.file).map_err(serial)?;
    let mut bundle = out
        .dir
        .bundle(out.name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    bundle
        .stream("section.json", |w| w.write_all(&json_section))
        .map_err(fail)?;
    bundle
        .stream("blocks.json", |w| w.write_all(&json_blocks))
        .map_err(fail)?;
    bundle
        .stream("blocks.svg", |w| w.write_all(blocks.picture.as_bytes()))
        .map_err(fail)?;
    let files = bundle.finish().into_iter().map(|f| f.0).collect();
    Ok(Written {
        report,
        files,
        blocks: Some(blocks.summary),
        layout: Some(layout),
        comparison,
    })
}

/// Refuses a mesh that gives up one of the blocks it was given.
fn every_block_kept(given: &Given, made: &quads::Report) -> Result<(), EngineError> {
    let kept: Vec<usize> = made
        .blocks
        .iter()
        .flat_map(|b| b.laid.iter().map(|b| b.stretch))
        .collect();
    let lost: Vec<String> = (0..given.blocks.len())
        .filter(|b| !kept.contains(b))
        .map(|b| (b + 1).to_string())
        .collect();
    if lost.is_empty() {
        return Ok(());
    }
    let why = made
        .regions
        .iter()
        .find(|r| r.stretches > 0)
        .map_or_else(String::new, |r| format!(": {}", r.why));
    Err(EngineError::new(
        ErrorCode::GenerationFailed,
        format!(
            "the change is not made, as {} {} would no longer be good enough and get free quads{why}. Nothing was written",
            if lost.len() == 1 { "block" } else { "blocks" },
            lost.join(", ")
        ),
    ))
}

/// The proposal of `layout`, the one the plan does not take, or why there
/// is none.
fn other_layout(
    section: &Section,
    plan: &Plan,
    layout: BlockLayout,
) -> Result<super::blocks::Proposed, String> {
    let plan = Plan {
        layout: Some(layout),
        given: None,
        ..plan.clone()
    };
    let options = options(&plan);
    let outline = outline(section).map_err(|e| e.to_string())?;
    let laid = match layout {
        BlockLayout::CentreLines => block_quads::mesh_from_blocks(&outline, &options),
        BlockLayout::CrossField => block_quads::mesh_from_patches(&outline, &options),
    };
    let (flat, made) = laid.map_err(|why| why.to_string())?;
    only_quads(&flat).map_err(|e| e.to_string())?;
    let measured = checked(&flat).map_err(|e| e.to_string())?;
    let cells = flat.cells.len() * (plan.levels.len() - 1);
    let report = report(section, &plan, &flat, &measured, cells, Some(&made));
    proposed(section, &plan, &flat, &made, &report, false)
        .map_err(|e| e.to_string())?
        .ok_or_else(|| "no block of it can be kept".to_owned())
}

/// A window of the mesh as a picture, for a closer look.
pub fn picture(section: &Section, mesh: &Mesh2, window: Option<(P2, P2)>) -> String {
    let names: Vec<String> = section.boundaries.iter().map(|b| b.name.clone()).collect();
    mesh_algorithms::mesh2d::svg::svg(mesh, &names, 1600.0, window)
}

/// For an error of the section file itself.
pub fn read_section(bytes: &[u8]) -> Result<Section, EngineError> {
    let section: Section = serde_json::from_slice(bytes)
        .map_err(|e| invalid(format!("the section file cannot be read: {e}")))?;
    section.check()?;
    Ok(section)
}
