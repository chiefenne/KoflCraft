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

use mesh_algorithms::mesh2d::Mesh2;
use mesh_core::geometry::Vec3;
use mesh_core::units::Units;
use mesh_io::handoff::{CellFaces, HandoffMesh, Patch, patches_from_names};
use serde_json::Value;

pub use mesh_blocking::section::build::*;

use super::Section;
use super::settings::{BlockLayout, Plan, Sides};
use crate::patches::PatchRole;
use crate::{EngineError, ErrorCode};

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
    let made = mesh_blocking::section::build::propose(section, plan, out.keep_blocks)?;
    let blocks = made.blocks;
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
        report: made.report,
        files,
        blocks: Some(blocks.summary),
        layout: Some(made.layout),
        comparison: made.comparison,
    })
}
