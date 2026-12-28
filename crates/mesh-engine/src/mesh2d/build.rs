//! The 2D mesh of a section, extruded (PL-09 to PL-15, PL-34 to PL-40).
//!
//! The section is meshed in its plane and in its own unit: quad layers at
//! the walls, triangles in the rest (`mesh_algorithms::mesh2d`). Pushed
//! through the thickness, a triangle becomes a prism and a quad a
//! hexahedron; the boundaries of the section become the patches of the
//! mesh, and its two sides the patches `front` (the plane of the section)
//! and `back`.

use std::collections::HashMap;

use mesh_algorithms::mesh2d::quality::{self, Grades, Quality};
use mesh_algorithms::mesh2d::{Edge, Loop, Mesh2, Options, Outline, P2};
use mesh_core::geometry::Vec3;
use mesh_core::units::Units;
use mesh_io::handoff::{CellFaces, HandoffMesh, Patch, patches_from_names};
use serde_json::{Value, json};

use super::settings::{Plan, Sides};
use super::{Section, invalid};
use crate::patches::PatchRole;
use crate::{EngineError, ErrorCode};

/// The name of the method in the mesh's evidence.
pub const MESH2D_ALGORITHM: &str = "mesh2d_layers_frontal_delaunay_v1";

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

/// The 2D mesh of a section. A place where no valid mesh can be built is
/// an error that names it (PL-06); a folded cell never leaves here.
pub fn mesh(section: &Section, plan: &Plan) -> Result<(Mesh2, Quality), EngineError> {
    let options = Options {
        size: plan.size.clone(),
        layers: plan.layers.clone(),
        fan_above: plan.fan_above,
        smoothing: SMOOTHING,
        placement: mesh_algorithms::mesh2d::Placement::Frontal,
    };
    let refused = |r: mesh_algorithms::mesh2d::Refusal| {
        EngineError::new(
            ErrorCode::GenerationFailed,
            format!("the 2D mesh was not built: {r}"),
        )
    };
    let mesh = mesh_algorithms::mesh2d::mesh(&outline(section)?, &options).map_err(refused)?;
    quality::check(&mesh).map_err(refused)?;
    let measured = quality::measure(&mesh);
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
    Ok((mesh, measured))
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
pub fn report(section: &Section, plan: &Plan, mesh: &Mesh2, q: &Quality, cells: usize) -> Value {
    let curves = section.curves().unwrap_or_default();
    let boundaries: Vec<Value> = section
        .boundaries
        .iter()
        .zip(&plan.layers)
        .map(|(b, layers)| {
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
                "layers": layers.as_ref().map(|l| json!({
                    "count": l.count,
                    "first_height": l.first,
                    "growth": l.growth,
                    "height": l.total(),
                })),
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
    let layers = plan.levels.len() - 1;
    json!({
        "mesher": "2d",
        "algorithm": MESH2D_ALGORITHM,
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
}

/// Everything a 2D build is given beside the section.
pub struct Output<'a> {
    pub handoff: crate::handoff::HandoffFormat,
    pub paraview: bool,
    pub gmsh: bool,
    pub dir: &'a crate::MeshDirectory,
    pub name: &'a std::ffi::OsStr,
}

/// Mesh a section and write the bundle: the solver mesh in metres,
/// `report.json`, `mesh-evidence.json`, the section with its names
/// (`section.json`) and the picture `mesh.svg`.
pub fn generate(section: &Section, plan: &Plan, out: &Output<'_>) -> Result<Written, EngineError> {
    section.check()?;
    let (flat, q) = mesh(section, plan)?;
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
    let report = report(section, plan, &flat, &q, cells);
    if section.units != Units::Metres {
        solid.scale(section.units.metres());
    }
    let names: Vec<String> = section.boundaries.iter().map(|b| b.name.clone()).collect();
    let picture = mesh_algorithms::mesh2d::svg::svg(&flat, &names, 1600.0, None);
    let fail = crate::handoff::stream_error;
    let serial = |e: serde_json::Error| EngineError::new(ErrorCode::SerializationFailed, e);
    let json_report = serde_json::to_vec_pretty(&report).map_err(serial)?;
    let json_section = serde_json::to_vec_pretty(section).map_err(serial)?;
    let mut bundle = out
        .dir
        .bundle(out.name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    let algorithm = [("koflcraft_algorithm", MESH2D_ALGORITHM.to_string())];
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
    bundle
        .stream(out.handoff.file_name(), |w| {
            out.handoff.write(&solid, &algorithm, w)
        })
        .map_err(fail)?;
    let evidence = crate::handoff::evidence(&solid, MESH2D_ALGORITHM, bundle.files())?;
    bundle
        .stream(crate::handoff::MESH_EVIDENCE, |w| w.write_all(&evidence))
        .map_err(fail)?;
    let files = bundle.finish().into_iter().map(|f| f.0).collect();
    Ok(Written { report, files })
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
