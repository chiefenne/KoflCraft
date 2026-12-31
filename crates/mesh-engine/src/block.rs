//! The block-structured variant behind the engine (OBJ-21, BS-01..BS-14):
//! the grid of a block topology and the build of a validated hexahedral
//! mesh into a new bundle (BS-13, BS-14), and the facets and faces of a
//! topology's STL and STEP surfaces, read with the engine's readers.
//!
//! The topology file `koflcraft.block-topology` (BS-02), the templates
//! (BS-03), the check (BS-05) and the edits live in the crate
//! `mesh-blocking`, which MurmelCraft uses too (SW-21); what this module
//! had of them is passed on under the same names.

use std::collections::{BTreeMap, HashMap};
use std::ffi::OsStr;

use mesh_algorithms::block::grid::EdgeFollows;
use mesh_algorithms::block::smooth::{SmoothOptions, smooth};
use mesh_algorithms::block::variational::{
    Twins, VariationalOptions, reference_faces, smooth_variational_with, wall_angles,
};
use mesh_algorithms::block::{self as algo, BlockGrid};
use mesh_blocking::{issues_error, role_patches, wall_patches};
use mesh_core::block::{Exact, Surface};
use mesh_core::geometry::Vec3;
use mesh_core::units::Units;
use mesh_io::handoff::{PatchRole, patches_from_names};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::{EngineError, ErrorCode, MeshDirectory};

pub use mesh_blocking::{
    AirBoxInput, BlockError, BlockFile, CurveFile, DistributionFile, EdgeChoices, EdgeFile,
    ElementInput, EqualFins, FINNED_PIPE_TEMPLATE, FinInput, FinnedPipeInput, FinnedPipeMaterials,
    FinsInput, FixedPoint, InterfaceFile, JunctionFile, PatchFile, ProposalState, Reference,
    RevolutionFile, SectionInput, SurfaceFile, SurfaceShape, TOPOLOGY_FORMAT,
    TOPOLOGY_FORMAT_VERSION, TOPOLOGY_FORMAT_VERSIONS, TOPOLOGY_PAIR_VERSION,
    TOPOLOGY_PLAIN_VERSION, TOPOLOGY_ZONE_VERSION, TemplateConfig, Tie, TopologyFile, Way,
    ZoneFile, ZoneKind, cell_count, check, core_distribution, distribution_file, has_recipes,
    has_wall, surface_edges_json, template, template_with, zones_json,
};
pub const ALGORITHM: &str = "block_tfi_v1";
pub const ELLIPTIC_ALGORITHM: &str = "block_elliptic_v1";
pub const VARIATIONAL_ALGORITHM: &str = "block_variational_v1";
const MULTI_ELEMENT_TEMPLATE: &str = "multi_element_airfoil";
/// The control decay the elliptic smoother uses on a multi-element airfoil.
const MULTI_ELEMENT_DECAY: f64 = 0.8;
/// The sweeps the elliptic smoother may take on a multi-element airfoil.
const MULTI_ELEMENT_ITERATIONS: usize = 40_000;

/// The volume algorithm of a block mesh (BS-09, `mesher.block` of `kofl
/// mesh`), a choice separate from the topology.
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum VolumeAlgorithm {
    /// Transfinite interpolation only.
    #[default]
    Tfi,
    /// TFI, then Thompson–Thames–Mastin elliptic smoothing of every node
    /// off the boundary, across block faces.
    Elliptic {
        /// Orthogonality and first-spacing control at the faces of the
        /// patches with the role `wall` (default true).
        #[serde(default = "yes")]
        wall_orthogonality: bool,
        /// Let the wall nodes slide along curved walls (section contours,
        /// cylinder and torus surfaces) toward
        /// orthogonal, smooth grid lines; corners sharper than 30° stay
        /// fixed (default false). Needs `wall_orthogonality`.
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        wall_sliding: bool,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_iterations: Option<usize>,
    },
    /// TFI, then the fold-free variational smoother (B1): every node off
    /// the boundary, block corners and edges included, minimises one
    /// energy of orthogonal corners with the TFI spacing; boundary nodes
    /// slide on the geometry they lie on (B2).
    Variational {
        /// Orthogonality and first-spacing terms at the faces of the
        /// patches with the role `wall` (default true when there is one).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        wall_orthogonality: Option<bool>,
        /// Let boundary nodes slide on curved walls (default true): on the
        /// topology's cylinders and tori and on the curved TFI wall
        /// (airfoils, Coons faces), along the curve where two surfaces
        /// meet (a pipe rim, a tee's intersection), fixed where three
        /// meet. Nodes on flat pieces slide in their plane either way.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        wall_sliding: Option<bool>,
        /// Weight of the volume term against the shape term (default 1).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        volume_weight: Option<f64>,
        /// Weight of the wall orthogonality and spacing terms (default 10).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        wall_weight: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_iterations: Option<usize>,
    },
}

fn yes() -> bool {
    true
}
/// Cells and points of a sum of cell volumes and of the volume the boundary
/// encloses may differ by this fraction at most (rounding only).
pub const CONSERVATION_TOLERANCE: f64 = 1e-10;

fn invalid(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidBlockTopology, message)
}

fn a3(p: Vec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// Read the facets of every STL surface and the faces of every STEP
/// surface from `files` (the bytes of each file by the path the
/// topology names it with). Without this the build refuses those
/// surfaces as not read.
pub fn load_meshes(
    topology: &mut TopologyFile,
    files: &BTreeMap<String, Vec<u8>>,
) -> Result<(), EngineError> {
    let read = |name: &str| {
        files
            .get(name)
            .cloned()
            .ok_or_else(|| invalid(format!("{name} was not read")))
    };
    let mut loaded = Vec::new();
    let mut exact = Vec::new();
    let mut breps: HashMap<String, mesh_geometry::step::StepBrep> = HashMap::new();
    for s in &topology.surfaces {
        if let SurfaceShape::Step {
            file,
            bodies,
            faces,
        } = &s.shape
        {
            if !breps.contains_key(file) {
                let brep = mesh_geometry::step::read_step(&read(file)?)
                    .map_err(|e| invalid(format!("surface {}: {file}: {e}", s.name)))?;
                breps.insert(file.clone(), brep);
            }
            let brep = &breps[file];
            let chosen = step_faces(brep, bodies, faces)
                .map_err(|e| invalid(format!("surface {}: {file}: {e}", s.name)))?;
            let set = mesh_geometry::trimmed::FaceSet::new(brep, &chosen);
            if let Some((f, why)) = set.warnings.first() {
                return Err(invalid(format!(
                    "surface {}: {file}: face {f} cannot be trimmed: {why}",
                    s.name
                )));
            }
            let samples = set
                .sample_points()
                .into_iter()
                .map(mesh_geometry::step_exact::to_core)
                .collect();
            loaded.push((s.name.clone(), samples, Vec::new()));
            exact.push((
                s.name.clone(),
                Exact(std::sync::Arc::new(
                    mesh_geometry::step_exact::StepExact::new(set),
                )),
            ));
            continue;
        }
        let SurfaceShape::Stl {
            file,
            patch_map,
            patches,
        } = &s.shape
        else {
            continue;
        };
        let bytes = read(file)?;
        // every facet's corners and patch name; only a patch map needs
        // the closed shell (its facet order is the shell's)
        let (points, facets, names): (Vec<Vec3>, Vec<[usize; 3]>, Vec<String>) = match patch_map {
            Some(map) => {
                let map: crate::patches::PatchMap = serde_json::from_slice(&read(map)?)
                    .map_err(|e| invalid(format!("surface {}: patch map: {e}", s.name)))?;
                let ps = crate::patches::PatchSurface::import_at(&bytes, map.resolution, None)?;
                let names = ps.facet_names(&map)?;
                let facets = ps.surface.facets().iter().map(|f| f.triangle.vertices);
                (ps.surface.vertices().to_vec(), facets.collect(), names)
            }
            None if crate::surface::is_surface_file(&bytes) => {
                let f = crate::surface::read_surface_file(&bytes)?;
                (
                    f.points
                        .iter()
                        .map(|&[x, y, z]| Vec3::new(x, y, z))
                        .collect(),
                    f.triangles.clone(),
                    f.facet_patch
                        .iter()
                        .map(|&p| f.patches[p].name.clone())
                        .collect(),
                )
            }
            None => {
                let (points, triangles, patch_names) =
                    mesh_geometry::import_stl_facets(&bytes, mesh_geometry::StlOptions::default())
                        .map_err(|e| invalid(format!("surface {}: {file}: {e}", s.name)))?;
                (
                    points,
                    triangles.iter().map(|t| t.vertices).collect(),
                    triangles
                        .iter()
                        .map(|t| patch_names[t.patch.0].clone())
                        .collect(),
                )
            }
        };
        for p in patches {
            if !names.contains(p) {
                let mut known: Vec<&String> = names.iter().collect();
                known.sort_unstable();
                known.dedup();
                return Err(invalid(format!(
                    "surface {}: {file} has no patch {p} (it has {})",
                    s.name,
                    known
                        .iter()
                        .map(|n| n.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                )));
            }
        }
        let mut index = HashMap::new();
        let mut vertices = Vec::new();
        let mut triangles = Vec::new();
        for (f, name) in facets.iter().zip(&names) {
            if !patches.is_empty() && !patches.contains(name) {
                continue;
            }
            triangles.push(f.map(|v| {
                *index.entry(v).or_insert_with(|| {
                    vertices.push(points[v]);
                    vertices.len() - 1
                })
            }));
        }
        loaded.push((s.name.clone(), vertices, triangles));
    }
    topology.meshes = loaded;
    topology.exact = exact;
    Ok(())
}

/// What a STEP file holds for block surfaces (`step.inspect`): its unit
/// and precision, its bodies with their face numbers, and every face with
/// its surface kind and size, a point on it and its box (metres), so the
/// faces of a `step` surface can be chosen. Faces whose loops cannot be
/// trimmed say why.
pub fn inspect_step(bytes: &[u8]) -> Result<Value, EngineError> {
    use mesh_geometry::cad::CadSurface;
    let brep = mesh_geometry::step::read_step(bytes).map_err(invalid)?;
    let all: Vec<usize> = (0..brep.faces.len()).collect();
    let set = mesh_geometry::trimmed::FaceSet::new(&brep, &all);
    let a3 = |v: mesh_geometry::step::Vec3| [v.x, v.y, v.z];
    let faces: Vec<Value> = brep
        .faces
        .iter()
        .zip(&set.faces)
        .enumerate()
        .map(|(n, (f, t))| {
            let size = match &f.surface {
                CadSurface::Plane { frame } => json!({"normal": a3(frame.z)}),
                CadSurface::Cylinder { frame, radius } => {
                    json!({"radius": radius, "axis": a3(frame.z), "point": a3(frame.origin)})
                }
                CadSurface::Cone {
                    frame,
                    radius,
                    semi_angle,
                } => json!({"radius": radius, "semi_angle_deg": semi_angle.to_degrees(),
                             "axis": a3(frame.z), "point": a3(frame.origin)}),
                CadSurface::Sphere { frame, radius } => {
                    json!({"radius": radius, "centre": a3(frame.origin)})
                }
                CadSurface::Torus {
                    frame,
                    major,
                    minor,
                } => json!({"major": major, "minor": minor, "axis": a3(frame.z),
                             "centre": a3(frame.origin)}),
                CadSurface::Nurbs(b) => json!({"degrees": [b.degree_u, b.degree_v],
                                                "control_points": [b.count_u, b.count_v]}),
            };
            let mut entry = json!({
                "number": n,
                "name": f.name,
                "body": brep.bodies[f.body].name,
                "kind": f.surface.kind(),
                "surface": size,
                "loops": f.loops.len(),
                "edges": f.edges.len(),
                "box": {"min": a3(t.min), "max": a3(t.max)},
            });
            if let Some(p) = t.inside_point() {
                entry["point"] = json!(a3(p));
            }
            if let Some((_, why)) = set.warnings.iter().find(|w| w.0 == n) {
                entry["not_trimmed"] = json!(why);
            }
            entry
        })
        .collect();
    Ok(json!({
        "unit": brep.unit,
        "to_metre": brep.to_metre,
        "precision": brep.precision,
        "originating_system": brep.system,
        "bodies": brep.bodies.iter().map(|b| json!({
            "name": b.name, "part": b.part, "solid": b.solid, "faces": b.faces,
        })).collect::<Vec<_>>(),
        "faces": faces,
        "skipped": brep.skipped,
    }))
}

/// The file numbers of the faces a STEP surface selects: those of the
/// named bodies (all when none is named), of them those numbered (all
/// when none is).
pub fn step_faces(
    brep: &mesh_geometry::step::StepBrep,
    bodies: &[String],
    faces: &[usize],
) -> Result<Vec<usize>, String> {
    let mut chosen: Vec<usize> = Vec::new();
    if bodies.is_empty() {
        chosen.extend(0..brep.faces.len());
    } else {
        for name in bodies {
            let Some(b) = brep.body(name) else {
                return Err(format!(
                    "has no body {name} (it has {})",
                    brep.bodies
                        .iter()
                        .map(|b| b.name.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                ));
            };
            chosen.extend(&brep.bodies[b].faces);
        }
    }
    if !faces.is_empty() {
        for f in faces {
            if !chosen.contains(f) {
                return Err(format!(
                    "has no face {f}{}",
                    if bodies.is_empty() {
                        String::new()
                    } else {
                        format!(" in the bodies {}", bodies.join(", "))
                    }
                ));
            }
        }
        chosen = faces.to_vec();
    }
    chosen.sort_unstable();
    chosen.dedup();
    if chosen.is_empty() {
        return Err("selects no face".into());
    }
    Ok(chosen)
}

fn validation(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::ValidationFailed, message)
}

/// Build, validate and write a block-structured mesh into the new
/// directory `name`: `volume.vtu`, `mesh.msh` (MSH 4.1),
/// `foehncraft.vtu`, `report.json` and `mesh-evidence.json`.
pub fn generate(
    file: &TopologyFile,
    algorithm: &VolumeAlgorithm,
    dir: &MeshDirectory,
    name: &OsStr,
) -> Result<Value, EngineError> {
    generate_with(
        file,
        algorithm,
        crate::handoff::HandoffFormat::Vtu,
        crate::duct::ExtraFiles::ALL,
        false,
        dir,
        name,
    )
}

/// [`generate`] with the solver mesh in `handoff` and the viewer files
/// (`volume.vtu`, `mesh.msh`) only as `extra` asks (`kofl mesh`); with
/// `full_part`, the files hold the whole part made of turned copies of
/// the sector whose cut faces are the topology's periodic pair (BS-26).
pub fn generate_with(
    file: &TopologyFile,
    algorithm: &VolumeAlgorithm,
    handoff_format: crate::handoff::HandoffFormat,
    extra: crate::duct::ExtraFiles,
    full_part: bool,
    dir: &MeshDirectory,
    name: &OsStr,
) -> Result<Value, EngineError> {
    let (mut grid, smoothing, tfi) = grid_with_tfi(file, algorithm)?;
    let (mut report, mut handoff, mut structure) = validate(file, &grid)?;
    if full_part {
        if !file.interfaces.is_empty() {
            return Err(validation(
                "the full part is made from a sector without non-conformal interfaces",
            ));
        }
        if extra.gmsh {
            return Err(validation(
                "the full part is written for FoehnCraft and ParaView; mesh.msh holds one sector only (output.gmsh false)",
            ));
        }
        let paired = crate::block_periodic::nodes(file, &grid)?;
        let (full, copies) = crate::block_periodic::full_part(&handoff, &paired)?;
        let summary = full.summary();
        if summary.inverted_faces > 0 {
            return Err(validation(format!(
                "the full part has {} interior faces with S·d ≤ 0",
                summary.inverted_faces
            )));
        }
        report["full_part"] = copies;
        report["summary"] = json!(summary);
        structure["copies"] = report["full_part"]["copies"].clone();
        structure["cell_order"] = json!(
            "copy by copy round the axis; inside a copy as in the sector: block by block, inside a block i fastest, then j, then k"
        );
        handoff = full;
    }
    report["volume_algorithm"] = json!(algorithm);
    report["algorithm"] = json!(algorithm_name(algorithm));
    report["smoothing"] = smoothing;
    report["surface_deviation"] = surface_deviation(file, &grid);
    if !file.revolutions.is_empty() {
        report["revolutions"] = revolution_deviation(file, &grid, &tfi);
    }
    if extra.units != Units::Metres {
        report["units"] = crate::duct::units_report(extra.units);
        let metres = extra.units.metres();
        handoff.scale(metres);
        for p in &mut grid.points {
            *p = *p * metres;
        }
    }
    let json_report = serde_json::to_vec_pretty(&report)
        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    let fail = crate::handoff::stream_error;
    let mut bundle = dir
        .bundle(name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    if extra.paraview {
        if file.interfaces.is_empty() && !full_part {
            bundle
                .stream("volume.vtu", |w| mesh_io::block::write_volume(&grid, w))
                .map_err(fail)?;
        } else {
            // non-conformal interfaces (BS-16): the joined polyhedral mesh
            bundle
                .stream("volume.vtu", |w| {
                    crate::handoff::HandoffFormat::Vtu.write(&handoff, &[], w)
                })
                .map_err(fail)?;
        }
    }
    if extra.gmsh {
        if file.interfaces.is_empty() {
            bundle
                .stream("mesh.msh", |w| {
                    mesh_io::block::write_gmsh(
                        &grid,
                        &handoff.patches,
                        mesh_io::GmshVersion::V4_1,
                        w,
                    )
                })
                .map_err(fail)?;
        } else {
            bundle
                .stream("mesh.msh", |w| {
                    mesh_io::block_join::write_gmsh_joined(
                        &grid,
                        &handoff,
                        mesh_io::GmshVersion::V4_1,
                        w,
                    )
                })
                .map_err(fail)?;
        }
    }
    let mut metadata = vec![("koflcraft_algorithm", algorithm_name(algorithm).to_string())];
    metadata.extend(handoff.zone_metadata());
    bundle
        .stream(handoff_format.file_name(), |w| {
            handoff_format.write(&handoff, &metadata, w)
        })
        .map_err(fail)?;
    bundle
        .stream("report.json", |w| w.write_all(&json_report))
        .map_err(fail)?;
    let evidence = crate::handoff::evidence_with(
        &handoff,
        algorithm_name(algorithm),
        bundle.files(),
        Some(structure),
    )?;
    bundle
        .stream(crate::handoff::MESH_EVIDENCE, |w| w.write_all(&evidence))
        .map_err(fail)?;
    bundle.finish();
    Ok(report)
}

fn algorithm_name(algorithm: &VolumeAlgorithm) -> &'static str {
    match algorithm {
        VolumeAlgorithm::Tfi => ALGORITHM,
        VolumeAlgorithm::Elliptic { .. } => ELLIPTIC_ALGORITHM,
        VolumeAlgorithm::Variational { .. } => VARIATIONAL_ALGORITHM,
    }
}

/// Whether the interpolated grid of this topology is the one its template
/// was laid out for. The grid of a finned pipe is graded line by line; the
/// smoothers take minutes for its millimetre fins and thin cells and move
/// next to nothing.
pub fn laid_out_for_tfi(file: &TopologyFile) -> bool {
    file.reference
        .as_ref()
        .is_some_and(|r| r.template == FINNED_PIPE_TEMPLATE)
}

/// Set the second side of every periodic pair to the image of the first
/// and say so in the smoother's report: the pair, its nodes and the
/// largest move.
fn close_pairs(
    file: &TopologyFile,
    grid: &mut BlockGrid,
    paired: &[crate::block_periodic::PairNodes],
    report: &mut Value,
) {
    if paired.is_empty() {
        return;
    }
    let moves = crate::block_periodic::close(grid, paired);
    report["periodic"] = paired
        .iter()
        .zip(moves)
        .map(|(p, m)| {
            json!({
                "patches": [file.patches[p.pair.a].name, file.patches[p.pair.b].name],
                "nodes": p.twin.len(),
                "largest_move": m,
            })
        })
        .collect();
}
/// How far the grid of each revolution is from rotational symmetry: its
/// nodes in rings (the nodes that share a meridian position in the TFI
/// grid `tfi`, at every azimuth), the largest spread of a ring's radius
/// and axial position after the grid algorithm, and the largest distance
/// of a node from its TFI meridian plane (from the axis for a node on
/// it). In metres.
pub fn revolution_deviation(file: &TopologyFile, grid: &BlockGrid, tfi: &[Vec3]) -> Value {
    let mut out = Vec::new();
    for (spec, r) in file.revolutions.iter().zip(file.revolutions(grid)) {
        let Some(a) = algo::attach::unit(r.axis) else {
            continue;
        };
        let reach = r
            .nodes
            .iter()
            .map(|&v| (tfi[v] - r.point).length())
            .fold(0.0f64, f64::max)
            .max(f64::MIN_POSITIVE);
        let (mut off_max, mut off_at) = (0.0f64, None);
        for &v in &r.nodes {
            let d0 = tfi[v] - r.point;
            let radial0 = d0 - a * d0.dot(a);
            let d = grid.points[v] - r.point;
            let off = match algo::attach::unit(radial0) {
                Some(e) if radial0.length() > 1e-9 * reach => d.dot(a.cross(e)).abs(),
                _ => (d - a * d.dot(a)).length(),
            };
            if off > off_max {
                off_max = off;
                off_at = Some(a3(grid.points[v]));
            }
        }
        let rings = algo::attach::rings(tfi, &r);
        let (mut rho_spread, mut s_spread, mut ringed) = (0.0f64, 0.0f64, 0);
        let mut spread_at = None;
        let mut count = 0;
        for nodes in &rings {
            count += 1;
            ringed += nodes.len();
            let (mut rlo, mut rhi, mut slo, mut shi) = (
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            );
            for &v in nodes {
                let d = grid.points[v] - r.point;
                let s = d.dot(a);
                let rho = (d - a * s).length();
                (rlo, rhi, slo, shi) = (rlo.min(rho), rhi.max(rho), slo.min(s), shi.max(s));
            }
            if (rhi - rlo).max(shi - slo) > rho_spread.max(s_spread) {
                spread_at = Some(a3(grid.points[nodes[0]]));
            }
            rho_spread = rho_spread.max(rhi - rlo);
            s_spread = s_spread.max(shi - slo);
        }
        out.push(json!({
            "name": spec.name, "nodes": r.nodes.len(), "rings": count, "nodes_in_rings": ringed,
            "off_meridian": {"max": off_max, "at": off_at},
            "ring_spread": {"radius": rho_spread, "axial": s_spread, "at": spread_at},
        }));
    }
    Value::Array(out)
}

/// The grid of a topology with the chosen volume algorithm, and what the
/// smoother did (for TFI: the wall angles of the TFI grid).
pub fn grid(
    file: &TopologyFile,
    algorithm: &VolumeAlgorithm,
) -> Result<(BlockGrid, Value), EngineError> {
    grid_with_tfi(file, algorithm).map(|(g, s, _)| (g, s))
}

/// [`grid`], and the TFI grid's points when the topology has revolutions
/// (for [`revolution_deviation`]; empty otherwise).
pub fn grid_with_tfi(
    file: &TopologyFile,
    algorithm: &VolumeAlgorithm,
) -> Result<(BlockGrid, Value, Vec<Vec3>), EngineError> {
    let t = file.topology()?;
    let mut grid = algo::build(&t).map_err(issues_error)?;
    // the nodes of each pair's two sides, before the smoother moves them
    let paired = crate::block_periodic::nodes(file, &grid)?;
    let tfi = if file.revolutions.is_empty() {
        Vec::new()
    } else {
        grid.points.clone()
    };
    let walls = wall_patches(file);
    if let VolumeAlgorithm::Variational { .. } = algorithm {
        let (mut grid, mut report) = variational_grid(file, grid, walls, &paired, algorithm)?;
        close_pairs(file, &mut grid, &paired, &mut report);
        return Ok((grid, report, tfi));
    }
    if matches!(algorithm, VolumeAlgorithm::Elliptic { .. }) && !file.revolutions.is_empty() {
        // BS-12: a request the algorithm cannot honour is refused
        return Err(EngineError::new(
            ErrorCode::InvalidArguments,
            "the elliptic grid does not hold nodes on the meridian planes of the topology's revolutions; use {\"kind\": \"variational\"} (the default) or {\"kind\": \"tfi\"}",
        ));
    }
    let mut options = SmoothOptions {
        wall_patches: walls.clone(),
        sliding_patches: role_patches(file, PatchRole::Symmetry),
        ..SmoothOptions::default()
    };
    if file
        .reference
        .as_ref()
        .is_some_and(|r| r.template == MULTI_ELEMENT_TEMPLATE)
    {
        // The slots between the elements hold long, thin blocks whose
        // controls oscillate with the default decay; a faster decay keeps
        // them near the walls, and they settle in more sweeps.
        options.decay = MULTI_ELEMENT_DECAY;
        options.max_iterations = MULTI_ELEMENT_ITERATIONS;
    }
    match *algorithm {
        VolumeAlgorithm::Tfi | VolumeAlgorithm::Variational { .. } => options.max_iterations = 0,
        VolumeAlgorithm::Elliptic {
            wall_orthogonality,
            wall_sliding,
            max_iterations,
        } => {
            if wall_sliding && !wall_orthogonality {
                return Err(EngineError::new(
                    ErrorCode::InvalidArguments,
                    "wall_sliding needs wall_orthogonality; set wall_orthogonality to true or wall_sliding to false",
                ));
            }
            if wall_sliding && !t.meshes.is_empty() {
                return Err(EngineError::new(
                    ErrorCode::InvalidArguments,
                    "wall_sliding of the elliptic grid does not follow STL surfaces; use {\"kind\": \"variational\"} (the default), whose wall nodes slide on them, or set wall_sliding to false",
                ));
            }
            options.slide_walls = wall_sliding;
            if wall_orthogonality && walls.is_empty() {
                // BS-12: a request the algorithm cannot honour is refused
                return Err(EngineError::new(
                    ErrorCode::InvalidArguments,
                    "wall_orthogonality needs a patch with the role wall; set wall_orthogonality to false or give a patch that role",
                ));
            }
            if !wall_orthogonality {
                options.wall_patches.clear();
            }
            if let Some(n) = max_iterations {
                options.max_iterations = n;
            }
        }
    }
    let unfolded =
        if matches!(algorithm, VolumeAlgorithm::Tfi) && algo::variational::has_folds(&grid) {
            let options = smoother_options(file, &grid, &paired, true)?;
            unfold(&mut grid, &options)?
        } else {
            None
        };
    let s = smooth(&mut grid, &options)
        .map_err(|e| EngineError::new(ErrorCode::GenerationFailed, e))?;
    if options.max_iterations > 0 && !s.converged {
        return Err(EngineError::new(
            ErrorCode::GenerationFailed,
            format!(
                "elliptic smoothing did not converge in {} iterations (last change {:e} of the shortest edge); raise max_iterations or use kind tfi (for kofl mesh: \"mesher\": {{\"block\": {{\"kind\": \"tfi\"}}}} in the settings)",
                s.iterations, s.last_change
            ),
        ));
    }
    let mut report = json!({
        "iterations": s.iterations, "converged": s.converged, "last_change": s.last_change,
        "moved_block_nodes": if options.max_iterations > 0 { s.block_nodes } else { 0 },
        "moved_face_nodes": if options.max_iterations > 0 { s.face_nodes } else { 0 },
        "moved_edge_nodes": if options.max_iterations > 0 { s.edge_nodes } else { 0 },
        "moved_vertex_nodes": if options.max_iterations > 0 { s.vertex_nodes } else { 0 },
        "sliding_patches": s.sliding_patches,
        "moved_sliding_nodes": if options.max_iterations > 0 { s.sliding_nodes } else { 0 },
        "wall_faces": s.wall_faces,
        "wall_angle_deg": {"max_tfi": s.wall_angle_max_before, "max": s.wall_angle_max_after,
                           "mean_tfi": s.wall_angle_mean_before, "mean": s.wall_angle_mean_after},
        "first_spacing_change": s.first_spacing_change,
        "contour_nodes": s.contour_nodes,
        "contour_slide_max": s.contour_slide_max,
    });
    if let Some(u) = unfolded {
        report["unfolded"] = u;
    }
    close_pairs(file, &mut grid, &paired, &mut report);
    Ok((grid, report, tfi))
}

/// How far the grid's nodes on each surface of the topology are from it
/// (BS-07): per surface its kind, node count and largest and mean
/// distance; for an STL surface from the input facets as read and from
/// the smooth (Phong) surface the nodes slide on, with the largest
/// relative to the STL's bounding-box diagonal.
pub fn surface_deviation(file: &TopologyFile, grid: &BlockGrid) -> Value {
    let mut out = Vec::new();
    for (sn, spec) in file.surfaces.iter().enumerate() {
        let mut nodes: Vec<usize> = grid
            .boundary
            .iter()
            .zip(&grid.boundary_surfaces)
            .filter(|(_, s)| **s == Some(sn))
            .flat_map(|((q, _, _), _)| *q)
            .collect();
        nodes.sort_unstable();
        nodes.dedup();
        // the largest, where it is, and the mean
        let stats_at = |d: &dyn Fn(Vec3) -> Option<f64>| {
            let (mut max, mut at, mut sum, mut count) = (0.0f64, None, 0.0, 0usize);
            for &v in &nodes {
                if let Some(x) = d(grid.points[v]) {
                    if at.is_none() || x > max {
                        max = x;
                        at = Some(grid.points[v]);
                    }
                    sum += x;
                    count += 1;
                }
            }
            (max, at, if count > 0 { sum / count as f64 } else { 0.0 })
        };
        let stats = |d: &dyn Fn(Vec3) -> Option<f64>| {
            let (max, _, mean) = stats_at(d);
            (max, mean)
        };
        let entry = match grid.surfaces.get(sn) {
            Some(Surface::Mesh { index }) => {
                let Some(tri) = grid.meshes.get(*index) else {
                    continue;
                };
                if tri.is_exact() {
                    let (max, at, mean) =
                        stats_at(&|p| tri.closest(p).map(|(q, _)| (q - p).length()));
                    let at = at.map(|p| [p.x, p.y, p.z]);
                    let mut entry = json!({"name": spec.name, "kind": "step", "nodes": nodes.len(),
                                           "from_exact_faces": {"max": max, "at": at, "mean": mean}});
                    entry["grid_faces"] = grid_face_deviation(grid, sn, tri);
                    out.push(entry);
                    continue;
                }
                let diagonal = file.meshes.get(*index).map_or(0.0, |(_, vs, _)| {
                    let Some(&first) = vs.first() else { return 0.0 };
                    let (mut lo, mut hi) = (first, first);
                    for v in vs {
                        lo = Vec3::new(lo.x.min(v.x), lo.y.min(v.y), lo.z.min(v.z));
                        hi = Vec3::new(hi.x.max(v.x), hi.y.max(v.y), hi.z.max(v.z));
                    }
                    (hi - lo).length()
                });
                let (fmax, fmean) = stats(&|p| tri.flat_distance(p));
                let (smax, smean) = stats(&|p| tri.closest(p).map(|(q, _)| (q - p).length()));
                json!({"name": spec.name, "kind": "stl", "nodes": nodes.len(),
                       "from_facets": {"max": fmax, "mean": fmean,
                                       "max_of_diagonal": if diagonal > 0.0 { fmax / diagonal } else { 0.0 }},
                       "from_smooth_surface": {"max": smax, "mean": smean},
                       "grid_faces": grid_face_deviation(grid, sn, tri)})
            }
            Some(surface) => {
                let (max, mean) = stats(&|p| Some((surface.project(p) - p).length()));
                let kind = match surface {
                    Surface::Cylinder { .. } => "cylinder",
                    Surface::Torus { .. } => "torus",
                    Surface::Mesh { .. } => "stl",
                };
                json!({"name": spec.name, "kind": kind, "nodes": nodes.len(),
                       "max": max, "mean": mean})
            }
            None => continue,
        };
        out.push(entry);
    }
    Value::Array(out)
}

/// How far the grid's boundary faces on surface `sn` are from it: the
/// distance of each quad's centre (the mean of its corners, where a face
/// that cuts across an edge or a corner is farthest from the surface), the
/// largest anywhere, and for each relaxed edge where the faces meet at an
/// angle (keep or relax, B2 step 3) the largest among the quads whose
/// centre is within one cell of it: what crossing the edge costs.
fn grid_face_deviation(grid: &BlockGrid, sn: usize, tri: &algo::attach::TriSurface) -> Value {
    let centres: Vec<(Vec3, f64)> = grid
        .boundary
        .iter()
        .zip(&grid.boundary_surfaces)
        .filter(|(_, s)| **s == Some(sn))
        .map(|((q, _, _), _)| {
            let p = q.map(|v| grid.points[v]);
            let c = (p[0] + p[1] + p[2] + p[3]) * 0.25;
            let size = ((p[2] - p[0]).length() + (p[3] - p[1]).length()) * 0.5;
            (c, size)
        })
        .collect();
    let dev: Vec<f64> = centres
        .iter()
        .map(|(c, _)| tri.closest(*c).map_or(0.0, |(q, _)| (q - *c).length()))
        .collect();
    let (mut max, mut at) = (0.0f64, Vec3::ZERO);
    for (k, d) in dev.iter().enumerate() {
        if *d > max {
            max = *d;
            at = centres[k].0;
        }
    }
    let mean = if dev.is_empty() {
        0.0
    } else {
        dev.iter().sum::<f64>() / dev.len() as f64
    };
    let mut relaxed = Vec::new();
    for e in tri.edge_classes().unwrap_or_default() {
        if e.class != algo::edges::EdgeClass::Relax || e.angle_deg < algo::edges::TANGENT_DEG {
            continue;
        }
        let Some(curve) = tri.edge_curve(e.id) else {
            continue;
        };
        let mut worst = 0.0f64;
        let mut quads = 0usize;
        for (k, (c, size)) in centres.iter().enumerate() {
            if curve
                .closest(*c)
                .is_some_and(|q| (q.point - *c).length() <= *size)
            {
                worst = worst.max(dev[k]);
                quads += 1;
            }
        }
        relaxed.push(
            json!({"id": e.id, "angle_deg": e.angle_deg, "reason": e.reason,
                            "quads": quads, "max": worst}),
        );
    }
    json!({"quad_centres": {"max": max, "mean": mean, "at": a3(at)},
           "across_relaxed_edges": relaxed})
}

/// The grid of the variational smoother and its report.
fn variational_grid(
    file: &TopologyFile,
    mut grid: BlockGrid,
    walls: Vec<usize>,
    paired: &[crate::block_periodic::PairNodes],
    algorithm: &VolumeAlgorithm,
) -> Result<(BlockGrid, Value), EngineError> {
    let VolumeAlgorithm::Variational {
        wall_orthogonality,
        wall_sliding,
        volume_weight,
        wall_weight,
        max_iterations,
    } = *algorithm
    else {
        return Err(EngineError::new(
            ErrorCode::InvalidArguments,
            "the variational grid needs the variational algorithm",
        ));
    };
    let wall_sliding = wall_sliding.unwrap_or(true);
    // a contact between a solid and a fluid is a wall for the fluid
    let solids = file.solids();
    let contact_walls = !solids.is_empty() && {
        let contacts = grid.contacts();
        let solid = |d: usize| solids.contains(&contacts.domains[d]);
        let wall = |c: &algo::grid::ContactQuad| solid(c.domains[0]) != solid(c.domains[1]);
        contacts.quads.iter().any(wall)
    };
    let any_wall = !walls.is_empty() || contact_walls;
    let use_walls = wall_orthogonality.unwrap_or(any_wall);
    if use_walls && !any_wall {
        // BS-12: a request the algorithm cannot honour is refused
        return Err(EngineError::new(
            ErrorCode::InvalidArguments,
            "wall_orthogonality needs a patch with the role wall or a solid zone beside a fluid one; set wall_orthogonality to false or give a patch that role",
        ));
    }
    let mut options = smoother_options(file, &grid, paired, wall_sliding)?;
    if use_walls {
        options.wall_patches = walls.clone();
        options.solid_domains = solids.clone();
    }
    if let Some(l) = volume_weight {
        options.lambda = l;
    }
    if let Some(w) = wall_weight {
        options.wall_weight = w;
        options.spacing_weight = w;
    }
    if let Some(n) = max_iterations {
        options.max_iterations = n;
    }
    let before = wall_angles(&grid, &walls, &solids, &options.sliding_patches);
    let unfolded = unfold(&mut grid, &options)?;
    let s = match crate::progress::sink() {
        None => smooth_variational_with(&mut grid, &options, &mut |_| {}),
        Some(show) => {
            let mut ticker = crate::progress::Ticker::new(crate::progress::EVERY, show);
            let mut last = None;
            // the rate from the first step on (the setup before it is no step)
            let mut first = None;
            let s = smooth_variational_with(&mut grid, &options, &mut |step| {
                last = Some(*step);
                let (t1, i1) = *first.get_or_insert((ticker.gone(), step.iterations));
                ticker.tick(|gone| {
                    let per_step = match step.iterations - i1 {
                        0 => gone / step.iterations.max(1) as u32,
                        n => gone.saturating_sub(t1) / n as u32,
                    };
                    crate::progress::smoother_line(step, gone, per_step)
                });
            });
            if ticker.shown()
                && let Some(step) = last
            {
                show(&format!(
                    "progress: smoothing done after {} steps in {}",
                    step.iterations,
                    crate::progress::clock(ticker.gone())
                ));
            }
            s
        }
    }
    .map_err(|e| EngineError::new(ErrorCode::GenerationFailed, e))?;
    if s.min_det_after <= 0.0 {
        return Err(EngineError::new(
            ErrorCode::GenerationFailed,
            format!(
                "variational smoothing left a folded hexahedron corner (smallest det J {:e}); use kind tfi or elliptic",
                s.min_det_after
            ),
        ));
    }
    let after = wall_angles(&grid, &walls, &solids, &options.sliding_patches);
    let mut report = json!({
        "iterations": s.iterations, "outer_steps": s.outer_steps, "converged": s.converged,
        "energy": {"tfi": s.energy_before, "final": s.energy_after},
        "min_corner_det": {"tfi": s.min_det_before, "final": s.min_det_after},
        "epsilon": s.epsilon,
        "nodes": {"free": s.free_nodes, "in_plane": s.plane_nodes, "on_line": s.line_nodes,
                  "fixed": s.fixed_nodes, "on_curved_walls": s.curved_nodes,
                  "on_creases": s.crease_nodes, "held_on_creases": s.crease_held,
                  "on_meridians": s.meridian_nodes, "held_on_meridians": s.meridian_held,
                  "in_tied_rings": s.tied_nodes},
        "tied_rings": s.tied_rings,
        "untied_rings": s.untied_rings,
        "periodic_nodes": {"moved_with_their_twins": s.tied_twins, "left_apart": s.untied_twins},
        "curved_pieces": s.curved_pieces,
        "curved_pieces_on_fine_faces": s.fine_pieces,
        "wall_lines": s.wall_lines,
        "contacts": {"surfaces": s.contact_pieces, "nodes": s.contact_nodes},
        "threads": s.threads,
        "wall_angle_deg": {"max_tfi": before.0, "max": after.0, "mean_tfi": before.1, "mean": after.1},
    });
    if let Some(u) = unfolded {
        report["unfolded"] = u;
    }
    Ok((grid, report))
}

/// How the nodes of a grid may move: the options of the variational
/// smoother that follow from the topology.
fn smoother_options(
    file: &TopologyFile,
    grid: &BlockGrid,
    paired: &[crate::block_periodic::PairNodes],
    slide_curved: bool,
) -> Result<VariationalOptions, EngineError> {
    Ok(VariationalOptions {
        sliding_patches: role_patches(file, PatchRole::Symmetry),
        slide_curved,
        fine_faces: if slide_curved {
            reference_faces(&file.topology()?, grid)
        } else {
            Vec::new()
        },
        revolutions: file.revolutions(grid),
        // the two sides of a periodic pair move as one: smoothed apart,
        // the cells of the second side would be bent when it is set back
        // onto the first's image
        twins: paired
            .iter()
            .map(|p| Twins {
                turn: [
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                ]
                .map(|e| p.pair.motion.turn(e)),
                nodes: p.twin.iter().map(|(&b, &a)| (a, b)).collect(),
            })
            .collect(),
        ..VariationalOptions::default()
    })
}

/// Unfold the places of the grid with folded cells
/// ([`algo::variational::untangle`]) and say what moved; nothing for a grid
/// without a folded cell.
fn unfold(
    grid: &mut BlockGrid,
    options: &VariationalOptions,
) -> Result<Option<Value>, EngineError> {
    if !algo::variational::has_folds(grid) {
        return Ok(None);
    }
    if let Some(show) = crate::progress::sink() {
        show("progress: repairing the places with folded cells");
    }
    let t0 = std::time::Instant::now();
    let u = algo::variational::untangle(grid, options)
        .map_err(|e| EngineError::new(ErrorCode::GenerationFailed, e))?;
    eprintln!("S6 {u:?} {:?}", t0.elapsed());
    Ok((u.folded_before > 0).then(|| {
        json!({"folded_cells": {"before": u.folded_before, "after": u.folded_after},
               "places": u.patches, "moved_nodes": u.moved, "farthest_move": u.farthest})
    }))
}

/// Contacts between two fluid zones (MD-08): the topology gives the two
/// zones and a shared face, which is right for two parts of one fluid (a
/// rotor and its casing) and a leak between two separate ones, so each is
/// named with its area.
fn undeclared_fluid_contacts(
    file: &TopologyFile,
    summary: &mesh_io::handoff::HandoffSummary,
) -> Vec<Value> {
    let fluid = |name: &String| {
        file.zones
            .iter()
            .any(|z| z.name == *name && z.kind == ZoneKind::Fluid)
    };
    summary
        .contacts
        .iter()
        .filter(|c| c.zones.iter().all(fluid))
        .map(|c| {
            json!({"zones": c.zones, "faces": c.faces, "area": c.area,
                   "note": "two fluid zones touch: flow passes between them"})
        })
        .collect()
}

/// The overlay snap at non-conformal interfaces, relative to the shortest
/// edge at a point (card B of step 3, 2026-11-28).
const INTERFACE_SNAP: f64 = 0.02;

/// The checks of BS-13 and the report; the hand-off mesh is the conforming
/// face-based mesh every writer of FoehnCraft files uses.
pub(crate) fn validate(
    file: &TopologyFile,
    grid: &BlockGrid,
) -> Result<(Value, mesh_io::handoff::HandoffMesh, Value), EngineError> {
    let quality = grid.quality();
    if let Some(q) = quality
        .iter()
        .find(|q| q.min_jacobian.is_nan() || q.min_jacobian <= 0.0)
    {
        return Err(validation(format!(
            "block {} has a hexahedron with the corner Jacobian {:e}; the volume algorithm folds this block",
            q.block, q.min_jacobian
        )));
    }
    let volumes = grid.volumes();
    let total: f64 = volumes.iter().sum();
    let enclosed = grid.boundary_volume();
    let conservation = (total / enclosed - 1.0).abs();
    if conservation.is_nan() || conservation > CONSERVATION_TOLERANCE {
        return Err(validation(format!(
            "cell volumes sum to {total:e} but the boundary encloses {enclosed:e}"
        )));
    }
    // a periodic patch is only a pair when its faces match its partner's
    // node for node (BS-26, FC-13): never write one that only says so
    let pairs = crate::block_periodic::pairs(file)?;
    let names: Vec<&str> = file.patches.iter().map(|p| p.name.as_str()).collect();
    let mut patches = patches_from_names(&names);
    for (patch, f) in patches.iter_mut().zip(&file.patches) {
        if let Some(role) = f.role {
            patch.role = role;
        }
    }
    let (mut handoff, joins) = if file.interfaces.is_empty() {
        let h = mesh_io::block::handoff(grid, patches)
            .map_err(|e| EngineError::new(ErrorCode::InvalidConnectivity, e))?;
        (h, Vec::new())
    } else {
        let index = |name: &str| {
            file.patches
                .iter()
                .position(|p| p.name == name)
                .ok_or_else(|| validation(format!("an interface names the unknown patch {name}")))
        };
        let interfaces = file
            .interfaces
            .iter()
            .map(|i| {
                Ok(mesh_io::block_join::Interface {
                    coarse: index(&i.coarse)?,
                    fine: index(&i.fine)?,
                })
            })
            .collect::<Result<Vec<_>, EngineError>>()?;
        mesh_io::block_join::handoff_joined(grid, patches, &interfaces, INTERFACE_SNAP)
            .map_err(|e| EngineError::new(ErrorCode::InvalidConnectivity, e))?
    };
    handoff.zone_tags = file.zone_tags(&handoff.zones);
    let periodic = crate::block_periodic::check(file, &handoff, &pairs)?;
    let summary = handoff.summary();
    if summary.inverted_faces > 0 {
        return Err(validation(format!(
            "{} interior faces have S·d ≤ 0",
            summary.inverted_faces
        )));
    }
    let blocks: Vec<Value> = grid
        .blocks
        .iter()
        .zip(&quality)
        .map(|(r, q)| {
            json!({
                "block": r.block, "domain": r.domain, "cells": r.cells,
                "first_cell": r.first_cell, "cell_count": r.cells.iter().product::<usize>(),
                "min_jacobian": q.min_jacobian, "min_scaled_jacobian": q.min_scaled_jacobian,
                "max_aspect_ratio": q.max_aspect_ratio,
            })
        })
        .collect();
    let structure = json!({
        "cell_order": "block by block; inside a block i fastest, then j, then k",
        "blocks": grid.blocks.iter().map(|r| json!({
            "block": r.block, "domain": r.domain, "cells": r.cells, "first_cell": r.first_cell
        })).collect::<Vec<_>>(),
    });
    let min_volume = volumes.iter().copied().fold(f64::INFINITY, f64::min);
    let reference = file.reference.as_ref().map(|r| {
        json!({
            "template": r.template,
            "analytic_volume": r.analytic_volume,
            "relative_deviation": total / r.analytic_volume - 1.0,
        })
    });
    let report = json!({
        "format": "koflcraft.block-report",
        "format_version": "1.0",
        "algorithm": ALGORITHM,
        "cells": grid.hexes.len(),
        "points": grid.points.len(),
        "volume": total,
        "boundary_volume": enclosed,
        "relative_conservation_error": conservation,
        "min_cell_volume": min_volume,
        "min_scaled_jacobian": quality.iter().map(|q| q.min_scaled_jacobian).fold(f64::INFINITY, f64::min),
        "max_aspect_ratio": quality.iter().map(|q| q.max_aspect_ratio).fold(1.0, f64::max),
        "reference": reference,
        "blocks": blocks,
        "edges": grid.edges.iter().map(|e| {
            let mut entry = json!({
                "vertices": e.vertices, "cells": e.cells, "length": e.length,
                "first_spacing": e.first_spacing, "last_spacing": e.last_spacing,
                "max_growth": e.max_growth,
            });
            // a straight edge put on an STL or STEP surface (B2 part 3)
            if let Some(note) = &e.note {
                entry["note"] = json!(note);
            }
            if let Some(f) = e.follows {
                entry["follows"] = json!(match f {
                    EdgeFollows::FeatureCurve => "stl_crease",
                    EdgeFollows::Surface => "stl_surface",
                    EdgeFollows::CadEdge => "cad_edge",
                    EdgeFollows::CadSurface => "cad_surface",
                });
            }
            entry
        }).collect::<Vec<_>>(),
        "undeclared_fluid_contacts": undeclared_fluid_contacts(file, &summary),
        "summary": summary,
        "interfaces": joins,
        "periodic": periodic,
        "polyhedra": mesh_io::block_join::polyhedral_cells(&handoff).iter().filter(|&&p| p).count(),
        "checks": [
            "topology: indices, right-handed blocks, count chains, faces, patches",
            "every hexahedron corner Jacobian positive",
            "sum of cell volumes equals the volume the boundary encloses",
            "conforming faces, closed cells, positive volumes (hand-off mesh)",
            "no interior face with S·d ≤ 0",
            "each periodic pair's second side the image of its first, face for face and node for node (FC-13)"
        ],
    });
    Ok((report, handoff, structure))
}

#[cfg(test)]
mod tests {
    use super::*;
    use mesh_blocking::edit::Change;
    use mesh_blocking::fixtures::{tet_on_box, turned, two_layers};
    use mesh_blocking::insert::{InsertOptions, MIN_SCALED_JACOBIAN, insert_prism_splits};
    use mesh_blocking::tet::{Join, split_tet};
    use mesh_blocking::triangle::{RowStop, split_triangle, split_triangle_with};

    /// volume, patches and zone; the evidence names the block ranges.
    #[test]
    fn pipe_validates_for_foehncraft() {
        let file = template(&TemplateConfig::PipeOgrid {
            radius: 0.5,
            length: 2.0,
            core_fraction: None,
            core_cells: 6,
            radial_cells: 4,
            axial_cells: 5,
            wall_spacing: Some(0.01),
        })
        .unwrap();
        let (grid, _) = super::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
        let (report, handoff, structure) = validate(&file, &grid).unwrap();
        let s = handoff.summary();
        assert_eq!(s.cells, 5 * (36 + 4 * 24));
        assert!((s.total_volume / report["volume"].as_f64().unwrap() - 1.0).abs() < 1e-12);
        assert_eq!(s.zones.len(), 1);
        let names: Vec<_> = s.patches.iter().map(|p| p.name.as_str()).collect();
        assert_eq!(names, ["inlet", "outlet", "walls"]);
        assert!((s.patches[0].area - s.patches[1].area).abs() < 1e-12);
        assert_eq!(structure["blocks"].as_array().unwrap().len(), 5);
        // 24 chords on the circle: the inscribed polygon is 1.14 % short
        let d = report["reference"]["relative_deviation"].as_f64().unwrap();
        assert!(d < 0.0 && d > -0.0115, "{d}");
    }

    /// Invariant (BS-07): the elbow's surfaces survive the file, it
    /// validates for FoehnCraft, and its volume is within the chord error
    /// of the Pappus value.
    #[test]
    fn elbow_validates_with_its_surfaces() {
        let file = template(&TemplateConfig::Elbow {
            radius: 0.5,
            bend_radius: 1.5,
            angle: 90.0,
            inlet_length: 1.0,
            outlet_length: 0.5,
            core_fraction: None,
            core_cells: 6,
            radial_cells: 4,
            axial_cells: 24,
            wall_spacing: Some(0.01),
        })
        .unwrap();
        let text = serde_json::to_string(&file).unwrap();
        let back: TopologyFile = serde_json::from_str(&text).unwrap();
        assert_eq!(back, file);
        let names: Vec<_> = file.surfaces.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, ["cylinder_0", "torus", "cylinder_4"]);
        let (grid, _) = super::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
        let (report, handoff, _) = validate(&file, &grid).unwrap();
        assert_eq!(handoff.summary().cells, 24 * (36 + 4 * 24));
        // 24 chords round the circle (1.14 %) plus the chords along the
        // bend: 1.25 % short
        let d = report["reference"]["relative_deviation"].as_f64().unwrap();
        assert!(d < -0.0114 && d > -0.0135, "{d}");
    }

    /// Invariant (BS-03, BS-19): the extruded NACA 0012 C-grid writes a
    /// file with spline edges that reads back and validates for FoehnCraft
    /// with its five patches; with one span cell the elliptic smoother
    /// moves nothing and says so.
    #[test]
    fn airfoil_cgrid_validates_and_smooths() {
        let file = template(&TemplateConfig::AirfoilCgrid {
            naca: Some("0012".into()),
            coordinates: None,
            chord: 1.0,
            span: 0.1,
            farfield: 5.0,
            wake_length: 5.0,
            surface_cells: 40,
            normal_cells: 20,
            wake_cells: 20,
            span_cells: 1,
            wall_spacing: 2e-3,
            leading_edge_spacing: None,
            trailing_edge_spacing: None,
        })
        .unwrap();
        let text = serde_json::to_string(&file).unwrap();
        let back: TopologyFile = serde_json::from_str(&text).unwrap();
        assert_eq!(back, file);
        let (grid, _) = super::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
        let (_, handoff, _) = validate(&file, &grid).unwrap();
        let names: Vec<_> = handoff
            .summary()
            .patches
            .iter()
            .map(|p| p.name.clone())
            .collect();
        assert_eq!(
            names,
            [
                "airfoil_wall",
                "inlet",
                "outlet",
                "symmetry_low",
                "symmetry_high"
            ]
        );
        // one cell along the span: every node is on a boundary; the nodes
        // on the two symmetry planes slide, so the smoother still works and
        // pulls the grid lines toward the wall normal
        let (smooth, report) = super::grid(
            &file,
            &VolumeAlgorithm::Elliptic {
                wall_orthogonality: true,
                wall_sliding: false,
                max_iterations: None,
            },
        )
        .unwrap();
        assert_eq!(report["converged"], true);
        assert_eq!(report["sliding_patches"], 2);
        assert!(report["moved_sliding_nodes"].as_u64().unwrap() > 0);
        let angle = &report["wall_angle_deg"];
        assert!(angle["max"].as_f64().unwrap() < 0.5 * angle["max_tfi"].as_f64().unwrap());
        assert!(angle["mean"].as_f64().unwrap() < 0.5 * angle["mean_tfi"].as_f64().unwrap());
        // the sliding nodes stay on their planes z = 0 and z = span
        for p in &smooth.points {
            let on_low = p.z.abs() < 1e-9;
            let on_high = (p.z - 0.1).abs() < 1e-9;
            assert!(on_low || on_high, "node left its symmetry plane: {p:?}");
        }
        // wall sliding: the nodes of the section slide and are reported;
        // it needs the wall controls
        let sliding = |wall_orthogonality| VolumeAlgorithm::Elliptic {
            wall_orthogonality,
            wall_sliding: true,
            max_iterations: None,
        };
        let (_, slid) = super::grid(&file, &sliding(true)).unwrap();
        assert_eq!(slid["converged"], true);
        assert!(slid["contour_nodes"].as_u64().unwrap() > 0, "{slid}");
        assert!(slid["contour_slide_max"].as_f64().unwrap() > 0.0);
        let e = super::grid(&file, &sliding(false)).unwrap_err();
        assert!(e.message.contains("wall_sliding needs wall_orthogonality"));
        let back: VolumeAlgorithm =
            serde_json::from_str(r#"{"kind": "elliptic", "wall_sliding": true}"#).unwrap();
        assert_eq!(back, sliding(true));
    }

    /// Invariant (BS-12): elliptic smoothing with wall orthogonality on a
    /// topology without a wall patch is refused, not run without it; with
    /// walls it validates and reports smaller wall angles than TFI.
    #[test]
    fn elliptic_needs_walls_and_improves_them() {
        let mut file = template(&TemplateConfig::PipeOgrid {
            radius: 0.5,
            length: 1.0,
            core_fraction: None,
            core_cells: 6,
            radial_cells: 6,
            axial_cells: 3,
            wall_spacing: Some(0.01),
        })
        .unwrap();
        let elliptic = VolumeAlgorithm::Elliptic {
            wall_orthogonality: true,
            wall_sliding: false,
            max_iterations: None,
        };
        let (grid_e, s) = super::grid(&file, &elliptic).unwrap();
        let (_, t) = super::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
        validate(&file, &grid_e).unwrap();
        let angle = |v: &Value, k: &str| v["wall_angle_deg"][k].as_f64().unwrap();
        assert!(angle(&s, "max") < 0.5 * angle(&t, "max"), "{s} {t}");
        assert_eq!(t["iterations"], 0);
        file.patches[2].role = Some(PatchRole::Unspecified);
        file.patches[2].name = "rim".into();
        let e = super::grid(&file, &elliptic).unwrap_err();
        assert_eq!(e.code, ErrorCode::InvalidArguments);
        super::grid(
            &file,
            &VolumeAlgorithm::Elliptic {
                wall_orthogonality: false,
                wall_sliding: false,
                max_iterations: None,
            },
        )
        .unwrap();
    }

    /// Invariant (BS-26, FC-13, AG-08): a block grid is never handed over
    /// with a patch that says periodic without a partner; the refusal
    /// names the fix. Breaking change: the guard taken out, so the mesh
    /// says periodic without a pair. No other test gives a block patch
    /// that role without `periodic`.
    #[test]
    fn a_block_grid_with_a_periodic_patch_without_partner_is_refused() {
        let mut file = template(&TemplateConfig::PipeOgrid {
            radius: 0.5,
            length: 1.0,
            core_fraction: None,
            core_cells: 4,
            radial_cells: 2,
            axial_cells: 2,
            wall_spacing: None,
        })
        .unwrap();
        let (grid, _) = super::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
        validate(&file, &grid).unwrap();
        file.patches[0].role = Some(PatchRole::Periodic);
        let e = validate(&file, &grid).unwrap_err();
        assert!(e.message.contains("but no partner"), "{}", e.message);
    }

    /// Invariant (FC-13, AG-08): the hand-off is checked as FoehnCraft
    /// pairs it, so a grid whose second side does not lie at the image of
    /// the first is refused, whatever made it: a node of the outlet of a
    /// pipe whose two ends are a pair moved by 1e-4 is caught. Breaking
    /// change: the check taken out, or its tolerance, so the mesh is
    /// written and FoehnCraft refuses it. The grids of the other tests are
    /// closed before the check and never reach it.
    #[test]
    fn a_periodic_pair_that_does_not_match_in_the_written_mesh_is_refused() {
        let mut file = template(&TemplateConfig::PipeOgrid {
            radius: 0.5,
            length: 1.0,
            core_fraction: None,
            core_cells: 4,
            radial_cells: 2,
            axial_cells: 2,
            wall_spacing: None,
        })
        .unwrap();
        // the centres of the two ends: the pipe runs from the one to the other
        let centre = |name: &str| {
            let p = file.patches.iter().find(|p| p.name == name).unwrap();
            let all: Vec<usize> = p.faces.iter().flatten().copied().collect();
            all.iter().fold(Vec3::ZERO, |c, &v| {
                let [x, y, z] = file.vertices[v];
                c + Vec3::new(x, y, z)
            }) / all.len() as f64
        };
        let t = centre("outlet") - centre("inlet");
        file.format_version = TOPOLOGY_PAIR_VERSION.into();
        let motion = mesh_io::handoff::Motion::Translation([t.x, t.y, t.z]);
        for (name, partner, m) in [
            ("inlet", "outlet", motion),
            ("outlet", "inlet", motion.inverse()),
        ] {
            let p = file.patches.iter_mut().find(|p| p.name == name).unwrap();
            p.role = Some(PatchRole::Periodic);
            p.periodic = Some(mesh_io::handoff::Pairing {
                partner: partner.into(),
                motion: m,
            });
        }
        let (mut grid, _) = super::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
        let (report, ..) = validate(&file, &grid).unwrap();
        assert!(
            report["periodic"][0]["max_node_gap"].as_f64().unwrap() < 1e-12,
            "{report}"
        );
        let outlet = file
            .patches
            .iter()
            .position(|p| p.name == "outlet")
            .unwrap();
        let (q, ..) = grid.boundary.iter().find(|(_, p, _)| *p == outlet).unwrap();
        // across the pipe, in the outlet's plane
        let across = Vec3::new(t.y, t.z, t.x) / t.length();
        grid.points[q[0]] = grid.points[q[0]] + across * 1e-4;
        let e = validate(&file, &grid).unwrap_err();
        assert!(
            e.message.contains("does not match node for node"),
            "{}",
            e.message
        );
    }

    /// Invariant (B1, BS-12): `{"kind": "variational"}` parses from the
    /// settings, its grid validates for FoehnCraft with a smaller wall
    /// angle than TFI, and wall orthogonality asked for on a topology
    /// without a wall patch is refused; without the request the walls'
    /// absence is fine. Breaks when the engine drops the new kind or runs
    /// it without its checks.
    #[test]
    fn variational_validates_and_honours_walls() {
        let mut file = template(&TemplateConfig::PipeOgrid {
            radius: 0.5,
            length: 1.0,
            core_fraction: None,
            core_cells: 6,
            radial_cells: 6,
            axial_cells: 3,
            wall_spacing: Some(0.01),
        })
        .unwrap();
        let variational: VolumeAlgorithm =
            serde_json::from_str(r#"{"kind": "variational"}"#).unwrap();
        assert_eq!(algorithm_name(&variational), VARIATIONAL_ALGORITHM);
        let (grid_v, s) = super::grid(&file, &variational).unwrap();
        let (_, t) = super::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
        validate(&file, &grid_v).unwrap();
        let angle = |v: &Value, k: &str| v["wall_angle_deg"][k].as_f64().unwrap();
        assert!(angle(&s, "max") < 0.5 * angle(&t, "max"), "{s} {t}");
        assert!(s["min_corner_det"]["final"].as_f64().unwrap() > 0.0);
        file.patches[2].role = Some(PatchRole::Unspecified);
        file.patches[2].name = "rim".into();
        let asked: VolumeAlgorithm =
            serde_json::from_str(r#"{"kind": "variational", "wall_orthogonality": true}"#).unwrap();
        let e = super::grid(&file, &asked).unwrap_err();
        assert_eq!(e.code, ErrorCode::InvalidArguments);
        super::grid(&file, &variational).unwrap();
    }

    /// Invariant (B3): a topology's revolution (here the whole pipe O-grid
    /// about its axis) holds the variational grid on the meridian planes:
    /// the report finds no node off its TFI meridian and rings of equal
    /// radius and axial position; the counts name the held nodes. The file
    /// keeps revolutions through a round trip; a revolution naming a
    /// missing block, a zero axis or a name twice is refused, and the
    /// elliptic grid, which cannot hold them, refuses the topology.
    /// Breaks when the engine drops the revolutions on the way to the
    /// smoother or the report loses its rings.
    #[test]
    fn revolutions_hold_the_grid_on_meridian_planes() {
        let mut file = template(&TemplateConfig::PipeOgrid {
            radius: 0.5,
            length: 1.0,
            core_fraction: None,
            core_cells: 6,
            radial_cells: 6,
            axial_cells: 3,
            wall_spacing: Some(0.01),
        })
        .unwrap();
        file.revolutions = vec![RevolutionFile {
            name: "pipe".into(),
            point: [0.0, 0.0, 0.0],
            axis: [2.0, 0.0, 0.0],
            blocks: (0..file.blocks.len()).collect(),
        }];
        let text = serde_json::to_string(&file).unwrap();
        assert_eq!(serde_json::from_str::<TopologyFile>(&text).unwrap(), file);
        let variational: VolumeAlgorithm =
            serde_json::from_str(r#"{"kind": "variational"}"#).unwrap();
        let (grid, s, tfi) = grid_with_tfi(&file, &variational).unwrap();
        assert!(s["nodes"]["on_meridians"].as_u64().unwrap() > 100, "{s}");
        let moved = grid
            .points
            .iter()
            .zip(&tfi)
            .map(|(p, q)| (*p - *q).length())
            .fold(0.0f64, f64::max);
        assert!(moved > 1e-4, "{moved}");
        let r = &revolution_deviation(&file, &grid, &tfi)[0];
        assert_eq!(r["nodes"].as_u64().unwrap() as usize, grid.points.len());
        assert!(r["off_meridian"]["max"].as_f64().unwrap() < 1e-12, "{r}");
        // the O-grid's rings (not its square core) share radius and axial
        // position at every azimuth
        assert!(r["rings"].as_u64().unwrap() > 20, "{r}");
        assert!(r["ring_spread"]["radius"].as_f64().unwrap() < 0.05, "{r}");
        let elliptic: VolumeAlgorithm = serde_json::from_str(r#"{"kind": "elliptic"}"#).unwrap();
        assert_eq!(
            super::grid(&file, &elliptic).unwrap_err().code,
            ErrorCode::InvalidArguments
        );
        for bad in [
            RevolutionFile {
                blocks: vec![file.blocks.len()],
                ..file.revolutions[0].clone()
            },
            RevolutionFile {
                blocks: vec![0, 0],
                ..file.revolutions[0].clone()
            },
            RevolutionFile {
                axis: [0.0; 3],
                ..file.revolutions[0].clone()
            },
        ] {
            let mut f = file.clone();
            f.revolutions = vec![bad];
            assert!(f.topology().is_err());
        }
        let mut twice = file.clone();
        twice.revolutions.push(file.revolutions[0].clone());
        assert!(twice.topology().is_err());
    }

    /// An ASCII STL of a closed cylinder along x from 0 to `length`:
    /// `around` facets round, `along` rows, caps fanned from the axis;
    /// solids wall, inlet (x = 0) and outlet.
    fn cylinder_stl(radius: f64, length: f64, around: usize, along: usize) -> Vec<u8> {
        let mut out = String::new();
        let p = |i: usize, j: usize| {
            let a = std::f64::consts::TAU * (i % around) as f64 / around as f64;
            [
                length * j as f64 / along as f64,
                radius * a.cos(),
                radius * a.sin(),
            ]
        };
        let facet = |out: &mut String, t: [[f64; 3]; 3]| {
            out.push_str("facet normal 0 0 0\nouter loop\n");
            for v in t {
                out.push_str(&format!("vertex {} {} {}\n", v[0], v[1], v[2]));
            }
            out.push_str("endloop\nendfacet\n");
        };
        out.push_str("solid wall\n");
        for j in 0..along {
            for i in 0..around {
                // outward: counter-clockwise seen from outside
                facet(&mut out, [p(i, j), p(i + 1, j), p(i + 1, j + 1)]);
                facet(&mut out, [p(i, j), p(i + 1, j + 1), p(i, j + 1)]);
            }
        }
        out.push_str("endsolid wall\nsolid inlet\n");
        for i in 0..around {
            facet(&mut out, [[0.0, 0.0, 0.0], p(i + 1, 0), p(i, 0)]);
        }
        out.push_str("endsolid inlet\nsolid outlet\n");
        for i in 0..around {
            facet(&mut out, [[length, 0.0, 0.0], p(i, along), p(i + 1, along)]);
        }
        out.push_str("endsolid outlet\n");
        out.into_bytes()
    }

    /// Invariant (B2, BS-07): a pipe whose wall is the "wall" solid of a
    /// faceted STL instead of the analytic cylinder grids like the analytic
    /// one: TFI projects the wall faces onto the smooth (Phong) facets, the
    /// variational grid slides the wall nodes on them, every wall node ends
    /// within a twentieth of the facets' sag of the true cylinder, the
    /// largest non-orthogonality stays within 0.5° of the analytic grid's,
    /// the grid validates, the STL entry survives a write and read of the
    /// topology, a vertex off the STL and an unknown patch are refused, and
    /// the elliptic wall sliding refuses STL walls. Projecting onto the
    /// flat facets puts nodes a whole sag off; not reading the file leaves
    /// the surface without facets.
    #[test]
    fn stl_walls_grid_like_their_cylinder() {
        let analytic = template(&TemplateConfig::PipeOgrid {
            radius: 0.5,
            length: 1.0,
            core_fraction: None,
            core_cells: 6,
            radial_cells: 6,
            axial_cells: 6,
            wall_spacing: Some(0.01),
        })
        .unwrap();
        let mut file = analytic.clone();
        for s in &mut file.surfaces {
            s.shape = SurfaceShape::Stl {
                file: "pipe.stl".into(),
                patch_map: None,
                patches: vec!["wall".into()],
            };
        }
        let around = 64;
        let stl = cylinder_stl(0.5, 1.0, around, 8);
        let files: BTreeMap<String, Vec<u8>> = [("pipe.stl".to_string(), stl)].into();
        // not read: refused by the check
        assert!(super::grid(&file, &VolumeAlgorithm::Tfi).is_err());
        load_meshes(&mut file, &files).unwrap();
        let variational: VolumeAlgorithm =
            serde_json::from_str(r#"{"kind": "variational"}"#).unwrap();
        let (g, report) = super::grid(&file, &variational).unwrap();
        let (ga, _) = super::grid(&analytic, &variational).unwrap();
        validate(&file, &g).unwrap();
        assert!(
            report["nodes"]["on_curved_walls"].as_u64().unwrap() > 50,
            "{report}"
        );
        let sag = 0.5 * (1.0 - (std::f64::consts::PI / around as f64).cos());
        let wall = file
            .patches
            .iter()
            .position(|p| p.name == "walls" || p.name == "wall")
            .unwrap();
        let mut off = 0.0f64;
        for &(q, p, _) in &g.boundary {
            if p == wall {
                for v in q {
                    let x = g.points[v];
                    off = off.max(((x.y * x.y + x.z * x.z).sqrt() - 0.5).abs());
                }
            }
        }
        assert!(
            off < 0.05 * sag,
            "wall nodes {off:e} off the cylinder, sag {sag:e}"
        );
        let (q, _) = mesh_algorithms::block::quality3d::measure(&g);
        let (qa, _) = mesh_algorithms::block::quality3d::measure(&ga);
        eprintln!(
            "stl pipe: max {:.2} deg vs analytic {:.2}, wall off {off:.2e} (sag {sag:.2e})",
            q.max_deg, qa.max_deg
        );
        assert!(
            q.max_deg < qa.max_deg + 0.5 && q.folded_corners == 0,
            "{q:?} {qa:?}"
        );
        // the STL entry is written back as it was read
        let t = file.topology().unwrap();
        let back = TopologyFile::from_topology(&t, None);
        assert_eq!(back.surfaces, file.surfaces);
        // elliptic wall sliding does not follow STL walls
        let sliding: VolumeAlgorithm =
            serde_json::from_str(r#"{"kind": "elliptic", "wall_sliding": true}"#).unwrap();
        assert_eq!(
            super::grid(&file, &sliding).unwrap_err().code,
            ErrorCode::InvalidArguments
        );
        // a patch the file does not have
        let mut wrong = file.clone();
        if let SurfaceShape::Stl { patches, .. } = &mut wrong.surfaces[0].shape {
            *patches = vec!["walls_typo".into()];
        }
        let e = load_meshes(&mut wrong, &files).unwrap_err();
        assert!(
            e.message.contains("has no patch walls_typo"),
            "{}",
            e.message
        );
        // a vertex moved off the STL
        let mut moved = file.clone();
        let v = moved.surfaces[0].faces[0][0];
        moved.vertices[v][1] *= 1.01;
        let e = super::grid(&moved, &VolumeAlgorithm::Tfi).unwrap_err();
        assert!(e.message.contains("off the surface"), "{}", e.message);
    }
    /// An ASCII STL of the roof z = h + (1 − |x − 1|)(s + a sin πy) over
    /// [0, 2] × [0, 1]: two ruled halves meeting at a ridge along x = 1
    /// that rises by `a` in the middle (a pent roof with a bowed ridge),
    /// `nx` facet columns per half and `ny` rows; solid roof.
    fn roof_stl(h: f64, s: f64, a: f64, nx: usize, ny: usize) -> Vec<u8> {
        let p = |i: usize, j: usize| {
            let x = i as f64 / nx as f64;
            let y = j as f64 / ny as f64;
            let z = h + (1.0 - (x - 1.0).abs()) * (s + a * (std::f64::consts::PI * y).sin());
            [x, y, z]
        };
        let mut out = String::from("solid roof\n");
        let mut facet = |t: [[f64; 3]; 3]| {
            out.push_str("facet normal 0 0 0\nouter loop\n");
            for v in t {
                out.push_str(&format!("vertex {} {} {}\n", v[0], v[1], v[2]));
            }
            out.push_str("endloop\nendfacet\n");
        };
        for j in 0..ny {
            for i in 0..2 * nx {
                // counter-clockwise seen from above: normal +z
                facet([p(i, j), p(i + 1, j), p(i + 1, j + 1)]);
                facet([p(i, j), p(i + 1, j + 1), p(i, j + 1)]);
            }
        }
        out.push_str("endsolid roof\n");
        out.into_bytes()
    }

    /// The two-block chamber under [`roof_stl`]: blocks [0, 1] and [1, 2]
    /// in x, the ridge a straight block edge from (1, 0) to (1, 1) at
    /// z = h + s (the roof rises `a` above it in the middle), the roof on
    /// the STL, every other face planar.
    /// The elbow benchmark's topology with its walls on the exact faces of
    /// `test-fixtures/block-bench/elbow.step` (one `step` surface of the
    /// three lateral faces) instead of the analytic cylinders and torus.
    pub(super) fn step_elbow(analytic: &TopologyFile) -> TopologyFile {
        let mut file = analytic.clone();
        let faces: Vec<[usize; 4]> = file
            .surfaces
            .iter()
            .flat_map(|s| s.faces.iter().copied())
            .collect();
        file.surfaces = vec![SurfaceFile {
            name: "wall".into(),
            shape: SurfaceShape::Step {
                file: "elbow.step".into(),
                bodies: vec!["elbow".into()],
                faces: vec![0, 1, 2],
            },
            faces,
            edges: EdgeChoices::default(),
        }];
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/block-bench/elbow.step"
        );
        let files: BTreeMap<String, Vec<u8>> =
            [("elbow.step".to_string(), std::fs::read(path).unwrap())].into();
        load_meshes(&mut file, &files).unwrap();
        file
    }

    /// Invariant (B2, STEP faces): the elbow on its STEP faces grids like
    /// the elbow on its analytic surfaces: TFI node for node (1e-12 m),
    /// the variational grid with every wall node on the exact faces (1e-12
    /// m, reported per surface as kind `step`) and the same quality to 1°;
    /// the file round-trips with its `step` surface; an unknown body and a
    /// face outside the body are refused with what the file has. A wrong
    /// loop direction, unit or seam handling puts wall nodes on the wrong
    /// piece of the elbow or off it; no other test reads a STEP surface
    /// through the topology.
    #[test]
    fn step_walls_grid_like_their_analytic_elbow() {
        let analytic = template(&TemplateConfig::Elbow {
            radius: 0.05,
            bend_radius: 0.15,
            angle: 90.0,
            inlet_length: 0.15,
            outlet_length: 0.15,
            core_fraction: None,
            core_cells: 6,
            radial_cells: 8,
            axial_cells: 24,
            wall_spacing: Some(0.0005),
        })
        .unwrap();
        let file = step_elbow(&analytic);
        let text = serde_json::to_string(&file).unwrap();
        assert!(text.contains(r#""kind":"step""#), "{text}");
        let back: TopologyFile = serde_json::from_str(&text).unwrap();
        assert_eq!(back.surfaces, file.surfaces);
        let topo = file.topology().unwrap();
        let again = TopologyFile::from_topology(&topo, None);
        assert_eq!(again.surfaces, file.surfaces);

        let (ta, _) = super::grid(&analytic, &VolumeAlgorithm::Tfi).unwrap();
        let (ts, _) = super::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
        let worst = ta
            .points
            .iter()
            .zip(&ts.points)
            .map(|(a, b)| (*a - *b).length())
            .fold(0.0, f64::max);
        assert!(worst < 1e-12, "TFI differs by {worst:e}");

        let variational: VolumeAlgorithm =
            serde_json::from_str(r#"{"kind": "variational"}"#).unwrap();
        let (ga, _) = super::grid(&analytic, &variational).unwrap();
        let (gs, report) = super::grid(&file, &variational).unwrap();
        validate(&file, &gs).unwrap();
        let dev = surface_deviation(&file, &gs);
        assert_eq!(dev[0]["kind"], "step", "{dev}");
        let off = dev[0]["from_exact_faces"]["max"].as_f64().unwrap();
        assert!(off < 1e-12, "{dev}");
        let (qa, _) = mesh_algorithms::block::quality3d::measure(&ga);
        let (qs, _) = mesh_algorithms::block::quality3d::measure(&gs);
        eprintln!(
            "elbow: analytic {:.2} deg, STEP {:.2} deg, off {off:.1e} m; {}",
            qa.max_deg, qs.max_deg, report["nodes"]
        );
        assert!((qa.max_deg - qs.max_deg).abs() < 1.0, "{qa:?} {qs:?}");

        let mut wrong = file.clone();
        wrong.surfaces[0].shape = SurfaceShape::Step {
            file: "elbow.step".into(),
            bodies: vec!["pipe".into()],
            faces: Vec::new(),
        };
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/block-bench/elbow.step"
        );
        let files: BTreeMap<String, Vec<u8>> =
            [("elbow.step".to_string(), std::fs::read(path).unwrap())].into();
        let e = load_meshes(&mut wrong, &files).unwrap_err().to_string();
        assert!(e.contains("has no body pipe (it has elbow)"), "{e}");
        wrong.surfaces[0].shape = SurfaceShape::Step {
            file: "elbow.step".into(),
            bodies: vec!["elbow".into()],
            faces: vec![7],
        };
        let e = load_meshes(&mut wrong, &files).unwrap_err().to_string();
        assert!(e.contains("has no face 7 in the bodies elbow"), "{e}");
    }

    /// Invariant (B2, STEP creases): in the barrel chamber
    /// (`test-fixtures/block-bench/barrel_chamber.step`, every wall one
    /// `step` surface of six faces) the sharp CAD edges are creases. The
    /// straight block edges under the two roof arcs follow the arcs (and
    /// those on the box's other edges their straight CAD edges), the ones
    /// across the faces at x = 1 are put on the faces; TFI's roof is on the roof; the
    /// variational grid slides the nodes on the sharp edges along them and
    /// keeps every wall node on the exact faces (1e-12 m), with a lower
    /// largest non-orthogonality than TFI. Without creases the end-wall
    /// arcs would pull their nodes onto one face or hold them; no other
    /// test has a curved sharp CAD edge.
    #[test]
    fn step_creases_follow_the_barrel_roof() {
        let (h, a) = (0.6, 0.15);
        let text = format!(
            r#"{{"format": "koflcraft.block-topology", "format_version": "1.0",
            "vertices": [[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,{h}],[1,0,{h}],[1,1,{h}],[0,1,{h}],
                         [2,0,0],[2,1,0],[2,0,{h}],[2,1,{h}]],
            "edges": [],
            "blocks": [{{"vertices": [0,1,2,3,4,5,6,7], "cells": [8,10,8]}},
                       {{"vertices": [1,8,9,2,5,10,11,6], "cells": [8,10,8]}}],
            "patches": [{{"name": "walls", "faces": [[4,5,6,7],[5,10,11,6],[0,1,2,3],[1,8,9,2],
                                                    [0,3,7,4],[8,9,11,10],[0,1,5,4],[1,8,10,5],
                                                    [3,2,6,7],[2,9,11,6]]}}],
            "surfaces": [{{"name": "chamber", "shape": {{"kind": "step", "file": "barrel_chamber.step"}},
                          "faces": [[4,5,6,7],[5,10,11,6],[0,1,2,3],[1,8,9,2],[0,3,7,4],[8,9,11,10],
                                    [0,1,5,4],[1,8,10,5],[3,2,6,7],[2,9,11,6]]}}]}}"#
        );
        let mut file: TopologyFile = serde_json::from_str(&text).unwrap();
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/block-bench/barrel_chamber.step"
        );
        let files: BTreeMap<String, Vec<u8>> = [(
            "barrel_chamber.step".to_string(),
            std::fs::read(path).unwrap(),
        )]
        .into();
        load_meshes(&mut file, &files).unwrap();
        let r = (0.25 + a * a) / (2.0 * a);
        let zc = h + a - r;
        let roof_z = |y: f64| zc + (r * r - (y - 0.5) * (y - 0.5)).sqrt();
        let (tfi, _) = super::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
        let follows =
            |how: EdgeFollows| tfi.edges.iter().filter(|e| e.follows == Some(how)).count();
        // the edges on the box's sharp edges (eaves and floor edges in two
        // halves) follow them; the four at x = 1 across the floor, the
        // sides and the roof are put on their faces
        assert_eq!(follows(EdgeFollows::CadEdge), 16, "{:?}", tfi.edges);
        assert_eq!(follows(EdgeFollows::CadSurface), 4, "{:?}", tfi.edges);
        // wall nodes above the eaves: on the roof, or on an end wall below it
        let roof_off = |g: &BlockGrid| {
            let mut worst: f64 = 0.0;
            for &(q, _, _) in &g.boundary {
                for v in q {
                    let p = g.points[v];
                    if p.z <= h + 1e-9 {
                        continue;
                    }
                    let on_end = p.x.abs() < 1e-9 || (p.x - 2.0).abs() < 1e-9;
                    let d = p.z - roof_z(p.y);
                    worst = worst.max(if on_end { d.max(0.0) } else { d.abs() });
                }
            }
            worst
        };
        assert!(roof_off(&tfi) < 1e-12, "TFI roof {:e}", roof_off(&tfi));
        let variational: VolumeAlgorithm =
            serde_json::from_str(r#"{"kind": "variational"}"#).unwrap();
        let (g, report) = super::grid(&file, &variational).unwrap();
        validate(&file, &g).unwrap();
        let dev = surface_deviation(&file, &g);
        let off = dev[0]["from_exact_faces"]["max"].as_f64().unwrap();
        assert!(off < 1e-12, "{dev}");
        assert!(roof_off(&g) < 1e-12, "roof {:e}", roof_off(&g));
        let (q, _) = mesh_algorithms::block::quality3d::measure(&g);
        let (qt, _) = mesh_algorithms::block::quality3d::measure(&tfi);
        eprintln!(
            "barrel: TFI {:.2} deg, variational {:.2} deg, off {off:.1e} m; {}",
            qt.max_deg, q.max_deg, report["nodes"]
        );
        assert!(
            report["nodes"]["on_creases"].as_u64().unwrap() > 50,
            "{report}"
        );
        assert!(q.max_deg < qt.max_deg, "{q:?} {qt:?}");
    }

    fn roof_chamber(h: f64, s: f64, cells: [usize; 3]) -> TopologyFile {
        let text = format!(
            r#"{{"format": "koflcraft.block-topology", "format_version": "1.0",
            "vertices": [[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,{h}],[1,0,{r}],[1,1,{r}],[0,1,{h}],
                         [2,0,0],[2,1,0],[2,0,{h}],[2,1,{h}]],
            "edges": [],
            "blocks": [{{"vertices": [0,1,2,3,4,5,6,7], "cells": [{c0},{c1},{c2}]}},
                       {{"vertices": [1,8,9,2,5,10,11,6], "cells": [{c0},{c1},{c2}]}}],
            "patches": [{{"name": "wall_roof", "faces": [[4,5,6,7],[5,10,11,6]]}},
                        {{"name": "walls", "faces": [[0,1,2,3],[1,8,9,2],[0,3,7,4],[8,9,11,10],
                                                    [0,1,5,4],[1,8,10,5],[3,2,6,7],[2,9,11,6]]}}],
            "surfaces": [{{"name": "roof", "shape": {{"kind": "stl", "file": "roof.stl", "patches": ["roof"]}},
                          "faces": [[4,5,6,7],[5,10,11,6]]}}]}}"#,
            r = h + s,
            c0 = cells[0],
            c1 = cells[1],
            c2 = cells[2],
        );
        serde_json::from_str(&text).unwrap()
    }

    /// Invariant (B2 part 3, BS-07): a crease inside one STL patch is a
    /// feature curve. The pent roof's ridge bows up by a = 0.08 over the
    /// straight block edge of the topology: the grid builder puts that
    /// edge on the ridge curve (spaced by its arc length), so TFI's ridge
    /// nodes are on the roof, and the variational grid slides the 15 ridge
    /// nodes along the ridge (x = 1 to 1e-9, on the roof within 2e-3 a)
    /// with every roof node on the roof, no fold, a valid grid and a lower
    /// largest non-orthogonality than TFI; the report's surface deviation
    /// gives the roof's nodes within the facets' sag of the smooth surface
    /// and of the facets (the crease curve and the Phong surfaces of its
    /// two sides are different interpolants of the same facets). Holding
    /// the crease nodes (part 2) left the ridge `a` off the roof and the
    /// TFI start folded; letting them slide on one side's surface moves
    /// them off x = 1.
    #[test]
    fn crease_nodes_slide_along_the_ridge() {
        let (h, s, a) = (0.6, 0.5, 0.08);
        let mut file = roof_chamber(h, s, [10, 16, 8]);
        let files: BTreeMap<String, Vec<u8>> =
            [("roof.stl".to_string(), roof_stl(h, s, a, 8, 32))].into();
        load_meshes(&mut file, &files).unwrap();
        let roof_z = |x: f64, y: f64| {
            h + (1.0 - (x - 1.0).abs()) * (s + a * (std::f64::consts::PI * y).sin())
        };
        let roof = file
            .patches
            .iter()
            .position(|p| p.name == "wall_roof")
            .unwrap();
        let measure = |g: &BlockGrid| {
            let (mut off, mut ridge_x, mut ridge_off) = (0.0f64, 0.0f64, 0.0f64);
            let mut ridge_nodes = 0;
            for &(q, p, _) in &g.boundary {
                if p != roof {
                    continue;
                }
                for v in q {
                    let x = g.points[v];
                    let d = (x.z - roof_z(x.x, x.y)).abs();
                    off = off.max(d);
                    if (x.x - 1.0).abs() < 1e-3 {
                        ridge_nodes += 1;
                        ridge_x = ridge_x.max((x.x - 1.0).abs());
                        ridge_off = ridge_off.max(d);
                    }
                }
            }
            (off, ridge_x, ridge_off, ridge_nodes)
        };
        let (tfi, _) = super::grid(&file, &VolumeAlgorithm::Tfi).unwrap();
        let variational: VolumeAlgorithm =
            serde_json::from_str(r#"{"kind": "variational"}"#).unwrap();
        let (g, report) = super::grid(&file, &variational).unwrap();
        validate(&file, &g).unwrap();
        let (t_off, _, t_ridge, _) = measure(&tfi);
        let (off, ridge_x, ridge_off, ridge_nodes) = measure(&g);
        let (q, _) = mesh_algorithms::block::quality3d::measure(&g);
        let (qt, _) = mesh_algorithms::block::quality3d::measure(&tfi);
        eprintln!(
            "roof: TFI off {t_off:.2e} (ridge {t_ridge:.2e}, max {:.2} deg), variational off {off:.2e} (ridge {ridge_off:.2e}, x {ridge_x:.1e}, {ridge_nodes} ridge node visits, max {:.2} deg); {}",
            qt.max_deg, q.max_deg, report["nodes"]
        );
        assert!(t_ridge < 2e-3 * a, "TFI ridge {t_ridge}");
        let on_curves = tfi
            .edges
            .iter()
            .filter(|e| e.follows == Some(mesh_algorithms::block::grid::EdgeFollows::FeatureCurve))
            .count();
        assert_eq!(on_curves, 1);
        assert_eq!(
            report["nodes"]["on_creases"].as_u64().unwrap(),
            15,
            "{report}"
        );
        assert!(q.max_deg < qt.max_deg, "{q:?} {qt:?}");
        // the report gives the roof's deviation from its facets and from
        // the smooth surface the nodes slide on
        let dev = surface_deviation(&file, &g);
        assert_eq!(dev[0]["kind"], "stl");
        let facets = dev[0]["from_facets"]["max"].as_f64().unwrap();
        let smooth = dev[0]["from_smooth_surface"]["max"].as_f64().unwrap();
        assert!(facets > 0.0 && facets < 2e-3 * a, "{dev}");
        assert!(smooth < 1e-3 * a, "{dev}");
        assert!(
            off < 2e-3 * a && ridge_off < 2e-3 * a,
            "{off:e} {ridge_off:e}"
        );
        assert!(ridge_x < 1e-9 && ridge_nodes > 0, "{ridge_x:e}");
        assert_eq!(q.folded_corners, 0);
    }

    /// The split chamber fixture with its STEP file read.
    fn split_chamber() -> TopologyFile {
        let dir = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/block-bench/"
        );
        let mut file: TopologyFile =
            serde_json::from_slice(&std::fs::read(format!("{dir}split_chamber.json")).unwrap())
                .unwrap();
        let files: BTreeMap<String, Vec<u8>> = [(
            "split_chamber.step".to_string(),
            std::fs::read(format!("{dir}split_chamber.step")).unwrap(),
        )]
        .into();
        load_meshes(&mut file, &files).unwrap();
        file
    }

    /// Invariant (keep or relax, B2 step 3): `block.check` gives every
    /// edge of the split chamber its class with a reason: the two split
    /// lines, the chamfer's three edges along it (a face 14 mm wide beside
    /// cells of 56 mm) and its two 14 mm end edges are relaxed, the 14 box
    /// edges kept; the two kept floor edges of the end walls, whose block
    /// edges start at the chamfer's top instead, are named in warnings and
    /// no other. The engineer keeps the chamfer's top edge through its face
    /// group; `auto` gives it back; an unknown edge, faces on an STL and an
    /// edge both kept and relaxed are refused. A rule set that kept every
    /// sharp edge, or a coverage that ignored block edges, would show here
    /// only.
    #[test]
    fn split_chamber_edges_have_classes_reasons_and_warnings() {
        let file = split_chamber();
        let c = check(&file).unwrap();
        let s = &c["surface_edges"][0];
        assert_eq!(s["kind"], "step");
        assert_eq!(
            (s["kept"].as_u64(), s["relaxed"].as_u64()),
            (Some(14), Some(7)),
            "{s}"
        );
        let reason = |id: u64| {
            s["edges"]
                .as_array()
                .unwrap()
                .iter()
                .find(|e| e["id"] == id)
                .map(|e| {
                    (
                        e["class"].as_str().unwrap().to_string(),
                        e["reason"].as_str().unwrap().to_string(),
                    )
                })
                .unwrap()
        };
        let starts = |id: u64, class: &str, word: &str| {
            let (c, r) = reason(id);
            assert!(c == class && r.starts_with(word), "{id}: {c} {r}");
        };
        starts(1, "relax", "split line");
        starts(9, "relax", "split line");
        for id in [10, 13, 14] {
            starts(id, "relax", "narrow face: face 4 is 14.043 mm wide");
        }
        starts(15, "relax", "sliver: 14.142 mm");
        starts(16, "relax", "sliver: 14.142 mm");
        starts(0, "keep", "sharp: the faces meet at 56.6°");
        let warnings: Vec<&str> = s["warnings"]
            .as_array()
            .unwrap()
            .iter()
            .map(|w| w.as_str().unwrap())
            .collect();
        assert_eq!(warnings.len(), 2, "{warnings:?}");
        assert!(
            warnings[0].starts_with("edge 7 is kept") && warnings[1].starts_with("edge 12 is kept")
        );

        let (kept, change) = crate::block_edit::set_edges(
            &file,
            "chamber",
            crate::block_edit::EdgeChoice::Keep,
            &[],
            &[4, 5],
        )
        .unwrap();
        assert_eq!(kept.surfaces[0].edges.keep, vec![14]);
        assert_eq!(change["edges"][0]["before"], "relax");
        assert_eq!(change["edges"][0]["after"], "keep");
        let c = check(&kept).unwrap();
        let e14 = c["surface_edges"][0]["edges"]
            .as_array()
            .unwrap()
            .iter()
            .find(|e| e["id"] == 14)
            .unwrap()
            .clone();
        assert_eq!(
            (e14["set_by"].as_str(), e14["auto"].as_str()),
            (Some("engineer"), Some("relax"))
        );
        let share = e14["followed_by_block_edges"].as_f64().unwrap();
        assert!((share - 1.0).abs() < 1e-9, "{e14}");
        let text = serde_json::to_string(&kept).unwrap();
        assert!(text.contains(r#""edges":{"keep":[14]}"#), "{text}");
        let (back, _) = crate::block_edit::set_edges(
            &kept,
            "chamber",
            crate::block_edit::EdgeChoice::Auto,
            &[14],
            &[],
        )
        .unwrap();
        assert!(back.surfaces[0].edges.is_empty());

        let refused = |r: Result<(TopologyFile, Value), BlockError>| r.unwrap_err().to_string();
        let m = refused(crate::block_edit::set_edges(
            &file,
            "chamber",
            crate::block_edit::EdgeChoice::Relax,
            &[99],
            &[],
        ));
        assert!(m.contains("no edge 99"), "{m}");
        let mut both = kept.clone();
        both.surfaces[0].edges.relax = vec![14];
        let m = check(&both).unwrap_err().to_string();
        assert!(m.contains("edge 14 is both kept and relaxed"), "{m}");
    }

    /// Invariant: the class changes the grid. Kept, the chamfer's top edge
    /// holds the 31 nodes of the block edges along it (they slide along it
    /// instead of staying where TFI put them); relaxed, the grid's faces cut
    /// across the 45° chamfer and the report gives what that costs beside
    /// each relaxed edge (5 mm, half the chamfer, never more than its 10
    /// mm). On the elbow, the tangent seams kept by the engineer hold the
    /// 40 nodes of their rings as curve nodes; auto they slide in the seam
    /// plane. A grid that ignored the classes would give the same counts
    /// both ways.
    #[test]
    fn kept_and_relaxed_edges_change_the_grid() {
        let variational: VolumeAlgorithm =
            serde_json::from_str(r#"{"kind": "variational"}"#).unwrap();
        let file = split_chamber();
        let (g, report) = super::grid(&file, &variational).unwrap();
        validate(&file, &g).unwrap();
        let dev = surface_deviation(&file, &g);
        let across = dev[0]["grid_faces"]["across_relaxed_edges"]
            .as_array()
            .unwrap();
        assert_eq!(across.len(), 5, "{dev}");
        for e in across {
            let max = e["max"].as_f64().unwrap();
            assert!(max > 0.004 && max <= 0.01, "{e}");
        }
        assert!(dev[0]["from_exact_faces"]["max"].as_f64().unwrap() < 1e-12);
        let (kept, _) = crate::block_edit::set_edges(
            &file,
            "chamber",
            crate::block_edit::EdgeChoice::Keep,
            &[14],
            &[],
        )
        .unwrap();
        let (gk, rk) = super::grid(&kept, &variational).unwrap();
        validate(&kept, &gk).unwrap();
        let held = |r: &Value| r["nodes"]["held_on_creases"].as_u64().unwrap();
        let on = |r: &Value| r["nodes"]["on_creases"].as_u64().unwrap();
        eprintln!(
            "split chamber: relaxed {} / kept {}",
            report["nodes"], rk["nodes"]
        );
        assert_eq!(
            held(&report) - held(&rk),
            31,
            "{} {}",
            report["nodes"],
            rk["nodes"]
        );
        assert_eq!(on(&rk) - on(&report), 31);
        // the kept edge's nodes stay on it: y = 0, z = 10 mm
        let on_edge = gk
            .points
            .iter()
            .filter(|p| p.y.abs() < 1e-12 && (p.z - 0.01).abs() < 1e-12)
            .count();
        assert_eq!(on_edge, 33);

        let analytic = template(&TemplateConfig::Elbow {
            radius: 0.05,
            bend_radius: 0.15,
            angle: 90.0,
            inlet_length: 0.15,
            outlet_length: 0.15,
            core_fraction: None,
            core_cells: 6,
            radial_cells: 8,
            axial_cells: 24,
            wall_spacing: Some(0.0005),
        })
        .unwrap();
        let elbow = step_elbow(&analytic);
        let (_, auto) = super::grid(&elbow, &variational).unwrap();
        let (seams, _) = crate::block_edit::set_edges(
            &elbow,
            "wall",
            crate::block_edit::EdgeChoice::Keep,
            &[1, 2],
            &[],
        )
        .unwrap();
        let c = check(&seams).unwrap();
        assert_eq!(
            c["surface_edges"][0]["warnings"].as_array().unwrap().len(),
            0,
            "{c}"
        );
        let (gs, rs) = super::grid(&seams, &variational).unwrap();
        validate(&seams, &gs).unwrap();
        assert_eq!(on(&auto), 0);
        assert_eq!(on(&rs), 40, "{}", rs["nodes"]);
        let curve_nodes: usize = gs.curve_nodes.iter().map(|c| c.2.len()).sum();
        assert_eq!(curve_nodes, 40);
        // on the seam circles: x = 0 (inlet) or y = 0.15 (outlet), radius 0.05
        for (_, _, nodes) in &gs.curve_nodes {
            for &v in nodes {
                let p = gs.points[v];
                let r = if p.x.abs() < 1e-12 {
                    (p.y * p.y + p.z * p.z).sqrt()
                } else {
                    assert!((p.y - 0.15).abs() < 1e-12, "{p:?}");
                    ((p.x - 0.15).powi(2) + p.z * p.z).sqrt()
                };
                assert!((r - 0.05).abs() < 1e-12, "{p:?}");
            }
        }
    }

    // The three tests below are of splits in `mesh-blocking`; they stand
    // here because they judge the split by the engine's grid and the
    // hand-off mesh.

    /// Invariant (BS-21): with `stop: t_junction` the row stops at the
    /// neighbouring blocks: no block outside the triangle's column is cut,
    /// the shared side edges get T-junctions, the count solve makes every
    /// sum add up, and the grid conforms with the volume kept. A split that
    /// still cuts the neighbours, leaves a junction out or skips the count
    /// solve breaks it; the sheet tests above never make a T-junction.
    #[test]
    fn a_t_junction_split_keeps_the_neighbours_whole() {
        let f = two_layers();
        let mut g = f.clone();
        let s = split_triangle_with(
            &mut g,
            2,
            13,
            Some(7),
            Some(3),
            RowStop::TJunction,
            &mut Change::default(),
        )
        .unwrap();
        assert!(s.row_blocks.is_empty(), "{:?}", s.row_blocks);
        assert_eq!(g.blocks.len(), 4 + 4, "the column's two blocks become six");
        let counts = s.counts.as_ref().unwrap();
        assert_eq!(counts.junctions, 3, "one per layer of the shared side");
        assert_eq!(g.junctions.len(), 3);
        assert!(counts.sums >= 3 && counts.tied_sheets >= 3, "{counts:?}");
        let checked = check(&g).unwrap();
        let cells: usize = g
            .blocks
            .iter()
            .map(|b| b.cells.iter().product::<usize>())
            .sum();
        assert_eq!(checked["cells"].as_u64().unwrap() as usize, cells);
        assert_eq!(counts.cells_after, cells);
        let (grid, _) = crate::block::grid(&g, &crate::block::VolumeAlgorithm::Tfi).unwrap();
        let vol: f64 = grid.volumes().iter().sum();
        let vol0: f64 = algo::build(&f.topology().unwrap())
            .unwrap()
            .volumes()
            .iter()
            .sum();
        assert!((vol - vol0).abs() < 1e-12 * vol0, "{vol} {vol0}");
        assert!((grid.boundary_volume() - vol).abs() < 1e-12 * vol);
        let names: Vec<&str> = g.patches.iter().map(|p| p.name.as_str()).collect();
        let mesh = mesh_io::block::handoff(&grid, mesh_io::handoff::patches_from_names(&names))
            .expect("the cells conform across the T-junction faces");
        assert_eq!(mesh.summary().inverted_faces, 0);
        let jmin = grid
            .quality()
            .iter()
            .map(|q| q.min_jacobian)
            .fold(f64::INFINITY, f64::min);
        assert!(jmin > 0.0, "{jmin}");
        // fewer cells than the sheet split, which cuts the neighbours too
        let mut h = f.clone();
        split_triangle(&mut h, 2, 13, Some(7), Some(3), &mut Change::default()).unwrap();
        let sheet: usize = h
            .blocks
            .iter()
            .map(|b| b.cells.iter().product::<usize>())
            .sum();
        assert!(h.blocks.len() > g.blocks.len());
        eprintln!(
            "t_junction: {} blocks {cells} cells; sheet: {} blocks {sheet} cells; {counts:?}",
            g.blocks.len(),
            h.blocks.len()
        );
    }

    /// Invariant (BS-16, card A of step 3 "Automatic fallback"): when the
    /// neighbour on a triangle cannot take a prism column, the automatic
    /// join leaves it whole and makes the shared face a non-conformal
    /// interface; `conformal_only` refuses. The joined hand-off mesh closes
    /// every cell, has no inverted face, conserves the volume and the
    /// interface area, and only the cells at the interface are polyhedra.
    #[test]
    fn a_box_neighbour_joins_non_conformally() {
        let f = tet_on_box();
        let mut refused_copy = f.clone();
        assert!(
            split_tet(
                &mut refused_copy,
                0,
                None,
                None,
                RowStop::Sheet,
                Join::ConformalOnly,
                &mut Change::default()
            )
            .is_err()
        );
        let mut g = f.clone();
        let split = split_tet(
            &mut g,
            0,
            None,
            None,
            RowStop::Sheet,
            Join::Auto,
            &mut Change::default(),
        )
        .unwrap();
        assert_eq!(split.join, "non_conformal");
        assert!(split.fallback.is_some());
        assert_eq!(split.interfaces.len(), 1);
        // cards C and E: the coarsest n0 from ceil(max(4, 5, 6) / 2) whose
        // tet cells reach a scaled Jacobian of 0.4
        assert_eq!(split.cells, 4);
        assert_eq!(g.blocks.len(), 5);
        assert_eq!(g.blocks[1].cells, [4, 5, 6], "the box stays as it was");
        check(&g).unwrap();
        let (grid, _) = crate::block::grid(&g, &crate::block::VolumeAlgorithm::Tfi).unwrap();
        let (report, handoff, _) = crate::block::validate(&g, &grid).unwrap();
        let joins = report["interfaces"].as_array().unwrap();
        assert_eq!(joins.len(), 1);
        let j = &joins[0];
        assert_eq!(j["coarse_faces"].as_u64(), Some(4 * 5));
        // snapping moves points by at most 2 % of a local edge, so a cell
        // face's overlay pieces differ from it by about that much
        assert!(j["max_area_error"].as_f64().unwrap() < 0.02, "{j}");
        assert!(j["max_gap"].as_f64().unwrap() < 1e-12, "{j}");
        let summary = handoff.summary();
        assert_eq!(summary.inverted_faces, 0);
        let hex_volume: f64 = grid.volumes().iter().sum();
        let poly_volume: f64 = handoff.cell_volumes().iter().map(|x| x.0).sum();
        assert!(
            (poly_volume / hex_volume - 1.0).abs() < 1e-9,
            "{poly_volume} {hex_volume}"
        );
        let poly = report["polyhedra"].as_u64().unwrap() as usize;
        // the box's top layer and the tet cells on the triangle, at most
        assert!(poly > 0 && poly <= 4 * 5 + 3 * 5 * 6 + 3 * 3 * 3, "{poly}");
        assert!(
            handoff
                .patches
                .iter()
                .all(|p| !p.name.starts_with("interface"))
        );
    }

    /// Invariant (BS-20): on a topology that is not extruded along z the
    /// trigger finds the prism-shaped column by geometry, keeps the split
    /// that lowers its blocks' worst angle (48° to 30°) and lifts their
    /// worst scaled Jacobian above 0.4 (0.16 to 0.52), prefers the
    /// T-junction end with fewer cells, and the result checks and
    /// conforms. A trigger that keeps any split, ignores the Jacobian or
    /// only runs on extruded layouts breaks it; the 2D trigger tests never
    /// leave the plane.
    #[test]
    fn the_3d_trigger_keeps_a_prism_split_that_helps() {
        let f = turned(&two_layers());
        let o = InsertOptions {
            max_added_share: 2.0,
            ..Default::default()
        };
        let i = insert_prism_splits(&f, &o).unwrap();
        assert_eq!(i.kept.len(), 1, "{:?}", i.skipped);
        let k = &i.kept[0];
        assert_eq!(k.split.stop, RowStop::TJunction);
        let m = &k.measured;
        assert!(m.touched_before_deg - m.touched_after_deg > 15.0, "{k:?}");
        assert!(m.touched_scaled_jacobian_before < 0.2);
        assert!(m.touched_scaled_jacobian_after >= MIN_SCALED_JACOBIAN);
        assert!(i.after.max_nonorthogonality_deg < i.before.max_nonorthogonality_deg);
        assert_eq!(i.after.folded_corners, 0);
        crate::block::check(&i.file).unwrap();
        let (grid, _) = crate::block::grid(&i.file, &crate::block::VolumeAlgorithm::Tfi).unwrap();
        let names: Vec<&str> = i.file.patches.iter().map(|p| p.name.as_str()).collect();
        mesh_io::block::handoff(&grid, mesh_io::handoff::patches_from_names(&names)).unwrap();
    }

    /// An empty blocking file on a round pipe of radius 0.05 and length
    /// 0.4 along x (an STL surface `pipe` of 64 x 40 facet pairs), as the
    /// editor starts on it.
    fn editor_pipe() -> TopologyFile {
        use mesh_blocking::{SurfaceFile, SurfaceShape};
        let (r, l) = (0.05, 0.4);
        let (around, rings) = (64, 41);
        let mut v = Vec::new();
        for j in 0..rings {
            for i in 0..around {
                let a = std::f64::consts::TAU * i as f64 / around as f64;
                v.push(Vec3::new(l * j as f64 / 40.0, r * a.cos(), r * a.sin()));
            }
        }
        let id = |i: usize, j: usize| j * around + i % around;
        let mut t = Vec::new();
        for j in 0..rings - 1 {
            for i in 0..around {
                t.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)]);
                t.push([id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
            }
        }
        let mut f: TopologyFile = serde_json::from_value(json!({
            "format": mesh_blocking::TOPOLOGY_FORMAT, "format_version": "1.0",
            "vertices": [], "blocks": [], "patches": [],
        }))
        .unwrap();
        f.surfaces.push(SurfaceFile {
            name: "pipe".into(),
            shape: SurfaceShape::Stl {
                file: "pipe.stl".into(),
                patch_map: None,
                patches: Vec::new(),
            },
            faces: Vec::new(),
            edges: Default::default(),
        });
        f.meshes.push(("pipe".into(), v, t));
        f
    }

    /// The report of `g` gridded as `kofl mesh` grids it: no tangled
    /// cell, the smoothing settled, the least scaled Jacobian above 0.2.
    fn grids_cleanly(g: &TopologyFile) {
        let (grid, smoothing) =
            super::grid(g, &crate::settings::default_block_algorithm()).unwrap();
        let (report, _, _) = validate(g, &grid).unwrap();
        assert_eq!(
            report["summary"]["tangled_cells"].as_u64(),
            Some(0),
            "{report}"
        );
        assert_eq!(smoothing["converged"].as_bool(), Some(true), "{smoothing}");
        let least = report["min_scaled_jacobian"].as_f64().unwrap();
        assert!(least > 0.2, "min scaled Jacobian {least}");
    }

    /// Invariant (BS-41, MurmelCraft's M4 contract in-process): a pipe
    /// blocked from both ends (a section swept in from each end) and
    /// bridged between the two inner faces grids as `kofl mesh` does,
    /// and so does the same pipe with the second block's inner face
    /// welded onto the first's instead: the bridge's four sides lie on
    /// the wall (sorted there), the weld keeps one block of corners, no
    /// cell is tangled, the smoothing settles, the least scaled Jacobian
    /// stays above 0.2. Breaks if the bridge twists, its wall sides stay
    /// open (kofl would not lay them on the pipe), or the weld folds the
    /// moved block. The crate's own tests stop at the check; this one
    /// grids.
    #[test]
    fn a_pipe_bridged_or_welded_the_editors_ways_grids() {
        use mesh_blocking::Walls;
        use mesh_blocking::build::{
            Corner, Joint, block_on_face, connect, outside_faces, section_under, weld_faces,
        };
        let r = 0.05;
        let f = editor_pipe();
        let walls = Walls::of(&f);
        let walled = |g: TopologyFile| {
            let mut g = g;
            g.meshes = f.meshes.clone();
            g
        };
        // a section at `x` swept by `by` along the pipe
        let swept = |g: &TopologyFile, x: f64, by: f64| {
            let s = section_under(&walls, Vec3::new(x, 0.0, r)).unwrap();
            let ring = s.corners.clone().map(|(p, tie)| Corner::New {
                at: [p.x, p.y, p.z],
                tie: Some(tie),
            });
            let p = s.corners.map(|c| c.0);
            let n = (p[1] - p[0]).cross(p[3] - p[0]);
            let by = if n.x > 0.0 { by } else { -by };
            walled(block_on_face(g, &walls, &ring, by, false, 6).unwrap().file)
        };
        let g = swept(&f, 0.05, 0.1);
        let g = swept(&g, 0.35, -0.1);
        assert_eq!(g.blocks.len(), 2);
        let inner = |g: &TopologyFile, b: usize, x: f64| {
            outside_faces(g, b)
                .into_iter()
                .find(|q| q.iter().all(|&v| (g.vertices[v][0] - x).abs() < 2e-3))
                .unwrap()
        };
        let (a, b) = (inner(&g, 0, 0.15), inner(&g, 1, 0.25));
        let (bridged, joint) = connect(&g, &walls, a, b, 6).unwrap();
        assert_eq!(joint, Joint::Bridge);
        let bridged = walled(bridged.file);
        crate::block::check(&bridged).unwrap();
        let pipe = bridged.patches.iter().find(|p| p.name == "pipe").unwrap();
        assert_eq!(pipe.faces.len(), 12, "the bridge's four sides are wall");
        grids_cleanly(&bridged);

        let welded = walled(weld_faces(&g, b, a).unwrap().file);
        crate::block::check(&welded).unwrap();
        assert_eq!(welded.vertices.len(), 12);
        grids_cleanly(&welded);
    }

    /// Invariant (BS-40, MurmelCraft's M3 contract in-process): a pipe
    /// blocked the editor's ways (the section under a wall point taken as
    /// a face, swept along the pipe, its open end extruded, the chain
    /// along the pipe split) grids with the default algorithm as `kofl
    /// mesh` does: its wall faces lie on the STL, no cell is tangled, the
    /// smoothing settles and the least scaled Jacobian stays above 0.2.
    /// Breaks if the build ways leave wall faces off the wall, corners off
    /// their ties, or blocks folded. The crate's own tests stop at the
    /// check; this one grids.
    #[test]
    fn a_pipe_built_the_editors_ways_grids() {
        use mesh_blocking::Walls;
        use mesh_blocking::build::{
            Corner, block_on_face, extrude, outside_faces, section_under, split,
        };
        let r = 0.05;
        let f = editor_pipe();
        let walls = Walls::of(&f);
        let walled = |g: TopologyFile| {
            let mut g = g;
            g.meshes = f.meshes.clone();
            g
        };
        let s = section_under(&walls, Vec3::new(0.1, 0.0, r)).unwrap();
        let ring = s.corners.clone().map(|(p, tie)| Corner::New {
            at: [p.x, p.y, p.z],
            tie: Some(tie),
        });
        let p = s.corners.map(|c| c.0);
        let n = (p[1] - p[0]).cross(p[3] - p[0]);
        let first = block_on_face(
            &f,
            &walls,
            &ring,
            if n.x > 0.0 { 0.1 } else { -0.1 },
            false,
            6,
        )
        .unwrap();
        let g = walled(first.file);
        let end = outside_faces(&g, 0)
            .into_iter()
            .find(|q| q.iter().all(|&v| g.vertices[v][0] > 0.15))
            .unwrap();
        let g = walled(extrude(&g, &walls, &[end], 0.1, false, 8).unwrap().file);
        let along = (4..8)
            .find(|&v| {
                (g.vertices[v][1] - g.vertices[0][1]).abs() < 1e-3
                    && (g.vertices[v][2] - g.vertices[0][2]).abs() < 1e-3
            })
            .unwrap();
        let g = walled(split(&g, &walls, [0, along], 0.5).unwrap().file);
        crate::block::check(&g).unwrap();
        assert_eq!(g.blocks.len(), 3);
        grids_cleanly(&g);
    }
}
