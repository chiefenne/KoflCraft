//! `mesher.core hex_cut`: cubes cut at the top of the wall layers
//! (ALG-08, `research/hex-core-cut.md`), from the partition of a part to
//! the files of a build. The mesher itself is
//! [`mesh_algorithms::hexcut`]; it needs no remeshed wall and no scaffold,
//! so this path leaves `duct.rs` right after the input is read.

use crate::artifact::digest;
use crate::duct::{ExtraFiles, Partition, PatchMap};
use crate::handoff::{HandoffFormat, export_error, stream_error};
use crate::{EngineError, ErrorCode, MeshDirectory};
use mesh_algorithms::duct;
use mesh_algorithms::hexcut::{self, HexCut, Input, Layers, Options};
use mesh_algorithms::sizing::thickness::ThicknessOptions;
use mesh_core::geometry::Vec3;
use mesh_core::units::Units;
use mesh_geometry::ClosedSurface;
use mesh_io::handoff::{HandoffMesh, PatchRole, patches_from_names, write_foehncraft_vtu};
use serde_json::{Value, json};
use std::ffi::OsStr;
use std::time::Instant;

/// Cube edge over `size.max`: a cube then takes as much room as a cell of
/// the median dual at the same setting, so the two compare cell by cell.
const CUBE: f64 = 1.09;
/// Builds with finer cubes at the curved walls when the mesh misses the
/// volume or a patch area by more than the limit.
const RETRIES: usize = 2;
/// Most cubes of a build.
const MOST: usize = 50_000_000;

/// A part read by `duct::prepare`: the surface, the patch id of every facet
/// and the name and role of every patch.
pub(crate) type Part<'a> = (&'a ClosedSurface, &'a [usize], &'a [(String, String)]);

fn invalid(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, message)
}

/// Refuses what the core does not know yet, every item at once.
fn refuse(data: &[u8], plan: &Partition, extra: ExtraFiles) -> Result<(), EngineError> {
    let spec = plan.volume_scaffold.as_ref();
    let asked = |on: bool, name: &'static str| on.then_some(name);
    let of = |f: &dyn Fn(&crate::duct::ScaffoldConfig) -> bool| spec.is_some_and(f);
    let not_yet: Vec<&str> = [
        asked(crate::step_input::is_step(data), "a STEP file as the input"),
        asked(!plan.shells.is_empty(), "shells"),
        asked(plan.zones.is_some(), "zones"),
        asked(plan.domains.is_some(), "domains"),
        asked(!plan.layers_yield.is_empty(), "layers.yield_on"),
        asked(
            plan.opening_layers.as_ref().is_some_and(|o| o.any()),
            "layers.openings",
        ),
        asked(of(&|s| s.build.feature_lines), "advanced.feature_lines"),
        asked(
            of(&|s| s.merge_cells_above.is_some()),
            "advanced.merge_cells_above",
        ),
        asked(of(&|s| !s.tolerance_of.is_empty()), "advanced.tolerance_of"),
        asked(of(&|s| s.hex_core.is_some()), "advanced.hex_core"),
        asked(extra.gmsh, "output.gmsh"),
    ]
    .into_iter()
    .flatten()
    .collect();
    if !not_yet.is_empty() {
        return Err(invalid(format!(
            "mesher.core hex_cut does not work with {} yet; take {} out or use mesher.core median_dual",
            not_yet.join(", "),
            if not_yet.len() == 1 { "it" } else { "them" }
        )));
    }
    if crate::features::stored_marks(data)?.is_some() {
        return Err(invalid(
            "the surface file holds marked edges or gaps to close, and mesher.core hex_cut does not read them yet; use mesher.core median_dual",
        ));
    }
    Ok(())
}

/// What a build aims at: the volume and the area of every patch.
struct Aim {
    volume: f64,
    areas: Vec<f64>,
}

impl Aim {
    /// The largest relative error of a mesh, and what has it.
    fn worst(&self, names: &[(String, String)], volume: f64, areas: &[f64]) -> (f64, String) {
        let mut worst = ((volume / self.volume - 1.0).abs(), "the volume".to_string());
        for ((name, _), (got, want)) in names.iter().zip(areas.iter().zip(&self.areas)) {
            if *want > 0.0 && (got / want - 1.0).abs() > worst.0 {
                worst = ((got / want - 1.0).abs(), format!("the area of {name}"));
            }
        }
        worst
    }
}

struct Built {
    cut: HexCut,
    mesh: HandoffMesh,
    aim: Aim,
    areas: Vec<f64>,
    volume: f64,
    /// Smallest cube and tolerance used, and the errors of the builds
    /// before.
    min_size: f64,
    tolerance: f64,
    misses: Vec<f64>,
}

fn build(part: Part<'_>, plan: &Partition) -> Result<Built, EngineError> {
    let (surface, tags, names) = part;
    let spec = plan.volume_scaffold.as_ref().ok_or_else(|| {
        invalid("the partition has no volume_scaffold; kofl mesh writes one from the settings")
    })?;
    let b = &spec.build;
    let at = surface.vertices();
    let vertices: Vec<[f64; 3]> = at.iter().map(|p| [p.x, p.y, p.z]).collect();
    let triangles: Vec<[usize; 3]> = (surface.facets().iter())
        .map(|f| f.triangle.vertices)
        .collect();
    let patch: Vec<usize> = (tags.iter()).map(|&t| duct::patch_index(t) - 1).collect();
    // (openings that contract as a cap in the median dual are flat and take
    // no layers here either)
    let mut bare = vec![false; names.len()];
    for (&t, &p) in tags.iter().zip(&patch) {
        bare[p] |= !duct::is_wall(t) || duct::is_slip(t);
    }
    let patch_names: Vec<String> = names.iter().map(|n| n.0.clone()).collect();
    let input = Input {
        vertices: &vertices,
        triangles: &triangles,
        patch: &patch,
        names: &patch_names,
        bare: &bare,
    };
    let mut aim = Aim {
        volume: surface.volume(),
        areas: vec![0.0; names.len()],
    };
    for (t, &p) in triangles.iter().zip(&patch) {
        let [a, b, c] = t.map(|i| at[i]);
        aim.areas[p] += 0.5 * (b - a).cross(c - a).length();
    }
    let field = (b.grading.as_ref()).map(|g| g.field(b)).transpose()?;
    let max_size = CUBE * b.max_size;
    let (mut min_size, mut tolerance) = (b.min_size.min(max_size), b.tolerance);
    let mut misses = Vec::new();
    loop {
        let options = Options {
            max_size,
            min_size,
            rate: b.rate,
            tolerance,
            feature_angle: b.feature_angle.to_radians(),
            gaps: b.thickness.as_ref().map(|t| ThicknessOptions {
                across: t.across,
                wedge_angle: t.wedge_angle.to_radians(),
                min_size: t.min_size,
                max_size,
            }),
            field: field.as_ref(),
            most: MOST,
            layers: Layers {
                first_height: plan.first_thickness,
                growth: plan.growth,
                count: plan.layers,
                keep_first: spec.keep_first_layers,
                ..Layers::default()
            },
        };
        let cut = hexcut::build(&input, &options).map_err(invalid)?;
        let mesh = hand_off(&cut, names)?;
        let summary = (mesh.cell_volumes().iter().map(|v| v.0)).sum::<f64>();
        let mut areas = vec![0.0; names.len()];
        for (k, p) in mesh.patches.iter().enumerate() {
            let source = p.source_name.as_ref().unwrap_or(&p.name);
            // (an opening flush with its wall has its name twice, once
            // without a facet)
            let of_name = |i: &usize| patch_names[*i] == *source && aim.areas[*i] > 0.0;
            if let Some(i) = (0..names.len()).find(of_name) {
                areas[i] = mesh.patch_area(k);
            }
        }
        let (miss, what) = aim.worst(names, summary, &areas);
        if miss <= spec.max_relative_geometry_error {
            return Ok(Built {
                cut,
                mesh,
                aim,
                areas,
                volume: summary,
                min_size,
                tolerance,
                misses,
            });
        }
        misses.push(miss);
        if misses.len() > RETRIES {
            return Err(EngineError::new(
                ErrorCode::ValidationFailed,
                format!(
                    "the mesh misses {what} by {:.3} % (limit {:.3} %), also with cubes down to {min_size:.4} at the curved walls; take a finer level or a smaller size.min, or raise advanced.max_relative_geometry_error",
                    100.0 * miss,
                    100.0 * spec.max_relative_geometry_error
                ),
            ));
        }
        // half the cubes at a curved wall: a quarter of the error
        min_size /= 2.0;
        tolerance /= 4.0;
    }
}

/// The mesh for the solver, its faces as the cut made them: a bent side of a
/// layer cell stays several flat faces (FC-14).
fn hand_off(cut: &HexCut, names: &[(String, String)]) -> Result<HandoffMesh, EngineError> {
    let m = &cut.mesh;
    let n = m.n_faces();
    let (mut offsets, mut nodes) = (Vec::with_capacity(n + 1), Vec::new());
    offsets.push(0);
    for f in 0..n {
        nodes.extend(m.face(f).iter().map(|&v| v as usize));
        offsets.push(nodes.len());
    }
    let index = |v: &[u32]| v.iter().map(|&c| c as usize).collect::<Vec<_>>();
    let mut patches = patches_from_names(
        &(m.boundaries.iter())
            .map(|b| b.name.as_str())
            .collect::<Vec<_>>(),
    );
    for (p, b) in patches.iter_mut().zip(&m.boundaries) {
        if let Some((_, role)) = names.iter().find(|(name, _)| *name == b.name) {
            p.role = PatchRole::from_name(role);
        }
    }
    let boundary = (m.boundaries.iter().enumerate())
        .flat_map(|(i, b)| std::iter::repeat_n(i, b.len))
        .collect();
    HandoffMesh::from_faces(
        (m.points.iter())
            .map(|p| Vec3::new(p[0], p[1], p[2]))
            .collect(),
        offsets,
        nodes,
        index(&m.owner),
        index(&m.neighbour[..m.n_interior_faces()]),
        boundary,
        vec![0; m.n_cells],
        vec!["fluid".into()],
        patches,
    )
    .map_err(export_error)
}

/// The number of cells of a build, counted by building it: the cut takes
/// seconds, and nothing else knows how many cubes it joins.
pub(crate) fn cell_count(
    data: &[u8],
    part: Part<'_>,
    plan: &Partition,
) -> Result<usize, EngineError> {
    refuse(data, plan, ExtraFiles::default())?;
    Ok(build(part, plan)?.mesh.cell_count())
}

/// Builds the part and writes its files.
#[allow(clippy::too_many_arguments)]
pub(crate) fn generate(
    data: &[u8],
    patch_map: &PatchMap,
    part: Part<'_>,
    plan: &Partition,
    dir: &MeshDirectory,
    name: &OsStr,
    format: HandoffFormat,
    extra: ExtraFiles,
    start: Instant,
    lap: &mut dyn FnMut(&'static str),
) -> Result<Value, EngineError> {
    refuse(data, plan, extra)?;
    let names = part.2;
    let Built {
        cut,
        mut mesh,
        aim,
        areas,
        volume,
        min_size,
        tolerance,
        misses,
    } = build(part, plan)?;
    lap("cubes, cut and layers");
    let (r, l) = (&cut.report, &cut.report.layers);
    let several = mesh.shared_by_several();
    let report = json!({
        "schema_version": 1,
        "algorithm": "volume_hex_cut_v1",
        "source_sha256": plan.source_sha256,
        "config_sha256": digest(&(patch_map, plan))?,
        "source_facets": part.0.facets().len(),
        "source_volume": aim.volume,
        "volume": volume,
        "patches": names.iter().enumerate().filter(|&(i, _)| aim.areas[i] > 0.0).map(|(i, (name, role))| json!({
            "id": i + 1, "name": name, "role": role,
            "layered": !part.1.iter().any(|&t| duct::patch_index(t) == i + 1 && (!duct::is_wall(t) || duct::is_slip(t))),
            "stl_area": aim.areas[i], "area": areas[i],
        })).collect::<Vec<_>>(),
        "polyhedra": mesh.cell_count(),
        "layer_polyhedra": mesh.cell_count() - cut.n_core,
        "hex_cut": {
            "cubes": r.cubes.iter().map(|&(edge, n)| json!({"edge": edge, "count": n})).collect::<Vec<_>>(),
            "smallest_edge_at_curved_walls": min_size,
            "tolerance": tolerance,
            "errors_before": misses,
            "flat_patches_cut_first": r.planes,
            "walls_that_ask_for_smaller_cubes": r.held,
            "patch_borders_not_followed": r.open_rims,
            "seconds": {"cubes": r.seconds[0], "flat_patches": r.seconds[1], "layers": r.seconds[2]},
        },
        "layers": {
            "count": plan.layers,
            "cells": l.cells,
            "first_height": {"minimum": l.first_height.0, "mean": l.first_height.1},
            "wall_area_with_layers": l.covered,
            "wall_area_with_full_height": l.full,
            "rounds": l.rounds,
        },
        "cell_pairs_with_several_faces": several.len(),
        "generation_seconds": start.elapsed().as_secs_f64(),
    });
    let mut report = report;
    if extra.units != Units::Metres {
        report["units"] = crate::duct::units_report(extra.units);
    }
    let layers: Vec<usize> = cut.layer.iter().map(|&k| usize::from(k)).collect();
    drop(cut);
    let run_report = crate::run_report::success(
        &mesh_io::file_digest(data),
        "every edge over the feature angle",
        &mesh,
        &layers,
        Vec::new(),
        &[],
        0.0,
        0.0,
    )
    .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    if extra.units != Units::Metres {
        mesh.scale(extra.units.metres());
    }
    // (a tangled cell stops the build before a file is written)
    let file = format.file_name();
    let stem = file.rsplit_once('.').map_or(file, |(stem, _)| stem);
    let report_bytes = serde_json::to_vec_pretty(&report)
        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    let mut bundle = (dir.bundle(name)).map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    bundle
        .stream("report.json", |w| w.write_all(&report_bytes))
        .map_err(stream_error)?;
    if extra.paraview {
        bundle
            .stream("volume.vtu", |w| write_foehncraft_vtu(&mesh, &[], w))
            .map_err(stream_error)?;
    }
    bundle
        .stream(file, |w| format.write(&mesh, &[], w))
        .map_err(stream_error)?;
    bundle
        .stream(&format!("{stem}.report.toml"), |w| {
            w.write_all(run_report.as_bytes())
        })
        .map_err(stream_error)?;
    lap("files");
    let evidence = crate::handoff::evidence(&mesh, "volume_hex_cut_v1", bundle.files())?;
    bundle
        .stream(crate::handoff::MESH_EVIDENCE, |w| w.write_all(&evidence))
        .map_err(stream_error)?;
    bundle.finish();
    lap("evidence");
    Ok(report)
}
