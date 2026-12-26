//! Fill the sweep regions of a region proposal with swept O-grids
//! (block-dominant meshing, BS-17, BS-18). Decided by the maintainer on a
//! card (2026-11-27): the stations of a sweep are level sets of the flow
//! potential, each meshed with the section of the pipe template (see
//! [`mesh_algorithms::fields::sweep`]). A sweep that ends at a port ends
//! there; a sweep that ends at another region is cut at the last calm
//! (flat) level set before it, so the remainder can join it on a plane.
//! The remainder (boxes, junctions, clashing parts, the stubs behind the
//! cuts) is not meshed yet: that is the polyhedral mesher with the
//! conformal join at the cuts (next step).

use std::collections::BTreeMap;
use std::time::Instant;

use mesh_algorithms::duct::{self, DuctMesh};
use mesh_algorithms::fields::Role;
use mesh_algorithms::fields::regions::{self, Kind};
use mesh_algorithms::fields::remainder::{self, Source};
use mesh_algorithms::fields::sweep::{self, CutCap, End, Side, SweepMesh, SweepOptions};
use mesh_algorithms::remesh::ClosestSet;
use mesh_algorithms::sizing::surface::Primitive;
use mesh_core::geometry::Vec3;
use mesh_core::units::Units;
use mesh_io::handoff::{CellFaces, HandoffMesh, Patch, PatchRole};
use serde_json::{Value, json};

use crate::duct::{ScaffoldBuild, ScaffoldConfig, mesh_surface};
use crate::join;
use crate::regions::{Analysis, RegionOptions, analyse};
use crate::{EngineError, ErrorCode};
use mesh_core::geometry::PatchId;
use mesh_geometry::{ClosedSurface, SurfaceTriangle};

pub const FILL_FORMAT: &str = "koflcraft.sweep-fill";
pub const FILL_ALGORITHM: &str = "sweep_potential_ogrid_v1";

/// The settings of a fill.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FillOptions {
    pub region: RegionOptions,
    /// Cells around a section (multiple of 4).
    pub cells_around: usize,
    /// Rows at the layer heights.
    pub layers: usize,
    pub growth: f64,
    /// First cell height; `None`: 0.5 % of each sweep's first section
    /// diameter.
    pub first_height: Option<f64>,
    pub core_fraction: f64,
    /// Axial cell length; `None`: the wall spacing around the section.
    pub axial_size: Option<f64>,
    /// Mesh the region behind the cuts with polyhedra and join it to the
    /// sweeps (MD-25).
    pub join: bool,
    /// Blended planar stations next to each mitre plane (default true);
    /// false keeps the level sets there (for the benchmark).
    pub mitre_blend: bool,
    /// Rectangular sections as an H-grid (default true); false gives them
    /// the O-grid of round sections (for the benchmark).
    pub h_grid: bool,
}

impl Default for FillOptions {
    fn default() -> Self {
        let s = SweepOptions::default();
        Self {
            region: RegionOptions {
                second_pass: false,
                ..RegionOptions::default()
            },
            cells_around: s.cells_around,
            layers: s.layers,
            growth: s.growth,
            first_height: None,
            core_fraction: s.core_fraction,
            axial_size: None,
            join: true,
            mitre_blend: true,
            h_grid: true,
        }
    }
}

/// The mesher the engineer chose for one region of the plan
/// (`mesher.regions`): a pipe region can be swept or meshed polyhedral,
/// every other region is polyhedral.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RegionMesher {
    Sweep,
    Polyhedral,
}

/// The boundary of the analysis mesh, each triangle with its region: what
/// the plan picture shows.
pub struct PlanView {
    pub points: Vec<Vec3>,
    pub triangles: Vec<[usize; 3]>,
    pub region: Vec<usize>,
}

/// The swept cells and the report.
pub struct Filled {
    pub report: Value,
    pub view: PlanView,
    /// The swept cells as one conforming mesh (walls, ports, and the cuts as
    /// interface patches); `None` when no sweep could be filled.
    pub mesh: Option<HandoffMesh>,
}

/// Outward faces of a hexahedron in VTK order (as the block mesher).
const HEX_FACES: [[usize; 4]; 6] = [
    [0, 4, 7, 3],
    [1, 2, 6, 5],
    [0, 1, 5, 4],
    [3, 7, 6, 2],
    [0, 3, 2, 1],
    [4, 5, 6, 7],
];

fn v3(p: Vec3) -> [f64; 3] {
    let r = |x: f64| (x * 1e6).round() / 1e6;
    [r(p.x), r(p.y), r(p.z)]
}

fn share(a: f64, b: f64) -> f64 {
    if b > 0.0 {
        ((a / b) * 1e4).round() / 1e4
    } else {
        0.0
    }
}

/// Largest angle between an interior face's normal and the line joining
/// its two cell centroids, in degrees, and the count above 70°, for the
/// faces between swept cells (the first `swept_cells`), between the others
/// and between one of each (the cuts).
pub fn non_orthogonality(mesh: &HandoffMesh, swept_cells: usize) -> [(f64, usize); 3] {
    let cells = mesh.cell_volumes();
    let mut out = [(0.0_f64, 0usize); 3];
    for f in 0..mesh.neighbour.len() {
        let ring = mesh.face(f);
        let mut n = Vec3::ZERO;
        for k in 0..ring.len() {
            n = n + mesh.points[ring[k]].cross(mesh.points[ring[(k + 1) % ring.len()]]);
        }
        let (o, m) = (mesh.owner[f], mesh.neighbour[f]);
        let d = cells[m].1 - cells[o].1;
        let c = n.dot(d) / (n.length() * d.length());
        let angle = c.clamp(-1.0, 1.0).acos().to_degrees();
        let kind = match (o < swept_cells, m < swept_cells) {
            (true, true) => 0,
            (false, false) => 1,
            _ => 2,
        };
        out[kind].0 = out[kind].0.max(angle);
        if angle > 70.0 {
            out[kind].1 += 1;
        }
    }
    out
}

/// Fill the sweep regions of an STL with its patch map; the polyhedra
/// behind the cuts take their sizes from the cut spacing alone.
pub fn fill(stl: &[u8], map: &Value, opts: FillOptions) -> Result<Filled, EngineError> {
    fill_with(stl, map, opts, None, &BTreeMap::new())
}

/// [`fill`] whose polyhedra behind the cuts take the sizes of `sizes`
/// (`kofl mesh`, maintainer 2026-11-30: the sizes of the settings, as a
/// polyhedral mesh): its tolerance, rate, grading, thickness, feature
/// angle, iterations and geometry limits, its smallest size down to and
/// largest size up to the cut spacing, which stays fixed at the caps.
/// `choice` names regions by their number in the report: a pipe region set
/// to polyhedral is not swept; a region that is not a pipe cannot be set to
/// sweep, and an unknown number is refused (`InvalidArguments`).
pub fn fill_with(
    stl: &[u8],
    map: &Value,
    opts: FillOptions,
    sizes: Option<&ScaffoldConfig>,
    choice: &BTreeMap<usize, RegionMesher>,
) -> Result<Filled, EngineError> {
    let a: Analysis = analyse(stl, map, opts.region)?;
    let t1 = Instant::now();
    let c = regions::classify(
        &a.mesh,
        &a.fem,
        &a.adjacent,
        &a.d,
        &a.p,
        opts.region.classify,
    );
    let classify_seconds = t1.elapsed().as_secs_f64();
    for (&id, &m) in choice {
        let Some(r) = c.regions.get(id) else {
            return Err(EngineError::new(
                ErrorCode::InvalidArguments,
                format!(
                    "mesher.regions names region {id}, and the plan of this geometry has regions 0 to {}",
                    c.regions.len().saturating_sub(1)
                ),
            ));
        };
        if m == RegionMesher::Sweep && r.kind != Kind::Sweep {
            return Err(EngineError::new(
                ErrorCode::InvalidArguments,
                format!(
                    "mesher.regions sets region {id} to sweep, but it is a {}, not a pipe; only pipe regions can be swept",
                    r.kind.name()
                ),
            ));
        }
    }
    // the STL's wall triangles for projection
    let walls: Vec<Primitive> = a
        .surface
        .facets()
        .iter()
        .zip(&a.roles)
        .filter(|(_, r)| **r == Role::Wall)
        .map(|(f, _)| Primitive::Triangle(f.triangle.vertices.map(|v| a.surface.vertices()[v])))
        .collect();
    let stl_walls = ClosestSet::new(walls);
    let t2 = Instant::now();
    // the sections' chord sag keeps to the wall deviation of the polyhedral
    // wall (advanced.max_wall_deviation)
    let max_dev = sizes.and_then(|c| c.max_wall_deviation);
    let run = |first: Option<f64>| -> (Vec<(usize, SweepMesh)>, Vec<Value>) {
        let mut sweeps = Vec::new();
        let mut skipped = Vec::new();
        for (i, r) in c.regions.iter().enumerate() {
            if r.kind != Kind::Sweep {
                continue;
            }
            if choice.get(&i) == Some(&RegionMesher::Polyhedral) {
                skipped.push(json!({"region": i, "reason": "mesher.regions meshes it polyhedral"}));
                continue;
            }
            let region: Vec<bool> = c.tet_region.iter().map(|&t| t == i).collect();
            let s = SweepOptions {
                cells_around: opts.cells_around,
                first_height: first.unwrap_or(f64::NAN),
                growth: opts.growth,
                layers: opts.layers,
                radial_cells: None,
                core_fraction: opts.core_fraction,
                axial_size: opts.axial_size,
                mitre_blend: opts.mitre_blend,
                h_grid: opts.h_grid,
                ..SweepOptions::default()
            };
            match sweep::fill(&a.mesh, &a.p, &region, &a.adjacent, &stl_walls, s) {
                Ok(m) => sweeps.push((
                    i,
                    within_deviation(m, s, &stl_walls, max_dev, |s| {
                        sweep::fill(&a.mesh, &a.p, &region, &a.adjacent, &stl_walls, s)
                    }),
                )),
                Err(e) => skipped.push(json!({"region": i, "reason": e})),
            }
        }
        (sweeps, skipped)
    };
    let (mut sweeps, skipped) = run(opts.first_height);
    // the region behind the cuts grows one layer stack, so every sweep
    // takes the smallest first height
    let join =
        opts.join && opts.layers > 0 && sweeps.iter().any(|(_, m)| m.ends.contains(&End::Cut));
    let first = |m: &SweepMesh| m.layer_heights.get(1).copied().unwrap_or(0.0);
    let lowest = sweeps
        .iter()
        .map(|(_, m)| first(m))
        .fold(f64::INFINITY, f64::min);
    let (mut sweeps, skipped) =
        if join && opts.first_height.is_none() && sweeps.iter().any(|(_, m)| first(m) != lowest) {
            run(Some(lowest))
        } else {
            (std::mem::take(&mut sweeps), skipped)
        };
    // the caps of the cuts (moves the layer rows of each cut section)
    let mut caps: Vec<(usize, CutCap)> = Vec::new();
    let mut join_error: Option<String> = None;
    if join {
        'caps: for (s, (_, m)) in sweeps.iter_mut().enumerate() {
            for end in 0..2 {
                if m.ends[end] == End::Cut {
                    match m.cut_cap(end) {
                        Ok(cap) => caps.push((s, cap)),
                        Err(e) => {
                            join_error = Some(e);
                            caps.clear();
                            break 'caps;
                        }
                    }
                }
            }
        }
    }
    let sweep_seconds = t2.elapsed().as_secs_f64();
    // one mesh of all swept cells
    let mut names: Vec<String> = vec!["walls".into(), "inlet".into(), "outlet".into()];
    let mut roles = vec![PatchRole::Wall, PatchRole::Inlet, PatchRole::Outlet];
    let mut points: Vec<Vec3> = Vec::new();
    let mut cells: Vec<CellFaces> = Vec::new();
    let mut boundary: Vec<(Vec<usize>, usize)> = Vec::new();
    let mut sweep_json = Vec::new();
    let mut swept_volume = 0.0;
    let mut cuts: Vec<Option<join::Cut>> = (0..caps.len()).map(|_| None).collect();
    for (s_index, (i, m)) in sweeps.iter().enumerate() {
        let base = points.len();
        let first_cell = cells.len();
        points.extend(m.points.iter().copied());
        for h in &m.hexes {
            cells.push(CellFaces {
                faces: HEX_FACES
                    .iter()
                    .map(|f| f.iter().map(|&s| base + h[s]).collect())
                    .collect(),
                zone: 0,
            });
        }
        let mut cut_patch = |end: usize| {
            names.push(format!(
                "cut_{i}_{}",
                if end == 0 { "start" } else { "end" }
            ));
            roles.push(PatchRole::Interface);
            names.len() - 1
        };
        let capped = |end: usize| caps.iter().position(|(s, c)| *s == s_index && c.end == end);
        let mut patch_of_end = |end: usize| match (m.ends[end], capped(end)) {
            (End::Port, _) => Some(end + 1),
            (End::Cut, Some(_)) => None,
            (End::Cut, None) => Some(cut_patch(end)),
        };
        let start_patch = patch_of_end(0);
        let end_patch = patch_of_end(1);
        let per = m.per_station();
        for end in 0..2 {
            if let Some(k) = capped(end) {
                let station = if end == 0 { 0 } else { m.stations.len() - 1 };
                cuts[k] = Some(join::Cut {
                    patch: 0,
                    normal: caps[k].1.normal,
                    nodes: (0..per).map(|v| base + station * per + v).collect(),
                    faces: Vec::new(),
                });
            }
        }
        for (q, side, cell) in &m.boundary {
            let (patch, end) = match side {
                Side::Wall => (Some(0), None),
                Side::Start => (start_patch, Some(0)),
                Side::Finish => (end_patch, Some(1)),
            };
            match patch {
                Some(p) => boundary.push((q.iter().map(|&v| base + v).collect(), p)),
                None => {
                    if let Some(k) = end.and_then(capped)
                        && let Some(cut) = cuts[k].as_mut()
                    {
                        cut.faces
                            .push((first_cell + cell, if end == Some(0) { 4 } else { 5 }));
                    }
                }
            }
        }
        swept_volume += m.volume;
        let st = &m.stations;
        let cut = |k: usize, end: End, calm: bool| -> Value {
            let s = &st[k];
            json!({
                "kind": match end { End::Port => "port", End::Cut => "cut" },
                "level": s.level,
                "centroid": v3(s.centroid),
                "normal": v3(s.normal),
                "area": s.area,
                "flatness": s.flatness,
                "calm": calm,
            })
        };
        sweep_json.push(json!({
            "region": i,
            "cells": m.hexes.len(),
            "first_cell": first_cell,
            "stations": st.len(),
            "section": {
                "cells_around": m.section[0],
                // more than the settings' when the sections' chord sag
                // would exceed advanced.max_wall_deviation
                "cells_around_requested": opts.cells_around,
                "rows": m.section[1],
                "core_cells": m.section[2],
                "corners": st[0].corners,
                "sharp_stations": st.iter().filter(|s| s.corners == 4).count(),
                "kind": if m.h_grid { "rectangular H-grid: the wall layers, then a tensor core clustered to all four walls" } else if st.iter().any(|s| s.corners == 4) && st.iter().any(|s| s.corners == 0) { "transition O-grid: ring corners on the section corners where they are sharp, carried by a rotation-minimising frame where the section is smooth" } else if st[0].corners == 4 { "rectangular O-grid: ring corners on the section corners" } else { "smooth: O-grid corners at 45° + 90° m of a rotation-minimising frame" },
            },
            "layer_heights": m.layer_heights,
            "ends": [cut(0, m.ends[0], m.calm_ends[0]), cut(st.len() - 1, m.ends[1], m.calm_ends[1])],
            "feature_stations": m.feature_stations,
            "missed_feature_edges": m.missed_features,
            "blended_stations": m.blended_stations,
            "unblended_mitre_sides": m.unblended_mitres,
            "max_station_flatness": st.iter().map(|s| s.flatness).fold(0.0, f64::max),
            "min_scaled_jacobian": m.min_scaled_jacobian,
            "max_wall_sag": m.wall_sag(&stl_walls),
            "volume": m.volume,
            "region_volume_between_ends": m.region_volume,
            "relative_volume_difference": if m.region_volume > 0.0 { m.volume / m.region_volume - 1.0 } else { 0.0 },
            "unlifted_nodes": m.unlifted,
        }));
    }
    // the region behind the cuts: polyhedra, joined at the cuts
    let sweep_cells = cells.len();
    let mut remainder_json = Value::Null;
    let mut poly_volume = 0.0;
    if !caps.is_empty() {
        let t3 = Instant::now();
        let steps: Vec<f64> = sweeps[caps[0].0]
            .1
            .layer_heights
            .windows(2)
            .map(|w| w[1] - w[0])
            .collect();
        let cap_list: Vec<CutCap> = caps.iter().map(|(_, c)| c.clone()).collect();
        let joined_all = remainder_mesh(&a, &cap_list, &steps, sizes).and_then(|shells| {
            let mut parts = Vec::with_capacity(shells.len());
            for (duct_mesh, cap_ids, in_shell, ports, surface_json) in shells {
                let shell_cuts: Vec<join::Cut> = (0..cuts.len())
                    .filter(|&k| in_shell[k])
                    .filter_map(|k| {
                        cuts[k].clone().map(|c| join::Cut {
                            patch: cap_ids[k],
                            ..c
                        })
                    })
                    .collect();
                let diameter = cap_list
                    .iter()
                    .zip(&in_shell)
                    .filter(|(_, i)| **i)
                    .map(|(c, _)| 2.0 * c.radius)
                    .fold(0.0, f64::max);
                let patch_of = |id: usize| -> Option<usize> {
                    if duct::is_wall(id) {
                        Some(0)
                    } else {
                        ports.iter().find(|(p, _)| *p == id).map(|(_, m)| *m)
                    }
                };
                let joined = join::join(
                    &mut points,
                    &mut cells,
                    &mut boundary,
                    sweep_cells,
                    &shell_cuts,
                    &duct_mesh,
                    &patch_of,
                    1e-8 * diameter,
                )
                .map_err(|e| EngineError::new(ErrorCode::InvalidConnectivity, e))?;
                parts.push((duct_mesh.measurements.volume, joined, surface_json));
            }
            Ok(parts)
        });
        match joined_all {
            Ok(parts) => {
                poly_volume = parts.iter().map(|p| p.0).sum();
                let sum =
                    |f: &dyn Fn(&join::Joined) -> f64| parts.iter().map(|p| f(&p.1)).sum::<f64>();
                let max = |f: &dyn Fn(&join::Joined) -> f64| {
                    parts.iter().map(|p| f(&p.1)).fold(0.0, f64::max)
                };
                remainder_json = json!({
                    "shells": parts.len(),
                    "surface": if parts.len() == 1 { parts[0].2.clone() } else { Value::Array(parts.iter().map(|p| p.2.clone()).collect()) },
                    "cells": sum(&|j| j.cells as f64) as usize,
                    "cap_faces_joined": sum(&|j| j.pieces as f64) as usize,
                    "edge_points_inserted": sum(&|j| j.edge_points as f64) as usize,
                    "welded_points": sum(&|j| j.welded as f64) as usize,
                    "max_weld_distance": max(&|j| j.max_weld),
                    "max_relative_area_error": max(&|j| j.area_error),
                    "volume": poly_volume,
                    "seconds": t3.elapsed().as_secs_f64(),
                });
            }
            Err(e) => {
                join_error = Some(e.message.clone());
                // the cuts stay open, as interface patches
                for (k, cut) in cuts.into_iter().enumerate() {
                    let Some(cut) = cut else { continue };
                    let (s, cap) = &caps[k];
                    names.push(format!(
                        "cut_{}_{}",
                        sweeps[*s].0,
                        if cap.end == 0 { "start" } else { "end" }
                    ));
                    roles.push(PatchRole::Interface);
                    for (c, fi) in cut.faces {
                        boundary.push((cells[c].faces[fi].clone(), names.len() - 1));
                    }
                }
            }
        }
    }
    if let Some(e) = &join_error {
        remainder_json = json!({"error": e});
    }
    let mut mesh = None;
    let mut validity = Value::Null;
    if !cells.is_empty() {
        let patches: Vec<Patch> = names
            .iter()
            .zip(&roles)
            .map(|(n, &role)| Patch {
                name: n.clone(),
                source_name: None,
                role,
            })
            .collect();
        let h = HandoffMesh::from_cells(points, cells, vec!["fluid".into()], &boundary, patches)
            .map_err(|e| {
                // name the cell ranges, so a bad cell can be traced to its sweep
                let ranges: Vec<Value> = sweep_json
                    .iter()
                    .map(|s| json!({"region": s["region"], "first_cell": s["first_cell"], "cells": s["cells"], "stations": s["stations"], "ends": s["ends"]}))
                    .collect();
                EngineError::new(
                    ErrorCode::InvalidConnectivity,
                    format!("{e}; sweeps: {}; cells behind the cuts from {sweep_cells}", Value::Array(ranges)),
                )
            })?;
        let summary = h.summary();
        let no = non_orthogonality(&h, sweep_cells);
        let max_no = no.iter().map(|k| k.0).fold(0.0, f64::max);
        let over: usize = no.iter().map(|k| k.1).sum();
        if summary.inverted_faces > 0 || summary.min_volume.is_nan() || summary.min_volume <= 0.0 {
            return Err(EngineError::new(
                ErrorCode::ValidationFailed,
                format!(
                    "the cells are not valid: {} inverted faces, smallest cell volume {:e}",
                    summary.inverted_faces, summary.min_volume
                ),
            ));
        }
        validity = json!({
            "cells": summary.cells,
            "faces": summary.faces,
            "points": summary.points,
            "total_volume": summary.total_volume,
            "min_volume": summary.min_volume,
            "inverted_faces": summary.inverted_faces,
            "max_relative_closure": summary.max_relative_closure,
            "max_non_orthogonality_deg": max_no,
            "faces_over_70_deg": over,
            "non_orthogonality_by_faces": {
                "between_hexahedra": {"max_deg": no[0].0, "over_70_deg": no[0].1},
                "between_polyhedra": {"max_deg": no[1].0, "over_70_deg": no[1].1},
                "at_the_cuts": {"max_deg": no[2].0, "over_70_deg": no[2].1},
            },
            "min_scaled_jacobian": sweeps.iter().map(|(_, m)| m.min_scaled_jacobian).fold(f64::INFINITY, f64::min),
            "patches": summary.patches,
        });
        mesh = Some(h);
    }
    let kv = c.kind_volumes();
    let report = json!({
        "format": FILL_FORMAT,
        "format_version": "1.0",
        "algorithm": FILL_ALGORITHM,
        "input": {
            "surface_sha256": a.sha,
            "facets": a.facets,
            "size": a.h,
            "cells_around": opts.cells_around,
            "layers": opts.layers,
            "growth": opts.growth,
            "first_height": opts.first_height,
            "core_fraction": opts.core_fraction,
            "axial_size": opts.axial_size,
        },
        "scaffold": {
            "tetrahedra": a.mesh.tets.len(),
            "volume": c.volume,
            "stl_volume": a.volume,
        },
        "regions": c.regions.iter().enumerate().map(|(i, r)| json!({
            "id": i,
            "kind": r.kind.name(),
            "volume_share": share(r.volume, c.volume),
            "centroid": v3(r.centroid),
        })).collect::<Vec<_>>(),
        "shares": {
            "sweep_regions": share(kv[0], c.volume),
            "swept_cells": share(swept_volume, c.volume),
            "polyhedral_cells": share(poly_volume, c.volume),
            "not_meshed": share((c.volume - swept_volume - poly_volume).max(0.0), c.volume),
        },
        "remainder": remainder_json,
        "sweeps": sweep_json,
        "not_swept": skipped,
        "validity": validity,
        "limitations": [
            if poly_volume > 0.0 { "the region behind the cuts is meshed as polyhedra (median dual with the sweeps' layer stack) and joined conformally at the cuts: the cut sections of the sweeps take the cap positions of the polyhedral mesh, each hex face at a cut is split into the polyhedral cap faces it holds" } else { "only the swept cells are meshed; the region behind the cuts is not (see remainder for why)" },
            "interior stations follow the potential's level sets at equal centreline spacing; at a mitre corner one station is the mitre plane and the others fan around the inner corner, so cells there are short at the inner wall and long at the outer wall (see max_non_orthogonality_deg)",
            "a sweep needs one closed wall loop per level set, each with four sharp corners or none (a square to round transition is one O-grid, no H-grid); other regions are listed under not_swept",
        ],
        "seconds": {
            "scaffold": a.scaffold_seconds,
            "fields": a.field_seconds,
            "classify": classify_seconds,
            "sweeps": sweep_seconds,
            "total": a.start.elapsed().as_secs_f64(),
        },
    });
    let view = plan_view(&a.mesh, &c.tet_region);
    Ok(Filled { report, view, mesh })
}

/// The boundary triangles of the analysis mesh with the region of the
/// tetrahedron behind each.
pub(crate) fn plan_view(mesh: &mesh_algorithms::fields::TetMesh, tet_region: &[usize]) -> PlanView {
    let mut index: std::collections::HashMap<[usize; 3], usize> = mesh
        .faces
        .iter()
        .enumerate()
        .map(|(k, (f, _))| {
            let mut key = *f;
            key.sort_unstable();
            (key, k)
        })
        .collect();
    let mut region = vec![0; mesh.faces.len()];
    for (t, tet) in mesh.tets.iter().enumerate() {
        for a in 0..4 {
            if let Some(k) = index.remove(&mesh_algorithms::fields::face_key(tet, a)) {
                region[k] = tet_region[t];
            }
        }
    }
    PlanView {
        points: mesh.points.clone(),
        triangles: mesh.faces.iter().map(|(f, _)| *f).collect(),
        region,
    }
}

/// The plan surface as a VTU: cell data `Region` (its number) and
/// `Hexahedra` (1 where the region is swept).
pub fn plan_vtu(view: &PlanView, rows: &[Value]) -> Result<Vec<u8>, EngineError> {
    let swept: Vec<usize> =
        view.region
            .iter()
            .map(|&r| {
                usize::from(rows.iter().any(|row| {
                    row["region"].as_u64() == Some(r as u64) && row["mesher"] == "sweep"
                }))
            })
            .collect();
    let mut out = Vec::new();
    mesh_io::picture::surface_vtu(
        &view.points,
        &view.triangles,
        &[("Region", &view.region), ("Hexahedra", &swept)],
        &mut out,
    )
    .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    Ok(out)
}

/// Colours of the plan: blues for swept regions, oranges for polyhedral.
pub(crate) const SWEPT: [[u8; 3]; 4] = [
    [47, 111, 176],
    [94, 155, 213],
    [31, 78, 121],
    [127, 179, 224],
];
pub(crate) const POLY: [[u8; 3]; 4] = [
    [217, 130, 43],
    [232, 163, 61],
    [181, 101, 29],
    [240, 178, 107],
];

/// The plan picture (SVG): the domain from four sides, each region in the
/// colour of its mesher (blue: hexahedra, orange: polyhedra) with its
/// number, and a line per region.
pub fn plan_picture(view: &PlanView, rows: &[Value], title: &str, note: &str) -> String {
    let n = rows.len().max(1);
    let mut colours = vec![[160, 160, 160]; n];
    let mut labels = Vec::new();
    let mut legend = Vec::new();
    for (k, row) in rows.iter().enumerate() {
        let id = row["region"].as_u64().unwrap_or(k as u64) as usize;
        let swept = row["mesher"] == "sweep";
        let c = if swept { SWEPT[id % 4] } else { POLY[id % 4] };
        if id < colours.len() {
            colours[id] = c;
        }
        if let Some(p) = row["centroid"].as_array() {
            let q: Vec<f64> = p.iter().filter_map(Value::as_f64).collect();
            if q.len() == 3 {
                labels.push((id.to_string(), Vec3::new(q[0], q[1], q[2])));
            }
        }
        let share = 100.0 * row["volume_share"].as_f64().unwrap_or(0.0);
        let text = if swept {
            format!(
                "{id}: hexahedra (sweep), {share:.0} % of the volume, {} hexahedra",
                row["hexahedra"]
            )
        } else {
            format!(
                "{id}: polyhedra ({}), {share:.0} % of the volume{}",
                row["kind"].as_str().unwrap_or("region"),
                row["why"]
                    .as_str()
                    .filter(|_| row["kind"] == "sweep")
                    .map(|w| format!(": {w}"))
                    .unwrap_or_default()
            )
        };
        legend.push((Some(c), text));
    }
    if !note.is_empty() {
        legend.push((None, note.to_string()));
    }
    mesh_io::picture::svg(&mesh_io::picture::Scene {
        points: &view.points,
        triangles: &view.triangles,
        group: &view.region,
        colours: &colours,
        labels: &labels,
        title,
        legend: &legend,
        lines: &[],
    })
}

/// The polyhedral mesh of one closed shell behind the cuts, the patch id
/// of every cap (meaningful for the caps in `in_shell`), the caps it holds,
/// the STL ports inside it as (patch id, merged patch) and a report.
type Remainder = (DuctMesh, Vec<usize>, Vec<bool>, Vec<(usize, usize)>, Value);

/// The polyhedral mesh of the region behind the cuts (MD-25): the STL
/// without the swept ducts, closed by the caps, meshed by the median dual
/// with the sweeps' layer stack, one mesh per closed shell (two headers
/// joined by swept tubes are two shells).
fn remainder_mesh(
    a: &Analysis,
    caps: &[CutCap],
    steps: &[f64],
    sizes: Option<&ScaffoldConfig>,
) -> Result<Vec<Remainder>, EngineError> {
    let bad = |m: String| EngineError::new(ErrorCode::InvalidDomain, m);
    let triangles: Vec<[usize; 3]> = a
        .surface
        .facets()
        .iter()
        .map(|f| f.triangle.vertices)
        .collect();
    let rem = remainder::remainder_surface(a.surface.vertices(), &triangles, caps).map_err(bad)?;
    // the closed shells: triangles joined over shared edges
    let mut parent: Vec<usize> = (0..rem.triangles.len()).collect();
    fn root(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    let mut edge_owner: std::collections::HashMap<(usize, usize), usize> =
        std::collections::HashMap::new();
    for (f, t) in rem.triangles.iter().enumerate() {
        for e in 0..3 {
            let (u, v) = (t[e], t[(e + 1) % 3]);
            if let Some(&g) = edge_owner.get(&(u.min(v), u.max(v))) {
                let (rf, rg) = (root(&mut parent, f), root(&mut parent, g));
                parent[rf] = rg;
            } else {
                edge_owner.insert((u.min(v), u.max(v)), f);
            }
        }
    }
    let mut shells: Vec<Vec<usize>> = Vec::new();
    let mut shell_of: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for f in 0..rem.triangles.len() {
        let r = root(&mut parent, f);
        let k = *shell_of.entry(r).or_insert_with(|| {
            shells.push(Vec::new());
            shells.len() - 1
        });
        shells[k].push(f);
    }
    let mut out = Vec::with_capacity(shells.len());
    for shell in &shells {
        let mut new_id = vec![usize::MAX; rem.points.len()];
        let mut shell_points = Vec::new();
        let shell_triangles: Vec<[usize; 3]> = shell
            .iter()
            .map(|&f| {
                rem.triangles[f].map(|v| {
                    if new_id[v] == usize::MAX {
                        new_id[v] = shell_points.len();
                        shell_points.push(rem.points[v]);
                    }
                    new_id[v]
                })
            })
            .collect();
        let shell_source: Vec<Source> = shell.iter().map(|&f| rem.source[f]).collect();
        out.push(shell_mesh(
            a,
            caps,
            steps,
            shell_points,
            shell_triangles,
            shell_source,
            rem.dropped,
            sizes,
        )?);
    }
    Ok(out)
}

/// The polyhedral mesh of one closed shell behind the cuts.
#[allow(clippy::too_many_arguments)]
fn shell_mesh(
    a: &Analysis,
    caps: &[CutCap],
    steps: &[f64],
    points: Vec<Vec3>,
    triangles: Vec<[usize; 3]>,
    source: Vec<Source>,
    dropped: usize,
    sizes: Option<&ScaffoldConfig>,
) -> Result<Remainder, EngineError> {
    let bad = |m: String| EngineError::new(ErrorCode::InvalidDomain, m);
    let in_shell: Vec<bool> = (0..caps.len())
        .map(|k| {
            source
                .iter()
                .any(|s| matches!(*s, Source::Cap(c) if c == k))
        })
        .collect();
    let has = |role: Role| {
        source
            .iter()
            .any(|s| matches!(*s, Source::Facet(f) if a.roles[f] == role))
    };
    if has(Role::Symmetry) {
        return Err(bad(
            "symmetry planes behind the cuts are not supported by the join yet".into(),
        ));
    }
    // STL ports keep their ids (1 inlet, 2 outlet), the cuts take the free ones
    let mut free = Vec::new();
    let mut ports = Vec::new();
    for (id, role) in [(1, Role::Inlet), (2, Role::Outlet)] {
        if has(role) {
            ports.push((id, id));
        } else {
            free.push(id);
        }
    }
    // every cut cap takes a free cap id; past two openings the caps share
    // one (the mesher gives each connected cap its own similarity, and the
    // join tells caps of one id apart by their planes)
    let shared = free.first().copied().unwrap_or(1);
    let mut cap_ids = vec![shared; caps.len()];
    for (j, k) in (0..caps.len()).filter(|&k| in_shell[k]).enumerate() {
        cap_ids[k] = free.get(j).copied().unwrap_or(shared);
    }
    let patches: Vec<usize> = source
        .iter()
        .map(|s| match *s {
            Source::Facet(f) => match a.roles[f] {
                Role::Inlet => 1,
                Role::Outlet => 2,
                _ => duct::WALL,
            },
            Source::Strip(_) => duct::WALL,
            Source::Cap(k) => cap_ids[k],
        })
        .collect();
    let faces: Vec<SurfaceTriangle> = triangles
        .iter()
        .zip(&patches)
        .map(|(t, &p)| SurfaceTriangle {
            vertices: *t,
            patch: PatchId(p - 1),
        })
        .collect();
    let surface = ClosedSurface::new(points, faces, vec!["1".into(), "2".into(), "3".into()])
        .map_err(|e| {
            bad(format!(
                "the region behind the cuts is not a closed surface: {e}"
            ))
        })?;
    // sizes: the cuts' wall spacing at the caps, the analysis spacing inside
    let spacing = caps
        .iter()
        .zip(&in_shell)
        .filter(|(_, i)| **i)
        .map(|(c, _)| {
            let rim = &c.points[..c.rim];
            (0..rim.len())
                .map(|i| (rim[(i + 1) % rim.len()] - rim[i]).length())
                .sum::<f64>()
                / rim.len() as f64
        })
        .fold(f64::INFINITY, f64::min);
    let build = match sizes.map(|c| &c.build) {
        Some(b) => ScaffoldBuild {
            min_size: b.min_size.min(spacing),
            max_size: b.max_size.max(spacing),
            rim_size: Some(spacing),
            fixed_caps: true,
            ..b.clone()
        },
        None => ScaffoldBuild {
            tolerance: 0.01 * spacing,
            min_size: 0.125 * spacing,
            max_size: a.h.max(spacing),
            rate: 0.4,
            rim_size: Some(spacing),
            feature_angle: 30.0,
            feature_lines: false,
            iterations: 10,
            thickness: None,
            grading: None,
            // the cut faces are the sweeps' end faces: never re-meshed
            fixed_caps: true,
        },
    };
    let report_build = json!({
        "tolerance": build.tolerance, "min_size": build.min_size, "max_size": build.max_size,
        "rate": build.rate, "rim_size": build.rim_size,
    });
    let (mesh, _shell, built) = mesh_surface(
        &surface,
        &patches,
        build,
        steps,
        sizes.map_or(0.002, |c| c.max_relative_geometry_error),
        sizes.and_then(|c| c.max_wall_deviation),
    )?;
    let report = json!({
        "stl_facets_dropped": dropped,
        "triangles": triangles.len(),
        "caps": in_shell.iter().filter(|&&i| i).count(),
        "build": report_build,
        "scaffold": built,
    });
    Ok((mesh, cap_ids, in_shell, ports, report))
}

/// Most cells around a section that [`within_deviation`] raises to.
const MAX_CELLS_AROUND: usize = 128;

/// The sweep `m` built with `s`, or, when the chord sag of its sections
/// against the wall exceeds `max_dev`, the sweep rebuilt by `build` with
/// more cells around (a multiple of 4, from sag ~ 1/n²) at the same axial
/// spacing, until the sag is within `max_dev` or [`MAX_CELLS_AROUND`] is
/// reached. A rebuild that fails keeps the last sweep. At 16 around a round
/// pipe's polygon misses 2.5 % of its section and deviates r(1 - cos 11.25°)
/// from the wall, 0.48 mm on the Manifold's 50 mm pipes, while the
/// polyhedral wall keeps to `max_dev`.
fn within_deviation(
    mut m: SweepMesh,
    s: SweepOptions,
    stl: &ClosestSet,
    max_dev: Option<f64>,
    build: impl Fn(SweepOptions) -> Result<SweepMesh, String>,
) -> SweepMesh {
    let Some(dev) = max_dev.filter(|d| *d > 0.0) else {
        return m;
    };
    let axial = s.axial_size.unwrap_or(m.axial);
    loop {
        let sag = m.wall_sag(stl);
        let n = m.section[0];
        if sag <= dev || n >= MAX_CELLS_AROUND {
            return m;
        }
        let want = (n as f64 * (sag / dev).sqrt()).ceil() as usize;
        let next = want.next_multiple_of(4).max(n + 4).min(MAX_CELLS_AROUND);
        match build(SweepOptions {
            cells_around: next,
            axial_size: Some(axial),
            ..s
        }) {
            Ok(r) => m = r,
            Err(_) => return m,
        }
    }
}

/// Why a fill is not a whole mesh of the domain, if it is not: no sweep
/// fits, the polyhedra behind the cuts were not built or not joined, or a
/// part of the domain has no cells. `kofl mesh` meshes the domain
/// polyhedral then and says why (maintainer, 2026-11-30).
pub fn incomplete(filled: &Filled) -> Option<String> {
    let r = &filled.report;
    let Some(mesh) = &filled.mesh else {
        let refused = r["not_swept"].as_array().map_or(0, Vec::len);
        let chosen = r["not_swept"].as_array().is_some_and(|a| {
            a.iter()
                .all(|n| n["reason"] == "mesher.regions meshes it polyhedral")
        });
        return Some(if refused > 0 && chosen {
            "mesher.regions meshes every pipe region polyhedral".into()
        } else if refused > 0 {
            format!(
                "no sweep could be filled ({refused} sweep regions refused, the first: {})",
                r["not_swept"][0]["reason"]
            )
        } else {
            "no part of the domain fits a sweep".into()
        });
    };
    if let Some(e) = r["remainder"]["error"].as_str() {
        return Some(format!(
            "the polyhedra behind the cuts could not be built or joined: {e}"
        ));
    }
    if mesh.patches.iter().any(|p| p.role == PatchRole::Interface) {
        return Some("a cut between a sweep and the rest stayed open".into());
    }
    // without cuts nothing is meshed behind the sweeps: every region must
    // be one of them (the volume cannot tell: a 16-gon section alone
    // leaves 2.5 % of a round pipe outside the cells)
    if r["remainder"].is_null() {
        let swept: Vec<u64> = r["sweeps"]
            .as_array()
            .map(|a| a.iter().filter_map(|s| s["region"].as_u64()).collect())
            .unwrap_or_default();
        let left: Vec<String> = r["regions"]
            .as_array()
            .map(|a| {
                a.iter()
                    .filter(|g| !g["id"].as_u64().is_some_and(|id| swept.contains(&id)))
                    .map(|g| format!("{} {}", g["kind"].as_str().unwrap_or("region"), g["id"]))
                    .collect()
            })
            .unwrap_or_default();
        if !left.is_empty() {
            return Some(format!(
                "the sweeps run from port to port and leave {} without cells (not swept: {})",
                left.join(", "),
                r["not_swept"]
            ));
        }
    }
    None
}

/// The plan of a fill (`kofl mesh --plan`): every region by its number
/// with its kind, volume share, centre and the mesher it gets (`sweep`:
/// hexahedra, `polyhedral`), with the reason where a pipe region is not
/// swept.
pub fn plan(report: &Value) -> Vec<Value> {
    let empty = Vec::new();
    let sweeps = report["sweeps"].as_array().unwrap_or(&empty);
    let not_swept = report["not_swept"].as_array().unwrap_or(&empty);
    report["regions"]
        .as_array()
        .unwrap_or(&empty)
        .iter()
        .map(|r| {
            let id = &r["id"];
            let swept = sweeps.iter().find(|s| s["region"] == *id);
            let refused = not_swept.iter().find(|s| s["region"] == *id);
            let kind = r["kind"].as_str().unwrap_or("region");
            let mut row = json!({
                "region": id,
                "kind": kind,
                "volume_share": r["volume_share"],
                "centroid": r["centroid"],
                "mesher": if swept.is_some() { "sweep" } else { "polyhedral" },
            });
            match (swept, refused) {
                (Some(s), _) => {
                    row["hexahedra"] = s["cells"].clone();
                    row["section"] = s["section"]["kind"].clone();
                }
                (None, Some(n)) => row["why"] = n["reason"].clone(),
                (None, None) => {
                    row["why"] = json!(format!("a {kind}, not a pipe: polyhedra"));
                }
            }
            row
        })
        .collect()
}

/// Write a filled mesh into the new directory `name`: the solver mesh
/// (`handoff`), `report.json`, `mesh-evidence.json` and, when asked for,
/// the ParaView files (`volume.vtu`, `inlet.vtu`, `outlet.vtu`,
/// `walls.vtu`, `mesh.vtm`) and `mesh.msh`.
pub fn write(
    mesh: &HandoffMesh,
    report: &Value,
    handoff: crate::handoff::HandoffFormat,
    extra: crate::duct::ExtraFiles,
    dir: &crate::MeshDirectory,
    name: &std::ffi::OsStr,
) -> Result<(), EngineError> {
    let mut report = report.clone();
    let mut in_metres = None;
    if extra.units != Units::Metres {
        report["units"] = crate::duct::units_report(extra.units);
        let mut m = mesh.clone();
        m.scale(extra.units.metres());
        in_metres = Some(m);
    }
    let mesh = in_metres.as_ref().unwrap_or(mesh);
    let json_report = serde_json::to_vec_pretty(&report)
        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    let fail = crate::handoff::stream_error;
    let mut bundle = dir
        .bundle(name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    let algorithm = [("koflcraft_algorithm", FILL_ALGORITHM.to_string())];
    if extra.paraview {
        bundle
            .stream("volume.vtu", |w| {
                crate::handoff::HandoffFormat::Vtu.write(mesh, &algorithm, w)
            })
            .map_err(fail)?;
    }
    if extra.gmsh {
        bundle
            .stream("mesh.msh", |w| {
                mesh_io::viewer::write_gmsh(mesh, mesh_io::GmshVersion::V4_1, w)
            })
            .map_err(fail)?;
    }
    if extra.paraview {
        bundle
            .stream("mesh.vtm", |w| w.write_all(mesh_io::viewer::MULTIBLOCK))
            .map_err(fail)?;
        for (group, file) in ["inlet.vtu", "outlet.vtu", "walls.vtu"]
            .into_iter()
            .enumerate()
        {
            bundle
                .stream(file, |w| mesh_io::viewer::patch_vtu(mesh, group + 1, w))
                .map_err(fail)?;
        }
    }
    bundle
        .stream("report.json", |w| w.write_all(&json_report))
        .map_err(fail)?;
    bundle
        .stream(handoff.file_name(), |w| handoff.write(mesh, &algorithm, w))
        .map_err(fail)?;
    let evidence = crate::handoff::evidence(mesh, FILL_ALGORITHM, bundle.files())?;
    bundle
        .stream(crate::handoff::MESH_EVIDENCE, |w| w.write_all(&evidence))
        .map_err(fail)?;
    bundle.finish();
    Ok(())
}

/// Fill and write the bundle: `foehncraft.vtu` (the swept cells, walls,
/// ports and cuts), `report.json` and `mesh-evidence.json` into a new
/// directory. Fails when no sweep could be filled.
pub fn generate(
    stl: &[u8],
    map: &Value,
    opts: FillOptions,
    dir: &crate::MeshDirectory,
    name: &std::ffi::OsStr,
) -> Result<Value, EngineError> {
    let filled = fill(stl, map, opts)?;
    let Some(mesh) = filled.mesh else {
        return Err(EngineError::new(
            ErrorCode::GenerationFailed,
            format!(
                "no sweep region could be filled: {}",
                filled.report["not_swept"]
            ),
        ));
    };
    let report = filled.report;
    let json_report = serde_json::to_vec_pretty(&report)
        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    let fail = crate::handoff::stream_error;
    let mut bundle = dir
        .bundle(name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    bundle
        .stream(crate::handoff::FOEHNCRAFT_VTU, |w| {
            crate::handoff::HandoffFormat::Vtu.write(
                &mesh,
                &[("koflcraft_algorithm", FILL_ALGORITHM.to_string())],
                w,
            )
        })
        .map_err(fail)?;
    bundle
        .stream("report.json", |w| w.write_all(&json_report))
        .map_err(fail)?;
    let evidence = crate::handoff::evidence(&mesh, FILL_ALGORITHM, bundle.files())?;
    bundle
        .stream(crate::handoff::MESH_EVIDENCE, |w| w.write_all(&evidence))
        .map_err(fail)?;
    bundle.finish();
    Ok(report)
}
