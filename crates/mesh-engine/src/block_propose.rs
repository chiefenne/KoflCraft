//! Automatic rough blocking (B4; BS-22, BS-23, BS-30, BS-31): a block
//! topology proposed for a part, by "skeleton, sections, sweep"
//! (`research/automatic-rough-blocking.md`).
//!
//! The regions and their fields are those of `regions.propose`. A sweep
//! region gets the stations the sweep fill uses
//! ([`mesh_algorithms::fields::sweep::skeleton`]) and a section layout
//! carried along them ([`mesh_algorithms::block::propose`]): blocks with
//! spline edges through the stations, the wall faces tied to the STL's wall
//! facets, so the grid slides on the wall like one of a hand-written
//! topology. Each region passes the gate on a trial grid that is not
//! written: `block.check`, the variational smoother without a fold, and
//! the smallest scaled Jacobian (0.4 good, 0.2 to 0.4 kept and flagged,
//! below 0.2 the next layout or route).
//!
//! This first step blocks sweeps, and a T of two round pipes by its
//! template ([`tee`]). Other junctions, chambers and bodies in the
//! flow are listed as not blocked, each with its reason (AG-08); their
//! routes (templates, split pieces, polyhedra) are the next steps.
//!
//! A proposal is not a blocking yet (BS-30): its topology carries the
//! state `proposal` with `confirmed: false`, [`picture`] shows the block
//! edges on the part, and `kofl mesh` grids it only after [`confirm`]
//! (the engineer's `--confirm`, or `block.confirm`).

use std::collections::BTreeMap;
use std::time::Instant;

use mesh_algorithms::block::grid::BlockGrid;
use mesh_algorithms::block::propose::{
    self as carry, CarryOptions, FINISH, START, SectionLayout, Stations, SweptBlocks, WALL,
};
use mesh_algorithms::block::sector::{self, PlaneFace, Sector};
use mesh_algorithms::block::stretch::{self, Source};
use mesh_algorithms::block::{attach, cross_field, grade};
use mesh_algorithms::fields::Role;
use mesh_algorithms::fields::regions::{self, Kind};
use mesh_algorithms::fields::sweep::{self, End, Skeleton, SweepOptions};
use mesh_algorithms::remesh::ClosestSet;
use mesh_algorithms::sizing::surface::Primitive;
use mesh_core::geometry::{PatchId, Vec3};
use mesh_geometry::SurfaceTriangle;
use mesh_io::handoff::PatchRole;
use serde_json::{Value, json};

use crate::block::{
    self, CurveFile, PatchFile, ProposalState, Reference, SurfaceFile, SurfaceShape, TopologyFile,
};
use crate::fill::{self, PlanView};
use crate::patches::{PATCH_MAP_FORMAT, PATCH_MAP_FORMAT_VERSION, PatchDef, PatchMap};
use crate::regions::{Analysis, RegionOptions, analyse_surface};
use crate::{EngineError, ErrorCode};

mod passage;
mod tee;

pub const PROPOSAL_FORMAT: &str = "koflcraft.block-proposal";
pub const PROPOSAL_FORMAT_VERSION: &str = "1.0";
pub const PROPOSAL_ALGORITHM: &str = "skeleton_sections_sweep_v1";
/// The name of the proposal as the topology's `reference.template`.
pub const PROPOSAL_REFERENCE: &str = "block.propose";

/// The gate of BS-31 (maintainer card, 2026-12-14): the smallest scaled
/// Jacobian of a region's trial grid.
pub const GATE_GOOD: f64 = 0.4;
pub const GATE_MINIMUM: f64 = 0.2;
/// How much better (smallest scaled Jacobian of the trial grid) a layout
/// must be to be recommended over one that comes before it in a region's
/// list: the layouts of the template catalogue come first and win a near
/// tie.
pub const LAYOUT_MARGIN: f64 = 0.05;
/// The picture says how tall the tallest wall cell of a region is when it
/// is more than this many times the wall spacing asked for.
pub const WALL_SPACING_NOTE: f64 = 1.5;
/// The picture says how skewed the most skewed face of a region's trial
/// grid is when it is above this: the level at which FoehnCraft's reader
/// (`foehn mesh`) lists skewed faces among its warnings.
pub const SKEWNESS_NOTE: f64 = 0.9;
/// With a wall spacing asked, a layout whose tallest wall cell is smaller
/// than another's by more than this factor is recommended before it,
/// whatever their scaled Jacobians.
pub const SPACING_FACTOR: f64 = 2.0;

/// The surface of the topology that holds the wall facets.
const WALL_SURFACE: &str = "wall";

/// A line named by hand: a point of it and its direction (any length,
/// either way).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HandAxis {
    pub point: Vec3,
    pub direction: Vec3,
}

/// The settings of a proposal.
#[derive(Clone, Debug, PartialEq)]
pub struct ProposeOptions {
    pub region: RegionOptions,
    /// Cells around a section; the cell size along the wall and along the
    /// sweep is the first section's perimeter over this.
    pub cells_around: usize,
    /// Height of the first cell at the wall; `None`: uniform edges (the
    /// spacings are set on the proposal with `block.set_distribution`).
    pub first_height: Option<f64>,
    /// Largest growth from the wall cell to the core.
    pub max_growth: f64,
    /// The O-grid's core corners, as a share of the way from the centre.
    pub core_fraction: f64,
    /// Run the gate on a trial grid (default true). Off, every region is
    /// kept unchecked.
    pub gate: bool,
    /// The axis of a half model or a whole part of revolution, named by
    /// hand (`mesher.axis`): a part with one symmetry plane is then blocked
    /// round this line in that plane, a part without symmetry faces and
    /// handles round this line through a whole turn, whatever share of its
    /// walls turns about it. `None`: the axis is found from the walls
    /// ([`sector::half_model`], [`sector::whole_part`]).
    pub axis: Option<HandAxis>,
    /// The names the topology gives the surface file and its patch map
    /// (read relative to the topology file's folder).
    pub surface_file: String,
    pub patch_map_file: String,
    /// The names of the picture and the report written beside the
    /// topology, which its `proposal` state points the engineer to.
    pub picture_file: String,
    pub report_file: String,
}

impl Default for ProposeOptions {
    fn default() -> Self {
        let c = CarryOptions::default();
        Self {
            // as the sweep fill, whose stations these are
            region: RegionOptions {
                second_pass: false,
                // a part without openings that is one closed tube (a ring,
                // a coil) is cut open at one section and blocked as a
                // sweep that closes on itself
                closed_loops: true,
                ..RegionOptions::default()
            },
            cells_around: c.cells_around,
            first_height: None,
            max_growth: c.max_growth,
            core_fraction: c.core_fraction,
            gate: true,
            axis: None,
            surface_file: "surface.stl".into(),
            patch_map_file: "patches.json".into(),
            picture_file: "blocks.svg".into(),
            report_file: "proposal.json".into(),
        }
    }
}

/// A proposal.
pub struct Proposed {
    /// The report `koflcraft.block-proposal`.
    pub report: Value,
    /// The topology of every blocked region, its wall facets read; `None`
    /// when no region could be blocked.
    pub topology: Option<TopologyFile>,
    /// The patches of the input as a `koflcraft.patch-map`, the file the
    /// topology's wall surface names.
    pub patch_map: PatchMap,
    /// The surface of the part with the region of each triangle, for the
    /// picture.
    pub view: PlanView,
    /// Per triangle of `view`: whether the blocks reach it. A pipe region
    /// is blocked between its end stations, which stop short of a
    /// junction; the stretch behind them is not blocked.
    pub reached: Vec<bool>,
}

fn bad(code: ErrorCode, m: impl std::fmt::Display) -> EngineError {
    EngineError::new(code, m)
}

fn r6(x: f64) -> f64 {
    (x * 1e6).round() / 1e6
}

/// A length with three significant digits, as an engineer writes it
/// (0.00985, not 9.85e-3).
pub fn digits3(x: f64) -> String {
    if !(x.is_finite() && x != 0.0) {
        return format!("{x}");
    }
    let scale = 10f64.powi(2 - x.abs().log10().floor() as i32);
    format!("{}", (x * scale).round() / scale)
}

fn share(a: f64, b: f64) -> f64 {
    if b > 0.0 {
        ((a / b) * 1e4).round() / 1e4
    } else {
        0.0
    }
}

/// The patch map of the input as a `koflcraft.patch-map`: a map is taken as
/// it is, a port file (`default_patch`, `ports`) or a map without its
/// header is written out with the STL's digest.
pub fn patch_map(map: &Value, facets: usize, sha256: &str) -> Result<PatchMap, EngineError> {
    let invalid = |m: String| bad(ErrorCode::InvalidPatchMap, m);
    let role = |v: &Value| -> PatchRole {
        serde_json::from_value(v.clone()).unwrap_or(PatchRole::Unspecified)
    };
    let name = |v: &Value, what: &str| -> Result<String, EngineError> {
        v.as_str()
            .map(str::to_string)
            .ok_or_else(|| invalid(format!("{what} has no name")))
    };
    let (patches, facet_patch): (Vec<PatchDef>, Vec<usize>) =
        if let (Some(ps), Some(fp)) = (map["patches"].as_array(), map["facet_patch"].as_array()) {
            let patches = ps
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    Ok(PatchDef {
                        name: name(&p["name"], &format!("patch {i}"))?,
                        role: role(&p["role"]),
                        source_name: p["source_name"].as_str().map(str::to_string),
                        periodic: p
                            .get("periodic")
                            .and_then(|v| serde_json::from_value(v.clone()).ok()),
                    })
                })
                .collect::<Result<Vec<_>, EngineError>>()?;
            let facet_patch = fp
                .iter()
                .enumerate()
                .map(|(f, p)| {
                    p.as_u64()
                        .map(|p| p as usize)
                        .filter(|&p| p < patches.len())
                        .ok_or_else(|| invalid(format!("facet {f} has no valid patch")))
                })
                .collect::<Result<Vec<_>, EngineError>>()?;
            (patches, facet_patch)
        } else if let Some(ports) = map["ports"].as_array() {
            let mut patches = vec![PatchDef {
                name: name(&map["default_patch"]["name"], "the default patch")?,
                role: role(&map["default_patch"]["role"]),
                source_name: None,
                periodic: None,
            }];
            let mut facet_patch = vec![0; facets];
            for (i, p) in ports.iter().enumerate() {
                let range = (
                    p["facet_range"][0].as_u64().map(|a| a as usize),
                    p["facet_range"][1].as_u64().map(|b| b as usize),
                );
                let (Some(a), Some(b)) = range else {
                    return Err(invalid(format!("port {i} has no valid facet_range")));
                };
                if a >= b || b > facets {
                    return Err(invalid(format!("port {i} has no valid facet_range")));
                }
                patches.push(PatchDef {
                    name: name(&p["name"], &format!("port {i}"))?,
                    role: role(&p["role"]),
                    source_name: None,
                    periodic: None,
                });
                facet_patch[a..b].fill(patches.len() - 1);
            }
            (patches, facet_patch)
        } else {
            return Err(invalid(
                "expected a patch map (patches, facet_patch) or a port file (ports)".into(),
            ));
        };
    if facet_patch.len() != facets {
        return Err(invalid(format!(
            "the patch map has {} facets, the STL {facets}",
            facet_patch.len()
        )));
    }
    let resolution = crate::patches::resolution_in(map)?;
    Ok(PatchMap {
        format: PATCH_MAP_FORMAT.into(),
        format_version: crate::patches::version_of(&patches, resolution).into(),
        resolution,
        source_sha256: sha256.into(),
        facet_count: facets,
        patches,
        facet_patch,
    })
}

/// The facets of the input by patch, for naming the block faces.
struct Patches<'a> {
    map: &'a PatchMap,
    /// Per patch of the map: the role its facets have in the fields and a
    /// search set of them (`None` for a patch without facets).
    sets: Vec<(Role, Option<ClosestSet>)>,
    /// The wall facets, as the topology's wall surface reads them.
    wall_vertices: Vec<Vec3>,
    wall_triangles: Vec<[usize; 3]>,
}

impl<'a> Patches<'a> {
    fn new(a: &Analysis, map: &'a PatchMap) -> Self {
        Self::of(&a.surface, &a.roles, map)
    }

    fn of(surface: &mesh_geometry::ClosedSurface, facet_roles: &[Role], map: &'a PatchMap) -> Self {
        let corners = |f: usize| {
            surface.facets()[f]
                .triangle
                .vertices
                .map(|v| surface.vertices()[v])
        };
        let mut items: Vec<Vec<Primitive>> = vec![Vec::new(); map.patches.len()];
        let mut roles = vec![Role::Wall; map.patches.len()];
        for (f, &p) in map.facet_patch.iter().enumerate() {
            items[p].push(Primitive::Triangle(corners(f)));
            roles[p] = facet_roles[f];
        }
        let mut index = std::collections::HashMap::new();
        let mut wall_vertices = Vec::new();
        let mut wall_triangles = Vec::new();
        for (f, facet) in surface.facets().iter().enumerate() {
            if facet_roles[f] != Role::Wall {
                continue;
            }
            wall_triangles.push(facet.triangle.vertices.map(|v| {
                *index.entry(v).or_insert_with(|| {
                    wall_vertices.push(surface.vertices()[v]);
                    wall_vertices.len() - 1
                })
            }));
        }
        Self {
            map,
            sets: roles
                .into_iter()
                .zip(items)
                .map(|(r, i)| (r, (!i.is_empty()).then(|| ClosestSet::new(i))))
                .collect(),
            wall_vertices,
            wall_triangles,
        }
    }

    /// The patch of the map closest to `x` among those `keep` takes.
    fn nearest(&self, x: Vec3, keep: impl Fn(Role) -> bool) -> Option<usize> {
        let mut best: Option<(usize, f64)> = None;
        for (p, (role, set)) in self.sets.iter().enumerate() {
            if !keep(*role) {
                continue;
            }
            if let Some((_, d)) = set.as_ref().and_then(|s| s.closest(x))
                && best.is_none_or(|(_, b)| d < b)
            {
                best = Some((p, d));
            }
        }
        best.map(|(p, _)| p)
    }

    /// The names of the patches whose facets are walls, in map order.
    fn wall_names(&self) -> Vec<String> {
        self.sets
            .iter()
            .zip(&self.map.patches)
            .filter(|((r, s), _)| *r == Role::Wall && s.is_some())
            .map(|(_, p)| p.name.clone())
            .collect()
    }
}

/// One sweep region carried with one layout, as a topology of its own.
struct Carried {
    file: TopologyFile,
    swept: SweptBlocks,
    /// The patch at the start and at the end.
    end_patches: [String; 2],
}

fn centre(file: &TopologyFile, face: &[usize; 4]) -> Vec3 {
    face.iter().fold(Vec3::ZERO, |s, &v| {
        let p = file.vertices[v];
        s + Vec3::new(p[0], p[1], p[2])
    }) / 4.0
}

/// The patches the two ends of a sweep region get: the port it starts or
/// ends at, else a cut named after the region.
fn sweep_ends(region: usize, sk: &Skeleton, patches: &Patches) -> Vec<(String, PatchRole)> {
    let n = sk.rings.len();
    // a sweep that closes on itself has no ends
    if sk.closed {
        return Vec::new();
    }
    [(0, 0), (1, n - 1)]
        .into_iter()
        .map(|(e, ring)| {
            let port = match sk.ends[e] {
                End::Port => patches.nearest(sk.rings[ring].centroid, |r| {
                    matches!(r, Role::Inlet | Role::Outlet)
                }),
                End::Cut => None,
            };
            match port {
                Some(p) => {
                    let def = &patches.map.patches[p];
                    (def.name.clone(), def.role)
                }
                // a cut before a region of another kind, or the section a
                // closed tube was cut open at (a part without openings has
                // no port to name the end after)
                None => (
                    format!("cut_{region}_{}", if e == 0 { "start" } else { "end" }),
                    PatchRole::Interface,
                ),
            }
        })
        .collect()
}

/// A plane square to the axis that ends a revolved stretch
/// ([`propose_stretch`]): the block faces that lie in it take its patch,
/// or where it is the part's own end the patch of the input nearest them,
/// and only those on a wall patch are on the wall surface.
struct EndPlane {
    point: Vec3,
    /// Unit vector.
    normal: Vec3,
    /// Corners this close to the plane lie in it.
    tol: f64,
    /// The patch of a cut end; `None` at the part's own end.
    patch: Option<(String, PatchRole)>,
}

/// The topology of one carried region: its patches named after the
/// input's (the start and the finish as `ends` says, none for a sweep that
/// closes on itself), its wall faces on the wall surface, those in one of
/// `planes` named as the plane says.
fn region_file(
    ends: &[(String, PatchRole)],
    swept: SweptBlocks,
    patches: &Patches,
    planes: &[EndPlane],
    opts: &ProposeOptions,
) -> Result<Carried, EngineError> {
    let mut file = TopologyFile::from_topology(&swept.topology, None);
    let faces_of = |name: &str| -> Vec<[usize; 4]> {
        swept
            .topology
            .patches
            .iter()
            .find(|p| p.name == name)
            .map(|p| p.faces.clone())
            .unwrap_or_default()
    };
    let mut out: Vec<PatchFile> = Vec::new();
    let mut end_patches = [String::new(), String::new()];
    for (e, ((name, role), carried)) in ends.iter().zip([START, FINISH]).enumerate() {
        end_patches[e] = name.clone();
        // two ends on one patch (the two cut faces of a sector both
        // symmetry) make one patch
        let faces = faces_of(carried);
        match out.iter_mut().find(|p| &p.name == name) {
            Some(p) => p.faces.extend(faces),
            None => out.push(PatchFile {
                name: name.clone(),
                role: Some(*role),
                periodic: None,
                faces,
            }),
        }
    }
    // the wall faces by the wall patch closest to each; those in an end
    // plane as it says, off the wall surface unless on a wall patch
    let mut by_patch: BTreeMap<usize, Vec<[usize; 4]>> = BTreeMap::new();
    let mut by_name: Vec<(String, PatchRole, Vec<[usize; 4]>)> = Vec::new();
    let mut off_wall: std::collections::HashSet<[usize; 4]> = Default::default();
    let point = |v: usize| {
        let p = file.vertices[v];
        Vec3::new(p[0], p[1], p[2])
    };
    for face in faces_of(WALL) {
        let plane = planes.iter().find(|e| {
            face.iter()
                .all(|&v| (point(v) - e.point).dot(e.normal).abs() <= e.tol)
        });
        match plane {
            Some(EndPlane {
                patch: Some((name, role)),
                ..
            }) => {
                off_wall.insert(face);
                match by_name.iter_mut().find(|(n, ..)| n == name) {
                    Some(p) => p.2.push(face),
                    None => by_name.push((name.clone(), *role, vec![face])),
                }
            }
            Some(_) => {
                let p = patches
                    .nearest(centre(&file, &face), |_| true)
                    .ok_or_else(|| bad(ErrorCode::InvalidPatchMap, "the map has no facets"))?;
                if patches.sets[p].0 != Role::Wall {
                    off_wall.insert(face);
                }
                by_patch.entry(p).or_default().push(face);
            }
            None => {
                let p = patches
                    .nearest(centre(&file, &face), |r| r == Role::Wall)
                    .ok_or_else(|| bad(ErrorCode::InvalidPatchMap, "the map has no wall facets"))?;
                by_patch.entry(p).or_default().push(face);
            }
        }
    }
    for (p, faces) in by_patch {
        let def = &patches.map.patches[p];
        out.push(PatchFile {
            name: def.name.clone(),
            role: Some(def.role),
            periodic: None,
            faces,
        });
    }
    for (name, role, faces) in by_name {
        out.push(PatchFile {
            name,
            role: Some(role),
            periodic: None,
            faces,
        });
    }
    // a periodic pair of the map stays a pair: both sides keep the
    // partner and the motion, which carry over to the blocks unchanged
    // (BS-26)
    for p in &mut out {
        if p.role == Some(PatchRole::Periodic) {
            p.periodic = patches
                .map
                .patches
                .iter()
                .find(|d| d.name == p.name)
                .and_then(|d| d.periodic.clone());
        }
    }
    if out.iter().any(|p| p.periodic.is_some()) {
        file.format_version = block::TOPOLOGY_PAIR_VERSION.into();
    }
    file.patches = out;
    file.surfaces = vec![SurfaceFile {
        name: WALL_SURFACE.into(),
        shape: SurfaceShape::Stl {
            file: opts.surface_file.clone(),
            patch_map: Some(opts.patch_map_file.clone()),
            patches: patches.wall_names(),
        },
        faces: swept
            .wall_faces
            .iter()
            .filter(|f| !off_wall.contains(*f))
            .copied()
            .collect(),
        edges: Default::default(),
    }];
    file.meshes = vec![(
        WALL_SURFACE.into(),
        patches.wall_vertices.clone(),
        patches.wall_triangles.clone(),
    )];
    Ok(Carried {
        file,
        swept,
        end_patches,
    })
}

/// The verdict of the gate on a trial grid without and with folded
/// corners: `good` from [`GATE_GOOD`] up, `flagged` (kept, for the engineer
/// to look at) from [`GATE_MINIMUM`] up, else `next_route`.
pub fn verdict(folded_corners: usize, min_scaled_jacobian: f64) -> &'static str {
    if folded_corners > 0 || min_scaled_jacobian.is_nan() || min_scaled_jacobian < GATE_MINIMUM {
        "next_route"
    } else if min_scaled_jacobian < GATE_GOOD {
        "flagged"
    } else {
        "good"
    }
}

/// The gate of one region on a trial grid: the numbers and the verdict
/// (`good`, `flagged`, `next_route`).
fn gate(c: &Carried, region_volume: f64, first_height: Option<f64>) -> (Value, &'static str) {
    gate_file(&c.file, &c.end_patches, region_volume, first_height)
}

/// The gate of a topology on a trial grid (see [`gate`]); the faces of the
/// patches `ends` are no wall for the wall spacing.
fn gate_file(
    file: &TopologyFile,
    ends: &[String],
    region_volume: f64,
    first_height: Option<f64>,
) -> (Value, &'static str) {
    let failed = |step: &str, e: EngineError| {
        (
            json!({"verdict": "next_route", "failed": step, "reason": e.message}),
            "next_route",
        )
    };
    let checked = match block::check(file) {
        Ok(v) => v,
        Err(e) => return failed("block.check", e.into()),
    };
    let (grid, smoother) = match block::grid(file, &crate::settings::default_block_algorithm()) {
        Ok(g) => g,
        Err(e) => return failed("variational smoother", e),
    };
    // the faces of a periodic pair are inner faces, measured across it
    let (q, _) = match crate::block_periodic::nodes(file, &grid) {
        Ok(paired) => crate::block_periodic::quality(&grid, &paired),
        Err(e) => return failed("periodic pairs", e),
    };
    let verdict = verdict(q.folded_corners, q.min_scaled_jacobian);
    let volume: f64 = grid.volumes().iter().sum();
    let mut numbers = json!({
            "verdict": verdict,
            "trial_cells": checked["cells"],
            "folded_corners": q.folded_corners,
            "min_scaled_jacobian": r6(q.min_scaled_jacobian),
            "max_non_orthogonality_deg": r6(q.max_deg.max(q.max_boundary_deg)),
            "max_boundary_non_orthogonality_deg": r6(q.max_boundary_deg),
            "max_growth": r6(q.max_growth),
            "max_skewness": r6(q.max_skewness),
            "relative_volume_difference": if region_volume > 0.0 { r6(volume / region_volume - 1.0) } else { 0.0 },
            "smoother_iterations": smoother["iterations"],
            "wall": block::surface_deviation(file, &grid),
    });
    if let Some(asked) = first_height {
        numbers["wall_spacing"] = wall_spacing(file, ends, &grid, asked);
    }
    (numbers, verdict)
}

/// The wall spacing a trial grid reached: the heights of its cells on the
/// wall, from the wall face to the middle of the face across, normal to
/// the wall. The spacing is set on the block edges; between them the
/// first cell follows the thickness of the block, so the largest tells the
/// engineer what a wall got.
fn wall_spacing(file: &TopologyFile, ends: &[String], grid: &BlockGrid, asked: f64) -> Value {
    let centre = |ids: &[usize]| {
        ids.iter().fold(Vec3::ZERO, |s, &i| s + grid.points[i]) / ids.len().max(1) as f64
    };
    let mut heights: Vec<f64> = grid
        .boundary
        .iter()
        .filter(|(_, patch, _)| {
            file.patches
                .get(*patch)
                .is_some_and(|p| !ends.contains(&p.name))
        })
        .filter_map(|(quad, _, cell)| {
            let across: Vec<usize> = grid
                .hexes
                .get(*cell)?
                .iter()
                .copied()
                .filter(|v| !quad.contains(v))
                .collect();
            let lift = centre(&across) - centre(quad);
            // the height normal to the wall: a cell in a corner whose side
            // leaves the wall aslant is no taller for it
            let [a, b, c, d] = quad.map(|v| grid.points[v]);
            let normal = (c - a).cross(d - b);
            let l = normal.length();
            Some(if l > 0.0 {
                lift.dot(normal).abs() / l
            } else {
                lift.length()
            })
        })
        .collect();
    heights.sort_by(f64::total_cmp);
    match (heights.get(heights.len() / 2), heights.last()) {
        (Some(&median), Some(&largest)) => json!({
            "asked": asked,
            "median": r6(median),
            "largest": r6(largest),
        }),
        _ => json!({"asked": asked}),
    }
}

/// Add the topology `part` to `whole`: its vertices after the others, its
/// patches joined by name.
fn append(whole: &mut TopologyFile, part: &TopologyFile) {
    if part.format_version == block::TOPOLOGY_PAIR_VERSION {
        whole.format_version = part.format_version.clone();
    }
    let base = whole.vertices.len();
    let face = |f: &[usize; 4]| f.map(|v| v + base);
    whole.vertices.extend(part.vertices.iter().copied());
    whole.edges.extend(part.edges.iter().map(|e| {
        let mut e = e.clone();
        e.vertices = e.vertices.map(|v| v + base);
        e
    }));
    whole.blocks.extend(part.blocks.iter().map(|b| {
        let mut b = b.clone();
        b.vertices = b.vertices.map(|v| v + base);
        b
    }));
    for p in &part.patches {
        let faces = p.faces.iter().map(face);
        match whole.patches.iter_mut().find(|q| q.name == p.name) {
            Some(q) => q.faces.extend(faces),
            None => whole.patches.push(PatchFile {
                name: p.name.clone(),
                role: p.role,
                periodic: p.periodic.clone(),
                faces: faces.collect(),
            }),
        }
    }
    for s in &part.surfaces {
        let faces = s.faces.iter().map(face);
        match whole.surfaces.iter_mut().find(|q| q.name == s.name) {
            Some(q) => q.faces.extend(faces),
            None => whole.surfaces.push(SurfaceFile {
                faces: faces.collect(),
                ..s.clone()
            }),
        }
    }
    if whole.meshes.is_empty() {
        whole.meshes = part.meshes.clone();
    }
}

/// The face a sweep region of a piece beyond a cut joins
/// ([`carry::joined`]): the faces of the revolved stretch on the cut, by
/// their points, and the patch of the piece's cap at that cut, which the
/// region ends on.
struct JoinFace {
    patch: String,
    points: Vec<Vec3>,
    quads: Vec<[usize; 4]>,
    /// How far the face's rim may lie from the loop of the region's end
    /// station (the station is where the flow potential meets the wall,
    /// the rim on the smooth wall).
    tol: f64,
}

/// The faces of patch `patch` of `w` as the face a piece's region joins at
/// its cap `cap`; `None` when `w` has no such patch.
fn join_face(w: &TopologyFile, patch: &str, cap: &str) -> Option<JoinFace> {
    let faces = &w.patches.iter().find(|p| p.name == patch)?.faces;
    let mut local: BTreeMap<usize, usize> = BTreeMap::new();
    for &v in faces.iter().flatten() {
        let next = local.len();
        local.entry(v).or_insert(next);
    }
    let point = |v: usize| {
        let p = w.vertices[v];
        Vec3::new(p[0], p[1], p[2])
    };
    let mut points = vec![Vec3::ZERO; local.len()];
    for (&v, &i) in &local {
        points[i] = point(v);
    }
    let quads: Vec<[usize; 4]> = faces.iter().map(|f| f.map(|v| local[&v])).collect();
    // a tenth of the face's shortest edge
    let shortest = quads
        .iter()
        .flat_map(|q| (0..4).map(move |i| (q[i], q[(i + 1) % 4])))
        .map(|(a, b)| (points[a] - points[b]).length())
        .fold(f64::INFINITY, f64::min);
    Some(JoinFace {
        patch: cap.to_string(),
        points,
        quads,
        tol: 0.1 * shortest,
    })
}

/// What the conformal join of the cuts came to: the joined topology when
/// the whole passed, the welds made (by their place in the list asked),
/// the reasons of those not made, the numbers of the gate, and what the
/// grading along the axis did.
struct JoinedCuts {
    file: Option<TopologyFile>,
    welded: Vec<usize>,
    refused: Vec<(usize, String)>,
    gate: Option<Value>,
    graded: Option<Value>,
    across: Option<Value>,
}

/// The grading of the stretch's cells along its axis towards the cells of
/// the pipes at the joined cuts: the stretch's blocks are the first
/// `blocks` of the whole, its axis the line `origin + s direction`.
struct AlongAxis {
    blocks: usize,
    origin: Vec3,
    direction: Vec3,
    growth: f64,
}

/// Grade the cells of the stretch along its axis ([`grade::along_line`])
/// towards the mean length, along the axis, of the pipes' first cells at
/// each joined cut (`cuts`: the points of the stretch's side of each),
/// and write the counts and laws into `joined`. The report says where the
/// cells beside each cut lie and how long they are, and how many sheets
/// were graded.
fn grade_along_axis(
    joined: &mut TopologyFile,
    cuts: &[Vec<[f64; 3]>],
    along: &AlongAxis,
) -> Result<Value, String> {
    let t = joined.topology().map_err(|err| err.message)?;
    let d = along.direction / along.direction.length();
    let mut beside = Vec::new();
    for points in cuts {
        let at: Vec<usize> = points
            .iter()
            .filter_map(|p| joined.vertices.iter().position(|v| v == p))
            .collect();
        let cells = grade::cells_beside(
            &t,
            along.blocks..t.blocks.len(),
            &at,
            along.origin,
            along.direction,
        )?;
        // a cut without cells beside it gives no place and no length, and
        // along_line refuses it
        let x = at
            .iter()
            .map(|&v| (t.vertices[v] - along.origin).dot(d))
            .sum::<f64>()
            / at.len() as f64;
        beside.push(grade::Beside {
            at: x,
            length: cells.iter().sum::<f64>() / cells.len() as f64,
        });
    }
    let g = grade::along_line(
        &t,
        0..along.blocks,
        along.origin,
        along.direction,
        &beside,
        along.growth,
    )?;
    write_graded(joined, &g);
    Ok(json!({
        "growth": along.growth,
        "beside_cuts": beside
            .iter()
            .map(|b| json!({"at": r6(b.at), "cell_length": r6(b.length)}))
            .collect::<Vec<_>>(),
        "sheets": g.sheets,
        "raised": g.raised,
    }))
}

/// Grade the cells of the stretch across its axis, by their distance from
/// it ([`grade::from_line`]): a ring of blocks one cell across beside finer
/// cells nearer the axis (the chamber's outer ring outside the pipe's
/// radius) takes cells that grow from those. The report says how many
/// sheets were graded and how many took more cells.
fn grade_across_axis(joined: &mut TopologyFile, along: &AlongAxis) -> Result<Value, String> {
    let t = joined.topology().map_err(|err| err.message)?;
    let g = grade::from_line(
        &t,
        0..along.blocks,
        along.origin,
        along.direction,
        along.growth,
    )?;
    write_graded(joined, &g);
    Ok(json!({
        "growth": along.growth,
        "sheets": g.sheets,
        "raised": g.raised,
    }))
}

/// Write the counts and laws of a grading into the file.
fn write_graded(joined: &mut TopologyFile, g: &grade::Graded) {
    for (b, c) in joined.blocks.iter_mut().zip(&g.cells) {
        b.cells = *c;
    }
    for (v, law) in &g.laws {
        let file = block::distribution_file(law.clone());
        // the law is on the edge's vertices in the order of the edge list
        match joined.edges.iter_mut().find(|e| e.vertices == *v) {
            Some(e) => e.distribution = file,
            None => joined.edges.push(block::EdgeFile {
                vertices: *v,
                curve: CurveFile::Line,
                distribution: file,
                way: None,
                must_pass: Vec::new(),
            }),
        }
    }
}

/// Welds each pair of cut patches of `whole` ([`weld`]), gives every sheet
/// of block edges through a cut the largest count of its blocks
/// (`counts::most`) and checks the whole: on a trial grid when `gate`
/// names the volume it should have and the wall spacing asked
/// ([`gate_file`]), else with `block.check`. With `along`, the cells of
/// the stretch along its axis are graded towards the pipes' at the cuts
/// first ([`grade_along_axis`]), then its cells across the axis by their
/// distance from it ([`grade_across_axis`]); a grading that fails leaves
/// the cells as they were and the report says why. When the whole does
/// not pass, no cut is joined and each weld made is refused with the
/// reason, so the cuts stay interfaces.
fn join_cuts(
    whole: &TopologyFile,
    welds: &[(String, String)],
    gate: Option<(f64, Option<f64>)>,
    along: Option<&AlongAxis>,
) -> JoinedCuts {
    let mut joined = whole.clone();
    // the points of the first side of each cut, which the weld keeps
    let cut_points: Vec<Vec<[f64; 3]>> = welds
        .iter()
        .map(|(a, _)| {
            let mut v: Vec<usize> = whole
                .patches
                .iter()
                .filter(|p| p.name == *a)
                .flat_map(|p| p.faces.iter().flatten().copied())
                .collect();
            v.sort_unstable();
            v.dedup();
            v.iter()
                .filter_map(|&i| whole.vertices.get(i).copied())
                .collect()
        })
        .collect();
    let (mut welded, mut refused) = (Vec::new(), Vec::new());
    for (i, (a, b)) in welds.iter().enumerate() {
        match weld(&mut joined, a, b) {
            Ok(()) => welded.push(i),
            Err(err) => refused.push((i, err)),
        }
    }
    if welded.is_empty() {
        // nothing welded: the cuts keep their patches
        return JoinedCuts {
            file: None,
            welded,
            refused,
            gate: None,
            graded: None,
            across: None,
        };
    }
    let mut numbers = None;
    let mut graded = None;
    let mut across = None;
    let passed = joined
        .topology()
        .map_err(|err| err.message)
        .and_then(|t| mesh_algorithms::block::counts::most(&t))
        .map_err(|err| format!("the counts of the joined blocks: {err}"))
        .and_then(|cells| {
            for (b, c) in joined.blocks.iter_mut().zip(cells) {
                b.cells = c;
            }
            if let Some(along) = along {
                let cuts: Vec<Vec<[f64; 3]>> =
                    welded.iter().map(|&i| cut_points[i].clone()).collect();
                let mut graded_file = joined.clone();
                graded = Some(match grade_along_axis(&mut graded_file, &cuts, along) {
                    Ok(report) => {
                        joined = graded_file;
                        report
                    }
                    Err(err) => json!({"reason": err}),
                });
                let mut across_file = joined.clone();
                across = Some(match grade_across_axis(&mut across_file, along) {
                    Ok(report) => {
                        joined = across_file;
                        report
                    }
                    Err(err) => json!({"reason": err}),
                });
            }
            match gate {
                Some((volume, first_height)) => {
                    let not_wall: Vec<String> = joined
                        .patches
                        .iter()
                        .filter(|p| p.role != Some(PatchRole::Wall))
                        .map(|p| p.name.clone())
                        .collect();
                    let (n, verdict) = gate_file(&joined, &not_wall, volume, first_height);
                    numbers = Some(n.clone());
                    if verdict == "next_route" {
                        let mut t = n;
                        t["layout"] = json!("joined grid");
                        Err(format!(
                            "the grid joined at the cuts did not pass the gate: {}",
                            what_reached(&t)
                        ))
                    } else {
                        Ok(())
                    }
                }
                None => block::check(&joined).map(|_| ()).map_err(|err| err.message),
            }
        });
    match passed {
        Ok(()) => JoinedCuts {
            file: Some(joined),
            welded,
            refused,
            gate: numbers,
            graded,
            across,
        },
        Err(err) => {
            refused.extend(welded.drain(..).map(|i| (i, err.clone())));
            JoinedCuts {
                file: None,
                welded,
                refused,
                gate: numbers,
                graded,
                across,
            }
        }
    }
}

/// Weld the block faces of patch `b` of `w` onto those of patch `a`, the
/// two sides of one cut whose blocks beyond took the layout of the
/// blocks before it ([`carry::joined`]): every block corner of `b` goes
/// onto the corner of `a` nearest it, which must lie within a tenth of
/// `a`'s shortest edge and be the nearest of no other, and every face of
/// `b` onto a face of `a`. The two patches go, their faces now inside the
/// grid, and so do the corners of `b`; an edge of the cut keeps the line
/// of `a`'s side. Nothing changes when the weld is refused.
fn weld(w: &mut TopologyFile, a: &str, b: &str) -> Result<(), String> {
    let faces = |name: &str| {
        w.patches
            .iter()
            .find(|p| p.name == name)
            .map(|p| p.faces.clone())
            .ok_or_else(|| format!("the topology has no patch {name}"))
    };
    let (fa, fb) = (faces(a)?, faces(b)?);
    if fa.len() != fb.len() {
        return Err(format!(
            "the cut has {} block faces on one side and {} on the other",
            fa.len(),
            fb.len()
        ));
    }
    let point = |v: usize| {
        let p = w.vertices[v];
        Vec3::new(p[0], p[1], p[2])
    };
    let va: std::collections::BTreeSet<usize> = fa.iter().flatten().copied().collect();
    let vb: std::collections::BTreeSet<usize> = fb.iter().flatten().copied().collect();
    let shortest = fa
        .iter()
        .flat_map(|f| (0..4).map(move |i| (f[i], f[(i + 1) % 4])))
        .map(|(x, y)| (point(x) - point(y)).length())
        .fold(f64::INFINITY, f64::min);
    let tol = 0.1 * shortest;
    let mut onto: BTreeMap<usize, usize> = BTreeMap::new();
    for &v in &vb {
        let (d, u) = va
            .iter()
            .map(|&u| ((point(u) - point(v)).length(), u))
            .min_by(|x, y| x.0.total_cmp(&y.0))
            .ok_or("the cut has no block corners")?;
        if d.is_nan() || d > tol {
            return Err(format!(
                "a block corner on one side of the cut is {d:.3e} from the nearest on the other, more than {tol:.3e}"
            ));
        }
        onto.insert(v, u);
    }
    let paired: std::collections::BTreeSet<usize> = onto.values().copied().collect();
    if paired != va || va.len() != vb.len() || !va.is_disjoint(&vb) {
        return Err("the block corners of the two sides of the cut do not pair up".into());
    }
    let sorted = |f: [usize; 4]| {
        let mut f = f;
        f.sort_unstable();
        f
    };
    let sides: std::collections::BTreeSet<[usize; 4]> = fa.iter().map(|&f| sorted(f)).collect();
    if fb
        .iter()
        .any(|f| !sides.contains(&sorted(f.map(|v| onto[&v]))))
    {
        return Err("the block faces of the two sides of the cut do not pair up".into());
    }
    // the corners of b go: every other corner keeps its order
    let mut index = vec![usize::MAX; w.vertices.len()];
    let mut vertices = Vec::with_capacity(w.vertices.len() - vb.len());
    for (v, p) in w.vertices.iter().enumerate() {
        if !vb.contains(&v) {
            index[v] = vertices.len();
            vertices.push(*p);
        }
    }
    let to = |v: usize| index[onto.get(&v).copied().unwrap_or(v)];
    w.vertices = vertices;
    // the cut's own edges of b's side give way to a's
    w.edges
        .retain(|e| !(vb.contains(&e.vertices[0]) && vb.contains(&e.vertices[1])));
    for e in &mut w.edges {
        e.vertices = e.vertices.map(to);
    }
    for block in &mut w.blocks {
        block.vertices = block.vertices.map(to);
    }
    w.patches.retain(|p| p.name != a && p.name != b);
    for p in &mut w.patches {
        for f in &mut p.faces {
            *f = f.map(to);
        }
    }
    for s in &mut w.surfaces {
        for f in &mut s.faces {
            *f = f.map(to);
        }
    }
    for j in &mut w.junctions {
        j.edge = j.edge.map(to);
        for v in &mut j.through {
            *v = to(*v);
        }
    }
    Ok(())
}

fn why_not(kind: Kind) -> &'static str {
    match kind {
        Kind::Sweep => "",
        Kind::Junction => {
            "a junction has no block route yet, except a T of two round pipes at a right angle, whole or half, without a step or a taper (further junction templates are a later step of the rough blocking)"
        }
        Kind::Obstacle => {
            "a body in the flow has no block route yet (O-grid around the body, H blocks beside it: a later step of the rough blocking)"
        }
        Kind::Box => {
            "a chamber has no block route yet (box and revolved layouts are a later step of the rough blocking)"
        }
        Kind::Remainder => {
            "no product structure was found; the polyhedral mesher takes this region (kofl mesh --mesher auto)"
        }
    }
}

/// One layout of a region carried and measured, with what it reached.
type Kept = Option<(Carried, Value, &'static str)>;

/// Carry every layout of `order` along the stations and measure it on the
/// gate's trial grid (BS-30, BS-31): what each reached, and the one kept,
/// the best by the smallest scaled Jacobian, a later one only when it is
/// better by [`LAYOUT_MARGIN`]. Without the gate the first that can be
/// carried is kept.
#[allow(clippy::too_many_arguments)]
fn measure(
    order: &[&SectionLayout],
    stations: &Stations,
    carry_opts: &CarryOptions,
    ends: &[(String, PatchRole)],
    patches: &Patches,
    planes: &[EndPlane],
    opts: &ProposeOptions,
    region_volume: f64,
) -> Result<(Vec<Value>, Kept), EngineError> {
    let mut tried = Vec::new();
    let mut kept: Kept = None;
    for layout in order {
        let swept = match carry::carry(stations, layout, carry_opts) {
            Ok(s) => s,
            Err(e) => {
                tried.push(json!({"layout": layout.name, "verdict": "next_route", "reason": e}));
                continue;
            }
        };
        let carried = region_file(ends, swept, patches, planes, opts)?;
        let (numbers, verdict) = if opts.gate {
            gate(&carried, region_volume, opts.first_height)
        } else {
            (json!({"verdict": "not_checked"}), "not_checked")
        };
        let mut t = numbers.clone();
        t["layout"] = json!(layout.name);
        tried.push(t);
        if verdict == "next_route" {
            continue;
        }
        if !opts.gate {
            // nothing is measured: the first layout that can be carried
            kept = Some((carried, numbers, verdict));
            break;
        }
        // every layout is measured and the best one recommended; the
        // layouts come in the order of the catalogue, and a later one must
        // be better by a margin to take the place of an earlier
        let quality = |n: &Value| {
            n["min_scaled_jacobian"]
                .as_f64()
                .unwrap_or(f64::NEG_INFINITY)
        };
        // with a wall spacing asked, the layout whose tallest wall cell is
        // smaller wins where the two are more than SPACING_FACTOR apart (a layout with a block corner on a rounded wall has wall
        // cells there as tall as the cells along the wall)
        let tallest = |n: &Value| n["wall_spacing"]["largest"].as_f64();
        let better = match &kept {
            None => true,
            Some((_, best, _)) => match (tallest(&numbers), tallest(best)) {
                (Some(a), Some(b)) if a * SPACING_FACTOR < b || b * SPACING_FACTOR < a => a < b,
                _ => quality(&numbers) > quality(best) + LAYOUT_MARGIN,
            },
        };
        if better {
            kept = Some((carried, numbers, verdict));
        }
    }
    Ok((tried, kept))
}

/// What one layout tried reached on the gate's trial grid, in words.
fn what_reached(t: &Value) -> String {
    let name = t["layout"].as_str().unwrap_or("?");
    match (t["min_scaled_jacobian"].as_f64(), t["failed"].as_str()) {
        (Some(q), _) if t["folded_corners"].as_u64().unwrap_or(0) > 0 => {
            format!("{name} folds ({q:.2})")
        }
        (Some(q), _) => format!("{name} reaches {q:.2}"),
        (None, Some(step)) => format!("{name} fails in {step}"),
        (None, None) => format!("{name} cannot be carried"),
    }
}

/// Why a region whose layouts all failed is not blocked: what each layout
/// reached.
fn no_layout_passed(tried: &[Value]) -> String {
    let reached: Vec<String> = tried.iter().map(what_reached).collect();
    format!(
        "no layout passed the gate (block.check, no folds, scaled Jacobian of at least {GATE_MINIMUM}): {}; the next routes (split pieces, polyhedra) are not part of the proposal yet",
        reached.join(", ")
    )
}

/// The gate's counts of a proposal.
fn gate_counts(verdicts: &BTreeMap<&'static str, usize>, not_blocked: usize) -> Value {
    let count = |v: &str| verdicts.get(v).copied().unwrap_or(0);
    json!({
        "limits": {"good": GATE_GOOD, "minimum": GATE_MINIMUM},
        "good": count("good"),
        "flagged": count("flagged"),
        "not_checked": count("not_checked"),
        "not_blocked": not_blocked,
    })
}

/// The whole proposal's topology made ready and checked once more as one:
/// the volume a grid of it is held against (the STL's when every region
/// is blocked, else that of the blocked regions), its state as a proposal
/// until the engineer confirms it (BS-30); its numbers for the report.
#[allow(clippy::too_many_arguments)]
fn finish_topology(
    whole: Option<&mut TopologyFile>,
    sha: &str,
    reference_regions: Vec<Value>,
    complete: bool,
    analytic_volume: f64,
    patches: &Patches,
    opts: &ProposeOptions,
) -> Result<Value, EngineError> {
    let Some(w) = whole else {
        return Ok(Value::Null);
    };
    w.reference = Some(Reference {
        template: PROPOSAL_REFERENCE.into(),
        parameters: json!({
            "algorithm": PROPOSAL_ALGORITHM,
            "source_sha256": sha,
            "regions": reference_regions,
            "complete": complete,
            "volume_of": if complete { "surface" } else { "blocked regions of the scaffold" },
        }),
        analytic_volume,
        layout: None,
    });
    w.proposal = Some(ProposalState {
        confirmed: false,
        complete,
        picture: opts.picture_file.clone(),
        report: opts.report_file.clone(),
    });
    let checked = block::check(w)?;
    Ok(json!({
        "blocks": checked["blocks"],
        "cells": checked["cells"],
        "points": checked["points"],
        "vertices": w.vertices.len(),
        "patches": w.patches.iter().map(|p| json!({
            "name": p.name, "role": p.role, "block_faces": p.faces.len(),
        })).collect::<Vec<_>>(),
        "wall_surface": {
            "name": WALL_SURFACE,
            "file": opts.surface_file,
            "patch_map": opts.patch_map_file,
            "patches": patches.wall_names(),
            "block_faces": w.surfaces.iter().map(|s| s.faces.len()).sum::<usize>(),
        },
    }))
}

/// The axis of a half model or of a whole part of revolution: the line
/// and the shares of the wall that turn about it, and whether the settings
/// named it (`mesher.axis`) or the walls did.
#[derive(Clone, Copy)]
struct Revolution {
    fit: sector::AxisFit,
    given: bool,
    /// When the settings named the axis: the best line the walls give,
    /// for the engineer to compare with.
    walls: Option<sector::AxisFit>,
}

/// A line as `mesher.axis` takes it: the point to a hundred-thousandth
/// of the part's size, the direction to six digits.
fn axis_text(surface: &mesh_geometry::ClosedSurface, q: Vec3, d: Vec3) -> String {
    let (lo, hi) = surface.vertices().iter().fold(
        (
            Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(lo, hi), p| {
            (
                Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
            )
        },
    );
    let size = (hi - lo).length();
    let digits = (-(1e-5 * size).log10()).ceil().clamp(0.0, 12.0) as usize;
    let n = |x: f64, digits: usize| {
        let text = format!("{:.*}", digits, x + 0.0);
        let text = if text.contains('.') {
            text.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            text
        };
        if text == "-0" { "0".to_string() } else { text }
    };
    format!(
        "{{\"point\": [{}, {}, {}], \"direction\": [{}, {}, {}]}}",
        n(q.x, digits),
        n(q.y, digits),
        n(q.z, digits),
        n(d.x, 6),
        n(d.y, 6),
        n(d.z, 6)
    )
}

/// What a part without openings is by its symmetry faces ([`sector_of`]).
enum Cut {
    /// A sector to block round its axis; with the axis of a half model or
    /// a whole part of revolution when it is one.
    Sector(Sector, Option<Revolution>),
    /// One symmetry plane, and no half model, for this reason.
    NoHalf(sector::NoHalf),
    /// No symmetry face and no handle, and no whole part of revolution,
    /// for this reason.
    NoWhole(sector::NoHalf),
    /// Neither.
    Other,
}

/// The settings name an axis (`mesher.axis`) and the part is no half
/// model that could take it.
fn axis_unused(why: &str) -> EngineError {
    bad(
        ErrorCode::InvalidArguments,
        format!(
            "mesher.axis names the axis of a part of revolution without openings: a half model, cut by one plane through its axis (the cut face with the role symmetry), or a whole part, without symmetry faces: {why}. Take mesher.axis out of the settings"
        ),
    )
}

/// The sector a part is, when it is one: a part without openings whose
/// symmetry facets lie in two planes that meet in a line, a sector cut out
/// of a body that repeats round that line (BS-24, BS-26), or in one plane
/// that holds the axis its walls turn about, a half model
/// ([`sector::half_model`]), or in none, a whole part of revolution when it
/// has no handle and its walls turn about a line ([`sector::whole_part`];
/// a ring or a coil keeps the route of a closed tube, BS-34). With `axis`
/// the line the settings name is the axis of the half model
/// ([`sector::half_about`]) or of the whole part ([`sector::whole_about`]),
/// and a part that is neither, or a line that is none of its cut plane, is
/// refused.
fn sector_of(
    surface: &mesh_geometry::ClosedSurface,
    roles: &[Role],
    axis: Option<HandAxis>,
) -> Result<Cut, EngineError> {
    if roles
        .iter()
        .any(|r| matches!(r, Role::Inlet | Role::Outlet))
    {
        if axis.is_some() {
            return Err(axis_unused(
                "this part has an inlet or an outlet and is blocked along its pipes",
            ));
        }
        return Ok(Cut::Other);
    }
    let vertices = surface.vertices();
    let (lo, hi) = vertices.iter().fold(
        (
            Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(lo, hi), p| {
            (
                Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
            )
        },
    );
    let size = (hi - lo).length();
    // the symmetry facets by plane: (unit normal, a point, area-weighted
    // normal, area-weighted centroid, area)
    let mut planes: Vec<(Vec3, Vec3, Vec3, Vec3, f64)> = Vec::new();
    for (f, facet) in surface.facets().iter().enumerate() {
        if roles[f] != Role::Symmetry {
            continue;
        }
        let [a, b, c] = facet.triangle.vertices.map(|v| vertices[v]);
        let twice = (b - a).cross(c - a);
        let area = 0.5 * twice.length();
        if area.is_nan() || area <= 0.0 {
            continue;
        }
        let n = twice / (2.0 * area);
        let centre = (a + b + c) / 3.0;
        let same = planes.iter_mut().find(|(normal, point, ..)| {
            normal.dot(n) > 1.0 - 1e-6 && (centre - *point).dot(*normal).abs() <= 1e-5 * size
        });
        match same {
            Some(p) => {
                p.2 = p.2 + n * area;
                p.3 = p.3 + centre * area;
                p.4 += area;
            }
            None => planes.push((n, centre, n * area, centre * area, area)),
        }
    }
    let face = |p: &(Vec3, Vec3, Vec3, Vec3, f64)| PlaneFace {
        normal: p.2 / p.2.length(),
        centroid: p.3 / p.4,
    };
    if axis.is_some() && planes.len() > 1 {
        return Err(axis_unused(&match planes.len() {
            2 => "this part has two symmetry planes, and the axis of a sector between two planes is the line they meet in".to_string(),
            n => format!("the symmetry faces of this part lie in {n} planes"),
        }));
    }
    Ok(match planes.as_slice() {
        // no symmetry face: a whole part of revolution, when it has no
        // handle and its walls turn about a line or the settings name its
        // axis; a ring keeps the route of a closed tube (BS-34)
        [] => {
            let walls: Vec<[usize; 3]> = surface
                .facets()
                .iter()
                .map(|facet| facet.triangle.vertices)
                .collect();
            if !crate::regions::without_handle(surface) {
                if axis.is_some() {
                    return Err(axis_unused(
                        "this part has a handle (a ring, a coil) and is blocked as a closed tube, cut open at one section",
                    ));
                }
                return Ok(Cut::Other);
            }
            let found = match axis {
                Some(line) => sector::whole_about(vertices, &walls, line.point, line.direction),
                None => sector::whole_part(vertices, &walls),
            };
            match found {
                Ok((whole, fit)) => Cut::Sector(
                    whole,
                    Some(Revolution {
                        fit,
                        given: axis.is_some(),
                        walls: axis.and_then(|_| sector::axis_of_revolution(vertices, &walls)),
                    }),
                ),
                Err(why) => Cut::NoWhole(why),
            }
        }
        [a, b] => Sector::between(face(a), face(b)).map_or(Cut::Other, |s| Cut::Sector(s, None)),
        // one plane: a half model, when its walls turn about a line in it
        // or the settings name its axis
        [a] => {
            let of = |cut: bool| -> Vec<[usize; 3]> {
                surface
                    .facets()
                    .iter()
                    .zip(roles)
                    .filter(|(_, role)| (**role == Role::Symmetry) == cut)
                    .map(|(facet, _)| facet.triangle.vertices)
                    .collect()
            };
            let (walls, cut) = (of(false), of(true));
            let found = match axis {
                Some(line) => {
                    sector::half_about(vertices, &walls, &cut, face(a), line.point, line.direction)
                }
                None => sector::half_model(vertices, &walls, &cut, face(a)),
            };
            match found {
                Ok((half, fit)) => Cut::Sector(
                    half,
                    Some(Revolution {
                        fit,
                        given: axis.is_some(),
                        walls: axis.and_then(|_| sector::axis_in_plane(vertices, &walls, face(a))),
                    }),
                ),
                Err(why) => Cut::NoHalf(why),
            }
        }
        _ => Cut::Other,
    })
}

/// The proposal of a part that is one sector ([`sector_of`]): one region,
/// its stations the half-planes through the axis ([`sector::stations`]),
/// a layout of its meridional section carried round the axis, the blocks
/// at the axis split so that none collapses.
#[allow(clippy::too_many_arguments)]
fn propose_sector(
    surface: &mesh_geometry::ClosedSurface,
    sha: &str,
    roles: &[Role],
    sec: Sector,
    half: Option<Revolution>,
    map: &Value,
    opts: &ProposeOptions,
    choice: &BTreeMap<usize, String>,
    start: Instant,
) -> Result<Proposed, EngineError> {
    let facets = surface.facets().len();
    let patch_map = patch_map(map, facets, sha)?;
    if let Some(&id) = choice.keys().find(|&&id| id != 0) {
        return Err(bad(
            ErrorCode::InvalidArguments,
            format!(
                "the layout of region {id} was chosen, and the proposal of this part (one sector) has region 0 alone"
            ),
        ));
    }
    let patches = Patches::of(surface, roles, &patch_map);
    let volume = surface.volume();
    let t2 = Instant::now();
    let closed = sec.is_whole();
    let degrees = sec.angle.to_degrees();
    let SectorRegion { entry, kept } = sector_region(
        &SectorPart {
            vertices: &patches.wall_vertices,
            triangles: &patches.wall_triangles,
            volume,
            share: 1.0,
            kind: "sector",
            planes: &[],
            rims: None,
            min_round: 0,
        },
        &patches,
        surface,
        sec,
        half,
        0,
        opts,
        choice.get(&0),
    )?;
    let mut verdicts: BTreeMap<&'static str, usize> = BTreeMap::new();
    let mut reference_regions = Vec::new();
    let mut whole: Option<TopologyFile> = None;
    if let Some((file, verdict)) = kept {
        *verdicts.entry(verdict).or_default() += 1;
        reference_regions.push(json!({"region": 0, "layout": entry["layout"]}));
        whole = Some(file);
    }
    let propose_seconds = t2.elapsed().as_secs_f64();
    let complete = whole.is_some();
    let topology_json = finish_topology(
        whole.as_mut(),
        sha,
        reference_regions,
        complete,
        volume,
        &patches,
        opts,
    )?;
    // a half model or a whole part: its axis is the line (in the cut
    // plane) that the walls turn about, or the one the settings name, and
    // this share of them is a surface of revolution about it; a component
    // that is rounding noise reads as 0, not -0
    let r6z = |x: f64| r6(x) + 0.0;
    let mut sector_entry = json!({
        "axis_point": [r6z(sec.origin.x), r6z(sec.origin.y), r6z(sec.origin.z)],
        "axis_direction": [r6z(sec.axis.x), r6z(sec.axis.y), r6z(sec.axis.z)],
        "angle_deg": r6(degrees),
        "half_model": half.is_some() && !closed,
        "whole_part": closed,
    });
    if let Some(half) = half {
        sector_entry["revolved"] = json!(r6(half.fit.revolved));
        sector_entry["axis_from"] = json!(if half.given { "settings" } else { "walls" });
        // the axis named: the best line from the walls beside it
        if let Some(w) = half.walls {
            sector_entry["walls_axis"] = json!({
                "point": [r6z(w.origin.x), r6z(w.origin.y), r6z(w.origin.z)],
                "direction": [r6z(w.axis.x), r6z(w.axis.y), r6z(w.axis.z)],
                "turned": r6(w.turned),
            });
        }
    }
    let report = json!({
        "format": PROPOSAL_FORMAT,
        "format_version": PROPOSAL_FORMAT_VERSION,
        "algorithm": PROPOSAL_ALGORITHM,
        "source_sha256": sha,
        "facets": facets,
        "volume": r6(volume),
        "closed_loop": Value::Null,
        "sector": sector_entry,
        "settings": {
            "cells_around": opts.cells_around,
            "first_height": opts.first_height,
            "max_growth": opts.max_growth,
            "core_fraction": opts.core_fraction,
            "gate": opts.gate,
            "scaffold_size": Value::Null,
        },
        "regions": [entry],
        "blocked": {
            "regions": usize::from(complete),
            "of_regions": 1,
            "volume_share": if complete { 1.0 } else { 0.0 },
        },
        "complete": complete,
        "gate": gate_counts(&verdicts, usize::from(!complete)),
        "topology": topology_json,
        "seconds": {
            "scaffold": 0.0,
            "fields": 0.0,
            "classify": 0.0,
            "propose": r6(propose_seconds),
            "total": r6(start.elapsed().as_secs_f64()),
        },
    });
    // the picture shows the part's own facets, all of the one region
    let view = PlanView {
        points: surface.vertices().to_vec(),
        triangles: surface
            .facets()
            .iter()
            .map(|f| f.triangle.vertices)
            .collect(),
        region: vec![0; facets],
    };
    let reached = vec![complete; facets];
    Ok(Proposed {
        report,
        topology: whole,
        patch_map,
        view,
        reached,
    })
}

/// The closed surface a sector region is sliced from, and how its blocks
/// are named ([`sector_region`]).
struct SectorPart<'a> {
    vertices: &'a [Vec3],
    triangles: &'a [[usize; 3]],
    /// Its volume, and that as a share of the whole part's.
    volume: f64,
    share: f64,
    /// The region's kind in the report: `sector`, or `revolved_stretch`.
    kind: &'static str,
    /// The planes square to the axis that end a revolved stretch.
    planes: &'a [EndPlane],
    /// The rims of a revolved stretch between its walls and its ends that
    /// are no wall ([`stretch::rims`]), the wall as the grid sees it, and
    /// how close to a rim a point lies on it.
    rims: Option<(&'a [stretch::Rim], &'a attach::TriSurface, f64)>,
    /// At least this many cells round the axis (0: by the cell size).
    min_round: usize,
}

/// A sector region blocked ([`sector_region`]): its entry of the report,
/// and its topology with the gate's verdict when it was blocked.
struct SectorRegion {
    entry: Value,
    kept: Option<(TopologyFile, &'static str)>,
}

/// One region blocked round an axis: the stations of `part` are the
/// half-planes through the axis of `sec` ([`sector::stations`]), a layout
/// of its meridional section is carried round the axis, the blocks at the
/// axis split so that none collapses. `region` is its number, `choice` the
/// layout chosen for it; `surface` is the whole part, for the line of an
/// axis in a reason.
#[allow(clippy::too_many_arguments)]
fn sector_region(
    part: &SectorPart,
    patches: &Patches,
    surface: &mesh_geometry::ClosedSurface,
    sec: Sector,
    half: Option<Revolution>,
    region: usize,
    opts: &ProposeOptions,
    choice: Option<&String>,
) -> Result<SectorRegion, EngineError> {
    let volume = part.volume;
    let smooth = attach::smooth_triangles(
        part.vertices.to_vec(),
        part.triangles.to_vec(),
        attach::SHARP_DEG,
    );
    let degrees = sec.angle.to_degrees();
    let mut entry = json!({
        "region": region,
        "kind": part.kind,
        "volume": r6(volume),
        "volume_share": part.share,
        // a component that is rounding noise reads as 0, not -0
        "axis": {
            "point": [r6(sec.origin.x) + 0.0, r6(sec.origin.y) + 0.0, r6(sec.origin.z) + 0.0],
            "direction": [r6(sec.axis.x) + 0.0, r6(sec.axis.y) + 0.0, r6(sec.axis.z) + 0.0],
        },
        "angle_deg": r6(degrees),
    });
    // a whole part of revolution: a sweep round the axis that closes on
    // itself, no cut face
    let closed = sec.is_whole();
    if let Some(half) = half {
        if part.kind == "sector" {
            entry[if closed { "whole_part" } else { "half_model" }] = json!(true);
        }
        entry["axis"]["from"] = json!(if half.given { "settings" } else { "walls" });
    }
    // blocks at the axis turn at most 90° over a pair of segments; the
    // stations: eight to a segment, the arcs of the block edges through
    // them
    let pairs = ((degrees / 90.0) - 1e-9).ceil().max(1.0) as usize;
    let steps = 16 * pairs;
    let mut kept_file = None;
    let outcome = sector::stations(part.vertices, part.triangles, &sec, steps, pairs);
    match outcome {
        Err(e) => {
            entry["route"] = json!("not_blocked");
            entry["reason"] = json!(format!("the sector has no stations round its axis: {e}"));
        }
        Ok(ss) => {
            let on_wall = |k: usize, x: Vec3| {
                let ring = &ss.rings[k];
                let mut x = x;
                for _ in 0..4 {
                    if let Some((q, _)) = smooth.closest(x) {
                        x = q;
                    }
                    x = x - ring.normal * (x - ring.centroid).dot(ring.normal);
                }
                // a point on the rim of an end that is no wall: on the wall
                // as the grid sees it, and in the end's plane
                if let Some((rims, wall, tol)) = part.rims
                    && let Some(rim) = rims.iter().find(|r| segment_distance(x, r.a, r.b) <= tol)
                {
                    for _ in 0..4 {
                        if let Some((q, _)) = wall.closest(x) {
                            x = q;
                        }
                        x = x - ring.normal * (x - ring.centroid).dot(ring.normal);
                        x = x - rim.normal * (x - rim.point).dot(rim.normal);
                    }
                }
                x
            };
            let stations = Stations {
                rings: &ss.rings,
                anchors: &ss.anchors,
                sharp_at: &ss.sharp_at,
                pinned: &ss.pinned,
                on_wall: None,
                closed,
                axis: ss.axis,
                rounded: &ss.rounded,
            }
            .with_wall(&on_wall);
            let mut layouts = carry::alternatives(&stations, opts.core_fraction);
            let mut no_field = None;
            match carry::cross_field(&stations, &cross_field::Options::default()) {
                Ok(l) => {
                    let one_block = l.inner.is_empty() && l.quads.len() == 1;
                    if !(one_block && layouts.iter().any(|c| c.inner.is_empty())) {
                        layouts.push(l);
                    }
                }
                Err(e) => {
                    entry["no_cross_field_layout"] = json!(e);
                    no_field = Some(e);
                }
            }
            // a section with a rounded corner: the cross field also inside a
            // ring along the wall, so no block corner sits on the rounding
            if no_field.is_none() && carry::rounded(&stations) {
                match carry::cross_field_ring(&stations, &cross_field::Options::default()) {
                    Ok(l) => layouts.push(l),
                    Err(e) => entry["no_ring_layout"] = json!(e),
                }
            }
            let names: Vec<&str> = layouts.iter().map(|l| l.name).collect();
            entry["alternatives"] = json!(names);
            let order: Vec<&SectionLayout> = match choice {
                Some(name) => match layouts.iter().find(|l| l.name == name) {
                    Some(l) => vec![l],
                    None => {
                        return Err(bad(
                            ErrorCode::InvalidArguments,
                            format!(
                                "region {region} has no layout {name}; its layouts are {}",
                                names.join(", ")
                            ),
                        ));
                    }
                },
                None => layouts.iter().collect(),
            };
            // the block stations are the pinned ones alone: the turn is
            // even, and the section changes round the axis without a step
            let carry_opts = CarryOptions {
                cells_around: opts.cells_around,
                first_height: opts.first_height,
                max_growth: opts.max_growth,
                core_fraction: opts.core_fraction,
                max_turn_deg: 360.0,
                bend_rate: f64::INFINITY,
                change_rate: f64::INFINITY,
                // the outer side of the turn is the longest
                along_longest: true,
                min_cells_along: part.min_round,
                ..CarryOptions::default()
            };
            // the two cut faces: their symmetry patches
            let end = |k: usize| -> (String, PatchRole) {
                match patches.nearest(ss.rings[k].centroid, |r| r == Role::Symmetry) {
                    Some(p) => {
                        let def = &patches.map.patches[p];
                        (def.name.clone(), def.role)
                    }
                    None => (
                        format!("cut_{region}_{}", if k == 0 { "start" } else { "end" }),
                        PatchRole::Interface,
                    ),
                }
            };
            let ends = if closed {
                Vec::new()
            } else {
                vec![end(0), end(ss.rings.len() - 1)]
            };
            let (tried, kept) = measure(
                &order,
                &stations,
                &carry_opts,
                &ends,
                patches,
                part.planes,
                opts,
                volume,
            )?;
            entry["tried"] = json!(tried);
            match kept {
                None => {
                    entry["route"] = json!("not_blocked");
                    entry["reason"] = json!(match (&no_field, layouts.is_empty()) {
                        (Some(e), true) => format!(
                            "the meridional section has {} corners, for which the template catalogue has no layout, and its cross field gives none: {e}",
                            ss.anchors[0].len()
                        ),
                        _ => no_layout_passed(&tried),
                    });
                }
                Some((carried, numbers, verdict)) => {
                    let s = &carried.swept;
                    entry["route"] = json!("sector_blocks");
                    entry["layout"] = json!(s.layout.name);
                    entry["section"] = json!({
                        "corners": ss.anchors[0].len(),
                        "on_axis": ss.axis.is_some(),
                    });
                    entry["closed"] = json!(closed);
                    entry["ends"] = if closed {
                        json!([])
                    } else {
                        json!([
                            {"kind": "symmetry", "patch": carried.end_patches[0]},
                            {"kind": "symmetry", "patch": carried.end_patches[1]},
                        ])
                    };
                    entry["stations"] = json!(ss.rings.len());
                    entry["cell_size"] = json!(r6(s.cell_size));
                    entry["segments"] = s
                        .segments
                        .iter()
                        .map(|g| {
                            json!({
                                "stations": g.stations,
                                "length": r6(g.length),
                                "turn_deg": r6(g.turn_deg),
                            })
                        })
                        .collect();
                    entry["blocks"] = json!({"first": 0, "count": carried.file.blocks.len()});
                    entry["blocked_volume"] = json!(r6(volume));
                    entry["blocked_share"] = json!(part.share);
                    entry["gate"] = numbers;
                    kept_file = Some((carried.file, verdict));
                }
            }
        }
    }
    // not blocked about an axis the walls gave, some of which do not turn
    // about it: pockets or bumps on one side pull the fit off the part's
    // own axis, and the engineer can name it
    if let Some(half) = half.filter(|h| !h.given && h.fit.revolved < 0.999)
        && entry["route"] == "not_blocked"
        && part.kind == "sector"
    {
        let reason = entry["reason"].as_str().unwrap_or_default().to_string();
        entry["reason"] = json!(format!(
            "{reason}. The axis is the line the walls turn about, {} ({:.0} % of the walls that can tell turn about it): pockets or bumps on one side pull it off the part's own axis, and a line off by a few thousandths of the part's size already puts block corners off the wall. Name the axis in the settings when it is known: mesher.axis",
            axis_text(surface, half.fit.origin, half.fit.axis),
            100.0 * half.fit.turned
        ));
    }
    // not blocked about a named axis: the axis may be off the part's own
    if let Some(half) = half.filter(|h| h.given)
        && entry["route"] == "not_blocked"
    {
        let walls = match half.walls {
            Some(w) => format!(
                "; the best line the walls give is {} ({:.0} % of the walls that can tell turn about it)",
                axis_text(surface, w.origin, w.axis),
                100.0 * w.turned
            ),
            None => "; the walls give no line to compare with".to_string(),
        };
        let reason = entry["reason"].as_str().unwrap_or_default().to_string();
        entry["reason"] = json!(format!(
            "{reason}. The axis is the one the settings name (mesher.axis): a line off the part's own axis by a few thousandths of its size already puts block corners off the wall{walls}"
        ));
    }
    Ok(SectorRegion {
        entry,
        kept: kept_file,
    })
}

/// The distance from `p` to the segment from `a` to `b`.
fn segment_distance(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let ab = b - a;
    let l = ab.dot(ab);
    let t = if l > 0.0 {
        ((p - a).dot(ab) / l).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - (a + ab * t)).length()
}

/// What the stretch route gave ([`propose_stretch`]).
enum Stretched {
    /// The stretch blocked round its axis, the pieces beyond by their
    /// pipes.
    Blocked(Box<Proposed>),
    /// A stretch was found and not blocked: what it is and why not, for
    /// the report of the region route.
    Not(Value),
    /// The part has no revolved stretch.
    None,
}

/// The patch a cut end of region `region` gets: `cut_<region>_start` or
/// `cut_<region>_end`.
fn cut_name(region: usize, end: usize) -> String {
    format!("cut_{region}_{}", if end == 0 { "start" } else { "end" })
}

/// The volume a closed piece of triangles holds.
fn piece_volume(p: &stretch::Piece) -> f64 {
    let c = p.vertices.iter().fold(Vec3::ZERO, |s, &v| s + v) / p.vertices.len().max(1) as f64;
    p.triangles
        .iter()
        .map(|t| {
            let [a, b, e] = t.map(|i| p.vertices[i] - c);
            a.dot(b.cross(e)) / 6.0
        })
        .sum()
}

/// The proposal of a part with openings that has a revolved stretch
/// ([`stretch::revolved_stretch`]): the stretch cut off at planes square
/// to its axis ([`stretch::cut`]) is region 0, blocked round its axis as a
/// whole part of revolution; its block faces on a cut are the interface
/// patches `cut_0_start` and `cut_0_end`, off the wall surface. Each piece
/// beyond a cut is a part of its own, its cut face the opening it lacks
/// (the outlet of a piece with the inlet), and goes the region route; its
/// regions follow, and the block faces on its cut face are the interface
/// patch of the region they belong to. A part whose stretch is not
/// blocked goes the region route as a whole, and its report says why
/// ([`Stretched::Not`]).
#[allow(clippy::too_many_arguments)]
fn propose_stretch(
    surface: &mesh_geometry::ClosedSurface,
    sha: &str,
    roles: &[Role],
    map: &Value,
    opts: &ProposeOptions,
    choice: &BTreeMap<usize, String>,
    start: Instant,
) -> Result<Stretched, EngineError> {
    let vertices = surface.vertices();
    let triangles: Vec<[usize; 3]> = surface
        .facets()
        .iter()
        .map(|f| f.triangle.vertices)
        .collect();
    let walls: Vec<bool> = roles.iter().map(|&r| r == Role::Wall).collect();
    let Some(st) = stretch::revolved_stretch(vertices, &triangles, &walls) else {
        return Ok(Stretched::None);
    };
    let cut = stretch::cut(vertices, &triangles, &st);
    let (q, d) = (st.fit.origin, st.fit.axis);
    let ends_at = |e: usize| q + d * st.levels[e];
    // a component that is rounding noise reads as 0, not -0
    let point = |p: Vec3| json!([r6(p.x) + 0.0, r6(p.y) + 0.0, r6(p.z) + 0.0]);
    let ends_json: Vec<Value> = (0..2)
        .map(|e| json!({"point": point(ends_at(e)), "cut": st.cut[e]}))
        .collect();
    let mut note = json!({
        "axis": {"point": point(q), "direction": point(d)},
        "revolved": r6(st.fit.revolved),
        "turned": r6(st.fit.turned),
        "ends": ends_json,
    });
    let not = |mut note: Value, reason: String| {
        note["blocked"] = json!(false);
        note["reason"] = json!(reason);
        Ok(Stretched::Not(note))
    };
    let side = |e: usize| if e == 0 { "lower" } else { "upper" };
    // a piece beyond is blocked by its pipes when it has the inlet or the
    // outlet: its cut face is then the other
    let mut cap_roles = [Role::Wall; 2];
    for (e, piece) in cut.beyond.iter().enumerate() {
        let Some(p) = piece else { continue };
        let has = |want: Role| {
            p.from
                .iter()
                .any(|f| matches!(f, Source::Facet(i) if roles[*i] == want))
        };
        cap_roles[e] = match (has(Role::Inlet), has(Role::Outlet)) {
            (true, false) => Role::Outlet,
            (false, true) => Role::Inlet,
            (both, _) => {
                return not(
                    note,
                    format!(
                        "the piece beyond the {} end of the stretch has {}: a piece beyond a cut goes the route of its pipes when it has the inlet or the outlet, and its cut face becomes the other",
                        side(e),
                        if both {
                            "both the inlet and the outlet"
                        } else {
                            "no opening"
                        }
                    ),
                );
            }
        };
    }
    let pieces: Vec<usize> = (0..2).filter(|&e| cut.beyond[e].is_some()).collect();
    if pieces.is_empty()
        && let Some(&id) = choice.keys().find(|&&id| id != 0)
    {
        return Err(bad(
            ErrorCode::InvalidArguments,
            format!(
                "the layout of region {id} was chosen, and the proposal of this part (one revolved stretch) has region 0 alone"
            ),
        ));
    }
    let patch_map = patch_map(map, triangles.len(), sha)?;
    let patches = Patches::of(surface, roles, &patch_map);
    let total = surface.volume();
    let size = surface.bounds().extent().length();
    let planes: Vec<EndPlane> = (0..2)
        .map(|e| EndPlane {
            point: ends_at(e),
            normal: d,
            tol: 1e-6 * size,
            patch: st.cut[e].then(|| (cut_name(0, e), PatchRole::Interface)),
        })
        .collect();
    // the rims of the cut ends and of an opening at the part's own end
    let rims = stretch::rims(&cut.stretch, |s| match s {
        Source::Facet(i) => roles[i] == Role::Wall,
        Source::Cap(_) => false,
    });
    let wall = attach::smooth_triangles(
        patches.wall_vertices.clone(),
        patches.wall_triangles.clone(),
        attach::SHARP_DEG,
    );
    let t2 = Instant::now();
    let volume = piece_volume(&cut.stretch);
    let SectorRegion { mut entry, kept } = sector_region(
        &SectorPart {
            vertices: &cut.stretch.vertices,
            triangles: &cut.stretch.triangles,
            volume,
            share: share(volume, total),
            kind: "revolved_stretch",
            planes: &planes,
            rims: Some((&rims, &wall, 1e-6 * size)),
            // as many round the axis as a pipe beyond a cut has round its
            // wall: the two sides of the cut have as many cell edges
            min_round: if pieces.is_empty() {
                0
            } else {
                opts.cells_around
            },
        },
        &patches,
        surface,
        Sector::whole(q, d),
        Some(Revolution {
            fit: st.fit,
            given: false,
            walls: None,
        }),
        0,
        opts,
        choice.get(&0),
    )?;
    let Some((mut whole, verdict)) = kept else {
        let reason = entry["reason"].as_str().unwrap_or_default().to_string();
        // what each layout reached, for the engineer
        note["tried"] = entry["tried"].clone();
        return not(
            note,
            format!("the stretch is not blocked round its axis: {reason}"),
        );
    };
    // the stretch's blocks come first in the whole
    let stretch_blocks = whole.blocks.len();
    entry["ends"] = (0..2)
        .map(|e| {
            if st.cut[e] {
                json!({"kind": "cut", "patch": cut_name(0, e), "point": point(ends_at(e))})
            } else {
                json!({"kind": "part_end", "point": point(ends_at(e))})
            }
        })
        .collect();
    let mut verdicts: BTreeMap<&'static str, usize> = BTreeMap::new();
    *verdicts.entry(verdict).or_default() += 1;
    let mut reference_regions = vec![json!({"region": 0, "layout": entry["layout"]})];
    let mut regions = vec![entry];
    let (mut blocked_volume, mut blocked_regions, mut count) = (volume, 1usize, 1usize);
    // the picture: the part's own facets of the stretch, region 0, reached
    let own: Vec<[usize; 3]> = cut
        .stretch
        .from
        .iter()
        .filter_map(|f| match f {
            Source::Facet(i) => Some(triangles[*i]),
            Source::Cap(_) => None,
        })
        .collect();
    let mut view = PlanView {
        points: vertices.to_vec(),
        region: vec![0; own.len()],
        triangles: own,
    };
    let mut reached = vec![true; view.triangles.len()];
    let mut seconds = [0.0f64; 3];
    let mut sizes = Vec::new();
    // the cuts to weld (stretch end, the piece's region and its end at the
    // cut, its patch there), and why a cut stays an interface
    let mut welds: Vec<(usize, usize, usize, String)> = Vec::new();
    let mut why_not_joined: [Option<String>; 2] = [None, None];
    for (k, &e) in pieces.iter().enumerate() {
        let Some(p) = &cut.beyond[e] else { continue };
        // the piece as a part of its own, its cut face the opening it
        // lacks, its patches the input's and the cut face
        let piece = mesh_geometry::ClosedSurface::new(
            p.vertices.clone(),
            p.triangles
                .iter()
                .map(|&t| SurfaceTriangle {
                    vertices: t,
                    patch: PatchId(0),
                })
                .collect(),
            vec!["piece".into()],
        );
        let piece = match piece {
            Ok(s) => s,
            Err(err) => {
                return not(
                    note,
                    format!(
                        "the piece beyond the {} end of the stretch is no closed surface: {err:?}",
                        side(e)
                    ),
                );
            }
        };
        let piece_roles: Vec<Role> = p
            .from
            .iter()
            .map(|f| match f {
                Source::Facet(i) => roles[*i],
                Source::Cap(_) => cap_roles[e],
            })
            .collect();
        let cap = format!("cut_0_{}_beyond", if e == 0 { "start" } else { "end" });
        let mut defs = patch_map.patches.clone();
        defs.push(PatchDef {
            name: cap.clone(),
            role: PatchRole::Interface,
            source_name: None,
            periodic: None,
        });
        let piece_map = PatchMap {
            format: PATCH_MAP_FORMAT.into(),
            format_version: PATCH_MAP_FORMAT_VERSION.into(),
            resolution: None,
            source_sha256: sha.into(),
            facet_count: p.triangles.len(),
            facet_patch: p
                .from
                .iter()
                .map(|f| match f {
                    Source::Facet(i) => patch_map.facet_patch[*i],
                    Source::Cap(_) => defs.len() - 1,
                })
                .collect(),
            patches: defs,
        };
        // the scaffold of the whole part: a piece is part of it, and its
        // own smaller volume would take finer tetrahedra to its details
        let region = RegionOptions {
            size: Some(
                opts.region
                    .size
                    .unwrap_or_else(|| crate::regions::default_size(total)),
            ),
            ..opts.region
        };
        let a = match analyse_surface(piece, sha.to_string(), piece_roles, region, Instant::now()) {
            Ok(a) => a,
            Err(err) => {
                return not(
                    note,
                    format!(
                        "the piece beyond the {} end of the stretch has no flow potential: {}",
                        side(e),
                        err.message
                    ),
                );
            }
        };
        // the stretch's faces on this cut, which the piece's region at its
        // cap takes as its layout
        let face = join_face(&whole, &cut_name(0, e), &cap);
        let r = propose_regions(
            &a,
            &piece_map,
            opts,
            choice,
            count,
            k + 1 == pieces.len(),
            Some(total),
            face.as_ref(),
        )?;
        // the region that ends at the cut face names it after itself
        let first_block = whole.blocks.len();
        let mut renamed: Option<String> = None;
        let mut piece_regions = r.regions;
        for entry in &mut piece_regions {
            let id = entry["region"].as_u64().unwrap_or_default() as usize;
            if let Some(first) = entry["blocks"]["first"].as_u64() {
                entry["blocks"]["first"] = json!(first as usize + first_block);
            }
            if let Some(ends) = entry["ends"].as_array_mut() {
                for (k, end) in ends.iter_mut().enumerate() {
                    if end["patch"] == cap.as_str() {
                        let name = cut_name(id, k);
                        end["patch"] = json!(name);
                        end["kind"] = json!("cut");
                        renamed.get_or_insert(name);
                    }
                }
            }
        }
        if let Some(mut w) = r.whole {
            for patch in &mut w.patches {
                if patch.name == cap
                    && let Some(name) = &renamed
                {
                    patch.name = name.clone();
                }
            }
            append(&mut whole, &w);
        }
        match (r.joined.first(), &renamed) {
            (Some(&(id, end)), Some(name)) => welds.push((e, id, end, name.clone())),
            _ => {
                why_not_joined[e] = Some(
                    piece_regions
                        .iter()
                        .find_map(|g| g["no_join"].as_str())
                        .unwrap_or("the piece beyond is not blocked where it meets the cut")
                        .to_string(),
                );
            }
        }
        regions.extend(piece_regions);
        reference_regions.extend(r.reference_regions);
        blocked_volume += r.blocked_volume;
        blocked_regions += r.blocked_regions;
        count += r.count;
        for (v, n) in r.verdicts {
            *verdicts.entry(v).or_default() += n;
        }
        seconds[0] += a.scaffold_seconds;
        seconds[1] += a.field_seconds;
        seconds[2] += r.classify_seconds;
        sizes.push(r6(a.h));
        let base = view.points.len();
        view.points.extend(r.view.points);
        view.triangles
            .extend(r.view.triangles.iter().map(|t| t.map(|v| v + base)));
        view.region.extend(r.view.region);
        reached.extend(r.reached);
    }
    // the conformal join: each cut whose region beyond took the layout of
    // the stretch's faces there is welded shut, the sheets through it take
    // the finer side's count, and the whole is one grid when its trial grid
    // passes the gate; else the cuts stay interfaces
    let mut joined_ends: Vec<(usize, usize, usize)> = Vec::new();
    if !welds.is_empty() {
        let pairs: Vec<(String, String)> = welds
            .iter()
            .map(|(e, _, _, name)| (cut_name(0, *e), name.clone()))
            .collect();
        let along = AlongAxis {
            blocks: stretch_blocks,
            origin: q,
            direction: d,
            growth: opts.max_growth,
        };
        let j = join_cuts(
            &whole,
            &pairs,
            opts.gate.then_some((blocked_volume, opts.first_height)),
            Some(&along),
        );
        if let Some(numbers) = j.gate {
            note["joined_gate"] = numbers;
        }
        if let Some(graded) = j.graded {
            note["along_axis"] = graded;
        }
        if let Some(across) = j.across {
            note["across_axis"] = across;
        }
        for (i, err) in j.refused {
            why_not_joined[welds[i].0] = Some(err);
        }
        joined_ends = j
            .welded
            .iter()
            .map(|&i| (welds[i].0, welds[i].1, welds[i].2))
            .collect();
        if let Some(file) = j.file {
            whole = file;
        }
    }
    for e in 0..2 {
        if !st.cut[e] {
            continue;
        }
        let end = &mut note["ends"][e];
        match joined_ends.iter().find(|j| j.0 == e) {
            Some(&(_, id, k)) => {
                end["join"] = json!("conformal");
                let mark = |g: &mut Value, end: usize, other: usize| {
                    if let Some(x) = g["ends"].get_mut(end) {
                        x["kind"] = json!("joined");
                        x["region"] = json!(other);
                        if let Some(o) = x.as_object_mut() {
                            o.remove("patch");
                        }
                    }
                };
                for g in regions.iter_mut() {
                    match g["region"].as_u64() {
                        Some(0) => mark(g, e, id),
                        Some(r) if r as usize == id => mark(g, k, 0),
                        _ => {}
                    }
                }
            }
            None => {
                end["join"] = json!("interface");
                end["join_reason"] = json!(
                    why_not_joined[e]
                        .clone()
                        .unwrap_or_else(|| "nothing beyond the cut was blocked".into())
                );
            }
        }
    }
    let propose_seconds = t2.elapsed().as_secs_f64() - seconds.iter().sum::<f64>();
    let complete = blocked_regions == count;
    let topology_json = finish_topology(
        Some(&mut whole),
        sha,
        reference_regions,
        complete,
        if complete { total } else { blocked_volume },
        &patches,
        opts,
    )?;
    note["blocked"] = json!(true);
    let report = json!({
        "format": PROPOSAL_FORMAT,
        "format_version": PROPOSAL_FORMAT_VERSION,
        "algorithm": PROPOSAL_ALGORITHM,
        "source_sha256": sha,
        "facets": triangles.len(),
        "volume": r6(total),
        "closed_loop": Value::Null,
        "revolved_stretch": note,
        "settings": {
            "cells_around": opts.cells_around,
            "first_height": opts.first_height,
            "max_growth": opts.max_growth,
            "core_fraction": opts.core_fraction,
            "gate": opts.gate,
            // the scaffold of each piece beyond, none for the stretch
            "scaffold_size": sizes.first().copied(),
        },
        "regions": regions,
        "blocked": {
            "regions": blocked_regions,
            "of_regions": count,
            "volume_share": share(blocked_volume, total),
        },
        "complete": complete,
        "gate": gate_counts(&verdicts, count - blocked_regions),
        "topology": topology_json,
        "seconds": {
            "scaffold": r6(seconds[0]),
            "fields": r6(seconds[1]),
            "classify": r6(seconds[2]),
            "propose": r6(propose_seconds.max(0.0)),
            "total": r6(start.elapsed().as_secs_f64()),
        },
    });
    Ok(Stretched::Blocked(Box::new(Proposed {
        report,
        topology: Some(whole),
        patch_map,
        view,
        reached,
    })))
}

/// Propose a block topology for an STL with its patch map. `choice` sets
/// the layout of a region by its number in the report, by the name of one
/// of the region's alternatives; an unknown region or name is refused.
pub fn propose(
    stl: &[u8],
    map: &Value,
    opts: &ProposeOptions,
    choice: &BTreeMap<usize, String>,
) -> Result<Proposed, EngineError> {
    if opts.cells_around < 8 || !opts.cells_around.is_multiple_of(4) {
        return Err(bad(
            ErrorCode::InvalidArguments,
            "cells_around must be a multiple of 4 and at least 8",
        ));
    }
    // a sector of a part that repeats round an axis, cut out between two
    // symmetry planes (or by one, a half model), is a sweep round the
    // axis: no scaffold needed
    let mut half_note = None;
    let start = Instant::now();
    let (surface, sha) =
        crate::surface::import_closed_at(stl, crate::patches::resolution_in(map)?, None)?;
    let roles = crate::regions::facet_roles(map, surface.facets().len(), &sha)?;
    {
        match sector_of(&surface, &roles, opts.axis)? {
            Cut::Sector(sector, half) => {
                return propose_sector(
                    &surface, &sha, &roles, sector, half, map, opts, choice, start,
                );
            }
            Cut::NoHalf(why) if opts.axis.is_some() => {
                return Err(bad(
                    ErrorCode::InvalidArguments,
                    match why {
                        sector::NoHalf::OffPlane {
                            degrees,
                            distance,
                            allowed,
                        } => format!(
                            "mesher.axis names the axis of a half model, a line in the symmetry plane of the part: the direction given leaves that plane by {degrees:.1}° and the point by {distance:.3} (up to {:.0}° and {allowed:.3}, 1 % of the part's size, are taken as rounding)",
                            sector::AXIS_OFF_DEG
                        ),
                        sector::NoHalf::OneSided => "mesher.axis names the axis of a half model, and the symmetry face of this part lies on one side of the line given only: the cut face of a half model lies on both sides of its axis".to_string(),
                        _ => "mesher.axis has no direction".to_string(),
                    },
                ));
            }
            Cut::NoHalf(why) => {
                let by_hand = "When the part is a half model all the same (bumps, pockets), name its axis in the settings: mesher.axis";
                let here = match why {
                    sector::NoHalf::NoAxis => format!(
                        "here they turn about no such line. {by_hand} {{\"point\": [x, y, z], \"direction\": [x, y, z]}}, a line in the symmetry plane"
                    ),
                    sector::NoHalf::Turned(fit) => format!(
                        "here {:.0} % of them are a surface of revolution about the best such line, and {:.0} % are needed. {by_hand} {}, a line in the symmetry plane (these numbers are the best line found here: check them against the part)",
                        100.0 * fit.turned,
                        100.0 * sector::HALF_TURNED,
                        axis_text(&surface, fit.origin, fit.axis)
                    ),
                    sector::NoHalf::OneSided | sector::NoHalf::OffPlane { .. } => {
                        "here the symmetry face lies on one side of that line only".to_string()
                    }
                };
                half_note = Some(format!(
                    "A part with one symmetry plane is blocked round its axis as a half model when its walls turn about a line in that plane: {here}. A sector cut out between two planes needs the role symmetry on both of its cut faces"
                ));
            }
            Cut::NoWhole(why) if opts.axis.is_some() => {
                return Err(bad(
                    ErrorCode::InvalidArguments,
                    match why {
                        sector::NoHalf::NoAxis => "mesher.axis has no direction",
                        _ => "mesher.axis names no axis of this part",
                    },
                ));
            }
            Cut::NoWhole(why) => {
                let by_hand = "When the part is one all the same (bumps, pockets, a ball), name its axis in the settings: mesher.axis";
                let here = match why {
                    sector::NoHalf::Turned(fit) => format!(
                        "here {:.0} % of them are a surface of revolution about the best line, and {:.0} % are needed. {by_hand} {} (these numbers are the best line found here: check them against the part)",
                        100.0 * fit.turned,
                        100.0 * sector::HALF_TURNED,
                        axis_text(&surface, fit.origin, fit.axis)
                    ),
                    _ => format!(
                        "here they turn about no single line. {by_hand} {{\"point\": [x, y, z], \"direction\": [x, y, z]}}"
                    ),
                };
                half_note = Some(format!(
                    "A part without openings and without symmetry faces is blocked round its axis as a whole part of revolution when its walls turn about a line: {here}"
                ));
            }
            Cut::Other => {}
        }
    }
    // two round pipes that meet at a right angle, whole or half: blocked
    // whole by the junction template (BS-28)
    if let Some(p) = tee::propose_tee(&surface, &sha, &roles, map, opts, choice, start)? {
        return Ok(p);
    }
    // one passage of a vaned wheel, its cut faces a turned pair: blocked
    // as a stack from hub to shroud (BS-24, BS-26)
    let mut passage_note = Value::Null;
    if [Role::Inlet, Role::Outlet, Role::Symmetry]
        .iter()
        .all(|r| roles.contains(r))
    {
        match passage::propose_passage(&surface, &sha, &roles, map, opts, choice, start)? {
            passage::Bladed::Blocked(p) => return Ok(*p),
            passage::Bladed::Not(note) => passage_note = note,
            passage::Bladed::None => {}
        }
    }
    // a part with openings whose walls turn about an axis over a stretch
    // with steps: that stretch cut off and blocked round the axis, the
    // pieces beyond by their pipes (BS-24, BS-25)
    let mut stretch_note = Value::Null;
    if roles
        .iter()
        .any(|r| matches!(r, Role::Inlet | Role::Outlet))
        && !roles.contains(&Role::Symmetry)
    {
        match propose_stretch(&surface, &sha, &roles, map, opts, choice, start)? {
            Stretched::Blocked(p) => return Ok(*p),
            Stretched::Not(note) => stretch_note = note,
            Stretched::None => {}
        }
    }
    let a: Analysis =
        analyse_surface(surface, sha, roles, opts.region, start).map_err(|e| match &half_note {
            Some(note) if e.code == ErrorCode::InvalidPatchMap => {
                bad(e.code, format!("{}. {note}", e.message))
            }
            _ => e,
        })?;
    let patch_map = patch_map(map, a.facets, &a.sha)?;
    let RegionRoute {
        count,
        volume: scaffold_volume,
        regions: region_json,
        mut whole,
        reference_regions,
        blocked_volume,
        blocked_regions,
        verdicts,
        classify_seconds,
        propose_seconds,
        view,
        reached,
        ..
    } = propose_regions(&a, &patch_map, opts, choice, 0, true, None, None)?;
    let patches = Patches::new(&a, &patch_map);
    let complete = whole.is_some() && blocked_regions == count;
    // the whole proposal: one topology, checked once more as one
    let topology_json = finish_topology(
        whole.as_mut(),
        &a.sha,
        reference_regions,
        complete,
        if complete { a.volume } else { blocked_volume },
        &patches,
        opts,
    )?;
    let report = json!({
        "format": PROPOSAL_FORMAT,
        "format_version": PROPOSAL_FORMAT_VERSION,
        "algorithm": PROPOSAL_ALGORITHM,
        "source_sha256": a.sha,
        "facets": a.facets,
        "volume": r6(a.volume),
        "closed_loop": a.loop_cut.map(|(tets, faces, area)| json!({
            "cut_tetrahedra": tets,
            "section_faces": faces,
            "section_area": r6(area),
        })),
        "settings": {
            "cells_around": opts.cells_around,
            "first_height": opts.first_height,
            "max_growth": opts.max_growth,
            "core_fraction": opts.core_fraction,
            "gate": opts.gate,
            "scaffold_size": r6(a.h),
        },
        "regions": region_json,
        "revolved_stretch": stretch_note,
        "blade_passage": passage_note,
        "blocked": {
            "regions": blocked_regions,
            "of_regions": count,
            "volume_share": share(blocked_volume, scaffold_volume),
        },
        "complete": complete,
        "gate": gate_counts(&verdicts, count - blocked_regions),
        "topology": topology_json,
        "seconds": {
            "scaffold": r6(a.scaffold_seconds),
            "fields": r6(a.field_seconds),
            "classify": r6(classify_seconds),
            "propose": r6(propose_seconds),
            "total": r6(a.start.elapsed().as_secs_f64()),
        },
    });
    Ok(Proposed {
        report,
        topology: whole,
        patch_map,
        view,
        reached,
    })
}

/// The region route of a part, or of a piece of one beyond its revolved
/// stretch: the regions of its flow potential, each pipe region blocked
/// as a sweep. `offset` is the number of the first region in the report;
/// `last` says that no region of the part comes after these, so a layout
/// chosen for a region beyond them is refused. `whole_volume` is the
/// volume the shares are taken of (`None`: the scaffold's). A sweep
/// region that ends on the cap of `join` takes the layout of its face
/// first ([`carry::joined`]), and says why when it does not.
#[allow(clippy::too_many_arguments)]
fn propose_regions(
    a: &Analysis,
    patch_map: &PatchMap,
    opts: &ProposeOptions,
    choice: &BTreeMap<usize, String>,
    offset: usize,
    last: bool,
    whole_volume: Option<f64>,
    join: Option<&JoinFace>,
) -> Result<RegionRoute, EngineError> {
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
    // the layouts chosen for regions of this part (or piece); a region
    // beyond the last of the whole part is refused here when `last`
    for (&id, _) in choice.range(offset..) {
        match c.regions.get(id - offset) {
            None if !last => break,
            None => {
                return Err(bad(
                    ErrorCode::InvalidArguments,
                    format!(
                        "the layout of region {id} was chosen, and the proposal of this part has regions 0 to {}",
                        (offset + c.regions.len()).saturating_sub(1)
                    ),
                ));
            }
            Some(r) if r.kind != Kind::Sweep => {
                return Err(bad(
                    ErrorCode::InvalidArguments,
                    format!(
                        "the layout of region {id} was chosen, but it is a {}, which is not blocked yet; only pipe regions have layouts",
                        r.kind.name()
                    ),
                ));
            }
            Some(_) => {}
        }
    }
    let patches = Patches::new(a, patch_map);
    let stl_walls = ClosestSet::new(
        patches
            .wall_triangles
            .iter()
            .map(|t| Primitive::Triangle(t.map(|v| patches.wall_vertices[v])))
            .collect(),
    );
    let smooth = attach::smooth_triangles(
        patches.wall_vertices.clone(),
        patches.wall_triangles.clone(),
        attach::SHARP_DEG,
    );
    let t2 = Instant::now();
    let mut whole: Option<TopologyFile> = None;
    let mut region_json = Vec::new();
    let mut reference_regions = Vec::new();
    let (mut blocked_volume, mut blocked_regions) = (0.0, 0usize);
    // per blocked region: the potential levels its blocks lie between
    let mut levels: BTreeMap<usize, (f64, f64)> = BTreeMap::new();
    let mut verdicts: BTreeMap<&'static str, usize> = BTreeMap::new();
    let mut joined: Vec<(usize, usize)> = Vec::new();
    let total = whole_volume.unwrap_or(c.volume);
    for (i, r) in c.regions.iter().enumerate() {
        let id = i + offset;
        let mut entry = json!({
            "region": id,
            "kind": r.kind.name(),
            "volume": r6(r.volume),
            "volume_share": share(r.volume, total),
            "centroid": [r6(r.centroid.x), r6(r.centroid.y), r6(r.centroid.z)],
        });
        let not_blocked = |entry: &mut Value, reason: String| {
            entry["route"] = json!("not_blocked");
            entry["reason"] = json!(reason);
        };
        if r.kind != Kind::Sweep {
            not_blocked(&mut entry, why_not(r.kind).into());
            region_json.push(entry);
            continue;
        }
        let tets: Vec<bool> = c.tet_region.iter().map(|&t| t == i).collect();
        // the stations of the sweep fill, at its default spacing
        let sk = match sweep::skeleton(
            &a.mesh,
            &a.p,
            &tets,
            &a.adjacent,
            &stl_walls,
            SweepOptions {
                first_height: f64::NAN,
                core_fraction: opts.core_fraction,
                // a section the catalogue has no layout for gets the one
                // of its cross field
                any_corners: true,
                // the scaffold of a closed tube was cut open
                closed_loop: a.loop_cut.is_some(),
                ..SweepOptions::default()
            },
        ) {
            Ok(sk) => sk,
            Err(e) => {
                not_blocked(&mut entry, format!("the pipe has no sweep stations: {e}"));
                region_json.push(entry);
                continue;
            }
        };
        // every wall point of the blocks on the wall surface as the block
        // grid sees it (the facets curved by Phong tessellation, on which
        // block.check wants the vertices), those of a planar station in
        // its plane too
        let on_wall = |k: usize, x: Vec3| {
            let ring = &sk.rings[k];
            let mut x = x;
            for _ in 0..if ring.planar { 4 } else { 2 } {
                if let Some((q, _)) = smooth.closest(x) {
                    x = q;
                }
                if ring.planar {
                    x = x - ring.normal * (x - ring.centroid).dot(ring.normal);
                }
            }
            x
        };
        let stations = Stations::from(&sk).with_wall(&on_wall);
        // the layouts of the catalogue first (the hand templates are the
        // bar), then the one of the section's cross field, unless that is
        // the catalogue's one block again
        let mut layouts = carry::alternatives(&stations, opts.core_fraction);
        match carry::cross_field(&stations, &cross_field::Options::default()) {
            Ok(l) => {
                let one_block = l.inner.is_empty() && l.quads.len() == 1;
                if !(one_block && layouts.iter().any(|c| c.inner.is_empty())) {
                    layouts.push(l);
                }
            }
            Err(e) if layouts.is_empty() => {
                let corners = sk.rings[0].corners.len();
                not_blocked(
                    &mut entry,
                    format!(
                        "the section has {corners} sharp corner{}, for which the template catalogue has no layout, and its cross field gives none: {e}",
                        if corners == 1 { "" } else { "s" }
                    ),
                );
                region_json.push(entry);
                continue;
            }
            Err(e) => entry["no_cross_field_layout"] = json!(e),
        }
        let ends = sweep_ends(id, &sk, &patches);
        // the face of the blocks before a cut that this region goes on
        // from, as its layout: the two sides of the cut are then one grid
        let mut no_join: Option<String> = None;
        let joined_layout = match join.and_then(|j| {
            ends.iter()
                .position(|(name, _)| *name == j.patch)
                .map(|e| (j, e))
        }) {
            Some((j, e)) => match carry::joined(&stations, e == 1, &j.points, &j.quads, j.tol) {
                Ok((l, _)) => Some(l),
                Err(err) => {
                    no_join = Some(format!("the cut face is no layout of the region: {err}"));
                    None
                }
            },
            None => None,
        };
        let all: Vec<&SectionLayout> = joined_layout.iter().chain(&layouts).collect();
        let names: Vec<&str> = all.iter().map(|l| l.name).collect();
        entry["alternatives"] = json!(names);
        // the layouts to try: the chosen one alone, else the one of the
        // cut face it joins, else the recommended one, then the others
        // while the gate sends a region on
        let chosen: Option<&SectionLayout> = match choice.get(&id) {
            Some(name) => match all.iter().find(|l| l.name == name) {
                Some(l) => Some(*l),
                None => {
                    return Err(bad(
                        ErrorCode::InvalidArguments,
                        format!(
                            "region {id} has no layout {name}; its layouts are {}",
                            names.join(", ")
                        ),
                    ));
                }
            },
            None => None,
        };
        let carry_opts = CarryOptions {
            cells_around: opts.cells_around,
            first_height: opts.first_height,
            max_growth: opts.max_growth,
            core_fraction: opts.core_fraction,
            ..CarryOptions::default()
        };
        let try_them = |order: &[&SectionLayout]| {
            measure(
                order,
                &stations,
                &carry_opts,
                &ends,
                &patches,
                &[],
                opts,
                sk.region_volume,
            )
        };
        let (mut tried, mut kept) = (Vec::new(), None);
        match (chosen, &joined_layout) {
            (None, Some(l)) => {
                (tried, kept) = try_them(&[l])?;
                if kept.is_none() {
                    no_join = Some(format!(
                        "the layout of the cut face did not pass the gate: {}",
                        tried
                            .iter()
                            .map(what_reached)
                            .collect::<Vec<_>>()
                            .join(", ")
                    ));
                }
            }
            (Some(l), Some(_)) if l.name != carry::JOINED => {
                no_join = Some(format!("the layout {} was chosen for the region", l.name));
            }
            _ => {}
        }
        if kept.is_none() {
            let order: Vec<&SectionLayout> = match chosen {
                Some(l) => vec![l],
                None => layouts.iter().collect(),
            };
            let (more, k) = try_them(&order)?;
            tried.extend(more);
            kept = k;
        }
        if let Some(why) = &no_join {
            entry["no_join"] = json!(why);
        }
        entry["tried"] = json!(tried);
        let Some((carried, numbers, verdict)) = kept else {
            not_blocked(&mut entry, no_layout_passed(&tried));
            region_json.push(entry);
            continue;
        };
        if carried.swept.layout.name == carry::JOINED
            && let Some(e) = join.and_then(|j| ends.iter().position(|(name, _)| *name == j.patch))
        {
            joined.push((id, e));
        }
        *verdicts.entry(verdict).or_default() += 1;
        let first_block = whole.as_ref().map_or(0, |w| w.blocks.len());
        let s = &carried.swept;
        let end = |e: usize| {
            json!({
                // the section a closed tube was cut open at is no port
                "kind": if sk.ends[e] == End::Port && a.loop_cut.is_none() {
                    "port"
                } else {
                    "cut"
                },
                "patch": carried.end_patches[e],
                "calm": sk.calm_ends[e],
            })
        };
        entry["route"] = json!("sweep_blocks");
        entry["layout"] = json!(s.layout.name);
        entry["section"] = json!({
            "diameter": r6(s.diameter),
            "sharp_corners": if sk.sharp_at.iter().all(|&b| b) { sk.anchors[0].len() } else { 0 },
            "transition": sk.sharp_at.iter().any(|&b| b) && !sk.sharp_at.iter().all(|&b| b),
        });
        // a sweep that closes on itself has none
        entry["closed"] = json!(sk.closed);
        if sk.closed {
            entry["loop_turn_deg"] = json!(r6(sk.loop_turn_deg));
        }
        entry["ends"] = if sk.closed {
            json!([])
        } else {
            json!([end(0), end(1)])
        };
        entry["stations"] = json!(sk.rings.len());
        entry["length"] = json!(r6(sk.length));
        entry["cell_size"] = json!(r6(s.cell_size));
        entry["segments"] = s
            .segments
            .iter()
            .map(|g| {
                json!({
                    "stations": g.stations,
                    "length": r6(g.length),
                    "turn_deg": r6(g.turn_deg),
                    "bent": g.bent,
                    "changing": g.changing,
                })
            })
            .collect();
        entry["blocks"] = json!({"first": first_block, "count": carried.file.blocks.len()});
        // the blocks fill the region between its end stations
        entry["blocked_volume"] = json!(r6(sk.region_volume));
        entry["blocked_share"] = json!(share(sk.region_volume, total));
        entry["gate"] = numbers;
        if let (Some(first), Some(last)) = (sk.rings.first(), sk.rings.last()) {
            // a port end reaches the port, whatever level its cap has
            let end = |e: usize, level: f64, open: f64| {
                if sk.ends[e] == End::Port { open } else { level }
            };
            let (a, b) = (
                end(0, first.level, f64::NEG_INFINITY),
                end(1, last.level, f64::INFINITY),
            );
            let (a, b) = if first.level <= last.level {
                (a, b)
            } else {
                (
                    end(1, last.level, f64::NEG_INFINITY),
                    end(0, first.level, f64::INFINITY),
                )
            };
            levels.insert(i, (a, b));
        }
        reference_regions.push(json!({"region": id, "layout": s.layout.name}));
        blocked_volume += sk.region_volume;
        blocked_regions += 1;
        match &mut whole {
            Some(w) => append(w, &carried.file),
            None => whole = Some(carried.file),
        }
        region_json.push(entry);
    }
    let propose_seconds = t2.elapsed().as_secs_f64();
    let mut view = fill::plan_view(&a.mesh, &c.tet_region);
    let reached = view
        .triangles
        .iter()
        .zip(&view.region)
        .map(|(t, region)| {
            levels.get(region).is_some_and(|&(lo, hi)| {
                let p = t.iter().map(|&v| a.p[v]).sum::<f64>() / 3.0;
                p >= lo && p <= hi
            })
        })
        .collect();
    for r in &mut view.region {
        *r += offset;
    }
    Ok(RegionRoute {
        count: c.regions.len(),
        volume: c.volume,
        regions: region_json,
        whole,
        reference_regions,
        blocked_volume,
        blocked_regions,
        verdicts,
        classify_seconds,
        propose_seconds,
        view,
        reached,
        joined,
    })
}

/// What the region route gave ([`propose_regions`]).
struct RegionRoute {
    /// The regions and the volume of the scaffold.
    count: usize,
    volume: f64,
    /// Their entries of the report.
    regions: Vec<Value>,
    /// The topology of the blocked ones.
    whole: Option<TopologyFile>,
    reference_regions: Vec<Value>,
    blocked_volume: f64,
    blocked_regions: usize,
    verdicts: BTreeMap<&'static str, usize>,
    classify_seconds: f64,
    propose_seconds: f64,
    view: PlanView,
    reached: Vec<bool>,
    /// The regions that took the layout of the face they join
    /// ([`JoinFace`]), each with the end it joins it at.
    joined: Vec<(usize, usize)>,
}

/// The twelve edges of a block as pairs of its vertex slots.
const BLOCK_EDGES: [(usize, usize); 12] = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 0),
    (4, 5),
    (5, 6),
    (6, 7),
    (7, 4),
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7),
];

/// Yellow: a region kept below the good limit of the gate.
const FLAGGED: [u8; 3] = [226, 196, 62];

/// The block edges of a topology as polylines, each once: a spline edge
/// through its points, any other edge straight.
fn edge_lines(file: &TopologyFile) -> Vec<mesh_io::picture::Line> {
    let v = |i: usize| {
        let p = file.vertices[i];
        Vec3::new(p[0], p[1], p[2])
    };
    let curves: std::collections::HashMap<(usize, usize), &CurveFile> = file
        .edges
        .iter()
        .map(|e| ((e.vertices[0], e.vertices[1]), &e.curve))
        .collect();
    let mut seen = std::collections::BTreeSet::new();
    let mut lines = Vec::new();
    for b in &file.blocks {
        for (i, j) in BLOCK_EDGES {
            let (a, c) = (b.vertices[i], b.vertices[j]);
            if a >= file.vertices.len()
                || c >= file.vertices.len()
                || !seen.insert((a.min(c), a.max(c)))
            {
                continue;
            }
            let mut points = vec![v(a)];
            match (curves.get(&(a, c)), curves.get(&(c, a))) {
                (Some(CurveFile::Spline { through }), _) => {
                    points.extend(through.iter().map(|p| Vec3::new(p[0], p[1], p[2])));
                }
                (_, Some(CurveFile::Spline { through })) => {
                    points.extend(through.iter().rev().map(|p| Vec3::new(p[0], p[1], p[2])));
                }
                _ => {}
            }
            points.push(v(c));
            lines.push(mesh_io::picture::Line {
                points,
                colour: [25, 25, 25],
                width: 1.1,
            });
        }
    }
    lines
}

/// The picture of a proposal (SVG, BS-30): the part from four sides, each
/// region in the colour of its state (blue: blocked, yellow: blocked and
/// flagged by the gate, orange: not blocked) with its number, the block
/// edges drawn over it (solid in view, dashed behind the surface), and a
/// line per region with its layout, blocks and quality, or why it is not
/// blocked. `notes` are added under the regions.
pub fn picture(p: &Proposed, title: &str, notes: &[String]) -> String {
    let rows: &[Value] = p.report["regions"].as_array().map_or(&[], Vec::as_slice);
    // a colour per region where the blocks reach, and a second one (the
    // colour of "not blocked") for the stretch of it they do not reach
    let n = rows.len().max(1);
    let mut colours = vec![[160, 160, 160]; 2 * n];
    let mut labels = Vec::new();
    let mut legend = Vec::new();
    let mut open_stretch = false;
    for (k, row) in rows.iter().enumerate() {
        let id = row["region"].as_u64().unwrap_or(k as u64) as usize;
        let blocked = row["route"] != "not_blocked";
        let flagged = row["gate"]["verdict"] == "flagged";
        let colour = if !blocked {
            fill::POLY[id % 4]
        } else if flagged {
            FLAGGED
        } else {
            fill::SWEPT[id % 4]
        };
        if id < n {
            colours[id] = colour;
            colours[n + id] = fill::POLY[id % 4];
        }
        let q: Vec<f64> = row["centroid"]
            .as_array()
            .map(|c| c.iter().filter_map(Value::as_f64).collect())
            .unwrap_or_default();
        if q.len() == 3 {
            labels.push((id.to_string(), Vec3::new(q[0], q[1], q[2])));
        }
        let percent = |key: &str| 100.0 * row[key].as_f64().unwrap_or(0.0);
        // whole percent; a region too small for that is not "0 %"
        let share = |percent: f64| {
            if percent > 0.0 && percent < 0.5 {
                "under 1 %".to_string()
            } else {
                format!("{percent:.0} %")
            }
        };
        // the kinds of regions.propose in plain words
        let kind = match row["kind"].as_str().unwrap_or("region") {
            "sweep" if row["closed"] == true => "pipe that closes on itself",
            "sweep" => "pipe",
            "obstacle" => "body in the flow",
            "box" => "chamber",
            "sector" if row["whole_part"] == true && row["axis"]["from"] == "settings" => {
                "part of revolution blocked round the axis the settings name"
            }
            "sector" if row["whole_part"] == true => "part of revolution blocked round its axis",
            "sector" if row["axis"]["from"] == "settings" => {
                "half model blocked round the axis the settings name"
            }
            "sector" if row["half_model"] == true => "half model blocked round its axis",
            "sector" => "sector blocked round its axis",
            "revolved_stretch" => "stretch along the axis cut off and blocked round it",
            tee::KIND => "round T blocked by the junction template",
            passage::KIND => "blade passage stacked from hub to shroud",
            other => other,
        };
        let text = if blocked {
            let quality = match row["gate"]["min_scaled_jacobian"].as_f64() {
                Some(q) if flagged => format!(
                    ", quality {q:.2}: below {GATE_GOOD}, kept for you to look at (flagged)"
                ),
                Some(q) => format!(", quality {q:.2} (good)"),
                None => ", quality not checked".to_string(),
            };
            // the other layouts, each with what its trial grid reached
            // when it was measured
            let reached = |name: &str| -> String {
                let tried = row["tried"]
                    .as_array()
                    .and_then(|t| t.iter().find(|t| t["layout"].as_str() == Some(name)));
                match tried {
                    Some(t) if t["folded_corners"].as_u64().unwrap_or(0) > 0 => {
                        format!("{name} (folds)")
                    }
                    Some(t) => match t["min_scaled_jacobian"].as_f64() {
                        Some(q) => format!("{name} ({q:.2})"),
                        None if t["verdict"] == "next_route" => format!("{name} (fails)"),
                        None => name.to_string(),
                    },
                    None => name.to_string(),
                }
            };
            let others: Vec<String> = row["alternatives"]
                .as_array()
                .map(|a| {
                    a.iter()
                        .filter_map(Value::as_str)
                        .filter(|n| Some(*n) != row["layout"].as_str())
                        .map(reached)
                        .collect()
                })
                .unwrap_or_default();
            // wall cells clearly taller than the spacing asked for
            let spacing = &row["gate"]["wall_spacing"];
            let tall = match (spacing["asked"].as_f64(), spacing["largest"].as_f64()) {
                (Some(asked), Some(largest)) if largest > WALL_SPACING_NOTE * asked => {
                    format!(
                        ", wall cells up to {} tall ({} asked)",
                        digits3(largest),
                        digits3(asked)
                    )
                }
                _ => String::new(),
            };
            // faces a solver will warn about
            let skewed = match row["gate"]["max_skewness"].as_f64() {
                Some(most) if most > SKEWNESS_NOTE => {
                    format!(", skewness up to {most:.2} (a solver warns above {SKEWNESS_NOTE})")
                }
                _ => String::new(),
            };
            let blocks = row["blocks"]["count"].as_u64().unwrap_or(0);
            // a pipe that ends at a junction is blocked up to its cut
            let (all, filled) = (percent("volume_share"), percent("blocked_share"));
            let volume = if all - filled >= 0.5 {
                open_stretch = true;
                format!("{} of the volume blocked, of {}", share(filled), share(all))
            } else {
                format!("{} of the volume", share(all))
            };
            format!(
                "{id}: {blocks} block{}, layout {} ({kind}, {volume}){quality}{tall}{skewed}{}",
                if blocks == 1 { "" } else { "s" },
                row["layout"].as_str().unwrap_or("?"),
                if others.is_empty() {
                    String::new()
                } else {
                    format!("; other layouts: {}", others.join(", "))
                }
            )
        } else {
            format!(
                "{id}: not blocked ({kind}, {} of the volume): {}",
                share(percent("volume_share")),
                row["reason"].as_str().unwrap_or("no reason given")
            )
        };
        legend.push((Some(colour), text));
    }
    if open_stretch {
        legend.push((
            None,
            "Orange at the end of a pipe: the stretch between its last block and the junction, not blocked.".to_string(),
        ));
    }
    legend.push((
        None,
        "Block edges: solid where in view, dashed behind the surface. Quality: the smallest scaled Jacobian of a trial grid (1 is a perfect cell).".to_string(),
    ));
    legend.extend(notes.iter().map(|n| (None, n.clone())));
    let lines = p.topology.as_ref().map(edge_lines).unwrap_or_default();
    let group: Vec<usize> = p
        .view
        .region
        .iter()
        .enumerate()
        .map(|(t, &r)| {
            let blocked = rows.get(r).is_some_and(|row| row["route"] != "not_blocked");
            if blocked && !p.reached.get(t).copied().unwrap_or(true) {
                n + r
            } else {
                r
            }
        })
        .collect();
    mesh_io::picture::svg(&mesh_io::picture::Scene {
        points: &p.view.points,
        triangles: &p.view.triangles,
        group: &group,
        colours: &colours,
        labels: &labels,
        title,
        legend: &legend,
        lines: &lines,
    })
}

/// Confirm a proposal (BS-30): the same topology with `confirmed` set,
/// which `kofl mesh` grids. Only a proposal that is not confirmed yet can
/// be confirmed; one that blocks only part of the domain needs
/// `incomplete` (its grid is a mesh of the blocked regions alone, unless
/// the engineer has added the missing blocks).
pub fn confirm(file: &TopologyFile, incomplete: bool) -> Result<TopologyFile, EngineError> {
    let Some(state) = &file.proposal else {
        return Err(bad(
            ErrorCode::InvalidArguments,
            "this topology is not a proposal (kofl mesh PART DIR --mesher block --plan writes one), so there is nothing to confirm: kofl mesh grids it as it is",
        ));
    };
    if state.confirmed {
        return Err(bad(
            ErrorCode::InvalidArguments,
            "this proposal is confirmed already: kofl mesh grids it as it is",
        ));
    }
    if !state.complete && !incomplete {
        return Err(bad(
            ErrorCode::InvalidArguments,
            format!(
                "this proposal blocks only part of the domain ({} beside it lists the regions that are not blocked and why), so its grid would be a mesh with holes. Mesh the part with kofl mesh PART DIR --mesher auto (hexahedra in the pipes, polyhedra in the rest); to grid the blocked regions alone, or after adding the missing blocks by hand (block.add_block), confirm with `incomplete`: true",
                state.report
            ),
        ));
    }
    let mut out = file.clone();
    out.proposal = Some(ProposalState {
        confirmed: true,
        ..state.clone()
    });
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two unit cubes side by side along x, 2 by 2 by 2 cells each, the
    /// second from x = 1 + gap, each with its own corners on the cut and an
    /// edge law there, and two more corners on each side of the cut beside
    /// the cubes (16 to 19); the patches `a` and `b` (role interface) hold
    /// the faces given.
    fn two_cubes(gap: f64, a: Vec<[usize; 4]>, b: Vec<[usize; 4]>) -> TopologyFile {
        use mesh_core::block::{BlockSpec, BlockTopology, Curve, Distribution, EdgeEnd, EdgeSpec};
        // the corners of the unit cube from x, in slot order
        let cube = |x: f64| -> Vec<Vec3> {
            [
                (0, 0, 0),
                (1, 0, 0),
                (1, 1, 0),
                (0, 1, 0),
                (0, 0, 1),
                (1, 0, 1),
                (1, 1, 1),
                (0, 1, 1),
            ]
            .iter()
            .map(|&(i, j, k)| Vec3::new(x + f64::from(i), f64::from(j), f64::from(k)))
            .collect()
        };
        let edge = |vertices: [usize; 2], spacing: f64| EdgeSpec {
            vertices,
            curve: Curve::Line,
            distribution: Distribution::Geometric {
                spacing,
                at: EdgeEnd::Start,
            },
        };
        let mut vertices = cube(0.0);
        vertices.extend(cube(1.0 + gap));
        for x in [1.0, 1.0 + gap] {
            vertices.extend([Vec3::new(x, 2.0, 0.0), Vec3::new(x, 2.0, 1.0)]);
        }
        let block = |first: usize| BlockSpec {
            vertices: std::array::from_fn(|i| first + i),
            cells: [2, 2, 2],
            domain: "fluid".into(),
        };
        let t = BlockTopology {
            vertices,
            blocks: vec![block(0), block(8)],
            edges: vec![edge([1, 2], 0.1), edge([8, 11], 0.2)],
            ..Default::default()
        };
        let mut f = TopologyFile::from_topology(&t, None);
        for (name, faces) in [("a", a), ("b", b)] {
            f.patches.push(PatchFile {
                name: name.into(),
                role: Some(PatchRole::Interface),
                periodic: None,
                faces,
            });
        }
        f
    }

    // Invariant (BS-24): the cuts are joined only when the joined whole
    // passes, its trial grid through the gate: each sheet through a cut
    // then has the largest count of its blocks. When it does not pass, no
    // cut is joined and each weld made is refused with the gate's reason,
    // so the cuts stay interfaces. Breaking change: a joined grid that
    // fails the gate kept as the proposal (a failure shown as a pass), or a
    // sheet through a cut left with one side's count. The engine tests'
    // joined grids all pass the gate, so none of them fails one.
    #[test]
    fn the_cuts_are_joined_only_when_the_whole_passes() {
        let cut = vec![("a".to_string(), "b".to_string())];
        // the two cubes with their outer faces in a patch of their own
        let cubes = || {
            let mut f = two_cubes(0.0, vec![[1, 2, 6, 5]], vec![[8, 11, 15, 12]]);
            let mut faces = Vec::new();
            for first in [0, 8] {
                let far = if first == 0 {
                    [0, 3, 7, 4]
                } else {
                    [1, 2, 6, 5]
                };
                for q in [far, [0, 1, 5, 4], [3, 2, 6, 7], [0, 1, 2, 3], [4, 5, 6, 7]] {
                    faces.push(q.map(|v| v + first));
                }
            }
            f.patches.push(PatchFile {
                name: "outside".into(),
                role: None,
                periodic: None,
                faces,
            });
            f
        };
        let mut f = cubes();
        f.blocks[1].cells = [3, 4, 5];
        let j = join_cuts(&f, &cut, Some((2.0, None)), None);
        assert_eq!(j.welded, [0]);
        assert!(j.refused.is_empty());
        assert_eq!(
            j.gate.as_ref().map(|g| g["verdict"].clone()),
            Some(json!("good"))
        );
        let joined = j.file.unwrap();
        let names: Vec<&str> = joined.patches.iter().map(|p| p.name.as_str()).collect();
        assert_eq!(names, ["outside"]);
        assert_eq!(joined.blocks[0].cells, [2, 4, 5]);
        assert_eq!(joined.blocks[1].cells, [3, 4, 5]);
        // the second cube's far corner pulled back through the cut: the
        // weld is made, the whole folds, and nothing is joined
        let mut folded = cubes();
        folded.vertices[14] = [0.5, 1.0, 1.0];
        let j = join_cuts(&folded, &cut, Some((2.0, None)), None);
        assert!(j.file.is_none());
        assert!(j.welded.is_empty());
        assert_eq!(j.refused.len(), 1);
        assert_eq!(j.refused[0].0, 0);
        assert!(
            j.refused[0].1.contains("did not pass the gate"),
            "{}",
            j.refused[0].1
        );
        assert_eq!(
            j.gate.map(|g| g["verdict"].clone()),
            Some(json!("next_route"))
        );
    }

    // Invariant (BS-24): the weld of a cut pairs every block corner of the
    // second side with the nearest of the first, keeps the first side's
    // corners and its edges on the cut, and takes both patches off, so the
    // two blocks share the face; corners further apart than a tenth of the
    // first side's shortest edge, corners or faces that do not pair up,
    // and sides with different numbers of faces are refused, and nothing
    // changes then. Breaking change: a weld that keeps the second side's
    // corners or edges on the cut, leaves a patch on the inner face, or
    // welds sides that do not meet. The engine tests weld only sides made
    // to meet.
    #[test]
    fn a_cut_is_welded_only_where_its_two_sides_meet() {
        let two = two_cubes;
        let (side_a, side_b) = (vec![[1, 2, 6, 5]], vec![[8, 11, 15, 12]]);
        let mut f = two(0.0, side_a.clone(), side_b.clone());
        weld(&mut f, "a", "b").unwrap();
        assert_eq!(f.vertices.len(), 16);
        assert!(f.patches.is_empty());
        // the second cube now stands on the first one's face
        assert_eq!(f.blocks[1].vertices, [1, 8, 9, 2, 5, 10, 11, 6]);
        assert_eq!(f.edges.len(), 1);
        assert_eq!(f.edges[0].vertices, [1, 2]);
        // refused, and nothing changed: a gap, a corner that pairs with
        // another's, faces that do not pair, one face against two
        let refused = |mut f: TopologyFile, why: &str| {
            let before = (f.vertices.clone(), f.blocks.clone(), f.patches.clone());
            let e = weld(&mut f, "a", "b").unwrap_err();
            assert!(e.contains(why), "{e}");
            assert_eq!((f.vertices, f.blocks, f.patches), before);
        };
        refused(two(0.2, side_a.clone(), side_b.clone()), "more than");
        let mut near = two(0.0, side_a.clone(), side_b.clone());
        near.vertices[11] = [1.0, 0.05, 0.0];
        refused(near, "corners of the two sides");
        refused(
            two(
                0.0,
                vec![[1, 2, 6, 5], [2, 16, 17, 6]],
                vec![[8, 11, 15, 12], [8, 18, 19, 12]],
            ),
            "faces of the two sides",
        );
        refused(
            two(0.0, side_a, vec![[8, 11, 15, 12], [11, 18, 19, 15]]),
            "block faces on one side",
        );
    }

    // Invariant: the two levels of the gate the maintainer decided (card of
    // 2026-12-14): 0.4 and above is good, 0.2 to 0.4 is kept and flagged,
    // below 0.2 or any folded corner sends the region to the next route. A
    // changed limit or a flagged region that is dropped breaks it; the
    // duct tests only reach `good` and one `flagged`.
    #[test]
    fn gate_has_two_levels() {
        assert_eq!(verdict(0, 0.81), "good");
        assert_eq!(verdict(0, 0.4), "good");
        assert_eq!(verdict(0, 0.399), "flagged");
        assert_eq!(verdict(0, 0.2), "flagged");
        assert_eq!(verdict(0, 0.199), "next_route");
        assert_eq!(verdict(0, -0.3), "next_route");
        assert_eq!(verdict(1, 0.9), "next_route");
        assert_eq!(verdict(0, f64::NAN), "next_route");
    }

    // Invariant: a port file and a map without its header become the same
    // `koflcraft.patch-map` the topology's wall surface can read, and a
    // map that does not cover the STL is refused. A port's facet range
    // taken as inclusive, or a facet without a patch let through, breaks
    // it; the duct tests read one port file whose ranges happen to fit.
    #[test]
    fn port_files_and_bare_maps_become_patch_maps() {
        let ports = json!({
            "default_patch": {"name": "walls", "role": "wall"},
            "ports": [
                {"name": "in", "role": "inlet", "facet_range": [0, 2]},
                {"name": "out", "role": "outlet", "facet_range": [4, 6]},
            ],
        });
        let m = patch_map(&ports, 8, "abc").unwrap();
        assert_eq!(m.format, PATCH_MAP_FORMAT);
        assert_eq!(m.source_sha256, "abc");
        assert_eq!(m.facet_patch, [1, 1, 0, 0, 2, 2, 0, 0]);
        assert_eq!(m.patches[2].role, PatchRole::Outlet);
        let bare = json!({
            "patches": [{"name": "w", "role": "wall"}, {"name": "i", "role": "inlet"}],
            "facet_patch": [0, 1, 0],
        });
        let m = patch_map(&bare, 3, "abc").unwrap();
        assert_eq!(m.facet_patch, [0, 1, 0]);
        assert_eq!(m.patches[1].name, "i");
        // refused: a facet too few, a patch that is not there, a range
        // past the end, neither kind of file
        for (map, facets) in [
            (bare.clone(), 4),
            (
                json!({"patches": [{"name": "w", "role": "wall"}], "facet_patch": [0, 1]}),
                2,
            ),
            (
                json!({"default_patch": {"name": "w", "role": "wall"},
                "ports": [{"name": "i", "role": "inlet", "facet_range": [2, 9]}]}),
                8,
            ),
            (json!({"facets": 3}), 3),
        ] {
            let e = patch_map(&map, facets, "abc").unwrap_err();
            assert_eq!(e.code, ErrorCode::InvalidPatchMap, "{map}");
        }
    }

    // Invariant (BS-24): the grading along the axis changes only the
    // stretch's blocks (the range before the pipes): their counts and the
    // laws of their edges along the axis, a law on an edge the file lists
    // written onto that edge and the others added as new edges, once each;
    // the pipe's blocks keep their cells even where the stretch's are the
    // finer. Breaking change: the laws not written onto the edges the file
    // lists (a wall spacing or an arc keeps the old law), the counts or the
    // new edges left out, or the pipes graded too (their cells refined
    // from the stretch's). The twins list none of their edges along the
    // axis and their pipes' cells are already the finer, so the engine
    // test sees neither case.
    #[test]
    fn only_the_stretch_takes_the_cells_graded_along_its_axis() {
        use mesh_core::block::{BlockSpec, BlockTopology, Curve, Distribution, EdgeEnd, EdgeSpec};
        // a unit cube at x = 0..1 (the stretch) and one at x = 1..2 (the
        // pipe) on the face x = 1, with `stretch` and `pipe` cells along x
        let pair = |stretch: usize, pipe: usize| {
            let corners = [
                (0, 0, 0),
                (1, 0, 0),
                (1, 1, 0),
                (0, 1, 0),
                (0, 0, 1),
                (1, 0, 1),
                (1, 1, 1),
                (0, 1, 1),
            ];
            let mut vertices: Vec<Vec3> = corners
                .iter()
                .map(|&(i, j, k)| Vec3::new(f64::from(i), f64::from(j), f64::from(k)))
                .collect();
            // the pipe's far corners: (2,0,0) = 8, (2,1,0) = 9, (2,0,1) =
            // 10, (2,1,1) = 11
            vertices.extend([
                Vec3::new(2.0, 0.0, 0.0),
                Vec3::new(2.0, 1.0, 0.0),
                Vec3::new(2.0, 0.0, 1.0),
                Vec3::new(2.0, 1.0, 1.0),
            ]);
            let t = BlockTopology {
                vertices,
                blocks: vec![
                    BlockSpec {
                        vertices: [0, 1, 2, 3, 4, 5, 6, 7],
                        cells: [stretch, 1, 1],
                        domain: "fluid".into(),
                    },
                    BlockSpec {
                        vertices: [1, 8, 9, 2, 5, 10, 11, 6],
                        cells: [pipe, 1, 1],
                        domain: "fluid".into(),
                    },
                ],
                // a wall spacing the file lists on one of the stretch's
                // edges along x
                edges: vec![EdgeSpec {
                    vertices: [0, 1],
                    curve: Curve::Line,
                    distribution: Distribution::Geometric {
                        spacing: 0.5,
                        at: EdgeEnd::Start,
                    },
                }],
                ..Default::default()
            };
            TopologyFile::from_topology(&t, None)
        };
        let cut: Vec<[f64; 3]> = [
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
        ]
        .to_vec();
        let along = AlongAxis {
            blocks: 1,
            origin: Vec3::ZERO,
            direction: Vec3::new(1.0, 0.0, 0.0),
            growth: 1.25,
        };
        // a coarse stretch beside a fine pipe: the stretch takes more
        // cells, graded towards the cut
        let mut f = pair(1, 5);
        let report = grade_along_axis(&mut f, std::slice::from_ref(&cut), &along).unwrap();
        assert_eq!(
            (report["sheets"].clone(), report["raised"].clone()),
            (json!(1), json!(1)),
            "{report}"
        );
        assert!(
            (report["beside_cuts"][0]["cell_length"].as_f64().unwrap() - 0.2).abs() < 1e-9,
            "{report}"
        );
        assert_eq!(f.blocks[0].cells, [3, 1, 1]);
        assert_eq!(f.blocks[1].cells, [5, 1, 1]);
        let t = f.topology().unwrap();
        for (a, b) in [(0, 1), (3, 2), (4, 5), (7, 6)] {
            let on: Vec<&EdgeSpec> = t
                .edges
                .iter()
                .filter(|e| {
                    let [p, q] = e.vertices;
                    (p.min(q), p.max(q)) == (a.min(b), a.max(b))
                })
                .collect();
            assert_eq!(on.len(), 1, "{a}-{b}: {on:?}");
            match on[0].distribution.clone() {
                // finer at the cut; at x = 0 no longer than the wall
                // spacing where the file had one
                Distribution::Tanh { first, last } => {
                    assert!(last < first && last < 0.25, "{a}-{b}: {first} {last}");
                    assert!((a, b) != (0, 1) || first <= 0.5);
                }
                other => panic!("{a}-{b}: {other:?}"),
            }
        }
        // a fine stretch beside a coarse pipe: nothing changes, the pipe
        // is not refined from the stretch's cells
        let mut f = pair(10, 2);
        let before = f.edges.len();
        grade_along_axis(&mut f, std::slice::from_ref(&cut), &along).unwrap();
        assert_eq!(f.blocks[0].cells, [10, 1, 1]);
        assert_eq!(f.blocks[1].cells, [2, 1, 1]);
        assert_eq!(f.edges.len(), before);
    }
}
