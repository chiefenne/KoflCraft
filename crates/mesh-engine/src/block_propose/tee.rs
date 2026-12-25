//! The route of a round T (BS-24, BS-28): two round pipes of one main and
//! one branch that meet at a right angle, whole or cut in half by the
//! plane through both axes, blocked whole by the junction template
//! ([`tee::tee`]).
//!
//! **Reading the part.** Every opening is a disc or half a disc: the
//! circle through the points of its rim on the wall gives the centre and
//! the radius. Two openings that look away from each other on one axis
//! with one radius are the main pipe, the third looks square to them and
//! is the branch. The part is taken only when every point of its wall lies
//! on one of the two cylinders, or beside the curve where they meet (a
//! fillet, up to half a branch radius), so a step or a taper leaves it to
//! the region route. The block vertices at the wall are moved onto the
//! wall as the grid reads it.

use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

use mesh_algorithms::block::attach;
use mesh_algorithms::block::tee::{self, Tee};
use mesh_algorithms::fields::Role;
use mesh_core::geometry::Vec3;
use mesh_io::handoff::PatchRole;
use serde_json::{Value, json};

use super::{
    Patches, ProposeOptions, Proposed, WALL_SURFACE, bad, centre, finish_topology, gate_counts,
    gate_file, patch_map, r6,
};
use crate::block::{PatchFile, SurfaceFile, SurfaceShape, TopologyFile};
use crate::fill::PlanView;
use crate::patches::PatchMap;
use crate::{EngineError, ErrorCode};

/// The kind of the region in the report.
pub(super) const KIND: &str = "tee";

/// How far a wall point may lie off its cylinder, and an axis off the
/// other, as a share of the main radius.
const OFF: f64 = 0.005;
/// The cosine of the angle within which two directions are one (0.8°), and
/// its sine.
const PARALLEL: f64 = 0.9999;
const SQUARE: f64 = 0.0141;

/// How far from both pipes a wall point of the fillet between them may
/// lie, as a share of the branch radius.
const FILLET: f64 = 0.5;

/// An opening: a disc, or half of one.
struct Opening {
    patch: usize,
    centre: Vec3,
    /// Out of the part.
    normal: Vec3,
    radius: f64,
}

/// The circle in the plane square to `normal` closest to `points` in the
/// least squares of the squared radius, when all of them lie on it.
fn circle(points: &[Vec3], normal: Vec3) -> Option<(Vec3, f64)> {
    let first = *points.first()?;
    let u = points
        .iter()
        .map(|p| *p - first)
        .max_by(|a, b| a.length().total_cmp(&b.length()))?;
    let size = u.length();
    if points.len() < 6 || size <= 0.0 {
        return None;
    }
    let u = u / size;
    let v = normal.cross(u);
    // x² + y² = 2 a x + 2 b y + c, in units of the rim's size
    let mut m = [[0.0f64; 4]; 3];
    for p in points {
        let d = (*p - first) / size;
        let (x, y) = (d.dot(u), d.dot(v));
        let row = [2.0 * x, 2.0 * y, 1.0, x * x + y * y];
        for i in 0..3 {
            for j in 0..4 {
                m[i][j] += row[i] * row[j];
            }
        }
    }
    for i in 0..3 {
        let pivot = (i..3).max_by(|&a, &b| m[a][i].abs().total_cmp(&m[b][i].abs()))?;
        m.swap(i, pivot);
        if m[i][i].abs() < 1e-9 {
            return None;
        }
        let head = m[i];
        for (k, row) in m.iter_mut().enumerate() {
            if k != i {
                let f = row[i] / head[i];
                row.iter_mut().zip(head).for_each(|(x, h)| *x -= f * h);
            }
        }
    }
    let [a, b, c] = [0, 1, 2].map(|i| m[i][3] / m[i][i]);
    let radius = (c + a * a + b * b).sqrt() * size;
    let centre = first + (u * a + v * b) * size;
    let on = |p: &Vec3| ((*p - centre).length() - radius).abs() <= OFF * radius;
    (radius.is_finite() && points.iter().all(on)).then_some((centre, radius))
}

/// The T of a part and the patches of its three ends (start and end of the
/// main pipe, end of the branch); `None` when the part is no round T.
fn read(
    surface: &mesh_geometry::ClosedSurface,
    roles: &[Role],
    map: &PatchMap,
    opts: &ProposeOptions,
) -> Option<(Tee, [usize; 3])> {
    let points = surface.vertices();
    let size = {
        let far = |s: f64| {
            points.iter().fold(f64::NEG_INFINITY, |m, p| {
                m.max(s * p.x).max(s * p.y).max(s * p.z)
            })
        };
        far(1.0) + far(-1.0)
    };
    let mut wall = BTreeSet::new();
    let mut cut: Vec<(Vec3, Vec3)> = Vec::new();
    // the flat pieces of the openings: patch, normal, their points
    let mut flats: Vec<(usize, Role, Vec3, BTreeSet<usize>)> = Vec::new();
    for (f, facet) in surface.facets().iter().enumerate() {
        let t = facet.triangle.vertices;
        if roles[f] == Role::Wall {
            wall.extend(t);
            continue;
        }
        let [a, b, c] = t.map(|v| points[v]);
        let n = (b - a).cross(c - a);
        if n.length() <= 0.0 {
            continue;
        }
        let n = n / n.length();
        if roles[f] == Role::Symmetry {
            cut.push((a, n));
            continue;
        }
        let patch = map.facet_patch[f];
        match flats.iter_mut().find(|(p, _, m, ids)| {
            *p == patch
                && m.dot(n) > PARALLEL
                && ids
                    .first()
                    .is_some_and(|&v| (points[v] - a).dot(n).abs() < 1e-4 * size)
        }) {
            Some((.., ids)) => ids.extend(t),
            None => flats.push((patch, roles[f], n, t.into())),
        }
    }
    if flats.len() != 3
        || ![Role::Inlet, Role::Outlet]
            .iter()
            .all(|r| flats.iter().any(|(_, q, ..)| q == r))
    {
        return None;
    }
    let openings: Vec<Opening> = flats
        .iter()
        .filter_map(|(patch, _, normal, ids)| {
            let rim: Vec<Vec3> = ids.intersection(&wall).map(|&v| points[v]).collect();
            let (centre, radius) = circle(&rim, *normal)?;
            Some(Opening {
                patch: *patch,
                centre,
                normal: *normal,
                radius,
            })
        })
        .collect();
    let [x, y, z] = &openings[..] else {
        return None;
    };
    // the main pipe: two that look away from each other on one axis
    let off_axis = |p: Vec3, o: Vec3, axis: Vec3| {
        let d = p - o;
        (d - axis * d.dot(axis)).length()
    };
    let (start, end, branch) =
        [(x, y, z), (y, z, x), (z, x, y)]
            .into_iter()
            .find(|(a, b, c)| {
                a.normal.dot(b.normal) < -PARALLEL
                    && (a.radius - b.radius).abs() <= OFF * a.radius
                    && off_axis(b.centre, a.centre, a.normal) <= OFF * a.radius
                    && c.normal.dot(a.normal).abs() < SQUARE
            })?;
    // from an inlet, when only one of the two is one
    let inlet = |o: &Opening| map.patches[o.patch].role == PatchRole::Inlet;
    let (start, end) = if inlet(end) && !inlet(start) {
        (end, start)
    } else {
        (start, end)
    };
    let along = (end.centre - start.centre) / (end.centre - start.centre).length();
    let radius = 0.5 * (start.radius + end.radius);
    let tol = OFF * radius;
    // the branch: square to it, and through its axis
    let up = branch.normal - along * branch.normal.dot(along);
    let up = up / up.length();
    let origin = start.centre + along * (branch.centre - start.centre).dot(along);
    if off_axis(branch.centre, origin, up) > tol {
        return None;
    }
    // the cut face: one plane, through both axes
    let half = match cut.first() {
        None => None,
        Some(&(_, n)) => {
            let flat = cut
                .iter()
                .all(|&(p, m)| m.dot(n) > PARALLEL && (p - origin).dot(n).abs() <= tol);
            if !flat || n.dot(along).abs() > SQUARE || n.dot(up).abs() > SQUARE {
                return None;
            }
            // its normal looks out of the half that is there
            let side = along.cross(up);
            Some(side * -side.dot(n).signum())
        }
    };
    let t = Tee {
        origin,
        along,
        up,
        half,
        main_radius: radius,
        branch_radius: branch.radius,
        upstream: (origin - start.centre).length(),
        downstream: (end.centre - origin).length(),
        branch: (branch.centre - origin).dot(up),
        cells_around: opts.cells_around,
        first_height: opts.first_height,
        max_growth: opts.max_growth,
        core_fraction: opts.core_fraction,
    };
    // every wall point on one of the two pipes, or in the fillet between
    // them: the main pipe, or outside it on the branch side
    let on = |p: Vec3| {
        let main = off_axis(p, origin, along) - radius;
        let side = off_axis(p, origin, up) - t.branch_radius;
        let fillet = FILLET * t.branch_radius;
        main.abs() <= tol
            || ((p - origin).dot(up) > 0.0
                && main > 0.0
                && (side.abs() <= tol || (side > 0.0 && side <= fillet && main <= fillet)))
    };
    (wall.iter().all(|&v| on(points[v])) && t.branch > radius)
        .then_some((t, [start.patch, end.patch, branch.patch]))
}

/// The proposal of a part that is a round T; `None` when it is none, or
/// when the template does not take it or its trial grid does not pass the
/// gate (the region route then says what it can block).
#[allow(clippy::too_many_arguments)]
pub(super) fn propose_tee(
    surface: &mesh_geometry::ClosedSurface,
    sha: &str,
    roles: &[Role],
    map: &Value,
    opts: &ProposeOptions,
    choice: &BTreeMap<usize, String>,
    start: Instant,
) -> Result<Option<Proposed>, EngineError> {
    let facets = surface.facets().len();
    let pmap = patch_map(map, facets, sha)?;
    let Some((t, ends)) = read(surface, roles, &pmap, opts) else {
        return Ok(None);
    };
    let Ok(made) = tee::tee(&t) else {
        return Ok(None);
    };
    if let Some((&id, name)) = choice.iter().find(|&(&id, n)| id != 0 || n != tee::LAYOUT) {
        return Err(bad(
            ErrorCode::InvalidArguments,
            format!(
                "the layout {name} of region {id} was chosen, and the proposal of this part (one round T) has region 0 alone, with the layout {}",
                tee::LAYOUT
            ),
        ));
    }
    let t2 = Instant::now();
    let volume = surface.volume();
    let patches = Patches::of(surface, roles, &pmap);
    let mut file = TopologyFile::from_topology(&made.topology, None);
    // the corners at the wall onto the wall as the grid reads it; those of
    // an end or of the cut face stay in its plane
    let smooth = attach::smooth_triangles(
        patches.wall_vertices.clone(),
        patches.wall_triangles.clone(),
        attach::SHARP_DEG,
    );
    let walls: Vec<[usize; 4]> = made
        .topology
        .patches
        .iter()
        .filter(|p| p.name == tee::WALL)
        .flat_map(|p| p.faces.iter().copied())
        .collect();
    let mut planes: BTreeMap<usize, Vec<(Vec3, Vec3)>> = BTreeMap::new();
    for (name, point, normal) in [
        (tee::UPSTREAM, t.origin - t.along * t.upstream, t.along),
        (tee::DOWNSTREAM, t.origin + t.along * t.downstream, t.along),
        (tee::BRANCH, t.origin + t.up * t.branch, t.up),
        (tee::SYMMETRY, t.origin, t.along.cross(t.up)),
    ] {
        for p in made.topology.patches.iter().filter(|p| p.name == name) {
            for v in p.faces.iter().flatten().collect::<BTreeSet<_>>() {
                planes.entry(*v).or_default().push((point, normal));
            }
        }
    }
    for v in walls.iter().flatten().collect::<BTreeSet<_>>() {
        let [x, y, z] = file.vertices[*v];
        let mut p = Vec3::new(x, y, z);
        for _ in 0..4 {
            if let Some((q, _)) = smooth.closest(p) {
                p = q;
            }
            for (point, normal) in planes.get(v).into_iter().flatten() {
                p = p - *normal * (p - *point).dot(*normal);
            }
        }
        file.vertices[*v] = [p.x, p.y, p.z];
    }
    // the patches by the map's: the ends as read, the wall and the cut
    // face by the nearest patch of their role
    let mut by_patch: Vec<(usize, Vec<[usize; 4]>)> = Vec::new();
    for p in &made.topology.patches {
        for &face in &p.faces {
            let near = |want: Role| {
                patches
                    .nearest(centre(&file, &face), |role| role == want)
                    .ok_or_else(|| {
                        bad(
                            ErrorCode::InvalidPatchMap,
                            format!("the map has no facets for {}", p.name),
                        )
                    })
            };
            let id = match p.name.as_str() {
                tee::UPSTREAM => ends[0],
                tee::DOWNSTREAM => ends[1],
                tee::BRANCH => ends[2],
                tee::SYMMETRY => near(Role::Symmetry)?,
                _ => near(Role::Wall)?,
            };
            match by_patch.iter_mut().find(|(q, _)| *q == id) {
                Some((_, faces)) => faces.push(face),
                None => by_patch.push((id, vec![face])),
            }
        }
    }
    file.patches = by_patch
        .into_iter()
        .map(|(id, faces)| PatchFile {
            name: pmap.patches[id].name.clone(),
            role: Some(pmap.patches[id].role),
            periodic: None,
            faces,
        })
        .collect();
    file.surfaces = vec![SurfaceFile {
        name: WALL_SURFACE.into(),
        shape: SurfaceShape::Stl {
            file: opts.surface_file.clone(),
            patch_map: Some(opts.patch_map_file.clone()),
            patches: patches.wall_names(),
        },
        faces: walls,
        edges: Default::default(),
    }];
    file.meshes = vec![(
        WALL_SURFACE.into(),
        patches.wall_vertices.clone(),
        patches.wall_triangles.clone(),
    )];
    let no_wall: Vec<String> = file
        .patches
        .iter()
        .filter(|p| p.role != Some(PatchRole::Wall))
        .map(|p| p.name.clone())
        .collect();
    let (numbers, verdict) = if opts.gate {
        gate_file(&file, &no_wall, volume, opts.first_height)
    } else {
        (json!({"verdict": "not_checked"}), "not_checked")
    };
    if verdict == "next_route" {
        return Ok(None);
    }
    let propose_seconds = t2.elapsed().as_secs_f64();
    let r6z = |v: Vec3| [v.x, v.y, v.z].map(|x| r6(x) + 0.0);
    let mut tried = numbers.clone();
    tried["layout"] = json!(tee::LAYOUT);
    let entry = json!({
        "region": 0,
        "kind": KIND,
        "volume": r6(volume),
        "volume_share": 1.0,
        "route": "tee_blocks",
        "layout": tee::LAYOUT,
        "alternatives": [tee::LAYOUT],
        "tried": [tried],
        "cell_size": r6(made.cell_size),
        "cells": {"core_to_wall": made.radial_cells},
        "blocks": {"first": 0, "count": file.blocks.len()},
        "blocked_volume": r6(volume),
        "blocked_share": 1.0,
        "gate": numbers,
    });
    let mut verdicts: BTreeMap<&'static str, usize> = BTreeMap::new();
    *verdicts.entry(verdict).or_default() += 1;
    let mut whole = Some(file);
    let topology_json = finish_topology(
        whole.as_mut(),
        sha,
        vec![json!({"region": 0, "layout": tee::LAYOUT})],
        true,
        volume,
        &patches,
        opts,
    )?;
    let report = json!({
        "format": super::PROPOSAL_FORMAT,
        "format_version": super::PROPOSAL_FORMAT_VERSION,
        "algorithm": super::PROPOSAL_ALGORITHM,
        "source_sha256": sha,
        "facets": facets,
        "volume": r6(volume),
        "closed_loop": Value::Null,
        "tee": {
            "origin": r6z(t.origin),
            "main_direction": r6z(t.along),
            "branch_direction": r6z(t.up),
            "main_radius": r6(t.main_radius),
            "branch_radius": r6(t.branch_radius),
            "half_model": t.half.is_some(),
        },
        "settings": {
            "cells_around": opts.cells_around,
            "first_height": opts.first_height,
            "max_growth": opts.max_growth,
            "core_fraction": opts.core_fraction,
            "gate": opts.gate,
            "scaffold_size": Value::Null,
        },
        "regions": [entry],
        "blocked": {"regions": 1, "of_regions": 1, "volume_share": 1.0},
        "complete": true,
        "gate": gate_counts(&verdicts, 0),
        "topology": topology_json,
        "seconds": {
            "scaffold": 0.0,
            "fields": 0.0,
            "classify": 0.0,
            "propose": r6(propose_seconds),
            "total": r6(start.elapsed().as_secs_f64()),
        },
    });
    let view = PlanView {
        points: surface.vertices().to_vec(),
        triangles: surface
            .facets()
            .iter()
            .map(|f| f.triangle.vertices)
            .collect(),
        region: vec![0; facets],
    };
    Ok(Some(Proposed {
        report,
        topology: whole,
        patch_map: pmap,
        view,
        reached: vec![true; facets],
    }))
}
