//! The route of a blade passage (BS-24, BS-26): one passage of a vaned
//! wheel, between a hub and a shroud, an inlet and an outlet, and two cut
//! faces that are a turned periodic pair of the patch map, with a vane
//! from the hub to the shroud. It is blocked as a stack from hub to
//! shroud ([`passage::stack`]); its two cut faces keep their pair.
//!
//! **Reading the part.** The pair of the map gives the axis, the pitch
//! and the first cut face, the one its turn carries onto the other; its
//! facets go to the stack, which reads the cut line of every station
//! from them (a plane through the axis or a curved face that follows a
//! swept-back vane). The
//! edges of the first cut face that it shares with walls make two chains
//! from the inlet to the outlet: the meridional curves of hub and shroud.
//! The vane is the wall that stays clear of the cut faces: the walls are
//! split into pieces at their sharp edges, and every piece that touches
//! neither cut face is the vane. The block vertices on the walls are then
//! moved onto the wall as the grid reads it, and the points of the edges
//! between them with them.
//!
//! **Cells.** The cell size comes from `cells_around`; a wall spacing
//! (`first_height`, `max_growth`) goes to the stack, which lays wall
//! layers on the vane, the hub and the shroud. The region's `cells` name
//! the counts along the span, round the vane, across the ring and from
//! cut face to cut face, and its gate the wall spacing the trial grid
//! reached.
//!
//! Limits: a vane that runs into the hub or the shroud without a sharp
//! edge (a fillet) is not told apart from them; a part with no such wall is
//! no blade passage and keeps the region route.

use std::collections::{BTreeMap, HashMap};
use std::time::Instant;

use mesh_algorithms::block::attach;
use mesh_algorithms::block::passage::{self, P2, Passage, StackOptions};
use mesh_algorithms::fields::Role;
use mesh_core::geometry::Vec3;
use mesh_io::handoff::{Motion, PatchRole};
use serde_json::{Value, json};

use super::{
    Patches, ProposeOptions, Proposed, WALL_SURFACE, bad, centre, finish_topology, gate_counts,
    gate_file, patch_map, r6,
};
use crate::block::{self, PatchFile, SurfaceFile, SurfaceShape, TopologyFile};
use crate::fill::PlanView;
use crate::patches::PatchMap;
use crate::{EngineError, ErrorCode};

/// The kind of the region in the report.
pub(super) const KIND: &str = "blade_passage";

/// What the passage route made of a part.
pub(super) enum Bladed {
    /// Blocked whole.
    Blocked(Box<Proposed>),
    /// A part with a turned pair, an inlet, an outlet and a vane that was
    /// not blocked: why, for the report of the route taken instead.
    Not(Value),
    /// No blade passage.
    None,
}

/// A passage as read from the part.
struct Read {
    /// The map's patches of the first and the second cut face.
    first: usize,
    second: usize,
    origin: Vec3,
    axis: Vec3,
    start: Vec3,
    pitch: f64,
    hub: Vec<P2>,
    shroud: Vec<P2>,
    vane_points: Vec<Vec3>,
    vane_triangles: Vec<[usize; 3]>,
    /// The first cut face's facets.
    cut_points: Vec<Vec3>,
    cut_triangles: Vec<[usize; 3]>,
}

fn v3(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn normal(points: &[Vec3], t: [usize; 3]) -> Vec3 {
    let [a, b, c] = t.map(|v| points[v]);
    let n = (b - a).cross(c - a);
    let l = n.length();
    if l > 0.0 { n / l } else { n }
}

/// The passage of a part, when it is one: `Ok(None)` when the map has no
/// turned pair or the walls no vane, an error (in words) when it has both
/// and is still no passage the stack can read.
fn read(
    surface: &mesh_geometry::ClosedSurface,
    roles: &[Role],
    map: &PatchMap,
) -> Result<Option<Read>, String> {
    // the turned pair: the first side is the one whose turn, read the way
    // that makes the angle positive, carries it onto its partner
    let pair = map.patches.iter().enumerate().find_map(|(a, p)| {
        let pairing = p.periodic.as_ref()?;
        let b = map.patches.iter().position(|q| q.name == pairing.partner)?;
        match pairing.motion {
            Motion::Rotation {
                point,
                axis,
                angle_deg,
            } if angle_deg > 0.0 => Some((a, b, v3(point), v3(axis), angle_deg)),
            _ => None,
        }
    });
    let Some((first, second, origin, axis, degrees)) = pair else {
        return Ok(None);
    };
    let axis = axis / axis.length();
    let pitch = degrees.to_radians();
    let points = surface.vertices();
    let tris: Vec<[usize; 3]> = surface
        .facets()
        .iter()
        .map(|f| f.triangle.vertices)
        .collect();
    let off = |p: Vec3| {
        let d = p - origin;
        d - axis * d.dot(axis)
    };
    // the edges and the facets on either side
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut sides: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (f, t) in tris.iter().enumerate() {
        for i in 0..3 {
            sides.entry(key(t[i], t[(i + 1) % 3])).or_default().push(f);
        }
    }
    let other = |e: (usize, usize), f: usize| -> Option<usize> {
        sides.get(&e)?.iter().copied().find(|&g| g != f)
    };
    // the vane: the pieces of wall, split at sharp edges, that touch
    // neither cut face
    let sharp = mesh_algorithms::block::attach::SHARP_DEG.to_radians().cos();
    let wall = |f: usize| roles[f] == Role::Wall;
    let mut piece = vec![usize::MAX; tris.len()];
    let mut touches_cut: Vec<bool> = Vec::new();
    for seed in 0..tris.len() {
        if !wall(seed) || piece[seed] != usize::MAX {
            continue;
        }
        let id = touches_cut.len();
        touches_cut.push(false);
        piece[seed] = id;
        let mut stack = vec![seed];
        while let Some(f) = stack.pop() {
            let t = tris[f];
            for i in 0..3 {
                let Some(g) = other(key(t[i], t[(i + 1) % 3]), f) else {
                    continue;
                };
                if roles[g] == Role::Symmetry {
                    touches_cut[id] = true;
                }
                if wall(g)
                    && piece[g] == usize::MAX
                    && normal(points, t).dot(normal(points, tris[g])) >= sharp
                {
                    piece[g] = id;
                    stack.push(g);
                }
            }
        }
    }
    let mut index: HashMap<usize, usize> = HashMap::new();
    let mut vane_points = Vec::new();
    let mut vane_triangles = Vec::new();
    for (f, t) in tris.iter().enumerate() {
        if wall(f) && !touches_cut[piece[f]] {
            vane_triangles.push(t.map(|v| {
                *index.entry(v).or_insert_with(|| {
                    vane_points.push(points[v]);
                    vane_points.len() - 1
                })
            }));
        }
    }
    if vane_triangles.is_empty() {
        return Ok(None);
    }
    // the first cut face: its direction from the axis, and its edges with
    // the walls, the inlet and the outlet
    let on_first = |f: usize| map.facet_patch[f] == first;
    let (mut sum, mut area) = (Vec3::ZERO, 0.0);
    let mut chain_edges: Vec<(usize, usize)> = Vec::new();
    let mut at_inlet: std::collections::HashSet<usize> = Default::default();
    let mut cut_index: HashMap<usize, usize> = HashMap::new();
    let mut cut_points = Vec::new();
    let mut cut_triangles = Vec::new();
    for (f, t) in tris.iter().enumerate() {
        if !on_first(f) {
            continue;
        }
        cut_triangles.push(t.map(|v| {
            *cut_index.entry(v).or_insert_with(|| {
                cut_points.push(points[v]);
                cut_points.len() - 1
            })
        }));
        let [a, b, c] = t.map(|v| points[v]);
        let w = 0.5 * (b - a).cross(c - a).length();
        sum = sum + (a + b + c) * (w / 3.0);
        area += w;
        for i in 0..3 {
            let e = key(t[i], t[(i + 1) % 3]);
            let Some(g) = other(e, f) else { continue };
            if on_first(g) {
                continue;
            }
            match roles[g] {
                Role::Wall => chain_edges.push(e),
                Role::Inlet => {
                    at_inlet.insert(e.0);
                    at_inlet.insert(e.1);
                }
                Role::Outlet => {}
                _ => {
                    return Err(format!(
                        "its cut face {} meets {} at an edge: the cut faces of a blade passage meet only the hub, the shroud, the inlet and the outlet",
                        map.patches[first].name, map.patches[map.facet_patch[g]].name
                    ));
                }
            }
        }
    }
    let start = off(sum / area.max(f64::MIN_POSITIVE));
    if area <= 0.0 || start.length() <= 0.0 {
        return Err(format!(
            "its cut face {} lies on the axis of its turn",
            map.patches[first].name
        ));
    }
    let start = start / start.length();
    // the chains of wall edges, each from its end at the inlet
    let mut next: HashMap<usize, Vec<usize>> = HashMap::new();
    for &(a, b) in &chain_edges {
        next.entry(a).or_default().push(b);
        next.entry(b).or_default().push(a);
    }
    if next.values().any(|n| n.len() > 2) {
        return Err(format!(
            "the walls along its cut face {} branch: a blade passage has one hub and one shroud there",
            map.patches[first].name
        ));
    }
    let mut ends: Vec<usize> = next
        .iter()
        .filter(|(v, n)| n.len() == 1 && at_inlet.contains(*v))
        .map(|(v, _)| *v)
        .collect();
    ends.sort_unstable();
    let mut chains: Vec<Vec<P2>> = Vec::new();
    for &s in &ends {
        let (mut prev, mut at) = (usize::MAX, s);
        let mut line = Vec::new();
        loop {
            let p = points[at] - origin;
            line.push([p.dot(axis), off(points[at]).length()]);
            match next[&at].iter().copied().find(|&n| n != prev) {
                Some(n) => (prev, at) = (at, n),
                None => break,
            }
            if line.len() > next.len() {
                break;
            }
        }
        chains.push(line);
    }
    let walked: usize = chains.iter().map(Vec::len).sum();
    if chains.len() != 2 || walked != next.len() {
        return Err(format!(
            "the walls along its cut face {} make {} lines from the inlet to the outlet, and a blade passage has two: the hub and the shroud",
            map.patches[first].name,
            chains.len()
        ));
    }
    // the stack reads the two alike: either may be the hub
    let shroud = chains.pop().unwrap_or_default();
    let hub = chains.pop().unwrap_or_default();
    Ok(Some(Read {
        first,
        second,
        origin,
        axis,
        start,
        pitch,
        hub,
        shroud,
        vane_points,
        vane_triangles,
        cut_points,
        cut_triangles,
    }))
}

/// The proposal of a part that is a blade passage: one region, blocked as
/// a stack from hub to shroud, its cut faces a pair whose grids match.
#[allow(clippy::too_many_arguments)]
pub(super) fn propose_passage(
    surface: &mesh_geometry::ClosedSurface,
    sha: &str,
    roles: &[Role],
    map: &Value,
    opts: &ProposeOptions,
    choice: &BTreeMap<usize, String>,
    start: Instant,
) -> Result<Bladed, EngineError> {
    let facets = surface.facets().len();
    let pmap = patch_map(map, facets, sha)?;
    let r = match read(surface, roles, &pmap) {
        Ok(Some(r)) => r,
        Ok(None) => return Ok(Bladed::None),
        Err(why) => {
            return Ok(Bladed::Not(json!({
                "route": "not_blocked",
                "reason": format!("the part has a turned pair of cut faces, an inlet, an outlet and a vane, and is no blade passage the stack reads: {why}"),
            })));
        }
    };
    if let Some((&id, name)) = choice.iter().next() {
        if id != 0 {
            return Err(bad(
                ErrorCode::InvalidArguments,
                format!(
                    "the layout of region {id} was chosen, and the proposal of this part (one blade passage) has region 0 alone"
                ),
            ));
        }
        if passage::Kind::named(name).is_none() {
            return Err(bad(
                ErrorCode::InvalidArguments,
                format!(
                    "region 0 has no layout {name}; its layouts are {}",
                    passage::Kind::ALL.map(|k| k.name()).join(", ")
                ),
            ));
        }
    }
    let chosen = choice.get(&0).and_then(|name| passage::Kind::named(name));
    let mut result = stacked(surface, sha, roles, &pmap, &r, opts, chosen, start)?;
    // A layout the engineer chose and that did not pass the gate: said
    // so, with the gate's numbers. (Handed on as "not a blade passage",
    // the part would be refused for a layout chosen for a region it does
    // not have.)
    if let (Some(kind), Bladed::Not(why)) = (chosen, &result)
        && why.get("gate").is_some()
    {
        let gate = &why["gate"];
        let numbers = match (gate.get("failed"), gate.get("min_scaled_jacobian")) {
            (Some(check), _) => format!("{} failed", check.as_str().unwrap_or("a check")),
            (None, Some(least)) => format!("its least scaled Jacobian is {least}"),
            _ => "it has folded cells".to_string(),
        };
        return Err(bad(
            ErrorCode::InvalidArguments,
            format!(
                "region 0 does not pass the gate with the layout {}: {numbers}; leave the choice out and the passage gets the layout that fits it",
                kind.name()
            ),
        ));
    }
    // A swept layout that the stack took by itself and that did not pass
    // the gate: the next plainer one the passage can have instead, down
    // to the ring and ten H blocks, which every passage had before. (No
    // test part does this.)
    while chosen.is_none() {
        let Bladed::Not(why) = &result else { break };
        let alternatives: Vec<&str> = why["alternatives"]
            .as_array()
            .map(|a| a.iter().filter_map(Value::as_str).collect())
            .unwrap_or_default();
        let plainer = alternatives
            .iter()
            .position(|name| why["layout"] == *name)
            .filter(|&at| at > 0)
            .and_then(|at| passage::Kind::named(alternatives[at - 1]));
        let Some(kind) = plainer else { break };
        result = stacked(surface, sha, roles, &pmap, &r, opts, Some(kind), start)?;
    }
    Ok(result)
}

/// The passage stacked with the layout `chosen` (None: the stack's own),
/// gated and reported.
#[allow(clippy::too_many_arguments)]
fn stacked(
    surface: &mesh_geometry::ClosedSurface,
    sha: &str,
    roles: &[Role],
    pmap: &PatchMap,
    r: &Read,
    opts: &ProposeOptions,
    chosen: Option<passage::Kind>,
    start: Instant,
) -> Result<Bladed, EngineError> {
    let facets = surface.facets().len();
    let t2 = Instant::now();
    let volume = surface.volume();
    let passage = Passage {
        origin: r.origin,
        axis: r.axis,
        start: r.start,
        pitch: r.pitch,
        hub: &r.hub,
        shroud: &r.shroud,
        vane_points: &r.vane_points,
        vane_triangles: &r.vane_triangles,
        cut_points: &r.cut_points,
        cut_triangles: &r.cut_triangles,
    };
    let options = |layout: Option<passage::Kind>| StackOptions {
        cells_around: opts.cells_around,
        max_growth: opts.max_growth,
        first_height: opts.first_height,
        layout,
        ..StackOptions::default()
    };
    let stacked = match passage::stack(&passage, &options(chosen)) {
        Ok(s) => s,
        // a layout the engineer chose and the passage cannot have, with
        // the one it gets by itself
        Err(why) if chosen.is_some_and(|k| k != passage::Kind::RingH) => {
            let own = passage::stack(&passage, &options(None))
                .map_or(passage::LAYOUT, |s| s.layout.name());
            return Err(bad(
                ErrorCode::InvalidArguments,
                format!(
                    "region 0 cannot have the layout {}: {why}; its layout is {own}",
                    chosen.map_or(passage::LAYOUT, |k| k.name())
                ),
            ));
        }
        Err(why) => {
            return Ok(Bladed::Not(json!({
                "route": "not_blocked",
                "reason": format!("the blade passage cannot be stacked from hub to shroud: {why}"),
            })));
        }
    };
    let layout = stacked.layout.name();
    let alternatives: Vec<&str> = stacked.alternatives.iter().map(|k| k.name()).collect();
    let patches = Patches::of(surface, roles, pmap);
    let mut file = TopologyFile::from_topology(&stacked.topology, None);
    // the stations of hub and shroud are surfaces of revolution through
    // the meridians, and the vane's sections lie on its flat facets: the
    // block vertices on the walls onto the wall as the grid reads it (its
    // facets, each curved by its normals)
    let smooth = attach::smooth_triangles(
        patches.wall_vertices.clone(),
        patches.wall_triangles.clone(),
        attach::SHARP_DEG,
    );
    let wall_faces = || {
        stacked
            .hub_faces
            .iter()
            .chain(&stacked.shroud_faces)
            .chain(&stacked.vane_faces)
    };
    let onto_wall = |p: &mut [f64; 3]| {
        if let Some((q, _)) = smooth.closest(v3(*p)) {
            *p = [q.x, q.y, q.z];
        }
    };
    let mut on_wall: Vec<usize> = wall_faces().flatten().copied().collect();
    on_wall.sort_unstable();
    on_wall.dedup();
    for v in on_wall {
        onto_wall(&mut file.vertices[v]);
    }
    // and the points of the edges of those faces with them: an edge whose
    // ends moved and whose points between stayed would leave its ends
    // toward the wall, and the short edges at a thin vane's nose are no
    // longer than a curved hub's facets are off its meridian
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let wall_edges: std::collections::HashSet<(usize, usize)> = wall_faces()
        .flat_map(|f| (0..4).map(move |i| key(f[i], f[(i + 1) % 4])))
        .collect();
    for e in &mut file.edges {
        if !wall_edges.contains(&key(e.vertices[0], e.vertices[1])) {
            continue;
        }
        if let block::CurveFile::Spline { through } = &mut e.curve {
            through.iter_mut().for_each(&onto_wall);
        }
    }
    // the patches of the stack by the map's: the walls, the inlet and the
    // outlet by the nearest patch of their role, the cut faces the pair
    let mut by_patch: Vec<(usize, Vec<[usize; 4]>)> = Vec::new();
    for p in &stacked.topology.patches {
        for &face in &p.faces {
            let fixed = match p.name.as_str() {
                passage::CUT_FIRST => Some(r.first),
                passage::CUT_SECOND => Some(r.second),
                _ => None,
            };
            let want = match p.name.as_str() {
                passage::INLET => Role::Inlet,
                passage::OUTLET => Role::Outlet,
                _ => Role::Wall,
            };
            let id = match fixed {
                Some(id) => id,
                None => patches
                    .nearest(centre(&file, &face), |role| role == want)
                    .ok_or_else(|| {
                        bad(
                            ErrorCode::InvalidPatchMap,
                            format!("the map has no facets of the role of {}", p.name),
                        )
                    })?,
            };
            match by_patch.iter_mut().find(|(q, _)| *q == id) {
                Some((_, faces)) => faces.push(face),
                None => by_patch.push((id, vec![face])),
            }
        }
    }
    file.patches = by_patch
        .into_iter()
        .map(|(id, faces)| {
            let def = &pmap.patches[id];
            PatchFile {
                name: def.name.clone(),
                role: Some(def.role),
                periodic: (def.role == PatchRole::Periodic)
                    .then(|| def.periodic.clone())
                    .flatten(),
                faces,
            }
        })
        .collect();
    if file.patches.iter().any(|p| p.periodic.is_some()) {
        file.format_version = block::TOPOLOGY_PAIR_VERSION.into();
    }
    file.surfaces = vec![SurfaceFile {
        name: WALL_SURFACE.into(),
        shape: SurfaceShape::Stl {
            file: opts.surface_file.clone(),
            patch_map: Some(opts.patch_map_file.clone()),
            patches: patches.wall_names(),
        },
        faces: stacked
            .hub_faces
            .iter()
            .chain(&stacked.shroud_faces)
            .chain(&stacked.vane_faces)
            .copied()
            .collect(),
        edges: Default::default(),
    }];
    file.meshes = vec![(
        WALL_SURFACE.into(),
        patches.wall_vertices.clone(),
        patches.wall_triangles.clone(),
    )];
    let ends: Vec<String> = file
        .patches
        .iter()
        .filter(|p| p.role != Some(PatchRole::Wall))
        .map(|p| p.name.clone())
        .collect();
    let (numbers, verdict) = if opts.gate {
        gate_file(&file, &ends, volume, opts.first_height)
    } else {
        (json!({"verdict": "not_checked"}), "not_checked")
    };
    if verdict == "next_route" {
        return Ok(Bladed::Not(json!({
            "route": "not_blocked",
            "layout": layout,
            "alternatives": alternatives,
            "gate": numbers,
            "reason": "the blade passage stacked from hub to shroud did not pass the gate (block.check, no folds, scaled Jacobian of at least 0.2)",
        })));
    }
    let propose_seconds = t2.elapsed().as_secs_f64();
    let mut tried = numbers.clone();
    tried["layout"] = json!(layout);
    let r6z = |x: f64| r6(x) + 0.0;
    let entry = json!({
        "region": 0,
        "kind": KIND,
        "volume": r6(volume),
        "volume_share": 1.0,
        "route": "stack_blocks",
        "layout": layout,
        "alternatives": alternatives,
        "tried": [tried],
        "stations": StackOptions::default().stations,
        "cell_size": r6(stacked.cell_size),
        "cells": {
            "span": stacked.span_cells,
            "around_vane": stacked.around_cells,
            "across_ring": stacked.ring_cells,
            "cut_to_cut": stacked.across_cells,
        },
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
        vec![json!({"region": 0, "layout": layout})],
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
        "passage": {
            "axis_point": [r6z(r.origin.x), r6z(r.origin.y), r6z(r.origin.z)],
            "axis_direction": [r6z(r.axis.x), r6z(r.axis.y), r6z(r.axis.z)],
            "pitch_deg": r6(r.pitch.to_degrees()),
            "cut_faces": [pmap.patches[r.first].name, pmap.patches[r.second].name],
            "vane_facets": r.vane_triangles.len(),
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
    Ok(Bladed::Blocked(Box::new(Proposed {
        report,
        topology: whole,
        patch_map: pmap.clone(),
        view,
        reached: vec![true; facets],
    })))
}
