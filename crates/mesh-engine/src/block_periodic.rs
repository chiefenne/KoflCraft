//! Periodic pairs of a block topology (BS-26, FC-13): two patches with the
//! role periodic, each naming the other with the motion that carries it
//! there (BC-04), whose grids match node for node under that motion.
//!
//! The pair is checked three times. On the topology, every block face of
//! the first patch, its corners carried by the motion, must be a block face
//! of the second ([`pairs`]). On the grid as the blocks make it, every node
//! of the second patch must lie at the image of one node of the first
//! ([`nodes`]): the counts of the edges and the edge laws carry the grid of
//! a face over, and the variational smoother moves each node of the second
//! side as its node of the first, turned by the motion (its twin), so the
//! cells on both sides weigh every move. After the smoother every node of
//! the second side is set to the image of its node of the first
//! ([`close`]), which takes up what the TFI left apart (faceted cut
//! faces) and the moves of the other smoothers, so that the two match to
//! round-off, and the hand-off checks that they do within FoehnCraft's
//! tolerance ([`check`]).

use std::collections::HashMap;

use mesh_algorithms::block::grid::BlockGrid;
use mesh_algorithms::block::quality3d::{self, BlockStats, GridQuality, Paired};
use mesh_core::geometry::Vec3;
use mesh_io::handoff::{HandoffMesh, Motion, PatchRole};
use serde_json::{Value, json};

use crate::block::TopologyFile;
use crate::{EngineError, ErrorCode};

/// How far, relative to the topology's size, the motion back of a pair's
/// second side may bring a corner of the first side from where it was: as
/// the patch map's pair check ([`crate::patches::PAIR_TOLERANCE`]).
pub const BACK_TOLERANCE: f64 = 1e-5;

/// How far apart a node of the second side and the image of its node of
/// the first side may lie in the written mesh, relative to the square
/// root of the area of the face it is on: FoehnCraft's node match.
pub const MATCH_TOLERANCE: f64 = 1e-6;

/// The share of the shortest edge of the first side within which a
/// corner (a node) of the second side is taken for the image of a corner
/// (a node) of the first, before the two sides are closed: far above the
/// little the smoother moves them apart, or the two cut planes of a
/// faceted part differ, far below the distance to the next one.
const NODE_SHARE: f64 = 0.25;

/// A periodic pair of a topology: patch `a` (the first of the two in the
/// file) and patch `b`, and the motion that carries `a` onto `b`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pair {
    pub a: usize,
    pub b: usize,
    pub motion: Motion,
}

/// A pair's grid nodes: each node of the second side's faces and the node
/// of the first side's faces it is the image of.
#[derive(Clone, Debug, PartialEq)]
pub struct PairNodes {
    pub pair: Pair,
    pub twin: HashMap<usize, usize>,
}

/// A topology whose pairs are wrong.
fn topology(message: String) -> EngineError {
    EngineError::new(ErrorCode::InvalidBlockTopology, message)
}

/// A grid whose pairs do not repeat.
fn invalid(message: String) -> EngineError {
    EngineError::new(ErrorCode::ValidationFailed, message)
}

fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// The periodic pairs of a topology, checked (BC-04): a patch has a
/// partner exactly when its role is periodic, the partner names it back
/// with the motion back, and every block face of the first side, its
/// corners carried by the motion, is a block face of the second.
pub fn pairs(file: &TopologyFile) -> Result<Vec<Pair>, EngineError> {
    let mut out = Vec::new();
    for (a, p) in file.patches.iter().enumerate() {
        let pairing = match (p.role, &p.periodic) {
            (Some(PatchRole::Periodic), Some(pairing)) => pairing,
            (Some(PatchRole::Periodic), None) => {
                return Err(topology(format!(
                    "patch {} has the role periodic but no partner: give it `periodic` with its partner and motion",
                    p.name
                )));
            }
            (_, Some(_)) => {
                return Err(topology(format!(
                    "patch {} has a periodic partner but not the role periodic",
                    p.name
                )));
            }
            (_, None) => continue,
        };
        if !pairing.motion.is_valid() {
            return Err(topology(format!(
                "patch {}: the periodic motion needs finite numbers and a rotation an axis",
                p.name
            )));
        }
        let Some(b) = file.patches.iter().position(|q| q.name == pairing.partner) else {
            return Err(topology(format!(
                "patch {} names the periodic partner {}, which the topology does not have",
                p.name, pairing.partner
            )));
        };
        if b == a {
            return Err(topology(format!(
                "patch {} cannot be its own periodic partner",
                p.name
            )));
        }
        let back = match &file.patches[b].periodic {
            Some(q) if q.partner == p.name && file.patches[b].role == Some(PatchRole::Periodic) => {
                q.motion
            }
            _ => {
                return Err(topology(format!(
                    "patch {} names {} as its periodic partner, but {} is not periodic with it",
                    p.name, pairing.partner, pairing.partner
                )));
            }
        };
        if b < a {
            continue;
        }
        let pair = Pair {
            a,
            b,
            motion: pairing.motion,
        };
        faces_match(file, &pair, back)?;
        out.push(pair);
    }
    Ok(out)
}

/// The size of a topology: the largest extent of its vertices.
fn size(file: &TopologyFile) -> f64 {
    let inf = f64::INFINITY;
    let (mut lo, mut hi) = (Vec3::new(inf, inf, inf), Vec3::new(-inf, -inf, -inf));
    for &v in &file.vertices {
        let p = v3(v);
        lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    (hi - lo).max_abs_component()
}

/// Every block face of the pair's first side, carried by the motion, is a
/// block face of the second, one for one, and the second side's motion
/// brings the corners back.
fn faces_match(file: &TopologyFile, pair: &Pair, back: Motion) -> Result<(), EngineError> {
    let (pa, pb) = (&file.patches[pair.a], &file.patches[pair.b]);
    let at = |v: usize| file.vertices.get(v).copied().map(v3);
    let back_tol = BACK_TOLERANCE * size(file);
    // a share of the shortest block edge of the first side: the corners
    // of the two sides of a faceted part lie on different facets
    let tol = NODE_SHARE
        * pa.faces
            .iter()
            .flat_map(|f| (0..4).map(move |i| (f[i], f[(i + 1) % 4])))
            .filter_map(|(u, v)| Some((at(u)? - at(v)?).length()))
            .fold(f64::INFINITY, f64::min);
    if !(tol > 0.0 && tol.is_finite()) {
        return Err(topology(format!(
            "patch {} of a periodic pair has a block edge of no length",
            pa.name
        )));
    }
    if pa.faces.len() != pb.faces.len() {
        return Err(topology(format!(
            "the periodic pair {} and {} has {} and {} block faces: the two sides must be alike",
            pa.name,
            pb.name,
            pa.faces.len(),
            pb.faces.len()
        )));
    }
    for face in &pa.faces {
        let mut corners = Vec::with_capacity(4);
        for &v in face {
            let x = at(v).ok_or_else(|| {
                topology(format!(
                    "patch {} names the vertex {v}, which the topology does not have",
                    pa.name
                ))
            })?;
            if (back.apply(pair.motion.apply(x)) - x).length() > back_tol {
                return Err(topology(format!(
                    "the motion of patch {} back from {} does not bring its corners back",
                    pb.name, pa.name
                )));
            }
            corners.push(pair.motion.apply(x));
        }
        // one face at most: the corners of another lie a block edge away
        let found = pb.faces.iter().any(|other| {
            corners.iter().all(|c| {
                other
                    .iter()
                    .any(|&w| at(w).is_some_and(|y| (y - *c).length() <= tol))
            })
        });
        if !found {
            return Err(topology(format!(
                "the block face {face:?} of patch {} carried by its periodic motion is no block face of {}: the two sides of a pair must repeat block for block",
                pa.name, pb.name
            )));
        }
    }
    Ok(())
}

/// The nodes of the boundary quads of a patch.
fn patch_nodes(grid: &BlockGrid, patch: usize) -> Vec<usize> {
    let mut nodes: Vec<usize> = grid
        .boundary
        .iter()
        .filter(|(_, p, _)| *p == patch)
        .flat_map(|(q, _, _)| *q)
        .collect();
    nodes.sort_unstable();
    nodes.dedup();
    nodes
}

/// The node pairs of every periodic pair of the topology, on the grid as
/// the blocks made it: each node of the second side is the node nearest
/// the image of a node of the first, within a quarter of the shortest grid
/// edge of the first side, one for one.
pub fn nodes(file: &TopologyFile, grid: &BlockGrid) -> Result<Vec<PairNodes>, EngineError> {
    let x = &grid.points;
    let mut out = Vec::new();
    for pair in pairs(file)? {
        let (na, nb) = (&file.patches[pair.a].name, &file.patches[pair.b].name);
        let (on_a, on_b) = (patch_nodes(grid, pair.a), patch_nodes(grid, pair.b));
        if on_a.len() != on_b.len() {
            return Err(invalid(format!(
                "the grids of the periodic pair {na} and {nb} differ: {} and {} nodes; give the edges of the two sides the same cell counts",
                on_a.len(),
                on_b.len()
            )));
        }
        let shortest = grid
            .boundary
            .iter()
            .filter(|(_, p, _)| *p == pair.a)
            .flat_map(|(q, _, _)| (0..4).map(move |i| (q[i], q[(i + 1) % 4])))
            .map(|(u, v)| (x[u] - x[v]).length())
            .fold(f64::INFINITY, f64::min);
        let tol = NODE_SHARE * shortest;
        if !(tol > 0.0 && tol.is_finite()) {
            return Err(invalid(format!(
                "patch {na} of a periodic pair has a grid edge of no length"
            )));
        }
        let cell = |p: Vec3| [p.x, p.y, p.z].map(|c| (c / tol).floor() as i64);
        let mut images: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
        for &a in &on_a {
            images
                .entry(cell(pair.motion.apply(x[a])))
                .or_default()
                .push(a);
        }
        let mut twin = HashMap::with_capacity(on_b.len());
        let mut used = HashMap::with_capacity(on_a.len());
        for &b in &on_b {
            let [i, j, k] = cell(x[b]);
            let mut best: Option<(f64, usize)> = None;
            for di in -1..=1 {
                for dj in -1..=1 {
                    for dk in -1..=1 {
                        for &a in images.get(&[i + di, j + dj, k + dk]).into_iter().flatten() {
                            let d = (pair.motion.apply(x[a]) - x[b]).length();
                            if d <= tol && best.is_none_or(|(e, _)| d < e) {
                                best = Some((d, a));
                            }
                        }
                    }
                }
            }
            let Some((_, a)) = best else {
                return Err(invalid(format!(
                    "the grids of the periodic pair {na} and {nb} do not repeat: no node of {na} turns onto the node {b} of {nb} at {:?}",
                    [x[b].x, x[b].y, x[b].z]
                )));
            };
            if let Some(other) = used.insert(a, b) {
                return Err(invalid(format!(
                    "the grids of the periodic pair {na} and {nb} do not repeat: the node {a} of {na} turns onto the nodes {other} and {b} of {nb}"
                )));
            }
            twin.insert(b, a);
        }
        out.push(PairNodes { pair, twin });
    }
    Ok(out)
}

/// Where a point on both sides of a pair goes: onto the line a turn
/// leaves where it is (the axis), the nearest point there.
fn onto_fixed(motion: &Motion, p: Vec3) -> Vec3 {
    match *motion {
        Motion::Rotation { point, axis, .. } => {
            let (o, k) = (v3(point), v3(axis));
            let k = k / k.length();
            o + k * (p - o).dot(k)
        }
        Motion::Translation(_) => p,
    }
}

/// Set every node of each pair's second side to the image of its node of
/// the first side, a node on both sides onto the axis of the turn first;
/// the largest move of each pair.
pub fn close(grid: &mut BlockGrid, pairs: &[PairNodes]) -> Vec<f64> {
    pairs
        .iter()
        .map(|p| {
            let mut largest = 0.0f64;
            let mut place = |grid: &mut BlockGrid, b: usize, to: Vec3| {
                largest = largest.max((to - grid.points[b]).length());
                grid.points[b] = to;
            };
            for (&b, _) in p.twin.iter().filter(|(b, a)| b == a) {
                let to = onto_fixed(&p.pair.motion, grid.points[b]);
                place(grid, b, to);
            }
            for (&b, &a) in p.twin.iter().filter(|(b, a)| b != a) {
                let to = p.pair.motion.apply(grid.points[a]);
                place(grid, b, to);
            }
            largest
        })
        .collect()
}

/// A ring's area vector (Newell) and the mean of its nodes.
fn ring(points: &[Vec3], nodes: &[usize]) -> (Vec3, Vec3) {
    let n = nodes.len();
    let mut area = Vec3::ZERO;
    let mut mean = Vec3::ZERO;
    for i in 0..n {
        let (p, q) = (points[nodes[i]], points[nodes[(i + 1) % n]]);
        area = area + p.cross(q) * 0.5;
        mean = mean + p;
    }
    (area, mean / n.max(1) as f64)
}

/// The index of a topology patch in the hand-off mesh.
fn handoff_patch(mesh: &HandoffMesh, name: &str) -> Option<usize> {
    mesh.patches
        .iter()
        .position(|p| p.source_name.as_deref().unwrap_or(&p.name) == name)
}

/// The pairs of the written mesh, as FoehnCraft pairs them (FC-13): every
/// face of the first side, carried by the motion, is a face of the second,
/// node for node within [`MATCH_TOLERANCE`] of the face's size, with the
/// area vector turned against it; the report of each pair. Refused when
/// one is not.
pub fn check(
    file: &TopologyFile,
    mesh: &HandoffMesh,
    pairs: &[Pair],
) -> Result<Value, EngineError> {
    let x = &mesh.points;
    let mut out = Vec::new();
    for pair in pairs {
        let (na, nb) = (&file.patches[pair.a].name, &file.patches[pair.b].name);
        let (Some(ia), Some(ib)) = (handoff_patch(mesh, na), handoff_patch(mesh, nb)) else {
            return Err(invalid(format!(
                "the periodic pair {na} and {nb} is not in the written mesh"
            )));
        };
        let (fa, fb) = (mesh.patch_faces(ia), mesh.patch_faces(ib));
        if fa.len() != fb.len() || fa.is_empty() {
            return Err(invalid(format!(
                "the periodic pair {na} and {nb} has {} and {} faces in the written mesh: the two sides must carry the same faces",
                fa.len(),
                fb.len()
            )));
        }
        let rings_b: Vec<(Vec3, Vec3)> = fb.clone().map(|f| ring(x, mesh.face(f))).collect();
        let h = rings_b
            .iter()
            .map(|(s, _)| s.length().sqrt())
            .fold(f64::INFINITY, f64::min);
        if !(h > 0.0 && h.is_finite()) {
            return Err(invalid(format!(
                "patch {nb} of a periodic pair has a face of no area"
            )));
        }
        let key = |p: Vec3| [p.x, p.y, p.z].map(|c| (c / h).floor() as i64);
        let mut near: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
        for (j, (_, c)) in rings_b.iter().enumerate() {
            near.entry(key(*c)).or_default().push(j);
        }
        let (mut worst, mut worst_area) = (0.0f64, 0.0f64);
        for f in fa.clone() {
            let nodes = mesh.face(f);
            let (s, c) = ring(x, nodes);
            let size = s.length().sqrt();
            let images: Vec<Vec3> = nodes.iter().map(|&v| pair.motion.apply(x[v])).collect();
            let to = pair.motion.apply(c);
            let [i, j, k] = key(to);
            // the face of the second side whose nodes are the images, and
            // how far the furthest of them is
            let mut best: Option<(f64, usize)> = None;
            for di in -1..=1 {
                for dj in -1..=1 {
                    for dk in -1..=1 {
                        for &m in near.get(&[i + di, j + dj, k + dk]).into_iter().flatten() {
                            let other = mesh.face(fb.start + m);
                            if other.len() != nodes.len() {
                                continue;
                            }
                            let gap = images
                                .iter()
                                .map(|p| {
                                    other
                                        .iter()
                                        .map(|&w| (x[w] - *p).length())
                                        .fold(f64::INFINITY, f64::min)
                                })
                                .fold(0.0f64, f64::max);
                            if best.is_none_or(|(e, _)| gap < e) {
                                best = Some((gap, m));
                            }
                        }
                    }
                }
            }
            let Some((gap, m)) = best.filter(|(e, _)| *e <= MATCH_TOLERANCE * size) else {
                return Err(invalid(format!(
                    "the periodic pair {na} and {nb} does not match node for node: the face {f} of {na} carried by the motion is no face of {nb} within {MATCH_TOLERANCE:e} of its size"
                )));
            };
            let turned = pair.motion.turn(s);
            let area_gap = (turned + rings_b[m].0).length() / s.length();
            if area_gap.is_nan() || area_gap > MATCH_TOLERANCE {
                return Err(invalid(format!(
                    "the periodic pair {na} and {nb}: the face {f} of {na} and its partner face differ in area or do not face each other"
                )));
            }
            worst = worst.max(gap / size);
            worst_area = worst_area.max(area_gap);
        }
        out.push(json!({
            "patches": [na, nb],
            "motion": pair.motion,
            "faces": fa.len(),
            "max_node_gap": worst,
            "max_area_gap": worst_area,
        }));
    }
    Ok(Value::Array(out))
}

/// The finite-volume quality of a grid with the faces of its periodic
/// pairs measured as the inner faces they are.
pub fn quality(grid: &BlockGrid, pairs: &[PairNodes]) -> (GridQuality, Vec<BlockStats>) {
    let backs: Vec<Motion> = pairs.iter().map(|p| p.pair.motion.inverse()).collect();
    let moves: Vec<Box<dyn Fn(Vec3) -> Vec3>> = backs
        .into_iter()
        .map(|m| Box::new(move |v: Vec3| m.apply(v)) as Box<dyn Fn(Vec3) -> Vec3>)
        .collect();
    let paired: Vec<Paired> = pairs
        .iter()
        .zip(&moves)
        .map(|(p, back)| Paired {
            twin: &p.twin,
            back: back.as_ref(),
        })
        .collect();
    quality3d::measure_paired(grid, &paired)
}

/// How far the turn of a pair may be from a whole fraction of a full turn
/// for the full part (relative to the count of copies).
pub const WHOLE_TURN_TOLERANCE: f64 = 1e-6;

/// The whole part from a sector whose cut faces are one periodic pair
/// turned by a whole fraction of a full turn (BS-26): `n` copies of the
/// written sector, copy `k` turned `k` times by the pair's motion; the
/// second side of each copy is welded node for node to the first side of
/// the next (the pair's nodes, `twin`), so the pair's faces become inner
/// faces and the two patches leave the mesh. A node on both sides (on the
/// axis) is one node of every copy. Refused with the reason for another
/// count of pairs, a translation, or a turn that does not divide the full
/// turn.
pub fn full_part(
    sector: &HandoffMesh,
    paired: &[PairNodes],
) -> Result<(HandoffMesh, Value), EngineError> {
    let [p] = paired else {
        return Err(invalid(format!(
            "the full part is made from a sector with one periodic pair; this topology has {}",
            paired.len()
        )));
    };
    let Motion::Rotation {
        point,
        axis,
        angle_deg,
    } = p.pair.motion
    else {
        return Err(invalid(
            "the full part is made from a sector whose cut faces are a turned pair; a translated pair repeats without end".into(),
        ));
    };
    let share = 360.0 / angle_deg.abs();
    let n = share.round();
    if !(share.is_finite() && n >= 2.0 && (share - n).abs() <= WHOLE_TURN_TOLERANCE * n) {
        return Err(invalid(format!(
            "the periodic pair turns by {angle_deg}°, which does not divide the full turn: the full part needs 360°/n"
        )));
    }
    let n = n as usize;
    let count = sector.points.len();
    if let Some(&bad) = p
        .twin
        .iter()
        .flat_map(|(b, a)| [b, a])
        .find(|&&v| v >= count)
    {
        return Err(invalid(format!(
            "node {bad} of the pair is no node of the written sector"
        )));
    }
    // weld: node b of copy k is node a of copy k + 1 (b = m(a), so
    // m^k(b) = m^(k+1)(a)); the smallest index stands for each group
    let mut parent: Vec<usize> = (0..n * count).collect();
    fn root(parent: &mut [usize], mut v: usize) -> usize {
        while parent[v] != v {
            parent[v] = parent[parent[v]];
            v = parent[v];
        }
        v
    }
    for k in 0..n {
        for (&b, &a) in &p.twin {
            let (x, y) = (
                root(&mut parent, k * count + b),
                root(&mut parent, (k + 1) % n * count + a),
            );
            let (lo, hi) = (x.min(y), x.max(y));
            parent[hi] = lo;
        }
    }
    let mut index = vec![usize::MAX; n * count];
    let mut points = Vec::new();
    for v in 0..n * count {
        let r = root(&mut parent, v);
        if index[r] == usize::MAX {
            index[r] = points.len();
            let turn = Motion::Rotation {
                point,
                axis,
                angle_deg: angle_deg * (r / count) as f64,
            };
            points.push(turn.apply(sector.points[r % count]));
        }
        index[v] = index[r];
    }
    let cut = [p.pair.a, p.pair.b];
    let names: Vec<&str> = cut
        .iter()
        .filter_map(|&c| sector.patches.get(c).map(|q| q.name.as_str()))
        .collect();
    let mut patches = Vec::new();
    let mut new_patch = vec![usize::MAX; sector.patches.len()];
    for (i, q) in sector.patches.iter().enumerate() {
        if !cut.contains(&i) {
            new_patch[i] = patches.len();
            patches.push(q.clone());
        }
    }
    let cell_faces = sector.cell_faces();
    let mut cells = Vec::with_capacity(n * cell_faces.len());
    let mut boundary = Vec::new();
    for k in 0..n {
        let at = |v: usize| index[k * count + v];
        for (c, faces) in cell_faces.iter().enumerate() {
            let faces = faces
                .iter()
                .map(|&(f, out)| {
                    let mut ring: Vec<usize> = sector.face(f).iter().map(|&v| at(v)).collect();
                    if !out {
                        ring.reverse();
                    }
                    ring
                })
                .collect();
            cells.push(mesh_io::handoff::CellFaces {
                faces,
                zone: sector.cell_zone[c],
            });
        }
        for (i, &np) in new_patch.iter().enumerate() {
            if np == usize::MAX {
                continue;
            }
            for f in sector.patch_faces(i) {
                boundary.push((sector.face(f).iter().map(|&v| at(v)).collect(), np));
            }
        }
    }
    let mut full = HandoffMesh::from_cells(points, cells, sector.zones.clone(), &boundary, patches)
        .map_err(|e| invalid(format!("the copies of the sector do not join: {e}")))?;
    full.zone_tags = sector.zone_tags.clone();
    let report = json!({
        "copies": n,
        "turn_deg": angle_deg,
        "axis_point": [point[0], point[1], point[2]],
        "axis": [axis[0], axis[1], axis[2]],
        "welded": names,
        "cells": full.cell_count(),
        "points": full.points.len(),
    });
    Ok((full, report))
}
