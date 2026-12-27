//! The blocking editor's ways to build blocks (BS-40; MurmelCraft's
//! stage M3 "Build", the part of K4 it needs): a block from eight corners
//! clicked in any order, a block grown from a face (pulled off the wall,
//! swept along a duct, or moved straight), a front of faces extruded, a
//! chain split at the cell border nearest a point of an edge, blocks
//! removed, down to none; and (BS-41, stage M4 "Connect") a block that
//! connects two outside faces (a bridge between faces apart, a corner
//! fill between faces that share an edge), the fill of a gap closed by
//! block edges all round, and the weld of one face onto another. Each
//! answer is the list of [`Edit`]s that does
//! it, as one step, with the file they make ([`Built`]): the edits run at
//! the editor's gate ([`Gate::Sound`]), so a block the whole check refuses
//! is still built and the editor's live check lists why (MurmelCraft
//! BE-40).
//!
//! A new block takes its cell counts from the blocks it touches: each of
//! its three directions takes the count of an edge it shares with a block
//! already there, and where two such edges disagree the joined chain gets
//! the first one's count; a direction that touches nothing gets the count
//! asked for. Its boundary faces go to the patch [`OPEN_PATCH`], except
//! those that lie on a wall ([`face_on_wall`]): these go on the wall's
//! surface and on a patch of the surface's name with the role wall, so
//! `kofl mesh` lays their grid on the wall.
//!
//! The walls are KoflCraft's own curved wall of stage K3
//! ([`crate::wall::Walls`]); the file's [`TopologyFile::meshes`] and
//! [`TopologyFile::exact`] are not needed and the [`Built::file`] has
//! none.

mod connect;
mod grow;
#[cfg(test)]
mod tests;

use std::collections::{BTreeMap, BTreeSet};

use mesh_algorithms::block::attach::unit;
use mesh_core::block::{block_edges, corner_slot, face_key};
use mesh_core::geometry::Vec3;
use mesh_core::patch::PatchRole;
use serde::{Deserialize, Serialize};

pub use connect::{Joint, block_quads, connect, fill_gap, gap_behind, weld_faces};
pub use grow::{
    GrowWay, Grown, SectionFace, block_on_face, duct_line, extrude, front_of, grow, grow_way,
    section_under,
};

use crate::BlockError;
use crate::edit::{
    Change, Edit, Gate, apply_with, axis_edges, carriers, face_users, face_vertices, key, refused,
};
use crate::file::TopologyFile;
use crate::recipe::Tie;
use crate::wall::{MarchStop, Walls};

/// The patch the boundary faces of a new block go to when they lie on no
/// wall, and the faces a removed block opens.
pub const OPEN_PATCH: &str = "open";

/// A face lies on a wall when the wall's normal at its middle is at
/// least this close to the face's normal (as a cosine)...
const ON_WALL_ALIGN: f64 = 0.5;
/// ...and its middle lies closer to the wall than this share of its mean
/// side (a quarter of a pipe's round sags by 0.2).
const ON_WALL_MIDDLE: f64 = 0.35;

/// A corner of a block to be built: one of the file's, or a new one with
/// its tie (none: free).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged, deny_unknown_fields)]
pub enum Corner {
    Old {
        corner: usize,
    },
    New {
        at: [f64; 3],
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tie: Option<Tie>,
    },
}

/// What a way of building answers: the edits, in order, and the file they
/// make from the one asked about (without the walls' facets).
#[derive(Clone, Debug)]
pub struct Built {
    pub edits: Vec<Edit>,
    pub file: TopologyFile,
    /// The blocks added, numbered in `file`.
    pub blocks: Vec<usize>,
    /// The corners added, numbered in `file`.
    pub corners: Vec<usize>,
    /// How the face grew, for the ways that grow one.
    pub way: Option<GrowWay>,
    /// Where a sweep stopped: [`MarchStop::End`] or [`MarchStop::Branch`]
    /// when it could not go the whole way.
    pub stop: Option<MarchStop>,
    /// How far the face went: along the duct for a sweep, along its
    /// normal else (signed).
    pub distance: f64,
}

pub(crate) fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

pub(crate) fn a3(p: Vec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// The file without the walls' facets and faces: what the edits change.
pub(crate) fn without_walls(file: &TopologyFile) -> TopologyFile {
    TopologyFile {
        format: file.format.clone(),
        format_version: file.format_version.clone(),
        vertices: file.vertices.clone(),
        ties: file.ties.clone(),
        edges: file.edges.clone(),
        blocks: file.blocks.clone(),
        patches: file.patches.clone(),
        surfaces: file.surfaces.clone(),
        junctions: file.junctions.clone(),
        interfaces: file.interfaces.clone(),
        revolutions: file.revolutions.clone(),
        zones: file.zones.clone(),
        reference: file.reference.clone(),
        proposal: file.proposal.clone(),
        units: file.units,
        meshes: Vec::new(),
        exact: Vec::new(),
    }
}

/// Run `edits` one after the other at the editor's gate.
pub(crate) fn run(
    file: &TopologyFile,
    edits: &[Edit],
) -> Result<(TopologyFile, Vec<Change>), BlockError> {
    let mut now = file.clone();
    let mut changes = Vec::with_capacity(edits.len());
    for e in edits {
        let (next, change) = apply_with(&now, e, Gate::Sound)?;
        now = next;
        changes.push(change);
    }
    Ok((now, changes))
}

pub(crate) fn mean(p: &[Vec3]) -> Vec3 {
    p.iter().fold(Vec3::ZERO, |s, &q| s + q) / p.len().max(1) as f64
}

/// The mean length of the sides of a closed polygon.
pub(crate) fn mean_side(p: &[Vec3]) -> f64 {
    (0..p.len())
        .map(|k| (p[(k + 1) % p.len()] - p[k]).length())
        .sum::<f64>()
        / p.len().max(1) as f64
}

/// The normal of a polygon by Newell's rule (its length twice the area).
pub(crate) fn newell(p: &[Vec3]) -> Vec3 {
    let mut n = Vec3::ZERO;
    for k in 0..p.len() {
        let (a, b) = (p[k], p[(k + 1) % p.len()]);
        n = n + Vec3::new(
            (a.y - b.y) * (a.z + b.z),
            (a.z - b.z) * (a.x + b.x),
            (a.x - b.x) * (a.y + b.y),
        );
    }
    n
}

/// The surface all of `ties` name, when every one is a tie.
pub(crate) fn common_surface<'a>(
    ties: impl IntoIterator<Item = Option<&'a Tie>>,
) -> Option<&'a str> {
    let mut on: Option<&str> = None;
    for t in ties {
        let s = t?.surface();
        if on.is_some_and(|o| o != s) {
            return None;
        }
        on = Some(s);
    }
    on
}

/// The surface the block face `face` lies on, when it lies on a wall:
/// its four corners are tied to that surface, its middle lies close to
/// the wall and the wall's normal there stands along the face's normal
/// (a face across a duct has it across). The middle, not the corners,
/// gives the normal: corners on the sharp lines of a square duct have
/// the normal of either face that meets there.
pub fn face_on_wall(file: &TopologyFile, walls: &Walls, face: [usize; 4]) -> Option<String> {
    let surface = common_surface(face.iter().map(|v| file.ties.get(v)))?;
    let wall = walls.get(surface)?;
    let p: Vec<Vec3> = face
        .iter()
        .map(|&v| file.vertices.get(v).copied().map(v3))
        .collect::<Option<_>>()?;
    let n = unit(newell(&p))?;
    let middle = wall.closest(mean(&p))?;
    let align = middle.normal.dot(n).abs();
    (align >= ON_WALL_ALIGN && middle.distance < ON_WALL_MIDDLE * mean_side(&p))
        .then(|| surface.to_string())
}

/// The faces of block `b` that no other block shares, wound as the block
/// has them.
pub fn outside_faces(file: &TopologyFile, b: usize) -> Vec<[usize; 4]> {
    let Some(block) = file.blocks.get(b) else {
        return Vec::new();
    };
    (0..6)
        .map(|g| face_vertices(&block.vertices, g))
        .filter(|f| face_users(file, face_key(*f)) == 1)
        .collect()
}

/// Every face no two blocks share, with its block, wound as the block has
/// it.
pub fn boundary_faces(file: &TopologyFile) -> Vec<(usize, [usize; 4])> {
    (0..file.blocks.len())
        .flat_map(|b| outside_faces(file, b).into_iter().map(move |f| (b, f)))
        .collect()
}

/// The normal of an outside face of block `b`, pointing out of the block.
pub fn outward_normal(file: &TopologyFile, b: usize, face: [usize; 4]) -> Option<Vec3> {
    let block = file.blocks.get(b)?;
    let p = face.map(|v| v3(file.vertices[v]));
    let middle = mean(&block.vertices.map(|v| v3(file.vertices[v])));
    let n = unit(newell(&p))?;
    Some(if n.dot(mean(&p) - middle) < 0.0 {
        n * -1.0
    } else {
        n
    })
}

/// The edits that put the boundary faces among `faces` that lie on a wall
/// on that wall's surface and on a patch of its name (role wall); the
/// others stay where they are.
pub fn sort_faces(file: &TopologyFile, walls: &Walls, faces: &[[usize; 4]]) -> Vec<Edit> {
    let mut on: BTreeMap<String, Vec<[usize; 4]>> = BTreeMap::new();
    for &f in faces {
        if face_users(file, face_key(f)) != 1 {
            continue;
        }
        if let Some(s) = face_on_wall(file, walls, f) {
            on.entry(s).or_default().push(f);
        }
    }
    on.into_iter()
        .map(|(surface, faces)| Edit::SetFaces {
            faces,
            patch: surface.clone(),
            role: Some(PatchRole::Wall),
            surface: Some(surface),
        })
        .collect()
}

/// The cell count of every block edge, by its vertex pair.
fn edge_counts(file: &TopologyFile) -> BTreeMap<(usize, usize), usize> {
    let mut out = BTreeMap::new();
    for b in 0..file.blocks.len() {
        for (axis, edges) in axis_edges(file, b).iter().enumerate() {
            for &k in edges {
                out.entry(k).or_insert(file.blocks[b].cells[axis]);
            }
        }
    }
    out
}

/// The cell count of the chain through `edge`.
pub fn chain_count(file: &TopologyFile, edge: [usize; 2]) -> Option<usize> {
    let (b, axis) = *carriers(file, edge).ok()?.first()?;
    Some(file.blocks[b].cells[axis])
}

/// The edges of the chain through `edge`: every block edge that
/// [`Edit::SetCount`] on it would give the same count.
pub fn chain(file: &TopologyFile, edge: [usize; 2]) -> Result<Vec<[usize; 2]>, BlockError> {
    let mut marked: BTreeSet<(usize, usize)> = carriers(file, edge)?.into_iter().collect();
    let mut keys: BTreeSet<(usize, usize)> = BTreeSet::new();
    loop {
        for &(b, a) in &marked {
            keys.extend(axis_edges(file, b)[a].iter().copied());
        }
        let before = marked.len();
        for b in 0..file.blocks.len() {
            for (a, edges) in axis_edges(file, b).iter().enumerate() {
                if edges.iter().any(|k| keys.contains(k)) {
                    marked.insert((b, a));
                }
            }
        }
        if marked.len() == before {
            break;
        }
    }
    Ok(keys.into_iter().map(|(p, q)| [p, q]).collect())
}

/// The order round a quad of four points given in any order: of the
/// three ways to walk them, the shortest.
pub fn ring_order(p: &[Vec3; 4]) -> [usize; 4] {
    let len = |o: &[usize; 4]| {
        (0..4)
            .map(|k| (p[o[(k + 1) % 4]] - p[o[k]]).length())
            .sum::<f64>()
    };
    [[0, 1, 2, 3], [0, 1, 3, 2], [0, 2, 1, 3]]
        .into_iter()
        .min_by(|a, b| len(a).total_cmp(&len(b)))
        .unwrap_or([0, 1, 2, 3])
}

/// Where a corner is, and its tie.
fn corner_at<'a>(
    file: &'a TopologyFile,
    c: &'a Corner,
) -> Result<(Vec3, Option<&'a Tie>), BlockError> {
    match c {
        Corner::Old { corner } => match file.vertices.get(*corner) {
            Some(p) => Ok((v3(*p), file.ties.get(corner))),
            None => Err(refused(format!(
                "corner {corner} does not exist (the file has {})",
                file.vertices.len()
            ))),
        },
        Corner::New { at, tie } => {
            if at.iter().any(|x| !x.is_finite()) {
                return Err(refused("a new corner's point is not finite"));
            }
            Ok((v3(*at), tie.as_ref()))
        }
    }
}

/// A block on eight corners clicked one by one: the first four are one
/// face in any order, the last four the face across in any order. Each
/// corner of the second face goes over the nearest of the first (of the
/// eight ways to pair the two rings, the one whose pairs are shortest).
pub fn block_of_corners(
    file: &TopologyFile,
    walls: &Walls,
    corners: &[Corner; 8],
    cells: usize,
) -> Result<Built, BlockError> {
    let mut at = [Vec3::ZERO; 8];
    for (k, c) in corners.iter().enumerate() {
        at[k] = corner_at(file, c)?.0;
    }
    let first = ring_order(&[at[0], at[1], at[2], at[3]]);
    let second = ring_order(&[at[4], at[5], at[6], at[7]]).map(|k| k + 4);
    let over =
        |turn: usize, flip: bool, k: usize| second[(turn + if flip { 4 - k } else { k }) % 4];
    let cost = |turn: usize, flip: bool| {
        (0..4)
            .map(|k| (at[first[k]] - at[over(turn, flip, k)]).length())
            .sum::<f64>()
    };
    let (turn, flip) = (0..4)
        .flat_map(|t| [false, true].map(|f| (t, f)))
        .min_by(|x, y| cost(x.0, x.1).total_cmp(&cost(y.0, y.1)))
        .unwrap_or((0, false));
    let lower = first.map(|k| corners[k].clone());
    let upper = [0, 1, 2, 3].map(|k| corners[over(turn, flip, k)].clone());
    block_of_faces(file, walls, &lower, &upper, cells)
}

/// A block on a lower and an upper face whose corners are paired
/// (`upper[k]` across from `lower[k]`, both rings round their face). New
/// corners are placed first (in the order given) with their ties; the
/// block is turned right-handed, takes its counts from its neighbours and
/// is added; its faces on a wall are put there.
pub fn block_of_faces(
    file: &TopologyFile,
    walls: &Walls,
    lower: &[Corner; 4],
    upper: &[Corner; 4],
    cells: usize,
) -> Result<Built, BlockError> {
    let base = without_walls(file);
    let first_new = base.vertices.len();
    let mut next = first_new;
    let mut edits = Vec::new();
    let mut ids = [0usize; 8];
    let mut at = [Vec3::ZERO; 8];
    for (k, c) in lower.iter().chain(upper.iter()).enumerate() {
        at[k] = corner_at(&base, c)?.0;
        match c {
            Corner::Old { corner } => ids[k] = *corner,
            Corner::New { at: p, tie } => {
                edits.push(Edit::AddVertex { point: *p });
                if let Some(t) = tie {
                    edits.push(Edit::SetTie {
                        vertex: next,
                        tie: Some(t.clone()),
                    });
                }
                ids[k] = next;
                next += 1;
            }
        }
    }
    if ids.iter().collect::<BTreeSet<_>>().len() < 8 {
        return Err(refused("a block needs eight different corners"));
    }
    let middle = mean(&at);
    let size = at
        .iter()
        .map(|&p| (p - middle).length())
        .fold(0.0, f64::max);
    if (0..8).any(|i| (0..i).any(|j| (at[i] - at[j]).length() <= 1e-9 * size.max(1e-300))) {
        return Err(refused("two corners of the block lie on one point"));
    }
    if (at[1] - at[0]).cross(at[3] - at[0]).dot(at[4] - at[0]) < 0.0 {
        ids = [
            ids[0], ids[3], ids[2], ids[1], ids[4], ids[7], ids[6], ids[5],
        ];
    }
    let mut sorted = ids;
    sorted.sort_unstable();
    if let Some(b) = base.blocks.iter().position(|b| {
        let mut s = b.vertices;
        s.sort_unstable();
        s == sorted
    }) {
        return Err(refused(format!(
            "block {b} stands on these eight corners already"
        )));
    }
    // the counts of the chains the new block joins
    let known = edge_counts(&base);
    let mut counts = [cells.max(1); 3];
    let mut fixes = Vec::new();
    for axis in 0..3 {
        let edges: Vec<[usize; 2]> = block_edges()
            .into_iter()
            .filter(|(a, _)| *a == axis)
            .map(|(_, c)| {
                let mut e = c;
                e[axis] = 1;
                [
                    ids[corner_slot(c[0], c[1], c[2])],
                    ids[corner_slot(e[0], e[1], e[2])],
                ]
            })
            .collect();
        let found: Vec<([usize; 2], usize)> = edges
            .iter()
            .filter_map(|e| known.get(&key(e[0], e[1])).map(|n| (*e, *n)))
            .collect();
        if let Some(&(_, n)) = found.first() {
            counts[axis] = n;
            for &(edge, m) in &found[1..] {
                if m != n {
                    fixes.push(Edit::SetCount { edge, cells: n });
                }
            }
        }
    }
    edits.push(Edit::AddBlock {
        vertices: ids,
        cells: counts,
        domain: None,
        patch: Some(OPEN_PATCH.into()),
        role: Some(PatchRole::Unspecified),
    });
    edits.extend(fixes);
    let (after, _) = run(&base, &edits)?;
    let b = after.blocks.len() - 1;
    let sorting = sort_faces(&after, walls, &outside_faces(&after, b));
    let (after, _) = run(&after, &sorting)?;
    edits.extend(sorting);
    Ok(Built {
        edits,
        file: after,
        blocks: vec![b],
        corners: (first_new..next).collect(),
        way: None,
        stop: None,
        distance: 0.0,
    })
}

/// Remove the blocks `blocks` (the faces they open go to [`OPEN_PATCH`]);
/// their corners stay. The last block may go too.
pub fn remove_blocks(file: &TopologyFile, blocks: &[usize]) -> Result<Built, BlockError> {
    let base = without_walls(file);
    let mut bs: Vec<usize> = blocks.to_vec();
    bs.sort_unstable();
    bs.dedup();
    if bs.is_empty() {
        return Err(refused("give the blocks to remove"));
    }
    let edits: Vec<Edit> = bs
        .iter()
        .rev()
        .map(|&block| Edit::RemoveBlock {
            block,
            patch: Some(OPEN_PATCH.into()),
            role: Some(PatchRole::Unspecified),
        })
        .collect();
    let (after, _) = run(&base, &edits)?;
    Ok(Built {
        edits,
        file: after,
        blocks: Vec::new(),
        corners: Vec::new(),
        way: None,
        stop: None,
        distance: 0.0,
    })
}

/// The block and direction a split through `edge` cuts, and the cell
/// border nearest the share `t` of the edge from `edge[0]` (0..1).
pub fn split_at(file: &TopologyFile, edge: [usize; 2], t: f64) -> Result<Edit, BlockError> {
    let (block, axis) = *carriers(file, edge)?
        .first()
        .ok_or_else(|| refused("no block has that edge"))?;
    let b = &file.blocks[block];
    let n = b.cells[axis];
    if n < 2 {
        return Err(refused(format!(
            "the chain across edge {}–{} has one cell: give it more before splitting it",
            edge[0], edge[1]
        )));
    }
    let forward = block_edges()
        .into_iter()
        .filter(|(a, _)| *a == axis)
        .find_map(|(_, c)| {
            let mut e = c;
            e[axis] = 1;
            let (p, q) = (
                b.vertices[corner_slot(c[0], c[1], c[2])],
                b.vertices[corner_slot(e[0], e[1], e[2])],
            );
            (key(p, q) == key(edge[0], edge[1])).then_some(p == edge[0])
        })
        .unwrap_or(true);
    let t = if forward { t } else { 1.0 - t };
    if !t.is_finite() {
        return Err(refused("the place of the cut is not finite"));
    }
    let at = ((t * n as f64).round() as usize).clamp(1, n - 1);
    Ok(Edit::SplitBlock { block, axis, at })
}

/// Where a split through `edge` at the share `t` cuts, for the editor's
/// preview under the pointer: one quad of four points per block cut, at
/// the cell border the split takes. It needs no walls: the cut is made
/// on a copy without surfaces, ties and edge ways, whose cut corners are
/// the corners the split puts in before they go onto the wall.
pub fn split_preview(
    file: &TopologyFile,
    edge: [usize; 2],
    t: f64,
) -> Result<Vec<[[f64; 3]; 4]>, BlockError> {
    let mut light = without_walls(file);
    light.surfaces.clear();
    light.ties.clear();
    for e in &mut light.edges {
        e.way = None;
        e.must_pass.clear();
    }
    light.settle_version();
    let cut = split_at(&light, edge, t)?;
    let (after, _) = apply_with(&light, &cut, Gate::Sound)?;
    let old = light.vertices.len();
    let mut quads = Vec::new();
    let mut seen = BTreeSet::new();
    for b in &after.blocks {
        for g in 0..6 {
            let f = face_vertices(&b.vertices, g);
            if f.iter().all(|&v| v >= old) && seen.insert(face_key(f)) {
                quads.push(f.map(|v| after.vertices[v]));
            }
        }
    }
    Ok(quads)
}

/// Split the chain through `edge` at the cell border nearest the share
/// `t` of the edge from `edge[0]`. A new corner on an edge of a wall face
/// (both ends tied to that wall) is put on the wall and tied there: on
/// the line both ends share, else on the wall.
///
/// A split asks the whole check of the file it starts from (it cuts along
/// chains), so `file` must hold its walls' facets
/// ([`TopologyFile::meshes`]) as the check reads them.
pub fn split(
    file: &TopologyFile,
    walls: &Walls,
    edge: [usize; 2],
    t: f64,
) -> Result<Built, BlockError> {
    let cut = split_at(file, edge, t)?;
    let (after, change) = apply_with(file, &cut, Gate::Sound)?;
    let after = without_walls(&after);
    let changes = [change];
    let base = without_walls(file);
    let old = base.vertices.len();
    // which old corners each new one lies between: its block edges to them
    let mut between: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for b in 0..after.blocks.len() {
        for edges in axis_edges(&after, b) {
            for (p, q) in edges {
                for (n, o) in [(p, q), (q, p)] {
                    if n >= old && o < old {
                        between.entry(n).or_default().insert(o);
                    }
                }
            }
        }
    }
    let wall_edge = |a: usize, b: usize, s: &str| {
        base.surfaces.iter().filter(|x| x.name == s).any(|x| {
            x.faces
                .iter()
                .any(|f| (0..4).any(|k| key(f[k], f[(k + 1) % 4]) == key(a, b)))
        })
    };
    let mut edits = vec![cut];
    let added = changes
        .first()
        .map(|c| c.added_vertices.clone())
        .unwrap_or_default();
    for &v in &added {
        let Some(ends) = between.get(&v).filter(|e| e.len() == 2) else {
            continue;
        };
        let ends: Vec<usize> = ends.iter().copied().collect();
        let (a, b) = (ends[0], ends[1]);
        let ties = [base.ties.get(&a), base.ties.get(&b)];
        let Some(surface) = common_surface(ties) else {
            continue;
        };
        if !wall_edge(a, b, surface) {
            continue;
        }
        let Some(wall) = walls.get(surface) else {
            continue;
        };
        let line = |t: Option<&Tie>| match t {
            Some(Tie::Line { line, .. }) => Some(*line),
            _ => None,
        };
        let tie = match (line(ties[0]), line(ties[1])) {
            (Some(l), Some(m)) if l == m => Tie::Line {
                surface: surface.into(),
                line: l,
            },
            (Some(l), None) | (None, Some(l))
                if ties.iter().any(|t| matches!(t, Some(Tie::Fixed { .. }))) =>
            {
                Tie::Line {
                    surface: surface.into(),
                    line: l,
                }
            }
            _ => Tie::Wall {
                surface: surface.into(),
            },
        };
        let p = v3(after.vertices[v]);
        let Ok(on) = wall.place(&tie, p) else {
            continue;
        };
        edits.push(Edit::MoveVertex {
            vertex: v,
            to: Some(a3(on.point)),
            by: None,
        });
        edits.push(Edit::SetTie {
            vertex: v,
            tie: Some(tie),
        });
    }
    let (after, _) = run(&after, &edits[1..])?;
    Ok(Built {
        edits,
        file: after,
        blocks: changes
            .first()
            .map(|c| c.added_blocks.clone())
            .unwrap_or_default(),
        corners: added,
        way: None,
        stop: None,
        distance: 0.0,
    })
}
