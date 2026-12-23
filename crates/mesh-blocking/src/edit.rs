//! Edits of a block topology file (`block.*` edit tools, BS-04). Each edit
//! takes a file and returns a new one with what changed; the new file is
//! checked before it is returned, so an edit that breaks the topology is
//! refused and nothing is written. Blocks and edges are named by their
//! vertex indices, as in the file.

use std::collections::BTreeSet;

use mesh_algorithms::block as algo;
use mesh_core::block::{BLOCK_FACES, block_edges, corner_slot, face_corner_slot, face_key};
use mesh_core::geometry::Vec3;
use mesh_core::patch::{PatchRole, ZoneKind};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::recipe::{self, FixedPoint, Tie, Way};
use crate::{BlockError, ErrorCode};
use crate::{
    BlockFile, CurveFile, DistributionFile, EdgeChoices, EdgeFile, PatchFile, SurfaceFile,
    SurfaceShape, TOPOLOGY_ZONE_VERSION, TopologyFile, ZoneFile, check,
};

/// One edit of a topology.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
pub enum Edit {
    /// Set the cell count of the chain of opposite edges through `edge`
    /// (BS-05): every block edge in the chain gets `cells`.
    SetCount { edge: [usize; 2], cells: usize },
    /// Set the law of one edge, read from `edge[0]` to `edge[1]`.
    SetDistribution {
        edge: [usize; 2],
        distribution: DistributionFile,
    },
    /// Set the curve of one edge; spline points run from `edge[0]` to
    /// `edge[1]`.
    SetCurve { edge: [usize; 2], curve: CurveFile },
    /// Move a vertex to `to`, or by `by`.
    MoveVertex {
        vertex: usize,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        to: Option<[f64; 3]>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        by: Option<[f64; 3]>,
    },
    /// Append a vertex; its index is the old vertex count.
    AddVertex { point: [f64; 3] },
    /// Remove a vertex that nothing uses; higher indices move down by one.
    RemoveVertex { vertex: usize },
    /// Weld corners: the first vertex of each pair is put onto the second,
    /// which takes its place in every block, edge, patch and surface face,
    /// and the first is removed (higher indices move down by one). Block
    /// faces the welds bring together become shared and leave their
    /// patches and surfaces, so a face weld is four pairs in one edit
    /// (MurmelCraft BE-26). The vertex kept keeps its position and its
    /// tie; the removed vertex's tie goes. Refused when a pair names a
    /// vertex that does not exist or a vertex twice, when a vertex is both
    /// welded and welded onto, or when a weld would put two corners of one
    /// block on one point.
    WeldVertices { pairs: Vec<[usize; 2]> },
    /// Append a block. Its faces that meet another block's face become
    /// shared (and leave their patches); its other faces go to `patch`.
    AddBlock {
        vertices: [usize; 8],
        cells: [usize; 3],
        #[serde(default, skip_serializing_if = "Option::is_none")]
        domain: Option<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        patch: Option<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        role: Option<PatchRole>,
    },
    /// Remove a block. Faces it shared become boundary faces of `patch`;
    /// its boundary faces leave their patches and surfaces.
    RemoveBlock {
        block: usize,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        patch: Option<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        role: Option<PatchRole>,
    },
    /// Split a block along `axis` after cell `at`; every block of the
    /// chain through that axis is split with it, so faces stay
    /// point-matched (BS-05). New vertices sit on the TFI grid nodes.
    SplitBlock {
        block: usize,
        axis: usize,
        at: usize,
    },
    /// Split a block whose cross-section is a triangle (its corner at
    /// `vertex` at least 120°, nearly flat) into three blocks around a
    /// centre vertex; a new row of `cells` cells (from the triangle's
    /// spacing when absent) runs from two of its sides through the
    /// neighbouring blocks to the boundary (BS-03).
    SplitTriangle {
        block: usize,
        vertex: usize,
        /// The other end of the flat edge (3D); the flattest edge at
        /// `vertex` when absent.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        along: Option<usize>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        cells: Option<usize>,
        /// Where the new row ends: `sheet` (default) cuts every block on
        /// its way to the boundary; `t_junction` stops at the neighbours,
        /// which keep their blocks with a T-junction and carry the new
        /// cells in their counts (BS-21).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        stop: Option<crate::triangle::RowStop>,
    },
    /// Split a block shaped like a tetrahedron (three faces at `corner`
    /// are triangles, each with one flat corner) into the four hexahedra
    /// of the tetrahedron around a centre vertex; the edges at `corner`
    /// get `cells` more cells (the mean of the block's counts when
    /// absent). A block on one of those triangles is split into three
    /// with it (a triangle split along its edge away from the tet), and
    /// the new cells run on as a row, ended as `stop` says (BS-20). Where
    /// a neighbour cannot be split so, `join` `auto` (the default) leaves
    /// the neighbours as they are and makes each shared face a
    /// non-conformal interface (BS-16); `conformal_only` refuses instead.
    SplitTet {
        block: usize,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        corner: Option<usize>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        cells: Option<usize>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        stop: Option<crate::triangle::RowStop>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        join: Option<crate::tet::Join>,
    },
    /// Tie a corner to a point, a line or the wall of an STL or STEP
    /// surface, or free it (`tie` absent) (format 1.3, BE-31).
    SetTie {
        vertex: usize,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tie: Option<Tie>,
    },
    /// Set how one edge finds its way and the points it passes through,
    /// from `edge[0]` to `edge[1]`, or take its recipe away (`way` absent)
    /// (format 1.3, BE-32, BE-33). The curve stays as it is; routing the
    /// path is the caller's.
    SetEdgeWay {
        edge: [usize; 2],
        #[serde(default, skip_serializing_if = "Option::is_none")]
        way: Option<Way>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        must_pass: Vec<[f64; 3]>,
    },
    /// Name a block, or take its name away (`name` absent) (format 1.3).
    SetBlockName {
        block: usize,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
    },
    /// Rename a patch and/or set its role.
    SetPatch {
        name: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        rename: Option<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        role: Option<PatchRole>,
    },
    /// Say what the zone `name` is (MD-07): its kind and its material, and
    /// with `blocks` put those blocks into it (a new zone needs them).
    /// What is left out stays.
    SetZone {
        name: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        kind: Option<ZoneKind>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        material: Option<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        blocks: Option<Vec<usize>>,
    },
    /// Put boundary faces (given in any winding) on the patch `patch`,
    /// created with `role` when absent (an existing patch takes `role`
    /// when given), and on the surface `surface`, or on no surface when it
    /// is absent; they leave every other patch and surface, and a patch or
    /// surface left without faces goes (BS-40). Refused when a face is no
    /// face of a block, is shared by two blocks, or is named twice, and
    /// when `surface` names no surface of the file.
    SetFaces {
        faces: Vec<[usize; 4]>,
        patch: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        role: Option<PatchRole>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        surface: Option<String>,
    },
}

/// What an edit changed.
#[derive(Clone, Debug, Default, Serialize, PartialEq)]
pub struct Change {
    pub blocks: Vec<usize>,
    pub edges: Vec<[usize; 2]>,
    pub vertices: Vec<usize>,
    pub patches: Vec<String>,
    /// The template's analytic volume no longer describes the shape after a
    /// geometric edit, so the file's `reference` is removed.
    pub reference_removed: bool,
    /// Blocks and vertices appended by the edit (indices in the new file).
    pub added_blocks: Vec<usize>,
    pub added_vertices: Vec<usize>,
    /// Patches or surfaces left without faces, removed.
    pub removed_patches: Vec<String>,
    /// Edges whose law or curve was fitted to the grid nodes (split).
    pub fitted_edges: Vec<[usize; 2]>,
    /// Non-conformal interfaces the edit made (their coarse patches,
    /// BS-16).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub interfaces: Vec<String>,
    /// Why a conformal split was refused when the edit joined
    /// non-conformally instead (`join` `auto`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fallback: Option<String>,
    /// Partners of periodic patches whose pair the edit ended: left
    /// without a role (BC-04).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub unpaired: Vec<String>,
    /// Zones the edit set, and zones left without blocks, whose kind and
    /// material it removed (MD-07).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub zones: Vec<String>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub removed_zones: Vec<String>,
}

pub(crate) fn refused(message: impl std::fmt::Display) -> BlockError {
    BlockError::new(ErrorCode::InvalidArguments, message)
}

pub(crate) fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// The edges of block `b` along each axis, as vertex keys.
pub(crate) fn axis_edges(file: &TopologyFile, b: usize) -> [Vec<(usize, usize)>; 3] {
    let v = &file.blocks[b].vertices;
    let mut out: [Vec<(usize, usize)>; 3] = Default::default();
    for (axis, c) in block_edges() {
        let mut e = c;
        e[axis] = 1;
        let (p, q) = (
            v[corner_slot(c[0], c[1], c[2])],
            v[corner_slot(e[0], e[1], e[2])],
        );
        out[axis].push(key(p, q));
    }
    out
}

/// The blocks and axes that carry `edge`; refused when it is no block edge.
pub(crate) fn carriers(
    file: &TopologyFile,
    edge: [usize; 2],
) -> Result<Vec<(usize, usize)>, BlockError> {
    let k = key(edge[0], edge[1]);
    let found: Vec<(usize, usize)> = (0..file.blocks.len())
        .flat_map(|b| {
            let edges = axis_edges(file, b);
            (0..3)
                .filter(move |&a| edges[a].contains(&k))
                .map(move |a| (b, a))
                .collect::<Vec<_>>()
        })
        .collect();
    if found.is_empty() {
        return Err(refused(format!(
            "edge {}–{} is not an edge of any block",
            edge[0], edge[1]
        )));
    }
    Ok(found)
}

/// The same law read from the other end.
pub(crate) fn reversed_law(d: &DistributionFile) -> DistributionFile {
    match d {
        DistributionFile::Uniform => DistributionFile::Uniform,
        DistributionFile::Geometric { first, last } => DistributionFile::Geometric {
            first: *last,
            last: *first,
        },
        DistributionFile::Tanh { first, last } => DistributionFile::Tanh {
            first: *last,
            last: *first,
        },
        DistributionFile::Growth {
            first,
            first_ratio,
            last,
            last_ratio,
            largest,
        } => DistributionFile::Growth {
            first: *last,
            first_ratio: *last_ratio,
            last: *first,
            last_ratio: *first_ratio,
            largest: *largest,
        },
        DistributionFile::Tabulated { fractions } => DistributionFile::Tabulated {
            fractions: fractions.iter().rev().map(|s| 1.0 - s).collect(),
        },
    }
}

pub(crate) fn reversed_curve(c: &CurveFile) -> CurveFile {
    match c {
        CurveFile::Spline { through } => CurveFile::Spline {
            through: through.iter().rev().copied().collect(),
        },
        other => other.clone(),
    }
}

/// The file's entry for `edge`, created as a uniform line when absent,
/// and whether it runs the other way.
fn edge_entry(file: &mut TopologyFile, edge: [usize; 2]) -> (&mut EdgeFile, bool) {
    let k = key(edge[0], edge[1]);
    let i = match file
        .edges
        .iter()
        .position(|e| key(e.vertices[0], e.vertices[1]) == k)
    {
        Some(i) => i,
        None => {
            file.edges.push(EdgeFile::line(edge));
            file.edges.len() - 1
        }
    };
    let e = &mut file.edges[i];
    let flipped = e.vertices != edge;
    (e, flipped)
}

/// The four vertices of block face `f` in local order (00, 10, 11, 01).
pub(crate) fn face_vertices(v: &[usize; 8], f: usize) -> [usize; 4] {
    let face = BLOCK_FACES[f];
    [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(a, b)| v[face_corner_slot(face, a, b)])
}

/// How many blocks have a face with this key.
pub(crate) fn face_users(file: &TopologyFile, k: [usize; 4]) -> usize {
    file.blocks
        .iter()
        .map(|b| {
            (0..6)
                .filter(|&f| face_key(face_vertices(&b.vertices, f)) == k)
                .count()
        })
        .sum()
}

/// Take faces with these keys out of every patch and surface.
fn unlist_faces(file: &mut TopologyFile, keys: &BTreeSet<[usize; 4]>) {
    for p in &mut file.patches {
        p.faces.retain(|f| !keys.contains(&face_key(*f)));
    }
    for s in &mut file.surfaces {
        s.faces.retain(|f| !keys.contains(&face_key(*f)));
    }
}

/// Patches and surfaces left without faces are removed.
/// A surface that a tie or an edge way names stays (format 1.3).
fn drop_empty(file: &mut TopologyFile, change: &mut Change) {
    let named = recipe::named_surfaces(file);
    for p in file.patches.iter().filter(|p| p.faces.is_empty()) {
        change.removed_patches.push(p.name.clone());
    }
    let gone = |s: &SurfaceFile| s.faces.is_empty() && !named.contains(&s.name);
    for s in file.surfaces.iter().filter(|s| gone(s)) {
        change.removed_patches.push(format!("surface {}", s.name));
    }
    file.patches.retain(|p| !p.faces.is_empty());
    file.surfaces.retain(|s| !gone(s));
}

/// Add faces to the patch `name`, created with `role` when absent.
fn list_faces(
    file: &mut TopologyFile,
    name: &str,
    role: Option<PatchRole>,
    faces: Vec<[usize; 4]>,
    change: &mut Change,
) {
    if faces.is_empty() {
        return;
    }
    match file.patches.iter_mut().find(|p| p.name == name) {
        Some(p) => {
            p.faces.extend(faces);
            if role.is_some() {
                p.role = role;
            }
        }
        None => file.patches.push(PatchFile {
            name: name.into(),
            role,
            periodic: None,
            faces,
        }),
    }
    change.patches.push(name.into());
}

/// Edge entries whose vertex pair is no longer a block edge are removed.
fn drop_loose_edges(file: &mut TopologyFile) {
    let keys: BTreeSet<(usize, usize)> = (0..file.blocks.len())
        .flat_map(|b| axis_edges(file, b).into_iter().flatten())
        .collect();
    file.edges
        .retain(|e| keys.contains(&key(e.vertices[0], e.vertices[1])));
}

fn remove_vertex(file: &mut TopologyFile, v: usize, change: &mut Change) -> Result<(), BlockError> {
    if v >= file.vertices.len() {
        return Err(refused(format!("vertex {v} does not exist")));
    }
    let used = file.blocks.iter().any(|b| b.vertices.contains(&v))
        || file.edges.iter().any(|e| e.vertices.contains(&v))
        || file
            .patches
            .iter()
            .any(|p| p.faces.iter().any(|f| f.contains(&v)))
        || file
            .surfaces
            .iter()
            .any(|s| s.faces.iter().any(|f| f.contains(&v)))
        || recipe::uses_vertex(file, v);
    if used {
        return Err(refused(format!(
            "vertex {v} is still used by a block, edge, patch, surface or edge way; remove those first"
        )));
    }
    file.vertices.remove(v);
    // its tie goes with it; the other ties follow the renumbering
    recipe::vertex_removed(file, v);
    let shift = |i: &mut usize| {
        if *i > v {
            *i -= 1;
        }
    };
    for b in &mut file.blocks {
        b.vertices.iter_mut().for_each(shift);
    }
    for e in &mut file.edges {
        e.vertices.iter_mut().for_each(shift);
    }
    for p in &mut file.patches {
        p.faces.iter_mut().flatten().for_each(shift);
    }
    for s in &mut file.surfaces {
        s.faces.iter_mut().flatten().for_each(shift);
    }
    change.vertices.push(v);
    Ok(())
}

/// Weld the first vertex of each pair onto the second ([`Edit::WeldVertices`]).
fn weld_vertices(
    file: &mut TopologyFile,
    pairs: &[[usize; 2]],
    change: &mut Change,
) -> Result<(), BlockError> {
    if pairs.is_empty() {
        return Err(refused("give at least one pair of vertices to weld"));
    }
    let n = file.vertices.len();
    let mut onto: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
    for &[from, to] in pairs {
        for v in [from, to] {
            if v >= n {
                return Err(refused(format!(
                    "vertex {v} does not exist (the file has {n})"
                )));
            }
        }
        if from == to {
            return Err(refused(format!(
                "vertex {from} cannot be welded onto itself"
            )));
        }
        if onto.insert(from, to).is_some() {
            return Err(refused(format!("vertex {from} is welded twice")));
        }
    }
    if let Some(v) = onto.values().find(|v| onto.contains_key(v)) {
        return Err(refused(format!(
            "vertex {v} is welded and welded onto; weld each vertex onto one that stays"
        )));
    }
    let map = |v: usize| onto.get(&v).copied().unwrap_or(v);
    for (b, block) in file.blocks.iter().enumerate() {
        let mapped = block.vertices.map(map);
        for i in 0..8 {
            if let Some(j) = (0..i).find(|&j| mapped[j] == mapped[i]) {
                return Err(refused(format!(
                    "the weld puts corners {} and {} of block {b} on one point",
                    block.vertices[j], block.vertices[i]
                )));
            }
        }
    }
    let touched: BTreeSet<usize> = onto.keys().chain(onto.values()).copied().collect();
    for (b, block) in file.blocks.iter_mut().enumerate() {
        if block.vertices.iter().any(|v| touched.contains(v)) {
            change.blocks.push(b);
        }
        block.vertices = block.vertices.map(map);
    }
    // an edge given twice now keeps the entry of the vertices that stay
    let mut seen: BTreeSet<(usize, usize)> = file
        .edges
        .iter()
        .filter(|e| !e.vertices.iter().any(|v| onto.contains_key(v)))
        .map(|e| key(e.vertices[0], e.vertices[1]))
        .collect();
    file.edges.retain_mut(|e| {
        if !e.vertices.iter().any(|v| onto.contains_key(v)) {
            return true;
        }
        e.vertices = e.vertices.map(map);
        e.vertices[0] != e.vertices[1] && seen.insert(key(e.vertices[0], e.vertices[1]))
    });
    for e in &mut file.edges {
        if let Some(Way::MeanBend { of }) = &mut e.way {
            for pair in of.iter_mut() {
                *pair = pair.map(map);
            }
        }
    }
    for p in &mut file.patches {
        p.faces.iter_mut().for_each(|f| *f = f.map(map));
    }
    for s in &mut file.surfaces {
        s.faces.iter_mut().for_each(|f| *f = f.map(map));
    }
    // faces brought together are shared now: they leave patches and surfaces
    let shared: BTreeSet<[usize; 4]> = file
        .blocks
        .iter()
        .filter(|b| b.vertices.iter().any(|v| touched.contains(v)))
        .flat_map(|b| (0..6).map(|f| face_key(face_vertices(&b.vertices, f))))
        .filter(|&k| face_users(file, k) > 1)
        .collect();
    unlist_faces(file, &shared);
    // a face listed twice in one patch or surface is listed once
    for p in &mut file.patches {
        let mut keys = BTreeSet::new();
        p.faces.retain(|f| keys.insert(face_key(*f)));
    }
    for s in &mut file.surfaces {
        let mut keys = BTreeSet::new();
        s.faces.retain(|f| keys.insert(face_key(*f)));
    }
    drop_empty(file, change);
    // the welded vertices go, highest first so the others keep their numbers
    for &from in onto.keys().rev() {
        remove_vertex(file, from, change)?;
    }
    change.reference_removed = file.reference.take().is_some();
    Ok(())
}

fn add_block(
    file: &mut TopologyFile,
    block: BlockFile,
    patch: Option<&str>,
    role: Option<PatchRole>,
    change: &mut Change,
) -> Result<(), BlockError> {
    let mut shared = BTreeSet::new();
    let mut open = Vec::new();
    for f in 0..6 {
        let fv = face_vertices(&block.vertices, f);
        if face_users(file, face_key(fv)) > 0 {
            shared.insert(face_key(fv));
        } else {
            open.push(fv);
        }
    }
    if !open.is_empty() && patch.is_none() {
        return Err(refused(format!(
            "the new block has {} boundary faces; name the `patch` they go to",
            open.len()
        )));
    }
    file.blocks.push(block);
    change.added_blocks.push(file.blocks.len() - 1);
    unlist_faces(file, &shared);
    if let Some(name) = patch {
        list_faces(file, name, role, open, change);
    }
    drop_empty(file, change);
    Ok(())
}

fn remove_block(
    file: &mut TopologyFile,
    b: usize,
    patch: Option<&str>,
    role: Option<PatchRole>,
    gate: Gate,
    change: &mut Change,
) -> Result<(), BlockError> {
    if b >= file.blocks.len() {
        return Err(refused(format!("block {b} does not exist")));
    }
    // a file without blocks is no topology for the whole check, but the
    // blocking editor starts from one and may go back to it (BS-40)
    if file.blocks.len() == 1 && gate == Gate::Check {
        return Err(refused("the last block cannot be removed"));
    }
    let removed = file.blocks.remove(b);
    // revolutions lose the block and follow the renumbering
    for r in &mut file.revolutions {
        r.blocks.retain(|&x| x != b);
        for x in &mut r.blocks {
            if *x > b {
                *x -= 1;
            }
        }
    }
    file.revolutions.retain(|r| !r.blocks.is_empty());
    let mut boundary = BTreeSet::new();
    let mut opened = Vec::new();
    for f in 0..6 {
        let fv = face_vertices(&removed.vertices, f);
        let k = face_key(fv);
        if face_users(file, k) > 0 {
            // the neighbour's face, which is wound for the neighbour
            let n = file
                .blocks
                .iter()
                .flat_map(|o| (0..6).map(move |g| face_vertices(&o.vertices, g)))
                .find(|g| face_key(*g) == k)
                .unwrap_or(fv);
            opened.push(n);
        } else {
            boundary.insert(k);
        }
    }
    if !opened.is_empty() && patch.is_none() {
        return Err(refused(format!(
            "removing block {b} opens {} faces of its neighbours; name the `patch` they go to",
            opened.len()
        )));
    }
    unlist_faces(file, &boundary);
    if let Some(name) = patch {
        list_faces(file, name, role, opened, change);
    }
    drop_loose_edges(file);
    drop_empty(file, change);
    change.blocks.push(b);
    Ok(())
}

/// [`Edit::SetFaces`]: the faces, wound as their block has them, go to
/// `patch` and to `surface` (or to no surface), away from the others.
fn set_faces(
    file: &mut TopologyFile,
    faces: &[[usize; 4]],
    patch: &str,
    role: Option<PatchRole>,
    surface: Option<&str>,
    change: &mut Change,
) -> Result<(), BlockError> {
    if faces.is_empty() {
        return Err(refused("give the faces to set"));
    }
    if patch.is_empty() {
        return Err(refused("a patch needs a name"));
    }
    // a pair is made and ended by both its patches together
    let paired = file
        .patches
        .iter()
        .any(|p| p.name == patch && p.periodic.is_some());
    if role.is_some_and(|r| (r == PatchRole::Periodic) != paired) {
        return Err(refused(format!(
            "block.set_faces does not change periodic pairs: end the pair of `{patch}` with block.set_patch, or give the patch and its partner `periodic` (partner and motion) in the topology file"
        )));
    }
    let on = match surface {
        Some(name) => Some(
            file.surfaces
                .iter()
                .position(|s| s.name == name)
                .ok_or_else(|| {
                    let known: Vec<&str> = file.surfaces.iter().map(|s| s.name.as_str()).collect();
                    if known.is_empty() {
                        refused(format!("no surface `{name}`: the file has no surfaces"))
                    } else {
                        refused(format!(
                            "no surface `{name}` (surfaces: {})",
                            known.join(", ")
                        ))
                    }
                })?,
        ),
        None => None,
    };
    let mut keys = BTreeSet::new();
    let mut wound = Vec::new();
    for f in faces {
        let k = face_key(*f);
        let name = || format!("{}-{}-{}-{}", f[0], f[1], f[2], f[3]);
        if k.windows(2).any(|w| w[0] == w[1]) {
            return Err(refused(format!("face {} names a vertex twice", name())));
        }
        let found: Vec<[usize; 4]> = file
            .blocks
            .iter()
            .flat_map(|b| (0..6).map(move |g| face_vertices(&b.vertices, g)))
            .filter(|g| face_key(*g) == k)
            .collect();
        match found.len() {
            0 => return Err(refused(format!("face {} is no face of a block", name()))),
            1 => wound.push(found[0]),
            _ => {
                return Err(refused(format!(
                    "face {} is shared by two blocks: no boundary face",
                    name()
                )));
            }
        }
        if !keys.insert(k) {
            return Err(refused(format!("face {} is named twice", name())));
        }
    }
    unlist_faces(file, &keys);
    list_faces(file, patch, role, wound.clone(), change);
    if let Some(i) = on {
        file.surfaces[i].faces.extend(wound);
        change
            .patches
            .push(format!("surface {}", file.surfaces[i].name));
    }
    drop_empty(file, change);
    Ok(())
}

pub(crate) fn a3(p: Vec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// A law for nodes along an edge: uniform when the spacings agree,
/// otherwise the `like` law's kind with the spacings at the ends.
pub(crate) fn fitted_law(
    nodes: &[Vec3],
    curve: &CurveFile,
    like: &DistributionFile,
) -> DistributionFile {
    let s = arc_spacings(nodes, curve);
    let (lo, hi) = s
        .iter()
        .fold((f64::INFINITY, 0.0f64), |(a, b), &x| (a.min(x), b.max(x)));
    if s.len() < 2 || hi - lo <= 1e-9 * hi {
        return DistributionFile::Uniform;
    }
    let (first, last) = (s[0], s[s.len() - 1]);
    // a table keeps the nodes exactly where they are
    if let DistributionFile::Tabulated { .. } = like {
        let total: f64 = s.iter().sum();
        let mut acc = 0.0;
        let mut fractions = vec![0.0];
        for h in &s[..s.len() - 1] {
            acc += h;
            fractions.push(acc / total);
        }
        fractions.push(1.0);
        return DistributionFile::Tabulated { fractions };
    }
    if s.len() == 2 {
        // two cells: the first spacing fixes both
        return DistributionFile::Geometric {
            first: Some(first),
            last: None,
        };
    }
    match like {
        DistributionFile::Geometric { first: Some(_), .. } => DistributionFile::Geometric {
            first: Some(first),
            last: None,
        },
        DistributionFile::Geometric { last: Some(_), .. } => DistributionFile::Geometric {
            first: None,
            last: Some(last),
        },
        // the growth law keeps its ratios and largest cell, with the cells
        // at the ends it had cells at
        &DistributionFile::Growth {
            first: a,
            first_ratio,
            last: z,
            last_ratio,
            largest,
        } => DistributionFile::Growth {
            first: a.map(|_| first),
            first_ratio,
            last: z.map(|_| last),
            last_ratio,
            largest,
        },
        // the two-sided law makes its end cells as long as asked
        _ => DistributionFile::Tanh { first, last },
    }
}

/// A curve through the nodes: a line when they are straight, an arc when
/// they lie on one circle, else a spline through the inner nodes.
pub(crate) fn fitted_curve(nodes: &[Vec3]) -> CurveFile {
    let (a, b) = (nodes[0], nodes[nodes.len() - 1]);
    let len = (b - a).length();
    let inner = &nodes[1..nodes.len() - 1];
    let off_line = inner
        .iter()
        .map(|&p| {
            let t = (p - a).dot(b - a) / (len * len);
            (p - (a + (b - a) * t)).length()
        })
        .fold(0.0f64, f64::max);
    if inner.is_empty() || off_line <= 1e-12 * len {
        return CurveFile::Line;
    }
    let mid = inner[inner.len() / 2];
    if let Some((centre, radius)) = circle(a, mid, b) {
        let on = inner
            .iter()
            .all(|&p| ((p - centre).length() - radius).abs() <= 1e-9 * radius);
        let w = (mid - a).cross(b - a);
        let plane = w / w.length();
        let flat = inner
            .iter()
            .all(|&p| (p - a).dot(plane).abs() <= 1e-9 * len);
        if on && flat {
            return CurveFile::Arc { through: a3(mid) };
        }
    }
    CurveFile::Spline {
        through: inner.iter().map(|&p| a3(p)).collect(),
    }
}

pub(crate) fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// The through points of a spline from `a` to `b` on either side of the
/// point `m` on it: the polyline segment nearest to `m` decides.
pub(crate) fn cut_spline(a: Vec3, through: &[Vec3], b: Vec3, m: Vec3) -> (Vec<Vec3>, Vec<Vec3>) {
    let mut poly = vec![a];
    poly.extend_from_slice(through);
    poly.push(b);
    let mut best = (f64::INFINITY, 0);
    for (i, w) in poly.windows(2).enumerate() {
        let d = w[1] - w[0];
        let t = ((m - w[0]).dot(d) / d.dot(d)).clamp(0.0, 1.0);
        let dist = (m - (w[0] + d * t)).length();
        if dist < best.0 {
            best = (dist, i);
        }
    }
    // segment i runs from poly[i] to poly[i + 1]: through[..i] before m
    let i = best.1;
    let len = (b - a).length();
    let apart = |p: &Vec3| (*p - m).length() > 1e-9 * len;
    let first = through[..i].iter().copied().filter(apart).collect();
    let second = through[i..].iter().copied().filter(apart).collect();
    (first, second)
}

/// The spacings of the nodes measured along `curve` from the first node to
/// the last, which is how a law places them (chords where it fails).
fn arc_spacings(nodes: &[Vec3], curve: &CurveFile) -> Vec<f64> {
    let chords = || nodes.windows(2).map(|w| (w[1] - w[0]).length()).collect();
    let c = match curve {
        CurveFile::Line => return chords(),
        CurveFile::Arc { through } => mesh_core::block::Curve::Arc {
            through: v3(*through),
        },
        CurveFile::Spline { through } => mesh_core::block::Curve::Spline {
            through: through.iter().map(|&p| v3(p)).collect(),
        },
    };
    let (a, b) = (nodes[0], nodes[nodes.len() - 1]);
    let Ok(ev) = algo::distribution::Evaluator::new(a, b, &c) else {
        return chords();
    };
    const SAMPLES: usize = 8192;
    let pts: Vec<Vec3> = (0..=SAMPLES)
        .map(|i| ev.at(i as f64 / SAMPLES as f64))
        .collect();
    // fraction of each node: projection onto the nearest sample segment
    let mut start = 0;
    let mut fr = Vec::with_capacity(nodes.len());
    for (k, &p) in nodes.iter().enumerate() {
        if k == 0 {
            fr.push(0.0);
            continue;
        }
        if k == nodes.len() - 1 {
            fr.push(1.0);
            continue;
        }
        let mut best = (f64::INFINITY, 0.0, start);
        for (i, w) in pts.windows(2).enumerate().skip(start) {
            let d = w[1] - w[0];
            let t = ((p - w[0]).dot(d) / d.dot(d)).clamp(0.0, 1.0);
            let dist = (p - (w[0] + d * t)).length();
            if dist < best.0 {
                best = (dist, (i as f64 + t) / SAMPLES as f64, i);
            }
        }
        start = best.2;
        fr.push(best.1);
    }
    let l = ev.length();
    fr.windows(2).map(|w| (w[1] - w[0]) * l).collect()
}

/// The circle through three points.
fn circle(a: Vec3, b: Vec3, c: Vec3) -> Option<(Vec3, f64)> {
    let (u, v) = (b - a, c - a);
    let w = u.cross(v);
    let d = 2.0 * w.dot(w);
    if d <= f64::EPSILON * u.dot(u) * v.dot(v) {
        return None;
    }
    let centre = a + (w.cross(u) * v.dot(v) + v.cross(w) * u.dot(u)) / d;
    Some((centre, (a - centre).length()))
}

/// The must-pass points of an edge entry, in order from vertex `from`.
fn passes_from(e: &EdgeFile, from: usize) -> Vec<[f64; 3]> {
    let mut p = e.must_pass.clone();
    if e.vertices[0] != from {
        p.reverse();
    }
    p
}

/// The two halves of a split edge's nodes, cut at node `k`.
fn part_of(nodes: &[Vec3], k: usize) -> [&[Vec3]; 2] {
    [&nodes[..=k], &nodes[k..]]
}

/// Which of two polylines lies nearer to `p` (0 or 1).
fn nearer_half(halves: [&[Vec3]; 2], p: Vec3) -> usize {
    let gap = |line: &[Vec3]| {
        line.windows(2)
            .map(|w| {
                let d = w[1] - w[0];
                let t = ((p - w[0]).dot(d) / d.dot(d).max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
                (w[0] + d * t - p).length()
            })
            .fold(f64::INFINITY, f64::min)
    };
    usize::from(gap(halves[1]) < gap(halves[0]))
}

/// The tie of a new corner in the middle of edge `p`–`q` (a split): on a
/// line when both ends are (a fixed corner where lines meet counts as on
/// it), on the wall when both ends are tied to one surface and the edge
/// runs on it (a face of that surface holds it, or its way names it);
/// else free. A triangle corner is never inherited.
fn tie_between(file: &TopologyFile, p: usize, q: usize) -> Option<Tie> {
    let (a, b) = (file.ties.get(&p)?, file.ties.get(&q)?);
    let surface = a.surface();
    if surface != b.surface() {
        return None;
    }
    let line = |t: &Tie| match t {
        Tie::Line { line, .. } => Some(Some(*line)),
        Tie::Fixed {
            at: FixedPoint::LineCorner,
            ..
        } => Some(None),
        _ => None,
    };
    if let (Some(la), Some(lb)) = (line(a), line(b)) {
        // a line corner fits any line; two corners name none
        let on = match (la, lb) {
            (Some(x), Some(y)) if x == y => Some(x),
            (Some(x), None) | (None, Some(x)) => Some(x),
            _ => None,
        };
        if let Some(line) = on {
            return Some(Tie::Line {
                surface: surface.to_string(),
                line,
            });
        }
    }
    let k = key(p, q);
    let on_face = file
        .surfaces
        .iter()
        .find(|s| s.name == surface)
        .is_some_and(|s| {
            s.faces
                .iter()
                .any(|f| (0..4).any(|i| key(f[i], f[(i + 1) % 4]) == k))
        });
    let by_way = file.edges.iter().any(|e| {
        key(e.vertices[0], e.vertices[1]) == k
            && e.way.as_ref().and_then(Way::surface) == Some(surface)
    });
    (on_face || by_way).then(|| Tie::Wall {
        surface: surface.to_string(),
    })
}

fn split_block(
    file: &mut TopologyFile,
    b0: usize,
    axis0: usize,
    at: usize,
    change: &mut Change,
) -> Result<(), BlockError> {
    if b0 >= file.blocks.len() || axis0 > 2 {
        return Err(refused(format!(
            "block {b0} axis {axis0} does not exist (axes are 0, 1, 2)"
        )));
    }
    let n0 = file.blocks[b0].cells[axis0];
    if at == 0 || at >= n0 {
        return Err(refused(format!(
            "split after cell {at}: block {b0} has {n0} cells along axis {axis0}, so `at` must be 1 to {}",
            n0.saturating_sub(1)
        )));
    }
    let t = file.topology()?;
    let grid = algo::build(&t).map_err(|issues| {
        refused(
            issues
                .iter()
                .map(|i| i.message.clone())
                .collect::<Vec<_>>()
                .join("; "),
        )
    })?;
    // oriented split edges: key → (start vertex, split index from start)
    let mut split: std::collections::BTreeMap<(usize, usize), (usize, usize)> =
        std::collections::BTreeMap::new();
    // chain blocks: block → (axis, split index from the local start)
    let mut chain: std::collections::BTreeMap<usize, (usize, usize)> =
        std::collections::BTreeMap::new();
    let ends = |file: &TopologyFile, b: usize, a: usize| -> Vec<(usize, usize)> {
        let v = &file.blocks[b].vertices;
        block_edges()
            .into_iter()
            .filter(|(ax, _)| *ax == a)
            .map(|(_, c)| {
                let mut e = c;
                e[a] = 1;
                (
                    v[corner_slot(c[0], c[1], c[2])],
                    v[corner_slot(e[0], e[1], e[2])],
                )
            })
            .collect()
    };
    let mut queue = vec![(b0, axis0, at)];
    while let Some((b, a, k)) = queue.pop() {
        if let Some(&(a2, k2)) = chain.get(&b) {
            if a2 != a || k2 != k {
                return Err(refused(format!(
                    "the split reaches block {b} twice in different ways; split it by hand"
                )));
            }
            continue;
        }
        chain.insert(b, (a, k));
        let n = file.blocks[b].cells[a];
        for (p, q) in ends(file, b, a) {
            let mine = (p, k);
            match split.get(&key(p, q)) {
                Some(&(s, ks)) => {
                    let same = if s == p { ks == k } else { ks == n - k };
                    if !same {
                        return Err(refused(format!(
                            "edge {p}–{q} would be split at two places; split by hand"
                        )));
                    }
                }
                None => {
                    split.insert(key(p, q), mine);
                }
            }
        }
        // neighbours that share one of these edges along some axis
        for o in 0..file.blocks.len() {
            if chain.contains_key(&o) {
                continue;
            }
            for a2 in 0..3 {
                for (p, q) in ends(file, o, a2) {
                    if let Some(&(s, ks)) = split.get(&key(p, q)) {
                        let n2 = file.blocks[o].cells[a2];
                        let k2 = if s == p { ks } else { n2 - ks };
                        queue.push((o, a2, k2));
                    }
                }
            }
        }
    }
    // the nodes along a grid line of block b: axis a, from local corner c
    let line = |b: usize, a: usize, c: [usize; 3]| -> Vec<Vec3> {
        let n = file.blocks[b].cells;
        let mut idx = [c[0] * n[0], c[1] * n[1], c[2] * n[2]];
        (0..=n[a])
            .map(|s| {
                idx[a] = s;
                grid.points[grid.block_corner(b, idx[0], idx[1], idx[2])]
            })
            .collect()
    };
    // new vertices and the two halves of each split edge
    let mut new_vertex: std::collections::BTreeMap<(usize, usize), usize> =
        std::collections::BTreeMap::new();
    let mut new_edges: Vec<EdgeFile> = Vec::new();
    let old_edges = file.edges.clone();
    for (&b, &(a, _)) in &chain {
        for (_, c) in block_edges().into_iter().filter(|(ax, _)| *ax == a) {
            let v = &file.blocks[b].vertices;
            let mut e = c;
            e[a] = 1;
            let (p, q) = (
                v[corner_slot(c[0], c[1], c[2])],
                v[corner_slot(e[0], e[1], e[2])],
            );
            if new_vertex.contains_key(&key(p, q)) {
                continue;
            }
            let (s, ks) = split[&key(p, q)];
            let mut nodes = line(b, a, c);
            if s != p {
                nodes.reverse();
            }
            let other = if s == p { q } else { p };
            file.vertices.push(a3(nodes[ks]));
            let m = file.vertices.len() - 1;
            new_vertex.insert(key(p, q), m);
            change.added_vertices.push(m);
            if let Some(tie) = tie_between(file, p, q) {
                file.ties.insert(m, tie);
            }
            let old = old_edges
                .iter()
                .find(|x| key(x.vertices[0], x.vertices[1]) == key(p, q));
            if let Some(old) = old {
                let like = if old.vertices[0] == s {
                    old.distribution.clone()
                } else {
                    reversed_law(&old.distribution)
                };
                // a spline keeps its own points, cut at the new vertex
                let halves = match &old.curve {
                    CurveFile::Spline { through } => {
                        let mut pts: Vec<Vec3> = through
                            .iter()
                            .map(|&p| Vec3::new(p[0], p[1], p[2]))
                            .collect();
                        if old.vertices[0] != s {
                            pts.reverse();
                        }
                        Some(cut_spline(
                            v3(file.vertices[s]),
                            &pts,
                            v3(file.vertices[other]),
                            nodes[ks],
                        ))
                    }
                    _ => None,
                };
                for (h, (from, to, part)) in [(s, m, &nodes[..=ks]), (m, other, &nodes[ks..])]
                    .into_iter()
                    .enumerate()
                {
                    let curve = match (&old.curve, &halves) {
                        (CurveFile::Line, _) => CurveFile::Line,
                        (_, Some((a, b))) => {
                            let pts = if h == 0 { a } else { b };
                            if pts.is_empty() {
                                fitted_curve(part)
                            } else {
                                CurveFile::Spline {
                                    through: pts.iter().map(|&p| a3(p)).collect(),
                                }
                            }
                        }
                        _ => fitted_curve(part),
                    };
                    let distribution = if like == DistributionFile::Uniform {
                        DistributionFile::Uniform
                    } else {
                        fitted_law(part, &curve, &like)
                    };
                    // both halves keep the way; a must-pass point goes to
                    // the half it lies nearer to
                    let way = old.way.as_ref().map(|w| {
                        if old.vertices[0] == s {
                            w.clone()
                        } else {
                            w.reversed()
                        }
                    });
                    let must_pass: Vec<[f64; 3]> = passes_from(old, s)
                        .into_iter()
                        .filter(|p| (nearer_half(part_of(&nodes, ks), v3(*p)) == 0) == (h == 0))
                        .collect();
                    let entry = EdgeFile {
                        vertices: [from, to],
                        curve,
                        distribution,
                        way,
                        must_pass,
                    };
                    if !entry.is_plain() {
                        if entry.curve != CurveFile::Line
                            || entry.distribution != DistributionFile::Uniform
                        {
                            change.fitted_edges.push([from, to]);
                        }
                        new_edges.push(entry);
                    }
                }
            }
        }
    }
    file.edges
        .retain(|x| !new_vertex.contains_key(&key(x.vertices[0], x.vertices[1])));
    // the blocks: the low half keeps the index, the high half is appended
    let mut faces_split: std::collections::BTreeMap<[usize; 4], [[usize; 4]; 2]> =
        std::collections::BTreeMap::new();
    let mut cut_edges = BTreeSet::new();
    for (&b, &(a, k)) in &chain {
        let old = file.blocks[b].clone();
        let mut low = old.clone();
        let mut high = old.clone();
        // the low half keeps the block's index and name (format 1.3)
        high.name = None;
        for (_, c) in block_edges().into_iter().filter(|(ax, _)| *ax == a) {
            let mut e = c;
            e[a] = 1;
            let (sa, sb) = (corner_slot(c[0], c[1], c[2]), corner_slot(e[0], e[1], e[2]));
            let m = new_vertex[&key(old.vertices[sa], old.vertices[sb])];
            low.vertices[sb] = m;
            high.vertices[sa] = m;
        }
        low.cells[a] = k;
        high.cells[a] = old.cells[a] - k;
        for (f, face) in BLOCK_FACES.iter().enumerate() {
            if face.0 != a {
                faces_split.insert(
                    face_key(face_vertices(&old.vertices, f)),
                    [
                        face_vertices(&low.vertices, f),
                        face_vertices(&high.vertices, f),
                    ],
                );
            }
        }
        // the edges of the cut face, fitted to the grid line at index k
        for (a2, c) in block_edges() {
            if a2 == a || c[a] != 0 {
                continue;
            }
            let mut e = c;
            e[a2] = 1;
            let (sa, sb) = (corner_slot(c[0], c[1], c[2]), corner_slot(e[0], e[1], e[2]));
            // on the cut face: the high block's low side
            let (p, q) = (high.vertices[sa], high.vertices[sb]);
            if !cut_edges.insert(key(p, q)) {
                continue;
            }
            let n = old.cells;
            let mut idx = [c[0] * n[0], c[1] * n[1], c[2] * n[2]];
            idx[a] = k;
            let nodes: Vec<Vec3> = (0..=n[a2])
                .map(|s| {
                    idx[a2] = s;
                    grid.points[grid.block_corner(b, idx[0], idx[1], idx[2])]
                })
                .collect();
            let curve = fitted_curve(&nodes);
            // the TFI line inside a block follows no law exactly; a tanh
            // law with the measured end cells comes closest
            let distribution = fitted_law(
                &nodes,
                &curve,
                &DistributionFile::Tanh {
                    first: 0.0,
                    last: 0.0,
                },
            );
            if curve != CurveFile::Line || distribution != DistributionFile::Uniform {
                new_edges.push(EdgeFile {
                    vertices: [p, q],
                    curve,
                    distribution,
                    way: None,
                    must_pass: Vec::new(),
                });
                change.fitted_edges.push([p, q]);
            }
        }
        file.blocks[b] = low;
        file.blocks.push(high);
        // the new half belongs to the revolutions of the block it came from
        let added = file.blocks.len() - 1;
        for r in &mut file.revolutions {
            if r.blocks.contains(&b) {
                r.blocks.push(added);
            }
        }
        change.blocks.push(b);
        change.added_blocks.push(added);
    }
    file.edges.extend(new_edges);
    let replace = |faces: &mut Vec<[usize; 4]>| {
        *faces = faces
            .iter()
            .flat_map(|f| match faces_split.get(&face_key(*f)) {
                Some(two) => two.to_vec(),
                None => vec![*f],
            })
            .collect();
    };
    for p in &mut file.patches {
        replace(&mut p.faces);
    }
    for s in &mut file.surfaces {
        replace(&mut s.faces);
    }
    Ok(())
}

/// [`Edit::SetZone`].
fn set_zone(
    out: &mut TopologyFile,
    name: &str,
    kind: Option<ZoneKind>,
    material: Option<&str>,
    blocks: Option<&[usize]>,
    change: &mut Change,
) -> Result<(), BlockError> {
    if kind.is_none() && material.is_none() && blocks.is_none() {
        return Err(refused("give `kind`, `material`, `blocks` or several"));
    }
    for &b in blocks.unwrap_or_default() {
        let count = out.blocks.len();
        let Some(block) = out.blocks.get_mut(b) else {
            return Err(refused(format!(
                "block {b} does not exist (the file has {count})"
            )));
        };
        if block.domain != name {
            block.domain = name.into();
            change.blocks.push(b);
        }
    }
    if !out.blocks.iter().any(|b| b.domain == name) {
        let mut known: Vec<&str> = out.blocks.iter().map(|b| b.domain.as_str()).collect();
        known.sort_unstable();
        known.dedup();
        return Err(refused(format!(
            "no block is in the zone `{name}` (zones: {}); give `blocks` for a new one",
            known.join(", ")
        )));
    }
    change.zones.push(name.into());
    if kind.is_none() && material.is_none() {
        return Ok(());
    }
    let i = match (out.zones.iter().position(|z| z.name == name), kind) {
        (Some(i), _) => i,
        (None, Some(kind)) => {
            out.zones.push(ZoneFile {
                name: name.into(),
                kind,
                material: None,
            });
            out.zones.len() - 1
        }
        (None, None) => {
            return Err(refused(format!(
                "give the zone `{name}` a `kind` (fluid, solid or porous) with its material"
            )));
        }
    };
    let zone = &mut out.zones[i];
    if let Some(k) = kind {
        zone.kind = k;
    }
    if let Some(m) = material {
        zone.material = Some(m.into());
    }
    out.format_version = TOPOLOGY_ZONE_VERSION.into();
    Ok(())
}

/// How much of the check an edit asks of the topology it starts from and
/// of the one it makes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Gate {
    /// The whole check ([`check`], BS-05) before and after: an edit that
    /// starts from, or would make, a topology the check refuses is
    /// refused. `kofl`'s file-to-file tools write only checked topologies.
    #[default]
    Check,
    /// Only what an edit needs to run and the file needs to be read again
    /// ([`sound`]): the format and its recipes, every index naming a vertex
    /// that exists, every point finite. The findings of the whole check
    /// stay for the caller to list: the blocking editor's live check warns
    /// and never takes an edit back (MurmelCraft BE-40), so an empty file
    /// takes its first corner and a block turned inside out by a drag can
    /// be dragged back. The splits still ask the whole check of the
    /// topology they start from: they cut along chains that only a checked
    /// topology has.
    Sound,
}

/// The topology is sound enough to be edited and read again, whatever the
/// whole check finds ([`Gate::Sound`]): the format, its recipes, its
/// revolutions and its edge laws are whole, every point is finite, every
/// block, edge, patch face, surface face and T-junction names vertices
/// that exist, and no edge joins a vertex to itself. It reads no wall, so
/// a caller may leave [`TopologyFile::meshes`] out of an edit.
pub fn sound(file: &TopologyFile) -> Result<(), BlockError> {
    file.check_entries()?;
    let n = file.vertices.len();
    if let Some(v) = file
        .vertices
        .iter()
        .position(|p| p.iter().any(|c| !c.is_finite()))
    {
        return Err(crate::error::invalid(format!("vertex {v} is not finite")));
    }
    fn missing(
        what: String,
        mut vs: impl Iterator<Item = usize>,
        n: usize,
    ) -> Result<(), BlockError> {
        match vs.find(|&v| v >= n) {
            Some(v) => Err(crate::error::invalid(format!(
                "{what} names vertex {v}, which does not exist (the file has {n})"
            ))),
            None => Ok(()),
        }
    }
    for (b, block) in file.blocks.iter().enumerate() {
        missing(format!("block {b}"), block.vertices.iter().copied(), n)?;
    }
    for e in &file.edges {
        missing(
            format!("edge {}–{}", e.vertices[0], e.vertices[1]),
            e.vertices.iter().copied(),
            n,
        )?;
        if e.vertices[0] == e.vertices[1] {
            return Err(crate::error::invalid(format!(
                "edge {}–{} joins a vertex to itself",
                e.vertices[0], e.vertices[1]
            )));
        }
    }
    for p in &file.patches {
        missing(
            format!("a face of patch `{}`", p.name),
            p.faces.iter().flatten().copied(),
            n,
        )?;
    }
    for s in &file.surfaces {
        missing(
            format!("a face of surface `{}`", s.name),
            s.faces.iter().flatten().copied(),
            n,
        )?;
    }
    for j in &file.junctions {
        missing(
            "a T-junction".to_string(),
            j.edge.iter().chain(&j.through).copied(),
            n,
        )?;
    }
    Ok(())
}

/// Apply one edit; the result is checked (BS-05) or refused.
pub fn apply(file: &TopologyFile, edit: &Edit) -> Result<(TopologyFile, Change), BlockError> {
    apply_with(file, edit, Gate::Check)
}

/// Apply one edit with the checks of `gate`: [`Gate::Check`] as [`apply`];
/// [`Gate::Sound`] for the blocking editor, whose live check lists what
/// the whole check finds and takes nothing back.
pub fn apply_with(
    file: &TopologyFile,
    edit: &Edit,
    gate: Gate,
) -> Result<(TopologyFile, Change), BlockError> {
    let splits = matches!(
        edit,
        Edit::SplitBlock { .. } | Edit::SplitTriangle { .. } | Edit::SplitTet { .. }
    );
    // the input must be a valid topology, so a refusal names this edit
    if gate == Gate::Check || splits {
        check(file)?;
    } else {
        sound(file)?;
    }
    if !file.junctions.is_empty()
        && !matches!(
            edit,
            Edit::MoveVertex { .. }
                | Edit::SetPatch { .. }
                | Edit::SetZone { .. }
                | Edit::SetDistribution { .. }
                | Edit::SetCurve { .. }
                | Edit::SplitTriangle { .. }
                | Edit::SplitTet { .. }
        )
    {
        return Err(refused(
            "the topology has T-junctions (BS-21); this edit does not handle them yet",
        ));
    }
    let mut out = file.clone();
    let mut change = Change::default();
    match edit {
        Edit::SetCount { edge, cells } => {
            if *cells == 0 {
                return Err(refused("a cell count must be at least 1"));
            }
            let mut marked: BTreeSet<(usize, usize)> = carriers(file, *edge)?.into_iter().collect();
            let mut keys: BTreeSet<(usize, usize)> = BTreeSet::new();
            // grow the chain: a block axis joins when it shares an edge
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
            for &(b, a) in &marked {
                if out.blocks[b].cells[a] != *cells {
                    out.blocks[b].cells[a] = *cells;
                    change.blocks.push(b);
                }
            }
            change.blocks.dedup();
            change.edges = keys.into_iter().map(|(p, q)| [p, q]).collect();
        }
        Edit::SetDistribution { edge, distribution } => {
            carriers(file, *edge)?;
            let (e, flipped) = edge_entry(&mut out, *edge);
            e.distribution = if flipped {
                reversed_law(distribution)
            } else {
                distribution.clone()
            };
            change.edges.push(*edge);
        }
        Edit::SetCurve { edge, curve } => {
            carriers(file, *edge)?;
            let (e, flipped) = edge_entry(&mut out, *edge);
            e.curve = if flipped {
                reversed_curve(curve)
            } else {
                curve.clone()
            };
            change.edges.push(*edge);
            change.reference_removed = out.reference.take().is_some();
        }
        Edit::MoveVertex { vertex, to, by } => {
            let Some(p) = out.vertices.get_mut(*vertex) else {
                return Err(refused(format!(
                    "vertex {vertex} does not exist (the file has {})",
                    file.vertices.len()
                )));
            };
            *p = match (to, by) {
                (Some(t), None) => *t,
                (None, Some(d)) => [p[0] + d[0], p[1] + d[1], p[2] + d[2]],
                _ => return Err(refused("give exactly one of `to` and `by`")),
            };
            if p.iter().any(|c| !c.is_finite()) {
                return Err(refused("the new position is not finite"));
            }
            change.vertices.push(*vertex);
            change.reference_removed = out.reference.take().is_some();
        }
        Edit::AddVertex { point } => {
            if point.iter().any(|c| !c.is_finite()) {
                return Err(refused("the point is not finite"));
            }
            out.vertices.push(*point);
            change.added_vertices.push(out.vertices.len() - 1);
        }
        Edit::RemoveVertex { vertex } => remove_vertex(&mut out, *vertex, &mut change)?,
        Edit::WeldVertices { pairs } => weld_vertices(&mut out, pairs, &mut change)?,
        Edit::AddBlock {
            vertices,
            cells,
            domain,
            patch,
            role,
        } => add_block(
            &mut out,
            BlockFile {
                vertices: *vertices,
                cells: *cells,
                domain: domain.clone().unwrap_or_else(|| "fluid".into()),
                name: None,
            },
            patch.as_deref(),
            *role,
            &mut change,
        )?,
        Edit::RemoveBlock { block, patch, role } => {
            remove_block(&mut out, *block, patch.as_deref(), *role, gate, &mut change)?
        }
        Edit::SplitBlock { block, axis, at } => {
            split_block(&mut out, *block, *axis, *at, &mut change)?
        }
        Edit::SplitTriangle {
            block,
            vertex,
            along,
            cells,
            stop,
        } => {
            crate::triangle::split_triangle_with(
                &mut out,
                *block,
                *vertex,
                *along,
                *cells,
                stop.unwrap_or_default(),
                &mut change,
            )?;
        }
        Edit::SplitTet {
            block,
            corner,
            cells,
            stop,
            join,
        } => {
            crate::tet::split_tet(
                &mut out,
                *block,
                *corner,
                *cells,
                stop.unwrap_or_default(),
                join.unwrap_or_default(),
                &mut change,
            )?;
        }
        Edit::SetTie { vertex, tie } => {
            if *vertex >= out.vertices.len() {
                return Err(refused(format!(
                    "vertex {vertex} does not exist (the file has {})",
                    file.vertices.len()
                )));
            }
            match tie {
                Some(t) => {
                    out.ties.insert(*vertex, t.clone());
                }
                None => {
                    out.ties.remove(vertex);
                }
            }
            change.vertices.push(*vertex);
        }
        Edit::SetEdgeWay {
            edge,
            way,
            must_pass,
        } => {
            carriers(file, *edge)?;
            if way.is_none() && !must_pass.is_empty() {
                return Err(refused(
                    "must-pass points need a way that passes through them",
                ));
            }
            let (e, flipped) = edge_entry(&mut out, *edge);
            e.way = if flipped {
                way.as_ref().map(Way::reversed)
            } else {
                way.clone()
            };
            e.must_pass = must_pass.clone();
            if flipped {
                e.must_pass.reverse();
            }
            change.edges.push(*edge);
            // an entry with nothing left to say goes, as if never written
            let k = key(edge[0], edge[1]);
            out.edges
                .retain(|x| key(x.vertices[0], x.vertices[1]) != k || !x.is_plain());
        }
        Edit::SetBlockName { block, name } => {
            let Some(b) = out.blocks.get_mut(*block) else {
                return Err(refused(format!(
                    "block {block} does not exist (the file has {})",
                    file.blocks.len()
                )));
            };
            b.name = name.clone();
            change.blocks.push(*block);
        }
        Edit::SetPatch { name, rename, role } => {
            if rename.is_none() && role.is_none() {
                return Err(refused("give `rename`, `role` or both"));
            }
            let Some(i) = out.patches.iter().position(|p| &p.name == name) else {
                let known: Vec<&str> = file.patches.iter().map(|p| p.name.as_str()).collect();
                return Err(BlockError::new(
                    ErrorCode::UnknownPatch,
                    format!("no patch `{name}` (patches: {})", known.join(", ")),
                ));
            };
            if *role == Some(PatchRole::Periodic) && out.patches[i].periodic.is_none() {
                return Err(refused(format!(
                    "block.set_patch does not pair patches: give `{name}` and its partner `periodic` (partner and motion) in the topology file"
                )));
            }
            let partner = out.patches[i]
                .periodic
                .as_ref()
                .and_then(|q| out.patches.iter().position(|p| p.name == q.partner));
            if let Some(new) = rename {
                if new != name && out.patches.iter().any(|p| &p.name == new) {
                    return Err(refused(format!("a patch `{new}` exists already")));
                }
                out.patches[i].name = new.clone();
                // the partner names the pair's patch by its new name
                if let Some(q) = partner.and_then(|j| out.patches[j].periodic.as_mut()) {
                    q.partner = new.clone();
                }
            }
            if let Some(r) = role {
                out.patches[i].role = Some(*r);
                // a patch that is no longer periodic ends its pair: the
                // partner is left without a role
                if *r != PatchRole::Periodic
                    && let Some(j) = partner
                {
                    out.patches[i].periodic = None;
                    out.patches[j].periodic = None;
                    out.patches[j].role = Some(PatchRole::Unspecified);
                    change.unpaired.push(out.patches[j].name.clone());
                }
            }
            change.patches.push(out.patches[i].name.clone());
        }
        Edit::SetZone {
            name,
            kind,
            material,
            blocks,
        } => set_zone(
            &mut out,
            name,
            *kind,
            material.as_deref(),
            blocks.as_deref(),
            &mut change,
        )?,
        Edit::SetFaces {
            faces,
            patch,
            role,
            surface,
        } => set_faces(
            &mut out,
            faces,
            patch,
            *role,
            surface.as_deref(),
            &mut change,
        )?,
    }
    // a zone whose last block went has nothing to be said about
    out.zones.retain(|z| {
        let used = out.blocks.iter().any(|b| b.domain == z.name);
        if !used {
            change.removed_zones.push(z.name.clone());
        }
        used
    });
    // a triangle or tet split replaces blocks by pieces that the meridian
    // lattice of a revolution does not follow
    if matches!(edit, Edit::SplitTriangle { .. } | Edit::SplitTet { .. })
        && let Some(r) = file
            .revolutions
            .iter()
            .find(|r| change.blocks.iter().any(|b| r.blocks.contains(b)))
    {
        return Err(refused(format!(
            "the split changes blocks of revolution `{}` (held on meridian planes); split them with block.split_block or take them out of the revolution",
            r.name
        )));
    }
    // 1.3 when a recipe came in, lower again when the last one went
    out.settle_version();
    match gate {
        Gate::Check => {
            check(&out)?;
        }
        Gate::Sound => sound(&out)?,
    }
    Ok((out, change))
}

/// Set the surface `name` (B2, BS-07): give it `shape` (a new surface
/// needs one), and with `patch` or `faces` put those boundary faces on it
/// (they leave any other surface; a surface left without faces is
/// removed). Without `shape`, `patch` and `faces` the surface is removed.
/// The result is not checked: an STL shape must be read first
/// ([`TopologyFile::load_meshes`]), then [`check`]ed.
pub fn set_surface(
    file: &TopologyFile,
    name: &str,
    shape: Option<&SurfaceShape>,
    patch: Option<&str>,
    faces: Option<&[[usize; 4]]>,
) -> Result<(TopologyFile, Change), BlockError> {
    check(file)?;
    if name.is_empty() {
        return Err(refused("a surface needs a name"));
    }
    if patch.is_some() && faces.is_some() {
        return Err(refused("give `patch` or `faces`, not both"));
    }
    let mut out = file.clone();
    let mut change = Change::default();
    let at = out.surfaces.iter().position(|s| s.name == name);
    if shape.is_none() && patch.is_none() && faces.is_none() {
        let Some(i) = at else {
            return Err(refused(format!("no surface `{name}` to remove")));
        };
        out.surfaces.remove(i);
        // the ties and ways on it go with it (format 1.3)
        let (untied, unrouted) = recipe::surface_removed(&mut out, name);
        change.vertices = untied;
        change.edges = unrouted;
        out.settle_version();
        out.reference = None;
        change.reference_removed = file.reference.is_some();
        return Ok((out, change));
    }
    let chosen: Option<Vec<[usize; 4]>> = match (patch, faces) {
        (Some(p), _) => {
            let Some(found) = file.patches.iter().find(|q| q.name == p) else {
                let known: Vec<&str> = file.patches.iter().map(|q| q.name.as_str()).collect();
                return Err(BlockError::new(
                    ErrorCode::UnknownPatch,
                    format!("no patch `{p}` (patches: {})", known.join(", ")),
                ));
            };
            change.patches.push(p.to_string());
            Some(found.faces.clone())
        }
        (None, Some(f)) => Some(f.to_vec()),
        (None, None) => None,
    };
    let i = match (at, shape) {
        (Some(i), _) => i,
        (None, Some(sh)) => {
            if chosen.is_none() {
                return Err(refused(format!(
                    "a new surface `{name}` needs its faces: give `patch` or `faces`"
                )));
            }
            out.surfaces.push(SurfaceFile {
                name: name.to_string(),
                shape: sh.clone(),
                faces: Vec::new(),
                edges: EdgeChoices::default(),
            });
            out.surfaces.len() - 1
        }
        (None, None) => {
            return Err(refused(format!(
                "no surface `{name}`: a new surface needs a `shape`"
            )));
        }
    };
    if let Some(sh) = shape {
        // edge numbers belong to the old file
        if out.surfaces[i].shape != *sh {
            out.surfaces[i].edges = EdgeChoices::default();
        }
        out.surfaces[i].shape = sh.clone();
    }
    if let Some(chosen) = chosen {
        let keys: BTreeSet<[usize; 4]> = chosen.iter().map(|&f| face_key(f)).collect();
        for (k, s) in out.surfaces.iter_mut().enumerate() {
            if k != i {
                s.faces.retain(|&f| !keys.contains(&face_key(f)));
            }
        }
        out.surfaces[i].faces = chosen;
        let kept = out.surfaces[i].name.clone();
        let named = recipe::named_surfaces(&out);
        out.surfaces
            .retain(|s| s.name == kept || !s.faces.is_empty() || named.contains(&s.name));
    }
    // the analytic volume of a template no longer holds on other geometry
    change.reference_removed = file.reference.is_some();
    out.reference = None;
    Ok((out, change))
}

/// The class an engineer gives edges of a surface (virtual topology).
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum EdgeChoice {
    /// Exact: block edges follow it, nodes slide only along it.
    Keep,
    /// The grid crosses it: its two faces act as one surface.
    Relax,
    /// Back to the automatic proposal.
    Auto,
}

/// Keep, relax or give back to the automatic proposal the edges `edges`
/// of the STL or STEP surface `surface` (STEP edge numbers, STL crease
/// numbers as `block.check` lists them), or every edge between two of the
/// STEP faces `faces` (a face group the grid treats as one surface when
/// relaxed). The topology's surfaces must have been read. Returns the new
/// file and, for each edge, its class before and after.
pub fn set_edges(
    file: &TopologyFile,
    surface: &str,
    choice: EdgeChoice,
    edges: &[usize],
    faces: &[usize],
) -> Result<(TopologyFile, Value), BlockError> {
    check(file)?;
    let Some(at) = file.surfaces.iter().position(|s| s.name == surface) else {
        let known: Vec<&str> = file
            .surfaces
            .iter()
            .filter(|s| s.shape.is_mesh())
            .map(|s| s.name.as_str())
            .collect();
        return Err(refused(format!(
            "no surface `{surface}` (STL and STEP surfaces: {})",
            known.join(", ")
        )));
    };
    if !file.surfaces[at].shape.is_mesh() {
        return Err(refused(format!(
            "surface `{surface}` is analytic: only STL and STEP surfaces have edges to keep or relax"
        )));
    }
    if edges.is_empty() && faces.is_empty() {
        return Err(refused("give `edges` or `faces`"));
    }
    let t = file.topology()?;
    let report = algo::edges::report(&t);
    let Some(found) = report.iter().find(|r| r.name == surface) else {
        return Err(refused(format!("surface `{surface}` was not read")));
    };
    let step = found.step;
    let what = if step { "edge" } else { "crease" };
    for id in edges {
        if !found.edges.iter().any(|e| e.id == *id) {
            return Err(refused(format!(
                "surface `{surface}` has no {what} {id} between two of its faces (block.check lists them)"
            )));
        }
    }
    let mut chosen: Vec<usize> = edges.to_vec();
    if !faces.is_empty() {
        if !step {
            return Err(refused(
                "an STL surface has no faces to group: name its creases in `edges`",
            ));
        }
        let inside: Vec<usize> = found
            .edges
            .iter()
            .filter(|e| {
                e.faces
                    .is_some_and(|f| faces.contains(&f[0]) && faces.contains(&f[1]))
            })
            .map(|e| e.id)
            .collect();
        if inside.is_empty() {
            return Err(refused(format!(
                "no edge of surface `{surface}` lies between two of the faces {faces:?}"
            )));
        }
        chosen.extend(inside);
    }
    chosen.sort_unstable();
    chosen.dedup();
    let mut out = file.clone();
    let lists = &mut out.surfaces[at].edges;
    lists.keep.retain(|x| !chosen.contains(x));
    lists.relax.retain(|x| !chosen.contains(x));
    match choice {
        EdgeChoice::Keep => lists.keep.extend(&chosen),
        EdgeChoice::Relax => lists.relax.extend(&chosen),
        EdgeChoice::Auto => {}
    }
    lists.keep.sort_unstable();
    lists.relax.sort_unstable();
    let new_t = out.topology()?;
    let after = algo::edges::report(&new_t);
    let after = after.iter().find(|r| r.name == surface);
    let changed: Vec<Value> = chosen
        .iter()
        .map(|id| {
            let before = found.edges.iter().find(|e| e.id == *id);
            let now = after.and_then(|a| a.edges.iter().find(|e| e.id == *id));
            json!({
                "id": id,
                "before": before.map(|e| e.class.word()),
                "after": now.map(|e| e.class.word()),
                "auto": before.map(|e| e.auto.word()),
                "reason": before.map(|e| e.reason.clone()),
            })
        })
        .collect();
    Ok((
        out,
        json!({"surface": surface, "ids_are": if step { "STEP edge numbers" } else { "crease numbers of the STL" },
               "edges": changed}),
    ))
}

/// The contents of a topology for `block.list`: vertices, blocks (with
/// their names), the ties of corners, edges with their curves, laws, ways
/// and must-pass points, patches with roles, surfaces, the check.
pub fn list(file: &TopologyFile) -> Result<Value, BlockError> {
    let checked = check(file)?;
    let curve = |c: &CurveFile| match c {
        CurveFile::Line => "line",
        CurveFile::Arc { .. } => "arc",
        CurveFile::Spline { .. } => "spline",
    };
    Ok(json!({
        "vertices": file.vertices.iter().enumerate()
            .map(|(i, p)| json!({"index": i, "point": p})).collect::<Vec<_>>(),
        "blocks": file.blocks.iter().enumerate()
            .map(|(i, b)| {
                let mut v = json!({"index": i, "vertices": b.vertices, "cells": b.cells, "domain": b.domain});
                if let Some(name) = &b.name {
                    v["name"] = json!(name);
                }
                v
            })
            .collect::<Vec<_>>(),
        "ties": file.ties.iter()
            .map(|(v, t)| {
                let mut out = json!({"vertex": v});
                if let (Value::Object(o), Ok(Value::Object(t))) = (&mut out, serde_json::to_value(t)) {
                    o.extend(t);
                }
                out
            })
            .collect::<Vec<_>>(),
        "edges": file.edges.iter()
            .map(|e| {
                let mut v = json!({"vertices": e.vertices, "curve": curve(&e.curve), "distribution": e.distribution});
                if let Some(way) = &e.way {
                    v["way"] = json!(way);
                }
                if !e.must_pass.is_empty() {
                    v["must_pass"] = json!(e.must_pass);
                }
                v
            })
            .collect::<Vec<_>>(),
        "patches": file.patches.iter()
            .map(|p| json!({"name": p.name, "role": p.role, "faces": p.faces.len()}))
            .collect::<Vec<_>>(),
        "surfaces": file.surfaces.iter()
            .map(|s| json!({"name": s.name, "faces": s.faces.len()})).collect::<Vec<_>>(),
        "reference": file.reference.as_ref().map(|r| json!({"template": r.template, "analytic_volume": r.analytic_volume})),
        "proposal": file.proposal,
        "check": checked,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{TemplateConfig, template};

    fn pipe() -> TopologyFile {
        template(&TemplateConfig::PipeOgrid {
            radius: 0.05,
            length: 0.2,
            core_fraction: None,
            core_cells: 4,
            radial_cells: 3,
            axial_cells: 6,
            wall_spacing: None,
        })
        .unwrap()
    }

    /// Invariant (B3): a revolution follows block edits: a removed block
    /// leaves it and the blocks after it keep their own numbers there, a
    /// split block's new half joins it, and a triangle split of one of its
    /// blocks (which works without the revolution) is refused. Without the renumbering a revolution would hold
    /// the wrong blocks (or a missing one) after a removal.
    #[test]
    fn revolutions_follow_block_edits() {
        let mut f = pipe();
        f.revolutions = vec![crate::RevolutionFile {
            name: "rings".into(),
            point: [0.0, 0.0, 0.0],
            axis: [1.0, 0.0, 0.0],
            blocks: vec![2, 4],
        }];
        let (g, _) = apply(
            &f,
            &Edit::RemoveBlock {
                block: 1,
                patch: Some("opened".into()),
                role: None,
            },
        )
        .unwrap();
        assert_eq!(g.revolutions[0].blocks, [1, 3]);
        assert_eq!(g.blocks[1], f.blocks[2]);
        let (h, _) = apply(
            &f,
            &Edit::SplitBlock {
                block: 2,
                axis: 2,
                at: 2,
            },
        )
        .unwrap();
        let mut held = h.revolutions[0].blocks.clone();
        held.sort_unstable();
        assert!(
            held.len() > 2 && held.contains(&2) && held.contains(&4),
            "{held:?}"
        );
        // a triangle split of a held block: the wedge's working split
        let mut w = crate::fixtures::wedge();
        let split = Edit::SplitTriangle {
            block: 0,
            vertex: 1,
            along: None,
            cells: Some(3),
            stop: None,
        };
        assert!(apply(&w, &split).is_ok(), "the split itself works");
        w.revolutions = vec![crate::RevolutionFile {
            blocks: vec![0],
            ..f.revolutions[0].clone()
        }];
        let e = apply(&w, &split).unwrap_err();
        assert!(e.message.contains("revolution `rings`"), "{}", e.message);
    }

    /// Invariant (BS-04, BS-05): a count set on one edge reaches every
    /// block of its chain, so the result checks, and the cell total follows.
    #[test]
    fn a_count_follows_its_chain() {
        let f = pipe();
        // the axial edge of the core block runs from vertex slot 0 to 4
        let v = f.blocks[0].vertices;
        let (g, c) = apply(
            &f,
            &Edit::SetCount {
                edge: [v[0], v[4]],
                cells: 9,
            },
        )
        .unwrap();
        assert_eq!(c.blocks, [0, 1, 2, 3, 4]);
        assert!(g.blocks.iter().all(|b| b.cells[2] == 9));
        let cells = check(&g).unwrap()["cells"].as_u64().unwrap();
        assert_eq!(cells, 9 * (16 + 4 * 12));
        assert_eq!(g.reference, f.reference, "a count keeps the shape");
    }

    /// Invariant: a law given from the other end of an edge is stored
    /// reversed, so it means the same spacing at the same vertex; a law
    /// on a vertex pair that is no block edge is refused.
    #[test]
    fn a_law_is_stored_in_the_edge_direction() {
        let f = pipe();
        let v = f.blocks[0].vertices;
        let (g, _) = apply(
            &f,
            &Edit::SetDistribution {
                edge: [v[4], v[0]],
                distribution: DistributionFile::Geometric {
                    first: Some(0.01),
                    last: None,
                },
            },
        )
        .unwrap();
        let e = g
            .edges
            .iter()
            .find(|e| key(e.vertices[0], e.vertices[1]) == key(v[0], v[4]))
            .unwrap();
        let expected = if e.vertices == [v[4], v[0]] {
            DistributionFile::Geometric {
                first: Some(0.01),
                last: None,
            }
        } else {
            DistributionFile::Geometric {
                first: None,
                last: Some(0.01),
            }
        };
        assert_eq!(e.distribution, expected);
        let err = apply(
            &f,
            &Edit::SetDistribution {
                edge: [v[0], v[6]],
                distribution: DistributionFile::Uniform,
            },
        )
        .unwrap_err();
        assert!(err.to_string().contains("not an edge"), "{err}");
    }

    /// Invariant: moving a vertex that a projected face needs off its
    /// surface is refused by the check, nothing else changes; a move that
    /// keeps the topology valid drops the template's analytic reference.
    #[test]
    fn moves_are_checked_and_drop_the_reference() {
        let f = template(&TemplateConfig::Elbow {
            radius: 0.5,
            bend_radius: 1.5,
            angle: 90.0,
            inlet_length: 1.0,
            outlet_length: 1.0,
            core_fraction: None,
            core_cells: 4,
            radial_cells: 3,
            axial_cells: 12,
            wall_spacing: None,
        })
        .unwrap();
        // a wall vertex is a corner of a projected face
        let wall = f.surfaces[0].faces[0][0];
        let err = apply(
            &f,
            &Edit::MoveVertex {
                vertex: wall,
                to: None,
                by: Some([0.0, 0.0, 0.01]),
            },
        )
        .unwrap_err();
        assert!(err.to_string().contains("surface"), "{err}");
        // a corner of the pipe's core block is on no surface: a small move
        // inside the core keeps the topology valid
        let p = pipe();
        let core = p.blocks[0].vertices[4];
        let (g, c) = apply(
            &p,
            &Edit::MoveVertex {
                vertex: core,
                to: None,
                by: Some([0.001, 0.0, 0.0]),
            },
        )
        .unwrap();
        assert_eq!(g.vertices[core][0], p.vertices[core][0] + 0.001);
        assert!(c.reference_removed && g.reference.is_none());
        assert!(
            apply(
                &p,
                &Edit::MoveVertex {
                    vertex: 10_000,
                    to: Some([0.0; 3]),
                    by: None
                }
            )
            .is_err()
        );
    }

    /// Invariant: a patch keeps its faces when renamed or given a role; a
    /// taken name and an unknown patch are refused.
    #[test]
    fn patches_are_renamed_and_given_roles() {
        let f = pipe();
        let (g, c) = apply(
            &f,
            &Edit::SetPatch {
                name: "walls".into(),
                rename: Some("pipe_wall".into()),
                role: Some(PatchRole::Wall),
            },
        )
        .unwrap();
        assert_eq!(c.patches, ["pipe_wall"]);
        let p = g.patches.iter().find(|p| p.name == "pipe_wall").unwrap();
        assert_eq!(p.role, Some(PatchRole::Wall));
        assert_eq!(
            p.faces,
            f.patches.iter().find(|p| p.name == "walls").unwrap().faces
        );
        let taken = Edit::SetPatch {
            name: "walls".into(),
            rename: Some("inlet".into()),
            role: None,
        };
        assert!(apply(&f, &taken).is_err());
        let unknown = Edit::SetPatch {
            name: "nope".into(),
            rename: None,
            role: Some(PatchRole::Wall),
        };
        assert!(apply(&f, &unknown).is_err());
    }

    /// Invariant (BC-04): `SetFaces` neither makes nor ends a periodic
    /// pair, which takes both patches. Without the refusal the editor's
    /// gate, which leaves pairs to the whole check, would keep a file that
    /// says periodic without a partner. The other tests of the edit set
    /// plain roles only.
    #[test]
    fn set_faces_leaves_periodic_pairs_alone() {
        let f = pipe();
        let set = |role| Edit::SetFaces {
            faces: vec![f.patches.iter().find(|p| p.name == "inlet").unwrap().faces[0]],
            patch: "inlet".into(),
            role: Some(role),
            surface: None,
        };
        let e = apply_with(&f, &set(PatchRole::Periodic), Gate::Sound).unwrap_err();
        assert!(e.message.contains("periodic pairs"), "{e}");
        let mut paired = f.clone();
        for p in paired.patches.iter_mut().filter(|p| p.name == "inlet") {
            p.role = Some(PatchRole::Periodic);
            p.periodic = Some(mesh_core::patch::Pairing {
                partner: "outlet".into(),
                motion: mesh_core::patch::Motion::Translation([1.0, 0.0, 0.0]),
            });
        }
        paired.settle_version();
        let e = apply_with(&paired, &set(PatchRole::Wall), Gate::Sound).unwrap_err();
        assert!(e.message.contains("periodic pairs"), "{e}");
        assert!(apply_with(&f, &set(PatchRole::Inlet), Gate::Sound).is_ok());
    }

    fn grid_of(f: &TopologyFile) -> algo::BlockGrid {
        algo::build(&f.topology().unwrap()).unwrap()
    }

    /// The largest distance from a node of `a` to the nearest node of `b`.
    fn node_gap(a: &algo::BlockGrid, b: &algo::BlockGrid) -> f64 {
        a.points
            .iter()
            .map(|p| {
                b.points
                    .iter()
                    .map(|q| (*p - *q).length())
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    }

    /// Invariant (BS-04, BS-05): splitting a pipe O-grid block along its
    /// axis splits all five blocks of the chain, keeps the cell count, the
    /// wall projection and the volume, and puts the cut-face nodes where
    /// the unsplit grid had them (wall edges become arcs).
    #[test]
    fn a_split_follows_its_chain_and_keeps_the_grid() {
        let f = template(&TemplateConfig::PipeOgrid {
            radius: 0.05,
            length: 0.2,
            core_fraction: None,
            core_cells: 4,
            radial_cells: 5,
            axial_cells: 6,
            wall_spacing: Some(0.002),
        })
        .unwrap();
        let (g, c) = apply(
            &f,
            &Edit::SplitBlock {
                block: 2,
                axis: 2,
                at: 2,
            },
        )
        .unwrap();
        assert_eq!(g.blocks.len(), 10);
        // four core and four wall edges along the axis
        assert_eq!(c.added_vertices.len(), 8);
        let cells = |f: &TopologyFile| check(f).unwrap()["cells"].as_u64().unwrap();
        assert_eq!(cells(&g), cells(&f));
        let (before, after) = (grid_of(&f), grid_of(&g));
        let gap = node_gap(&before, &after);
        assert!(gap < 1e-9, "{gap}");
        let arcs = g
            .edges
            .iter()
            .filter(|e| matches!(e.curve, CurveFile::Arc { .. }))
            .count();
        assert!(arcs >= 4 * 3, "{arcs}");
    }

    /// Invariant: a split along a clustered direction off the middle puts
    /// every node where the unsplit grid had it (the halves' tanh laws are
    /// fitted to the measured end cells), and a split index outside the
    /// block is refused.
    #[test]
    fn a_split_keeps_the_clustering() {
        let f = template(&TemplateConfig::Channel {
            length: 1.0,
            width: 0.2,
            height: 0.1,
            cells: [8, 12, 6],
            wall_spacing: Some(0.002),
        })
        .unwrap();
        let (g, c) = apply(
            &f,
            &Edit::SplitBlock {
                block: 0,
                axis: 1,
                at: 4,
            },
        )
        .unwrap();
        assert_eq!(g.blocks.len(), 2);
        assert!(!c.fitted_edges.is_empty());
        let gap = node_gap(&grid_of(&f), &grid_of(&g));
        // a piece of a Vinokur distribution is again one, so the fitted
        // halves reproduce the nodes (measured 3e-14)
        assert!(gap < 1e-9, "{gap}");
        for at in [0, 12] {
            assert!(
                apply(
                    &f,
                    &Edit::SplitBlock {
                        block: 0,
                        axis: 1,
                        at
                    }
                )
                .is_err()
            );
        }
    }

    /// Invariant: a block added on the outlet takes the outlet face out of
    /// its patch (the empty patch is removed) and puts its open faces into
    /// the named patch; removing it again opens the face into a patch, and
    /// its now unused vertices can be removed, which gives back the cell
    /// count and vertex count of the start.
    #[test]
    fn blocks_are_added_and_removed() {
        let f = template(&TemplateConfig::Channel {
            length: 1.0,
            width: 0.2,
            height: 0.1,
            cells: [4, 3, 2],
            wall_spacing: None,
        })
        .unwrap();
        let outlet = f.patches.iter().find(|p| p.name == "outlet").unwrap().faces[0];
        // the outlet face is x = 1; the new block reaches to x = 1.5
        let v = f.blocks[0].vertices;
        let mut g = f.clone();
        let mut fresh = [0usize; 8];
        for (slot, &old) in v.iter().enumerate() {
            let p = f.vertices[old];
            if outlet.contains(&old) {
                fresh[slot] = old;
            } else {
                g = apply(
                    &g,
                    &Edit::AddVertex {
                        point: [1.5, p[1], p[2]],
                    },
                )
                .unwrap()
                .0;
                fresh[slot] = g.vertices.len() - 1;
            }
        }
        // the old block's high-x corners are the new block's low-x corners
        let mut nb = [0usize; 8];
        for (slot, corner) in nb.iter_mut().enumerate() {
            let (i, j, k) = match slot {
                0 => (0, 0, 0),
                1 => (1, 0, 0),
                2 => (1, 1, 0),
                3 => (0, 1, 0),
                4 => (0, 0, 1),
                5 => (1, 0, 1),
                6 => (1, 1, 1),
                _ => (0, 1, 1),
            };
            *corner = if i == 0 {
                v[corner_slot(1, j, k)]
            } else {
                fresh[corner_slot(0, j, k)]
            };
        }
        let refused_without_patch = apply(
            &g,
            &Edit::AddBlock {
                vertices: nb,
                cells: [2, 3, 2],
                domain: None,
                patch: None,
                role: None,
            },
        );
        assert!(refused_without_patch.is_err());
        let (h, c) = apply(
            &g,
            &Edit::AddBlock {
                vertices: nb,
                cells: [2, 3, 2],
                domain: None,
                patch: Some("extension".into()),
                role: Some(PatchRole::Wall),
            },
        )
        .unwrap();
        assert_eq!(c.removed_patches, ["outlet"]);
        assert_eq!(check(&h).unwrap()["cells"], 4 * 3 * 2 + 2 * 3 * 2);
        let (back, _) = apply(
            &h,
            &Edit::RemoveBlock {
                block: 1,
                patch: Some("outlet".into()),
                role: Some(PatchRole::Outlet),
            },
        )
        .unwrap();
        let mut back = back;
        while back.vertices.len() > f.vertices.len() {
            let last = back.vertices.len() - 1;
            back = apply(&back, &Edit::RemoveVertex { vertex: last })
                .unwrap()
                .0;
        }
        assert_eq!(check(&back).unwrap()["cells"], check(&f).unwrap()["cells"]);
        assert!(
            apply(&back, &Edit::RemoveVertex { vertex: 0 }).is_err(),
            "a used vertex stays"
        );
        assert!(
            apply(
                &back,
                &Edit::RemoveBlock {
                    block: 0,
                    patch: None,
                    role: None
                }
            )
            .is_err()
        );
    }

    /// The largest distance of a node on patch `name` of `a` to the
    /// nearest node of `b`.
    fn patch_gap(f: &TopologyFile, a: &algo::BlockGrid, b: &algo::BlockGrid, name: &str) -> f64 {
        let patch = f.patches.iter().position(|p| p.name == name).unwrap();
        let ids: BTreeSet<usize> = a
            .boundary
            .iter()
            .filter(|(_, p, _)| *p == patch)
            .flat_map(|(q, _, _)| *q)
            .collect();
        ids.iter()
            .map(|&i| {
                b.points
                    .iter()
                    .map(|q| (a.points[i] - *q).length())
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    }

    /// Invariant: splitting the airfoil C-grid's front block along the wall
    /// keeps the spline wall's own points in each half and fits the halves'
    /// laws by arc length, so the wall nodes stay (measured 1.5e-8 chords).
    /// Interior nodes follow the TFI of the new blocks, which is not the
    /// TFI of the whole: they move by up to 5.0e-2 chords on the airfoil,
    /// at 2 chords from it, where its cells are 1.2 to 2.3 chords tall
    /// (2.2e-3 before the wall cell was held on every grid line: the cut
    /// gets a geometric law from the wall cell for its own length, while
    /// the line it replaces keeps the interpolation's spacing with its wall
    /// cell set, and the two differ inside), and, on the elbow,
    /// the projected wall face interiors slide along the torus by 4.8e-5
    /// (radius 0.5), all measured.
    #[test]
    fn curved_walls_survive_a_split() {
        let airfoil = template(&TemplateConfig::AirfoilCgrid {
            naca: Some("2412".into()),
            coordinates: None,
            chord: 1.0,
            span: 0.1,
            farfield: 5.0,
            wake_length: 5.0,
            surface_cells: 40,
            normal_cells: 12,
            wake_cells: 10,
            span_cells: 1,
            wall_spacing: 2e-3,
            leading_edge_spacing: None,
            trailing_edge_spacing: None,
        })
        .unwrap();
        let (g, _) = apply(
            &airfoil,
            &Edit::SplitBlock {
                block: 0,
                axis: 0,
                at: 11,
            },
        )
        .unwrap();
        assert_eq!(g.blocks.len(), 7);
        let (a, b) = (grid_of(&airfoil), grid_of(&g));
        let wall = patch_gap(&airfoil, &a, &b, "airfoil_wall");
        let all = node_gap(&a, &b);
        assert!(wall < 1e-7, "{wall}");
        assert!(all < 6e-2, "{all}");

        let elbow = template(&TemplateConfig::Elbow {
            radius: 0.5,
            bend_radius: 1.5,
            angle: 90.0,
            inlet_length: 1.0,
            outlet_length: 1.0,
            core_fraction: None,
            core_cells: 4,
            radial_cells: 3,
            axial_cells: 24,
            wall_spacing: None,
        })
        .unwrap();
        let (g, _) = apply(
            &elbow,
            &Edit::SplitBlock {
                block: 0,
                axis: 0,
                at: 3,
            },
        )
        .unwrap();
        let (a, b) = (grid_of(&elbow), grid_of(&g));
        let all = node_gap(&a, &b);
        assert!(all < 1e-4, "{all}");
    }

    /// Invariant (B2, BS-07): `set_surface` moves faces between surfaces
    /// (a surface left without faces goes), removes a surface by its name
    /// alone, refuses a new surface without faces or shape and an unknown
    /// patch, and drops the template's analytic volume.
    #[test]
    fn surfaces_are_set_moved_and_removed() {
        let f = pipe();
        let name = f.surfaces[0].name.clone();
        let wall = f.patches.iter().find(|p| p.name == "walls").unwrap();
        let shape = f.surfaces[0].shape.clone();
        // the same wall faces on a second, equal cylinder: the first goes
        let (g, c) = set_surface(&f, "copy", Some(&shape), Some("walls"), None).unwrap();
        assert_eq!(g.surfaces.len(), 1);
        assert_eq!(g.surfaces[0].name, "copy");
        assert_eq!(g.surfaces[0].faces.len(), wall.faces.len());
        assert!(c.reference_removed && g.reference.is_none());
        check(&g).unwrap();
        // the name alone removes it
        let (h, _) = set_surface(&g, "copy", None, None, None).unwrap();
        assert!(h.surfaces.is_empty());
        let e = set_surface(&f, "new", Some(&shape), None, None).unwrap_err();
        assert!(e.message.contains("needs its faces"), "{}", e.message);
        let e = set_surface(&f, "new", None, Some("walls"), None).unwrap_err();
        assert!(e.message.contains("needs a `shape`"), "{}", e.message);
        let e = set_surface(&f, &name, None, Some("wal"), None).unwrap_err();
        assert!(e.message.contains("no patch `wal`"), "{}", e.message);
    }

    /// A file without vertices or blocks, as the blocking editor starts one.
    fn empty() -> TopologyFile {
        serde_json::from_value(json!({
            "format": crate::TOPOLOGY_FORMAT,
            "format_version": "1.0",
            "vertices": [],
            "blocks": [],
            "patches": []
        }))
        .unwrap()
    }

    /// The eight corners of the unit cube at `x0` in KoflCraft's order:
    /// counter-clockwise about k, bottom first.
    fn cube_corners(x0: f64) -> [[f64; 3]; 8] {
        [
            [x0, 0.0, 0.0],
            [x0 + 1.0, 0.0, 0.0],
            [x0 + 1.0, 1.0, 0.0],
            [x0, 1.0, 0.0],
            [x0, 0.0, 1.0],
            [x0 + 1.0, 0.0, 1.0],
            [x0 + 1.0, 1.0, 1.0],
            [x0, 1.0, 1.0],
        ]
    }

    /// `f` with a unit cube at `x0` added corner by corner and as a block
    /// whose faces go to the patch `walls`, all with the editor's gate.
    fn add_cube(mut f: TopologyFile, x0: f64) -> TopologyFile {
        let first = f.vertices.len();
        for point in cube_corners(x0) {
            f = apply_with(&f, &Edit::AddVertex { point }, Gate::Sound)
                .unwrap()
                .0;
        }
        let vertices: [usize; 8] = std::array::from_fn(|i| first + i);
        let add = Edit::AddBlock {
            vertices,
            cells: [2, 2, 2],
            domain: None,
            patch: Some("walls".into()),
            role: None,
        };
        apply_with(&f, &add, Gate::Sound).unwrap().0
    }

    /// Invariant (MurmelCraft BE-40, card 5 of prototype round 4 "Warn,
    /// never refuse"): with `Gate::Sound` an edit stands where the whole
    /// check would refuse it, and the check still finds what is wrong; the
    /// strict `apply` refuses as before. An empty file takes its first
    /// corner, a block turned inside out by a move can be moved back, a
    /// split still asks the whole check, and a file whose block names a
    /// vertex that does not exist is refused by both gates. Breaks when
    /// the editor's gate runs the whole check (no corner in an empty file,
    /// a drag that folds a block sticks) or lets a broken index through
    /// (an edit would index out of range).
    #[test]
    fn the_editor_gate_lets_an_edit_stand_and_the_check_finds_the_rest() {
        let f = empty();
        let add = Edit::AddVertex {
            point: [0.0, 0.0, 0.0],
        };
        let e = apply(&f, &add).unwrap_err();
        assert!(e.message.contains("no blocks"), "{}", e.message);
        let (g, c) = apply_with(&f, &add, Gate::Sound).unwrap();
        assert_eq!(g.vertices, vec![[0.0, 0.0, 0.0]]);
        assert_eq!(c.added_vertices, vec![0]);
        assert!(check(&g).is_err(), "a corner alone is no blocking yet");

        let cube = add_cube(empty(), 0.0);
        check(&cube).unwrap();
        assert_eq!(cube.patches[0].faces.len(), 6);
        // corner 1 dragged through the opposite face: the block is inside out
        let fold = Edit::MoveVertex {
            vertex: 1,
            to: Some([-0.5, 0.0, 0.0]),
            by: None,
        };
        let e = apply(&cube, &fold).unwrap_err();
        assert!(e.message.contains("right-handed"), "{}", e.message);
        let (folded, _) = apply_with(&cube, &fold, Gate::Sound).unwrap();
        let e = check(&folded).unwrap_err();
        assert!(e.message.contains("right-handed"), "{}", e.message);
        // the strict gate refuses even the move back; the editor's takes it
        let back = Edit::MoveVertex {
            vertex: 1,
            to: Some([1.0, 0.0, 0.0]),
            by: None,
        };
        assert!(apply(&folded, &back).is_err());
        let (again, _) = apply_with(&folded, &back, Gate::Sound).unwrap();
        check(&again).unwrap();
        assert_eq!(again, cube);
        // a split cuts along chains: it still asks the whole check
        let split = Edit::SplitBlock {
            block: 0,
            axis: 0,
            at: 1,
        };
        assert!(apply_with(&folded, &split, Gate::Sound).is_err());
        assert!(apply_with(&cube, &split, Gate::Sound).is_ok());
        // a broken index is refused by both gates
        let mut broken = cube.clone();
        broken.blocks[0].vertices[7] = 99;
        for gate in [Gate::Check, Gate::Sound] {
            assert!(apply_with(&broken, &add, gate).is_err());
        }
        let e = sound(&broken).unwrap_err();
        assert!(e.message.contains("vertex 99"), "{}", e.message);
    }

    /// Invariant (MurmelCraft BE-26, the weld of the blocking editor): a
    /// weld of four corner pairs joins two blocks at one face: the
    /// welded vertices go, the others are numbered down, the face is
    /// shared and leaves the patch, and the result passes the whole check
    /// (so the strict `apply` takes it too). The kept vertex keeps its
    /// tie; the welded vertex's tie goes. Refused: a weld that would
    /// collapse a block, a vertex welded twice, a vertex welded and welded
    /// onto, a vertex onto itself, a missing vertex. Breaks when a face
    /// brought together stays in its patch (the check refuses a shared
    /// face on a patch) or when indices after a removed vertex are not
    /// moved down.
    #[test]
    fn a_weld_joins_two_blocks_at_a_face() {
        let two = add_cube(add_cube(empty(), 0.0), 1.0);
        assert_eq!(two.vertices.len(), 16);
        assert_eq!(two.patches[0].faces.len(), 12);
        check(&two).unwrap();
        // the second cube's face at x = 1 (its corners 0, 3, 4, 7) onto the
        // first cube's (its corners 1, 2, 5, 6)
        let pairs = vec![[8, 1], [11, 2], [12, 5], [15, 6]];
        let mut tied = two.clone();
        tied.surfaces.push(SurfaceFile {
            name: "wall".into(),
            shape: SurfaceShape::Stl {
                file: "wall.stl".into(),
                patch_map: None,
                patches: Vec::new(),
            },
            faces: Vec::new(),
            edges: EdgeChoices::default(),
        });
        tied.format_version = "1.3".into();
        let wall = Tie::Wall {
            surface: "wall".into(),
        };
        tied.ties.insert(1, wall.clone());
        tied.ties.insert(8, wall.clone());
        tied.ties.insert(13, wall.clone());
        let (w, c) = apply_with(
            &tied,
            &Edit::WeldVertices {
                pairs: pairs.clone(),
            },
            Gate::Sound,
        )
        .unwrap();
        assert_eq!(w.vertices.len(), 12);
        assert_eq!(c.blocks, vec![0, 1]);
        assert_eq!(c.vertices, vec![15, 12, 11, 8]);
        // the second block's corners are the first block's face and its own
        // far corners, numbered down past the four removed vertices
        assert_eq!(w.blocks[1].vertices, [1, 8, 9, 2, 5, 10, 11, 6]);
        assert_eq!(w.vertices[8], [2.0, 0.0, 0.0]);
        assert_eq!(w.patches[0].faces.len(), 10);
        // vertex 1 kept its tie, vertex 8 (welded) lost its own, and vertex
        // 13 is vertex 10 now
        assert_eq!(w.ties.get(&1), Some(&wall));
        assert_eq!(w.ties.get(&10), Some(&wall));
        assert_eq!(w.ties.len(), 2);
        // the strict gate takes the weld too (without the unread wall): the
        // result is a valid topology with one shared face
        let (strict, _) = apply(&two, &Edit::WeldVertices { pairs }).unwrap();
        assert_eq!(strict.blocks, w.blocks);
        let checked = check(&strict).unwrap();
        assert_eq!(checked["shared_block_faces"], json!(1));
        // refusals
        let weld = |pairs: Vec<[usize; 2]>| {
            apply_with(&two, &Edit::WeldVertices { pairs }, Gate::Sound)
                .unwrap_err()
                .message
        };
        assert!(weld(vec![[0, 1]]).contains("on one point"));
        assert!(weld(vec![[8, 1], [8, 2]]).contains("welded twice"));
        assert!(weld(vec![[8, 1], [1, 2]]).contains("welded and welded onto"));
        assert!(weld(vec![[3, 3]]).contains("onto itself"));
        assert!(weld(vec![[3, 99]]).contains("does not exist"));
        assert!(weld(Vec::new()).contains("at least one pair"));
    }
}
