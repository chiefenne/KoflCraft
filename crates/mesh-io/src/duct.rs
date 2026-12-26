use crate::handoff::{HandoffError, HandoffMesh, patches_from_names};
use crate::msh::{GmshVersion, Model};
use crate::rings::Rings;
use crate::{end_array, end_vtu, start_array, vtu_points, write_array, write_ids};
use mesh_algorithms::duct::{BoundaryFace, Cell, DuctMesh, Element, FaceKey, KeyMap, KeySet};
use mesh_core::geometry::Vec3;
use std::collections::HashMap;
use std::io::{self, Write};

pub fn volume(mesh: &DuctMesh, out: &mut dyn Write) -> io::Result<()> {
    vtu_points(&mesh.points, mesh.cells.len(), out)?;
    start_array(out, "Int64", "connectivity")?;
    let mut offsets = Vec::with_capacity(mesh.cells.len());
    let mut n = 0;
    for cell in &mesh.cells {
        let nodes = cell.element.nodes();
        write_ids(out, nodes, false)?;
        writeln!(out)?;
        n += nodes.len();
        offsets.push(n);
    }
    end_array(out)?;
    write_array(out, "offsets", &offsets)?;
    start_array(out, "UInt8", "types")?;
    for cell in &mesh.cells {
        writeln!(
            out,
            "{}",
            match cell.element {
                Element::Tet(_) => 10,
                Element::Wedge(_) => 13,
                Element::Polyhedron(_) => 42,
            }
        )?;
    }
    end_array(out)?;
    if mesh
        .cells
        .iter()
        .any(|c| matches!(c.element, Element::Polyhedron(_)))
    {
        start_array(out, "Int64", "faces")?;
        let mut offset = 0_i64;
        let mut face_offsets = Vec::with_capacity(mesh.cells.len());
        for cell in &mesh.cells {
            let Element::Polyhedron(ref p) = cell.element else {
                face_offsets.push(-1);
                continue;
            };
            write!(out, "{}", p.faces.len())?;
            offset += 1;
            for f in p.faces.iter() {
                let f = &f.to_vec();
                write!(out, " {} ", f.len())?;
                write_ids(out, f, false)?;
                offset += 1 + f.len() as i64;
            }
            writeln!(out)?;
            face_offsets.push(offset);
        }
        end_array(out)?;
        start_array(out, "Int64", "faceoffsets")?;
        for end in face_offsets {
            writeln!(out, "{end}")?;
        }
        end_array(out)?;
    }
    writeln!(out, "</Cells>\n<CellData Scalars=\"LayerIndex\">")?;
    write_array(
        out,
        "LayerIndex",
        &mesh.cells.iter().map(|c| c.layer).collect::<Vec<_>>(),
    )?;
    write_array(
        out,
        "RegionId",
        &mesh.cells.iter().map(|c| c.region).collect::<Vec<_>>(),
    )?;
    writeln!(out, "</CellData>")?;
    end_vtu(out)
}

pub fn patch(mesh: &DuctMesh, tag: usize, out: &mut dyn Write) -> io::Result<()> {
    let faces = mesh
        .boundary
        .iter()
        .filter(|f| f.patch == tag)
        .map(|f| (f.nodes.as_slice(), f.owner, mesh.cells[f.owner].layer));
    crate::viewer::write_boundary_vtu(&mesh.points, tag, faces, out)
}

/// Triangles of a polygon face for Gmsh, in the ring's orientation: the
/// end triangles of the poly-prism wedges where the face is a prism cap (so
/// both sides of the face split it alike), otherwise a fan from a centre
/// point shared by both sides.
struct Splits {
    caps: KeyMap<Vec<[usize; 3]>>,
    /// Faces fanned from a centre although they have at most four corners:
    /// one of each pair of a cell's faces that share more than one edge.
    /// Cones over both faces would be two elements sharing two faces.
    folds: KeySet,
    centres: KeyMap<usize>,
}

impl Splits {
    /// `natives`: per cell, whether it is written as its native prisms.
    fn new(mesh: &DuctMesh, natives: &[bool]) -> Self {
        // Only boundary faces and faces of general polyhedra are ever split,
        // so only those can be caps.
        let general = |id: usize| match &mesh.cells[id].element {
            Element::Polyhedron(p) if !natives[id] => Some(p),
            _ => None,
        };
        let mut asked = KeySet::default();
        asked.extend(mesh.boundary.iter().map(|f| FaceKey::new(&f.nodes)));
        for id in 0..mesh.cells.len() {
            if let Some(p) = general(id) {
                asked.extend(p.faces.iter().map(|f| FaceKey::new(&f.to_vec())));
            }
        }
        let mut caps = KeyMap::default();
        for (id, cell) in mesh.cells.iter().enumerate() {
            if let Element::Polyhedron(p) = &cell.element
                && natives[id]
                && let Some(wedges) = &p.prism
            {
                let ends: Vec<[usize; 3]> = wedges
                    .iter()
                    .flat_map(|w| [[w[0], w[1], w[2]], [w[3], w[4], w[5]]])
                    .collect();
                for face in p.faces.iter() {
                    let face = &face.to_vec();
                    let key = FaceKey::new(face);
                    if !asked.contains(&key) {
                        continue;
                    }
                    let tris = end_triangles(&ends, face);
                    if !tris.is_empty() {
                        caps.insert(key, tris);
                    }
                }
            }
        }
        let pairs: Vec<(usize, Vec<(usize, usize)>)> = (0..mesh.cells.len())
            .filter_map(|id| general(id).map(|p| (id, folded_pairs(&p.faces.to_vecs()))))
            .filter(|(_, pairs)| !pairs.is_empty())
            .collect();
        // faces of tetrahedra, wedges and wall columns keep their shape
        let mut wanted = KeySet::default();
        for (id, list) in &pairs {
            if let Some(p) = general(*id) {
                let faces = p.faces.to_vecs();
                for &(i, j) in list {
                    wanted.insert(FaceKey::new(&faces[i]));
                    wanted.insert(FaceKey::new(&faces[j]));
                }
            }
        }
        let mut fixed = KeySet::default();
        let mut keep = |ring: &[usize]| {
            let key = FaceKey::new(ring);
            if wanted.contains(&key) {
                fixed.insert(key);
            }
        };
        if !wanted.is_empty() {
            for (id, cell) in mesh.cells.iter().enumerate() {
                match &cell.element {
                    Element::Tet(n) => {
                        for f in [[0, 1, 2], [0, 1, 3], [1, 2, 3], [0, 2, 3]] {
                            keep(&f.map(|i| n[i]));
                        }
                    }
                    Element::Wedge(n) => {
                        for f in [[0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]] {
                            keep(&f.map(|i| n[i]));
                        }
                    }
                    Element::Polyhedron(p) if natives[id] => {
                        for f in p.faces.iter() {
                            keep(&f.to_vec());
                        }
                    }
                    Element::Polyhedron(_) => {}
                }
            }
        }
        let mut folds = KeySet::default();
        for (id, list) in pairs {
            let Some(p) = general(id) else {
                continue;
            };
            let faces = p.faces.to_vecs();
            for (i, j) in list {
                let (fi, fj) = (&faces[i], &faces[j]);
                let fanned = |f: &Vec<usize>| {
                    let key = FaceKey::new(f);
                    f.len() > 4 || caps.contains_key(&key) || folds.contains(&key)
                };
                if fanned(fi) || fanned(fj) {
                    continue;
                }
                if let Some(f) = [fi, fj]
                    .into_iter()
                    .find(|f| !fixed.contains(&FaceKey::new(f)))
                {
                    folds.insert(FaceKey::new(f));
                }
            }
        }
        Self {
            caps,
            folds,
            centres: KeyMap::default(),
        }
    }

    /// Whether a face is split: tiled by the end triangles of a native layer cell
    /// (a quadrilateral cap of a wall column is two triangles, not a quad), or
    /// a fold (see `folds`).
    fn is_cap(&self, ring: &[usize]) -> bool {
        let key = FaceKey::new(ring);
        self.caps.contains_key(&key) || self.folds.contains(&key)
    }

    fn split(&mut self, points: &mut Vec<Vec3>, ring: &[usize]) -> Vec<[usize; 3]> {
        let key = FaceKey::new(ring);
        if let Some(tris) = self.caps.get(&key) {
            let n = newell(points, ring);
            return tris
                .iter()
                .map(|&[a, b, c]| {
                    if (points[b] - points[a]).cross(points[c] - points[a]).dot(n) < 0.0 {
                        [a, c, b]
                    } else {
                        [a, b, c]
                    }
                })
                .collect();
        }
        let centre = *self.centres.entry(key).or_insert_with(|| {
            let c = ring.iter().fold(Vec3::ZERO, |s, &v| s + points[v]) / ring.len() as f64;
            points.push(c);
            points.len() - 1
        });
        (0..ring.len())
            .map(|k| [centre, ring[k], ring[(k + 1) % ring.len()]])
            .collect()
    }
}

/// The pairs of a cell's faces that share more than one edge (in face
/// order): a vertex between them belongs to no other face of the cell.
fn folded_pairs(faces: &[Vec<usize>]) -> Vec<(usize, usize)> {
    let mut first: HashMap<(usize, usize), usize> = HashMap::new();
    let mut shared: std::collections::BTreeMap<(usize, usize), usize> =
        std::collections::BTreeMap::new();
    for (i, f) in faces.iter().enumerate() {
        for k in 0..f.len() {
            let (a, b) = (f[k], f[(k + 1) % f.len()]);
            let edge = (a.min(b), a.max(b));
            if let Some(&j) = first.get(&edge) {
                *shared.entry((j, i)).or_insert(0) += 1;
            } else {
                first.insert(edge, i);
            }
        }
    }
    shared
        .into_iter()
        .filter(|&(_, n)| n > 1)
        .map(|(pair, _)| pair)
        .collect()
}

/// The end triangles of a cell's wedges that lie in one of its faces.
fn end_triangles(ends: &[[usize; 3]], face: &[usize]) -> Vec<[usize; 3]> {
    ends.iter()
        .filter(|t| t.iter().all(|v| face.contains(v)))
        .copied()
        .collect()
}

/// A layer cell that can be written as its native Gmsh prisms: every face
/// is a wedge side (a quadrilateral) or exactly tiled by wedge end
/// triangles. A wall column qualifies; a split cap, whose faces carry core
/// vertices that are no wedge corners, does not.
fn native(p: &mesh_algorithms::duct::Polyhedron) -> bool {
    let Some(wedges) = &p.prism else {
        return false;
    };
    let ends: Vec<[usize; 3]> = wedges
        .iter()
        .flat_map(|w| [[w[0], w[1], w[2]], [w[3], w[4], w[5]]])
        .collect();
    p.faces.iter().all(|f| {
        let tris = end_triangles(&ends, &f.to_vec()).len();
        tris + 2 == f.len() || (f.len() == 4 && tris == 0)
    })
}

fn sorted(ring: &[usize]) -> Vec<usize> {
    let mut k = ring.to_vec();
    k.sort_unstable();
    k
}

fn newell(points: &[Vec3], ring: &[usize]) -> Vec3 {
    let mut n = Vec3::ZERO;
    for k in 0..ring.len() {
        let (a, b) = (points[ring[k]], points[ring[(k + 1) % ring.len()]]);
        n = n + Vec3::new(
            (a.y - b.y) * (a.z + b.z),
            (a.z - b.z) * (a.x + b.x),
            (a.x - b.x) * (a.y + b.y),
        );
    }
    n
}

pub fn gmsh(mesh: &DuctMesh, version: GmshVersion, out: &mut dyn Write) -> io::Result<()> {
    let mut points = mesh.points.clone();
    let natives: Vec<bool> = mesh
        .cells
        .iter()
        .map(|c| matches!(&c.element, Element::Polyhedron(p) if native(p)))
        .collect();
    let mut apexes = Vec::with_capacity(mesh.cells.len());
    for (cell, &native) in mesh.cells.iter().zip(&natives) {
        apexes.push(match &cell.element {
            Element::Polyhedron(p) if !native => Some(p.cone_apex.unwrap_or_else(|| {
                points.push(p.interior);
                points.len() - 1
            })),
            _ => None,
        });
    }
    // polygons beyond quadrilaterals are split into triangles first
    let mut splits = Splits::new(mesh, &natives);
    let mut boundary_split = Vec::with_capacity(mesh.boundary.len());
    for face in &mesh.boundary {
        let split = face.nodes.len() > 4 || splits.is_cap(&face.nodes);
        boundary_split.push(split.then(|| splits.split(&mut points, &face.nodes)));
    }
    let mut cell_split = Vec::with_capacity(mesh.cells.len());
    for (cell, &native) in mesh.cells.iter().zip(&natives) {
        cell_split.push(match &cell.element {
            Element::Polyhedron(p) if !native => p
                .faces
                .iter()
                .map(|f| f.to_vec())
                .map(|f| (f.len() > 4 || splits.is_cap(&f)).then(|| splits.split(&mut points, &f)))
                .collect(),
            _ => Vec::new(),
        });
    }
    let mut model = Model::new(points);
    let used = used_patches(mesh);
    for &tag in &used {
        model.group(2, tag, &mesh.patches[tag - 1].0);
    }
    // the classic duct keeps physical groups 1 to 3 and fluid 4
    let fluid = used.last().copied().unwrap_or(0).max(3) + 1;
    model.group(3, fluid, "fluid");
    for (face, split) in mesh.boundary.iter().zip(&boundary_split) {
        match split {
            Some(tris) => {
                for t in tris {
                    model.element(2, face.patch, face.patch, t)?;
                }
            }
            None => {
                let kind = if face.nodes.len() == 3 { 2 } else { 3 };
                model.element(kind, face.patch, face.patch, &face.nodes)?;
            }
        }
    }
    let polyhedral = mesh
        .cells
        .iter()
        .any(|c| matches!(c.element, Element::Polyhedron(_)));
    for (parent, c) in mesh.cells.iter().enumerate() {
        let entity = c.region + 1;
        let parent_id = polyhedral.then_some(parent);
        match &c.element {
            Element::Tet(n) => model.element_of(4, fluid, entity, n, parent_id)?,
            Element::Wedge(n) => model.element_of(6, fluid, entity, n, parent_id)?,
            Element::Polyhedron(p) if natives[parent] => {
                for w in p.prism.iter().flatten() {
                    model.element_of(6, fluid, entity, w, parent_id)?;
                }
            }
            Element::Polyhedron(p) => {
                let apex = apexes[parent].expect("apex of a general polyhedron");
                for (face, split) in p.faces.to_vecs().iter().zip(&cell_split[parent]) {
                    if face.contains(&apex) {
                        continue;
                    }
                    match split {
                        Some(tris) => {
                            for t in tris {
                                model.element_of(
                                    4,
                                    fluid,
                                    entity,
                                    &[t[2], t[1], t[0], apex],
                                    parent_id,
                                )?;
                            }
                        }
                        None => {
                            let mut nodes: Vec<usize> = face.iter().rev().copied().collect();
                            nodes.push(apex);
                            let kind = if face.len() == 3 { 4 } else { 7 };
                            model.element_of(kind, fluid, entity, &nodes, parent_id)?;
                        }
                    }
                }
            }
        }
    }
    model.write(version, out)
}

/// The duct as the FoehnCraft hand-off mesh: tetrahedra, wedges and
/// polyhedra as face rings, patches inlet, outlet, walls; one zone `fluid`
/// (the regions of the partition are a construction aid, not cell zones).
pub fn handoff(mesh: &DuctMesh) -> Result<HandoffMesh, HandoffError> {
    handoff_zoned(mesh, None, vec!["fluid".to_string()])
}

/// [`handoff`] of a mesh that nothing reads afterwards, see
/// [`into_handoff_zoned`].
pub fn into_handoff(mesh: DuctMesh) -> Result<HandoffMesh, HandoffError> {
    into_handoff_zoned(mesh, None, vec!["fluid".to_string()])
}

/// [`handoff`] with a cell zone per cell (`cell_zone[c]` indexes `zones`);
/// `None` puts every cell in `zones[0]`.
pub fn handoff_zoned(
    mesh: &DuctMesh,
    cell_zone: Option<&[usize]>,
    zones: Vec<String>,
) -> Result<HandoffMesh, HandoffError> {
    if cell_zone.is_some_and(|z| z.len() != mesh.cells.len()) {
        return Err(HandoffError("one zone per cell is needed".into()));
    }
    let rings = cell_rings(&mesh.cells, corner_counts(&mesh.cells))?;
    from_rings(mesh, mesh.points.clone(), rings, cell_zone, zones)
}

/// [`handoff_zoned`] of a mesh that nothing reads afterwards: a cell goes
/// as soon as its faces are in the hand-off. [`handoff_zoned`] has the mesh
/// and a copy of all its faces at once.
pub fn into_handoff_zoned(
    mut mesh: DuctMesh,
    cell_zone: Option<&[usize]>,
    zones: Vec<String>,
) -> Result<HandoffMesh, HandoffError> {
    if cell_zone.is_some_and(|z| z.len() != mesh.cells.len()) {
        return Err(HandoffError("one zone per cell is needed".into()));
    }
    let cells = std::mem::take(&mut mesh.cells);
    let counts = corner_counts(&cells);
    let rings = cell_rings(cells, counts)?;
    let points = std::mem::take(&mut mesh.points);
    from_rings(&mesh, points, rings, cell_zone, zones)
}

/// The numbers of cells, of face rings and of their corners.
fn corner_counts(cells: &[Cell]) -> [usize; 3] {
    let mut counts = [cells.len(), 0, 0];
    for cell in cells {
        let (rings, corners) = match &cell.element {
            Element::Polyhedron(p) => (p.faces.len(), p.faces.corners().len()),
            Element::Tet(_) => (4, 12),
            Element::Wedge(_) => (5, 18),
        };
        counts[1] += rings;
        counts[2] += corners;
    }
    counts
}

/// The face rings of all cells in one block, with room for `counts`.
fn cell_rings(
    cells: impl IntoIterator<Item = impl std::borrow::Borrow<Cell>>,
    counts: [usize; 3],
) -> Result<Rings, HandoffError> {
    let mut rings = Rings::with_capacity(counts[0], counts[1], counts[2]);
    for cell in cells {
        match &cell.borrow().element {
            Element::Polyhedron(p) => rings.push_faces(&p.faces)?,
            native => {
                for ring in native_faces(native) {
                    rings.push(ring)?;
                }
            }
        }
        rings.end_cell()?;
    }
    Ok(rings)
}

/// The face rings of a tetrahedron or a wedge (none for a polyhedron,
/// which lists its own).
fn native_faces(element: &Element) -> Vec<Vec<usize>> {
    match element {
        Element::Tet(n) => [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]]
            .iter()
            .map(|f| f.iter().map(|&i| n[i]).collect())
            .collect(),
        Element::Wedge(n) => {
            let tri = [[0, 2, 1], [3, 4, 5]];
            let quad = [[0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]];
            tri.iter()
                .map(|f| f.iter().map(|&i| n[i]).collect())
                .chain(quad.iter().map(|f| f.iter().map(|&i| n[i]).collect()))
                .collect()
        }
        Element::Polyhedron(_) => Vec::new(),
    }
}

/// The hand-off of `mesh` from its points and the face rings of its cells:
/// the boundary faces and patch names are read from `mesh`, its points and
/// cells are not.
fn from_rings(
    mesh: &DuctMesh,
    points: Vec<Vec3>,
    mut rings: Rings,
    cell_zone: Option<&[usize]>,
    zones: Vec<String>,
) -> Result<HandoffMesh, HandoffError> {
    rings.outward(&points)?;
    let used = used_patches(mesh);
    // patch id to the index among the patches in use
    let index = |id: usize| {
        used.binary_search(&id)
            .map_err(|_| HandoffError(format!("boundary face on unknown patch {id}")))
    };
    let Boundary { pieces, merged } = merge_boundary(&mut rings, &points, &mesh.boundary);
    let boundary = pieces
        .into_iter()
        .map(|(ring, id)| Ok((ring, index(id)?)))
        .collect::<Result<Vec<_>, HandoffError>>()?;
    let merged = merged
        .into_iter()
        .map(|(id, cell, ring)| Ok((index(id)?, cell, ring)))
        .collect::<Result<Vec<_>, HandoffError>>()?;
    let names: Vec<&str> = used
        .iter()
        .map(|&t| mesh.patches[t - 1].0.as_str())
        .collect();
    let mut patches = patches_from_names(&names);
    for (patch, &t) in patches.iter_mut().zip(&used) {
        patch.role = crate::handoff::PatchRole::from_name(&mesh.patches[t - 1].1);
    }
    let cell_zone = cell_zone.map_or_else(|| vec![0; rings.cell_count()], <[usize]>::to_vec);
    HandoffMesh::from_rings(points, rings, cell_zone, zones, &boundary, merged, patches)
}

/// The patch ids that have boundary faces, ascending; every one must be
/// named in `mesh.patches`.
fn used_patches(mesh: &DuctMesh) -> Vec<usize> {
    let mut used: Vec<usize> = mesh
        .boundary
        .iter()
        .map(|f| f.patch)
        .filter(|&p| p >= 1 && p <= mesh.patches.len())
        .collect();
    used.sort_unstable();
    used.dedup();
    used
}

/// Boundary faces of one cell on one patch, merged into one polygon where
/// they form a single loop, as the hand-off already does for the faces two
/// cells share. A wide wall-layer cell then has one wall face whose centroid
/// lies over the cell's, instead of many small ones beside it. A cell at
/// an edge of the wall has faces on both sides of the edge: they merge
/// into one polygon per flat side. The rings of the pieces of a merged face
/// are left out of `rings`.
fn merge_boundary(rings: &mut Rings, points: &[Vec3], boundary: &[BoundaryFace]) -> Boundary {
    let block = rings;
    type Key = (usize, usize);
    type Rings<'a> = Vec<&'a Vec<usize>>;
    let mut by_cell: std::collections::BTreeMap<(usize, usize), Vec<&Vec<usize>>> =
        std::collections::BTreeMap::new();
    for f in boundary {
        by_cell
            .entry((f.owner, f.patch))
            .or_default()
            .push(&f.nodes);
    }
    // per set of pieces: the cell and the patch, and the pieces
    let mut groups: Vec<(Key, Rings)> = Vec::with_capacity(by_cell.len());
    for (key, rings) in by_cell {
        let whole = rings.len() < 2
            || single_loop(&rings).is_some_and(|ring| planar(points, &ring, &rings));
        if whole {
            groups.push((key, rings));
        } else {
            groups.extend(flat_sets(points, &rings).into_iter().map(|set| (key, set)));
        }
    }
    // the merged loop of each group, where there is one
    let merged: Vec<Option<Vec<usize>>> = groups
        .iter()
        .map(|(_, rings)| {
            (rings.len() > 1)
                .then(|| single_loop(rings))
                .flatten()
                .filter(|ring| planar(points, ring, rings))
        })
        .collect();
    // A merged loop drops the inner points of its pieces. On a
    // zero-thickness shell whose inner points are doubled but whose free
    // edge is not, the loops of the two sides can then be one ring: keep
    // the pieces of every group whose loop would meet another face.
    let mut count: HashMap<Vec<usize>, usize> = HashMap::new();
    for ((_, rings), m) in groups.iter().zip(&merged) {
        match m {
            Some(ring) => *count.entry(sorted(ring)).or_default() += 1,
            None => {
                for r in rings {
                    *count.entry(sorted(r)).or_default() += 1;
                }
            }
        }
    }
    let mut out = Boundary::default();
    let mut dropped = Vec::new();
    let mut face = Vec::new();
    for (((owner, patch), rings), m) in groups.into_iter().zip(merged) {
        let Some(mut ring) = m.filter(|ring| count[&sorted(ring)] == 1) else {
            (out.pieces).extend(rings.into_iter().map(|r| (r.clone(), patch)));
            continue;
        };
        let keys: Vec<Vec<usize>> = rings.iter().map(|r| sorted(r)).collect();
        // the cell lists the same faces, possibly reversed by `outward`
        let mut reversed = None;
        for r in block.cell(owner) {
            let face = block.read_into(r, &mut face);
            let key = sorted(face);
            if key == keys[0] && reversed.is_none() {
                reversed = Some(!same_cycle(face, rings[0]));
            }
            if keys.contains(&key) {
                dropped.push(r);
            }
        }
        if reversed == Some(true) {
            ring.reverse();
        }
        out.merged.push((patch, owner, ring));
    }
    block.drop_rings(dropped);
    out
}

/// The boundary faces of a mesh, with the ids of their patches.
#[derive(Default)]
struct Boundary {
    /// The faces as the mesh lists them.
    pieces: Vec<(Vec<usize>, usize)>,
    /// Those made from several: patch, cell, ring wound outward.
    merged: Vec<(usize, usize, Vec<usize>)>,
}

/// The pieces one cell has on one patch as the sets that lie in one plane
/// and hang together over edges.
fn flat_sets<'a>(points: &[Vec3], rings: &[&'a Vec<usize>]) -> Vec<Vec<&'a Vec<usize>>> {
    let mut edge: HashMap<(usize, usize), usize> = HashMap::new();
    for (i, r) in rings.iter().enumerate() {
        for k in 0..r.len() {
            edge.insert((r[k], r[(k + 1) % r.len()]), i);
        }
    }
    let mut set: Vec<usize> = (0..rings.len()).collect();
    let root = |set: &[usize], mut i: usize| {
        while set[i] != i {
            i = set[i];
        }
        i
    };
    for (i, r) in rings.iter().enumerate() {
        for k in 0..r.len() {
            let Some(&j) = edge.get(&(r[(k + 1) % r.len()], r[k])) else {
                continue;
            };
            let (a, b) = (root(&set, i), root(&set, j));
            if a != b
                && newell(points, r).dot(newell(points, rings[j])) > 0.0
                && planar(points, r, &[rings[j]])
            {
                set[a.max(b)] = a.min(b);
            }
        }
    }
    let mut out: std::collections::BTreeMap<usize, Vec<&'a Vec<usize>>> =
        std::collections::BTreeMap::new();
    for (i, r) in rings.iter().enumerate() {
        out.entry(root(&set, i)).or_default().push(*r);
    }
    out.into_values().collect()
}

/// Whether a merged boundary polygon is planar to roundoff. FoehnCraft fans
/// a polygon about its node average, so a bent wall face would move the wall
/// and change the volume; such faces stay as their planar pieces. Every
/// vertex of the pieces is tested, not only the merged loop: pieces with a
/// flat rim around a raised inner vertex are no flat polygon.
fn planar(points: &[Vec3], ring: &[usize], pieces: &[&Vec<usize>]) -> bool {
    let centre = ring.iter().fold(Vec3::ZERO, |s, &v| s + points[v]) / ring.len() as f64;
    let n = newell(points, ring);
    let len = n.length();
    if len.is_nan() || len <= 0.0 {
        return false;
    }
    let unit = n / len;
    let size = ring
        .iter()
        .map(|&v| (points[v] - centre).length())
        .fold(0.0, f64::max);
    let tol = 1e-10 * size + 256.0 * f64::EPSILON * centre.max_abs_component().max(size);
    pieces
        .iter()
        .flat_map(|r| r.iter())
        .chain(ring)
        .all(|&v| (points[v] - centre).dot(unit).abs() <= tol)
}

fn same_cycle(a: &[usize], b: &[usize]) -> bool {
    let n = a.len();
    n == b.len()
        && a.iter()
            .position(|&v| v == b[0])
            .is_some_and(|s| (0..n).all(|i| a[(s + i) % n] == b[i]))
}

fn single_loop(rings: &[&Vec<usize>]) -> Option<Vec<usize>> {
    let mut edges: HashMap<(usize, usize), i32> = HashMap::new();
    for ring in rings {
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            if let Some(n) = edges.get_mut(&(b, a)) {
                *n -= 1;
                if *n == 0 {
                    edges.remove(&(b, a));
                }
            } else {
                *edges.entry((a, b)).or_insert(0) += 1;
            }
        }
    }
    let mut next = HashMap::new();
    for (&(a, b), &n) in &edges {
        if n != 1 || next.insert(a, b).is_some() {
            return None;
        }
    }
    let &start = next.keys().min()?;
    let mut ring = vec![start];
    let mut at = next[&start];
    while at != start {
        if ring.len() >= next.len() {
            return None;
        }
        ring.push(at);
        at = *next.get(&at)?;
    }
    (ring.len() == next.len()).then_some(ring)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keep: the hand-off merges the boundary faces one cell has on a patch
    /// only when the result is flat. A bent wall face would be fanned about
    /// its node average by FoehnCraft and move the wall (0.14% of the
    /// Manifold volume with merged wall columns). Removing the test in
    /// `merge_boundary` breaks this; the Manifold volume check of the
    /// workflow test catches it too, but only after a long build.
    #[test]
    fn only_flat_boundary_polygons_merge() {
        let p = [
            [0., 0., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [0., 1., 0.01],
            [0.5, 0.5, 0.01],
        ]
        .map(|[x, y, z]| Vec3::new(x, y, z));
        assert!(planar(&p, &[0, 1, 2, 3], &[]));
        assert!(!planar(&p, &[0, 1, 2, 4], &[]));
        // a flat rim around a raised inner vertex (a tent) is not flat
        let tent = [0, 1, 2, 3].map(|k| vec![k, (k + 1) % 4, 5]);
        let refs: Vec<&Vec<usize>> = tent.iter().collect();
        assert!(!planar(&p, &[0, 1, 2, 3], &refs));
    }

    /// Keep: a cell at an edge of the wall has boundary faces on both
    /// sides of the edge, on one patch; they merge into one polygon per
    /// flat side, wound as the pieces were. Until 2026-12-24 such a cell
    /// kept all its pieces, because the pieces of the patch were merged
    /// only when all of them lie in one plane; FoehnCraft then measures
    /// each small piece of a flat cell against the cell centre (353
    /// faces over 70 degrees on the duct assembly with swept plates, none
    /// after). Dropping `flat_sets` breaks this; no other test has a cell
    /// with wall faces in two planes.
    #[test]
    fn a_cell_at_a_wall_edge_gets_one_boundary_face_per_flat_side() {
        let points: Vec<Vec3> = [
            [0., 0., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [1., 0., 1.],
            [1., 1., 1.],
            [0., 1., 1.],
        ]
        .iter()
        .map(|&[x, y, z]| Vec3::new(x, y, z))
        .collect();
        // a cube: its bottom and its front are wall, each cut in two
        let pieces = [vec![0, 3, 2], vec![0, 2, 1], vec![0, 1, 5], vec![0, 5, 4]];
        let inner = [
            vec![4, 5, 6, 7],
            vec![3, 7, 6, 2],
            vec![0, 4, 7, 3],
            vec![1, 2, 6, 5],
        ];
        let boundary: Vec<BoundaryFace> = (pieces.iter())
            .map(|nodes| BoundaryFace {
                nodes: nodes.clone(),
                patch: 3,
                owner: 0,
            })
            .collect();
        let mut rings = Rings::default();
        for ring in pieces.iter().chain(&inner) {
            rings.push(ring.iter().copied()).unwrap();
        }
        rings.end_cell().unwrap();
        let found = merge_boundary(&mut rings, &points, &boundary);
        assert!(found.pieces.is_empty(), "{:?}", found.pieces);
        assert_eq!(found.merged.len(), 2, "{:?}", found.merged);
        for whole in [[0, 3, 2, 1], [0, 1, 5, 4]] {
            assert!(
                (found.merged.iter())
                    .any(|(id, cell, ring)| (*id, *cell) == (3, 0) && same_cycle(ring, &whole)),
                "{:?}",
                found.merged
            );
        }
        // the cell keeps its four other faces, and is closed with the two
        let partners = rings.partners(points.len()).unwrap();
        let left: Vec<usize> = rings.unmatched(&partners).map(|(_, r)| r).collect();
        assert_eq!(left, vec![4, 5, 6, 7]);
        let rest: Vec<_> = inner.iter().map(|r| (r.clone(), 0)).collect();
        let merged = (found.merged.into_iter())
            .map(|(_, cell, ring)| (1, cell, ring))
            .collect();
        let patches = patches_from_names(&["rest", "wall"]);
        let zones = vec!["fluid".into()];
        let mesh = HandoffMesh::from_rings(points, rings, vec![0], zones, &rest, merged, patches);
        assert_eq!(mesh.unwrap().patch_faces(1).len(), 2);
    }

    /// Keep: two quadrilateral faces of one polyhedron that share the edges
    /// a-v and v-b (v belongs to no other face) are found as a fold, so the
    /// Gmsh export fans one of them about its centre. Pyramids over both
    /// would share two triangles, which FoehnCraft refuses ("cells ... share
    /// more than one face"); this happened on Manifold after the wall flips.
    #[test]
    fn faces_sharing_two_edges_are_a_fold() {
        // a = 0, v = 1, b = 2; the faces close a wedge-like cell
        let faces = vec![
            vec![0, 1, 2, 3],
            vec![2, 1, 0, 4],
            vec![0, 3, 4],
            vec![2, 4, 3],
        ];
        assert_eq!(folded_pairs(&faces), vec![(0, 1)]);
        let cube = vec![
            vec![0, 1, 2, 3],
            vec![4, 7, 6, 5],
            vec![0, 4, 5, 1],
            vec![1, 5, 6, 2],
            vec![2, 6, 7, 3],
            vec![3, 7, 4, 0],
        ];
        assert!(folded_pairs(&cube).is_empty());
    }
}
