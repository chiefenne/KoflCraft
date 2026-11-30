//! The viewer files of any hand-off mesh: one ParaView file per patch
//! group and the Gmsh file. Used where a mesh exists only as a
//! [`HandoffMesh`] (the sweep fill joined to polyhedra, the joined block
//! mesh); the duct mesher writes the same files from its own mesh.

use std::collections::HashMap;
use std::io::{self, Write};

use mesh_core::geometry::Vec3;

use crate::handoff::{HandoffMesh, PatchRole};
use crate::msh::{GmshVersion, Model};

/// The patch group of a ParaView patch file, as the duct mesher numbers
/// them: 1 `inlet.vtu` (inlets), 2 `outlet.vtu` (outlets), 3 `walls.vtu`
/// (every other patch).
pub fn patch_group(role: PatchRole) -> usize {
    match role {
        PatchRole::Inlet => 1,
        PatchRole::Outlet => 2,
        _ => 3,
    }
}

/// The boundary faces of patch group `group` ([`patch_group`]) as a VTU
/// of polygons with the cell data `PatchId` (the group), `OwnerCellId` and
/// `LayerIndex` (0: a hand-off mesh does not know its layers).
pub fn patch_vtu(mesh: &HandoffMesh, group: usize, out: &mut dyn Write) -> io::Result<()> {
    let faces = (0..mesh.patches.len())
        .filter(|&p| patch_group(mesh.patches[p].role) == group)
        .flat_map(|p| mesh.patch_faces(p))
        .map(|f| (mesh.face(f), mesh.owner[f], 0));
    crate::channel::write_boundary_vtu(&mesh.points, group, faces, out)
}

/// The nodes of cell `c` in VTK (and Gmsh) order when it is a hexahedron:
/// six faces of four points. The first face is the bottom, wound so that
/// its normal points into the cell; each top node is the bottom node's
/// neighbour along the side edges.
pub fn hex_nodes(
    mesh: &HandoffMesh,
    list: &crate::handoff::CellFaceList,
    c: usize,
) -> Option<[usize; 8]> {
    if list.len(c) != 6 {
        return None;
    }
    let mut rings: Vec<Vec<usize>> = Vec::with_capacity(6);
    for (f, outward) in list.cell(c) {
        let mut r = mesh.face(f).to_vec();
        if r.len() != 4 {
            return None;
        }
        if !outward {
            r.reverse();
        }
        rings.push(r);
    }
    // the bottom, wound inward
    let mut bottom = rings[0].clone();
    bottom.reverse();
    let mut top = [usize::MAX; 4];
    for r in &rings[1..] {
        for k in 0..4 {
            let (a, b) = (r[k], r[(k + 1) % 4]);
            for (i, &v) in bottom.iter().enumerate() {
                let other = if a == v {
                    b
                } else if b == v {
                    a
                } else {
                    continue;
                };
                if !bottom.contains(&other) {
                    if top[i] != usize::MAX && top[i] != other {
                        return None;
                    }
                    top[i] = other;
                }
            }
        }
    }
    let mut all = [0usize; 8];
    all[..4].copy_from_slice(&bottom);
    all[4..].copy_from_slice(&top);
    let mut sorted = all;
    sorted.sort_unstable();
    if top.contains(&usize::MAX) || sorted.windows(2).any(|w| w[0] == w[1]) {
        return None;
    }
    Some(all)
}

/// MSH of a hand-off mesh: the hexahedra ([`hex_nodes`]) stay hexahedra;
/// every other cell is written as pyramids and tetrahedra from its centroid.
pub fn write_gmsh(mesh: &HandoffMesh, version: GmshVersion, out: &mut dyn Write) -> io::Result<()> {
    let list = mesh.cell_face_list();
    let hexes: Vec<Option<[usize; 8]>> = (0..mesh.cell_count())
        .map(|c| hex_nodes(mesh, &list, c))
        .collect();
    write_gmsh_cells(mesh, &hexes, version, out)
}

/// MSH of a hand-off mesh whose hexahedra are `hexes` (VTK order; `None`
/// for a polyhedron): every polyhedron is written as pyramids and
/// tetrahedra from its centroid over its faces (a face with more than four
/// points as a fan from its own centroid), each piece carrying its
/// polyhedron as parent, as KoflCraft's polyhedral meshes are written.
/// Boundary polygons are fans from the same face centroids, so the pieces
/// match them.
pub fn write_gmsh_cells(
    mesh: &HandoffMesh,
    hexes: &[Option<[usize; 8]>],
    version: GmshVersion,
    out: &mut dyn Write,
) -> io::Result<()> {
    let poly: Vec<bool> = hexes.iter().map(Option::is_none).collect();
    let measures = mesh.cell_volumes();
    let mut points = mesh.points.clone();
    let mut centre: HashMap<usize, usize> = HashMap::new();
    let mut face_centre = |f: usize, points: &mut Vec<Vec3>| -> usize {
        *centre.entry(f).or_insert_with(|| {
            let r = mesh.face(f);
            let c = r.iter().fold(Vec3::ZERO, |s, &v| s + mesh.points[v]) / r.len() as f64;
            points.push(c);
            points.len() - 1
        })
    };
    // pieces as (kind, nodes, cell)
    let mut pieces: Vec<(u8, Vec<usize>, usize)> = Vec::new();
    let mut boundary: Vec<(u8, Vec<usize>, usize)> = Vec::new();
    let list = mesh.cell_face_list();
    for (p, _) in mesh.patches.iter().enumerate() {
        for f in mesh.patch_faces(p) {
            let r = mesh.face(f).to_vec();
            match r.len() {
                3 => boundary.push((2, r, p)),
                4 => boundary.push((3, r, p)),
                n => {
                    let fc = face_centre(f, &mut points);
                    for k in 0..n {
                        boundary.push((2, vec![fc, r[k], r[(k + 1) % n]], p));
                    }
                }
            }
        }
    }
    for c in 0..mesh.cell_count() {
        if !poly[c] {
            continue;
        }
        points.push(measures[c].1);
        let apex = points.len() - 1;
        for (f, outward) in list.cell(c) {
            let mut r = mesh.face(f).to_vec();
            if !outward {
                r.reverse();
            }
            // pieces need the face wound inward, towards the apex
            r.reverse();
            match r.len() {
                3 => pieces.push((4, vec![r[0], r[1], r[2], apex], c)),
                4 => pieces.push((7, vec![r[0], r[1], r[2], r[3], apex], c)),
                n => {
                    let fc = face_centre(f, &mut points);
                    for k in 0..n {
                        pieces.push((4, vec![fc, r[k], r[(k + 1) % n], apex], c));
                    }
                }
            }
        }
    }
    let mut model = Model::new(points);
    let np = mesh.patches.len();
    for (p, patch) in mesh.patches.iter().enumerate() {
        model.group(2, p + 1, &patch.name);
    }
    for (d, name) in mesh.zones.iter().enumerate() {
        model.group(3, np + 1 + d, name);
    }
    for (kind, nodes, p) in &boundary {
        model.element(*kind, p + 1, p + 1, nodes)?;
    }
    let any_poly = poly.iter().any(|&x| x);
    let mut next = 0;
    for (c, h) in hexes.iter().enumerate() {
        let zone = mesh.cell_zone[c];
        let parent = any_poly.then_some(c);
        match h {
            None => {
                while next < pieces.len() && pieces[next].2 == c {
                    let (kind, nodes, _) = &pieces[next];
                    model.element_of(*kind, np + 1 + zone, zone + 1, nodes, parent)?;
                    next += 1;
                }
            }
            Some(h) => model.element_of(5, np + 1 + zone, zone + 1, h, parent)?,
        }
    }
    model.write(version, out)
}
