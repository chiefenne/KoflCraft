//! The boundary faces of a mesh as a surface with a search tree.

use crate::geometry::{Geometry, node_average, norm, scale};
use crate::mesh::Mesh;
use mesh_query::bvh::{Bvh, SurfaceFaces};

/// The search tree over all boundary faces of `mesh`, `None` without any.
/// The normals point into the mesh.
pub(crate) fn boundary_tree(mesh: &Mesh, geo: &Geometry) -> Option<Bvh> {
    let mut s = SurfaceFaces::default();
    for f in mesh.n_interior_faces()..mesh.n_faces() {
        push_face(&mut s, mesh, geo, f);
    }
    (!s.is_empty()).then(|| Bvh::build_on(s, rayon::current_num_threads()))
}

fn push_face(s: &mut SurfaceFaces, mesh: &Mesh, geo: &Geometry, f: usize) {
    let id = s.global_id.len() as u32;
    let nodes = mesh.face(f);
    let p = |i: usize| mesh.points[nodes[i] as usize];
    if nodes.len() == 3 {
        s.tris.push([p(0), p(1), p(2)]);
        s.tri_face.push(id);
    } else {
        let m = node_average(&mesh.points, nodes);
        for i in 0..nodes.len() {
            s.tris.push([p(i), p((i + 1) % nodes.len()), m]);
            s.tri_face.push(id);
        }
    }
    let area = geo.face_area[f];
    let a = norm(area);
    let n = if a > 0.0 {
        scale(area, -1.0 / a)
    } else {
        [0.0; 3]
    };
    s.global_id.push(f as u64);
    s.mesh_face.push(f);
    s.normal.push(n);
}
