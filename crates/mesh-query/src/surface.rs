//! A triangle surface ready for queries.

use crate::bvh::{Aabb, Bvh, SurfaceFaces, Triangle};
use crate::winding::Winding;

/// A triangle surface with its tree and the far-field data of its winding
/// number. Holes, crossings and doubled triangles are allowed: nothing is
/// repaired, and the winding number degrades gracefully (Jacobson et al.
/// 2013).
#[derive(Debug, Clone)]
pub struct Surface {
    /// The distinct corner points.
    pub vertices: Vec<[f64; 3]>,
    /// The corners of every triangle, in input order.
    pub triangles: Vec<[u32; 3]>,
    pub(crate) bvh: Bvh,
    pub(crate) winding: Winding,
}

impl Surface {
    /// The surface of a triangle soup, such as the facets of an STL file.
    /// Corners are one point where their coordinates are **bitwise equal**
    /// (`-0` as `0`), without a tolerance, numbered as they first appear.
    pub fn new(tris: &[Triangle]) -> Self {
        Self::new_on(tris, 0)
    }

    /// [`Self::new`] on at most `threads` threads (0: all): the same
    /// surface.
    pub fn new_on(tris: &[Triangle], threads: usize) -> Self {
        let mut index = std::collections::HashMap::new();
        let mut vertices = Vec::new();
        let mut triangles = Vec::with_capacity(tris.len());
        for t in tris {
            let mut ids = [0u32; 3];
            for (k, p) in t.iter().enumerate() {
                let key = p.map(|x| if x == 0.0 { 0u64 } else { x.to_bits() });
                ids[k] = *index.entry(key).or_insert_with(|| {
                    vertices.push(*p);
                    (vertices.len() - 1) as u32
                });
            }
            triangles.push(ids);
        }
        Self::with_faces(
            vertices,
            triangles,
            SurfaceFaces::of_triangles(tris.iter().copied()),
            threads,
        )
    }

    /// The surface of triangles given by the numbers of their corners, on
    /// at most `threads` threads (0: all). Every number must be one of a
    /// point.
    pub fn indexed(vertices: Vec<[f64; 3]>, triangles: Vec<[u32; 3]>, threads: usize) -> Self {
        let faces =
            SurfaceFaces::of_triangles(triangles.iter().map(|t| t.map(|v| vertices[v as usize])));
        Self::with_faces(vertices, triangles, faces, threads)
    }

    fn with_faces(
        vertices: Vec<[f64; 3]>,
        triangles: Vec<[u32; 3]>,
        faces: SurfaceFaces,
        threads: usize,
    ) -> Self {
        let bvh = Bvh::build_on(faces, threads);
        let winding = Winding::build(&bvh, threads);
        Surface {
            vertices,
            triangles,
            bvh,
            winding,
        }
    }

    /// Number of triangles.
    pub fn len(&self) -> usize {
        self.triangles.len()
    }

    /// No triangles.
    pub fn is_empty(&self) -> bool {
        self.triangles.is_empty()
    }

    /// The corners of triangle `t`.
    pub fn corners(&self, t: usize) -> Triangle {
        self.triangles[t].map(|v| self.vertices[v as usize])
    }

    /// The tree over the triangles (nearest point, rays).
    pub fn bvh(&self) -> &Bvh {
        &self.bvh
    }

    /// The box of the triangles ([`Aabb::EMPTY`] without any).
    pub fn bounds(&self) -> Aabb {
        self.bvh.nodes.first().map_or(Aabb::EMPTY, |n| n.bx)
    }
}
