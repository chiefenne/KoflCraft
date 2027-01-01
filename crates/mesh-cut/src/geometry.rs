//! Mesh geometry: face area vectors and centroids, cell volumes and
//! centroids, in the same arithmetic as FoehnCraft's solver, so that a mesh
//! the cut accepts is the mesh the solver sees.
//!
//! A face may be a non-planar polygon. It is split into triangles fanning
//! out from the average of its nodes; its area vector is their sum, which
//! depends only on the loop of the face, so the area vectors of a closed
//! cell sum to zero for any face shape. A cell is split into tetrahedra from
//! the average of its face centroids to those triangles.

use crate::mesh::Mesh;
use rayon::prelude::*;

/// Vector sum.
#[inline(always)]
pub fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// Vector difference.
#[inline(always)]
pub fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Scaled vector.
#[inline(always)]
pub fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

/// Dot product.
#[inline(always)]
pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Cross product.
#[inline(always)]
pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Euclidean norm.
#[inline(always)]
pub fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Average of the nodes of a polygon.
#[inline]
pub fn node_average(points: &[[f64; 3]], nodes: &[u32]) -> [f64; 3] {
    let mut c = [0.0; 3];
    for &n in nodes {
        c = add(c, points[n as usize]);
    }
    scale(c, 1.0 / nodes.len() as f64)
}

/// Area vector and centroid of a (possibly non-planar) polygon.
pub fn polygon_area_centroid(points: &[[f64; 3]], nodes: &[u32]) -> ([f64; 3], [f64; 3]) {
    let k = nodes.len();
    if k == 3 {
        let (a, b, c) = (
            points[nodes[0] as usize],
            points[nodes[1] as usize],
            points[nodes[2] as usize],
        );
        let s = scale(cross(sub(b, a), sub(c, a)), 0.5);
        return (s, scale(add(add(a, b), c), 1.0 / 3.0));
    }
    let m = node_average(points, nodes);
    let mut s = [0.0; 3];
    let mut tri_s = [[0.0; 3]; 32];
    let mut big: Vec<[f64; 3]> = Vec::new();
    for i in 0..k {
        let p = points[nodes[i] as usize];
        let q = points[nodes[(i + 1) % k] as usize];
        let t = scale(cross(sub(p, m), sub(q, m)), 0.5);
        s = add(s, t);
        if k <= 32 {
            tri_s[i] = t;
        } else {
            big.push(t);
        }
    }
    let ns = norm(s);
    if ns == 0.0 {
        return (s, m);
    }
    let n = scale(s, 1.0 / ns);
    let mut c = [0.0; 3];
    let mut w = 0.0;
    let mut turned = false;
    for i in 0..k {
        let p = points[nodes[i] as usize];
        let q = points[nodes[(i + 1) % k] as usize];
        let t = if k <= 32 { tri_s[i] } else { big[i] };
        let a = dot(t, n);
        turned |= a <= 0.0;
        c = add(c, scale(add(add(p, q), m), a / 3.0));
        w += a;
    }
    let centroid = scale(c, 1.0 / w);
    if turned && !in_node_box(points, nodes, centroid) {
        // a fan triangle turns against the mean normal and the centroid of
        // the signed weights has left the box of the nodes, where the true
        // centroid of a polygon always lies: a ribbon-thin face twisted
        // along its length, whose signed weights nearly cancel. Weigh by
        // the triangle areas instead, which keeps the centroid in the
        // convex hull of the nodes. Every other face, planar or warped,
        // convex or not, keeps the signed weights.
        let mut c = [0.0; 3];
        let mut w = 0.0;
        for i in 0..k {
            let p = points[nodes[i] as usize];
            let q = points[nodes[(i + 1) % k] as usize];
            let t = if k <= 32 { tri_s[i] } else { big[i] };
            let a = norm(t);
            c = add(c, scale(add(add(p, q), m), a / 3.0));
            w += a;
        }
        if w > 0.0 {
            return (s, scale(c, 1.0 / w));
        }
        return (s, m);
    }
    (s, centroid)
}

/// Relative margin of the node box in [`in_node_box`] (of its largest side).
const BOX_MARGIN: f64 = 1e-9;

/// `true` if `x` lies in the bounding box of the polygon's nodes, widened
/// by [`BOX_MARGIN`].
fn in_node_box(points: &[[f64; 3]], nodes: &[u32], x: [f64; 3]) -> bool {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for &v in nodes {
        let p = points[v as usize];
        for d in 0..3 {
            lo[d] = lo[d].min(p[d]);
            hi[d] = hi[d].max(p[d]);
        }
    }
    let side = (0..3).map(|d| hi[d] - lo[d]).fold(0.0, f64::max);
    let pad = BOX_MARGIN * side;
    (0..3).all(|d| {
        let v = x[d];
        v >= lo[d] - pad && v <= hi[d] + pad
    })
}

/// Below this many faces [`Geometry::faces`] runs on one thread.
const SERIAL_FACES: usize = 50_000;

/// Geometry of a mesh.
#[derive(Debug, Clone, Default)]
pub struct Geometry {
    /// Area vector of each face (normal out of the owner, length = area).
    pub face_area: Vec<[f64; 3]>,
    /// Centroid of each face.
    pub face_centroid: Vec<[f64; 3]>,
    /// Volume of each cell.
    pub cell_volume: Vec<f64>,
    /// Centroid of each cell.
    pub cell_centroid: Vec<[f64; 3]>,
}

impl Geometry {
    /// Computes the geometry of all faces and cells.
    pub fn compute(mesh: &Mesh) -> Self {
        let (face_area, face_centroid) = Self::faces(mesh);
        let mut cell_volume = vec![0.0; mesh.n_cells];
        let mut cell_centroid = vec![[0.0; 3]; mesh.n_cells];
        cell_volume
            .par_iter_mut()
            .zip(cell_centroid.par_iter_mut())
            .enumerate()
            .for_each(|(c, (v, x))| {
                let (vol, cen) = cell_volume_centroid(mesh, &face_centroid, c);
                *v = vol;
                *x = cen;
            });
        Self {
            face_area,
            face_centroid,
            cell_volume,
            cell_centroid,
        }
    }

    /// The area vectors and centroids of all faces (the face part of
    /// [`Geometry::compute`]).
    /// Small meshes run on the calling thread: handing the work to the
    /// thread pool would cost more than it saves (same result).
    pub fn faces(mesh: &Mesh) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
        let one = |f: usize| face_area_centroid(mesh, &mesh.points, f);
        if mesh.n_faces() < SERIAL_FACES {
            (0..mesh.n_faces()).map(one).unzip()
        } else {
            (0..mesh.n_faces()).into_par_iter().map(one).unzip()
        }
    }

    /// Sum of the outward area vectors of cell `c` (zero for a closed
    /// cell).
    pub fn closure(&self, mesh: &Mesh, c: usize) -> [f64; 3] {
        let mut s = [0.0; 3];
        for (f, is_nb) in mesh.cell_face_iter(c) {
            let a = self.face_area[f];
            s = if is_nb { sub(s, a) } else { add(s, a) };
        }
        s
    }

    /// Unit normal and area of face `f`.
    #[inline]
    pub fn normal_area(&self, f: usize) -> ([f64; 3], f64) {
        let a = norm(self.face_area[f]);
        (scale(self.face_area[f], 1.0 / a), a)
    }
}

/// Area vector (out of the owner) and centroid of face `f`.
#[inline]
pub fn face_area_centroid(mesh: &Mesh, points: &[[f64; 3]], f: usize) -> ([f64; 3], [f64; 3]) {
    polygon_area_centroid(points, mesh.face(f))
}

/// Interior point of a cell used for its tetrahedral decomposition:
/// the average of its face centroids.
pub fn cell_apex(mesh: &Mesh, face_centroid: &[[f64; 3]], c: usize) -> [f64; 3] {
    let mut x = [0.0; 3];
    let mut k = 0.0;
    for (f, _) in mesh.cell_face_iter(c) {
        x = add(x, face_centroid[f]);
        k += 1.0;
    }
    scale(x, 1.0 / k)
}

/// Volume and centroid of cell `c`.
pub fn cell_volume_centroid(mesh: &Mesh, face_centroid: &[[f64; 3]], c: usize) -> (f64, [f64; 3]) {
    cell_volume_centroid_of(mesh, &mesh.points, face_centroid, c)
}

/// Volume and centroid of cell `c` of `mesh` with the node
/// coordinates `points` (`face_centroid` from the same
/// points).
pub fn cell_volume_centroid_of(
    mesh: &Mesh,
    points: &[[f64; 3]],
    face_centroid: &[[f64; 3]],
    c: usize,
) -> (f64, [f64; 3]) {
    let apex = cell_apex(mesh, face_centroid, c);
    let mut vol = 0.0;
    let mut cen = [0.0; 3];
    for (f, is_nb) in mesh.cell_face_iter(c) {
        let nodes = mesh.face(f);
        let k = nodes.len();
        // fan about the node average, the same surface as the area vector
        let fc = if k == 3 {
            face_centroid[f]
        } else {
            node_average(points, nodes)
        };
        for i in 0..k {
            let p = points[nodes[i] as usize];
            let q = points[nodes[(i + 1) % k] as usize];
            // tetrahedron (apex, fc, p, q), outward orientation of (fc, p, q)
            let mut v = dot(sub(fc, apex), cross(sub(p, apex), sub(q, apex))) / 6.0;
            if is_nb {
                v = -v;
            }
            vol += v;
            let tc = scale(add(add(apex, fc), add(p, q)), 0.25);
            cen = add(cen, scale(tc, v));
        }
    }
    (vol, scale(cen, 1.0 / vol))
}
