//! Queries of the blocking editor on a [`TriSurface`], each down its
//! bounding volume hierarchy: the closest flat triangle, the first hit of a
//! ray (Möller and Trumbore, *Fast, minimum storage ray-triangle
//! intersection*, JGT 2(1), 1997), the triangles near a point and the
//! segments where a plane cuts the triangles. A surface of real size has a
//! million triangles and the editor asks these under the pointer, so none
//! of them walks every triangle (round 4 of the prototype).
//!
//! Exact surfaces (STEP faces) have no triangles: every query here finds
//! nothing on them.

use mesh_core::geometry::Vec3;

use super::{TriSurface, unit};

/// The first hit of a ray on the flat triangles.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RayHit {
    /// The distance along the ray (in lengths of its direction).
    pub distance: f64,
    /// The triangle hit.
    pub triangle: usize,
    /// The barycentric coordinates of the hit on that triangle.
    pub barycentric: [f64; 3],
}

fn axis(v: Vec3, k: usize) -> f64 {
    match k {
        0 => v.x,
        1 => v.y,
        _ => v.z,
    }
}

/// Whether the ray from `o` along `d` meets the box before `tmax`. A
/// direction without a part along an axis meets the box only from between
/// its two faces on that axis: zero times an infinite slope is no number,
/// and a ray lying in a face of a box was lost that way (round 4).
fn ray_box(o: Vec3, d: Vec3, lo: Vec3, hi: Vec3, tmax: f64) -> bool {
    let (mut t0, mut t1) = (0.0f64, tmax);
    for k in 0..3 {
        let (ok, dk, lk, hk) = (axis(o, k), axis(d, k), axis(lo, k), axis(hi, k));
        if dk == 0.0 {
            if ok < lk || ok > hk {
                return false;
            }
            continue;
        }
        let (a, b) = ((lk - ok) / dk, (hk - ok) / dk);
        t0 = t0.max(a.min(b));
        t1 = t1.min(a.max(b));
        if t0 > t1 {
            return false;
        }
    }
    true
}

impl TriSurface {
    /// The welded vertices of the flat triangles (none for exact geometry).
    pub fn vertices(&self) -> &[Vec3] {
        &self.vertices
    }

    /// The flat triangles (none for exact geometry).
    pub fn triangles(&self) -> &[[usize; 3]] {
        &self.triangles
    }

    /// The unit normal of the flat triangle `t`, by its corners' turn.
    pub fn triangle_normal(&self, t: usize) -> Option<Vec3> {
        let [a, b, c] = self.triangles.get(t)?.map(|v| self.vertices[v]);
        unit((b - a).cross(c - a))
    }

    /// The length of the diagonal of the triangles' box (0 without any).
    pub fn diagonal(&self) -> f64 {
        self.nodes.first().map_or(0.0, |n| (n.max - n.min).length())
    }

    /// The vertex chains of the STL's creases, numbered as `block.check`
    /// numbers them, with a closed flag; `None` for exact geometry and
    /// before [`TriSurface::classify_edges`].
    pub fn crease_chains(&self) -> Option<&[(Vec<usize>, bool)]> {
        let c = self.classes.as_ref()?;
        self.exact.is_none().then_some(c.chains.as_slice())
    }

    /// The closest flat triangle to `p` and the barycentric coordinates of
    /// the closest point on it (by the tree).
    pub fn closest_triangle(&self, p: Vec3) -> Option<(usize, [f64; 3])> {
        self.closest_flat(p)
    }

    /// The first flat triangle the ray from `origin` along `direction`
    /// meets, beyond a hair of the surface's size from the origin (so a
    /// ray cast from a point on the wall does not hit its own triangle).
    pub fn ray(&self, origin: Vec3, direction: Vec3) -> Option<RayHit> {
        let length = direction.length();
        if self.nodes.is_empty() || !(length > 0.0 && length.is_finite()) {
            return None;
        }
        let near = 1e-9 * self.diagonal() / length;
        let mut best: Option<RayHit> = None;
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let node = self.nodes[i];
            let reach = best.map_or(f64::INFINITY, |b| b.distance);
            if !ray_box(origin, direction, node.min, node.max, reach) {
                continue;
            }
            if let Some((l, r)) = node.children {
                stack.push(r);
                stack.push(l);
                continue;
            }
            for &t in &self.order[node.start..node.end] {
                let [a, b, c] = self.triangles[t].map(|v| self.vertices[v]);
                let (e1, e2) = (b - a, c - a);
                let h = direction.cross(e2);
                let det = e1.dot(h);
                if det.abs() < 1e-300 {
                    continue;
                }
                let s = origin - a;
                let u = s.dot(h) / det;
                let q = s.cross(e1);
                let v = direction.dot(q) / det;
                let distance = e2.dot(q) / det;
                let tol = 1e-9;
                if u >= -tol
                    && v >= -tol
                    && u + v <= 1.0 + tol
                    && distance > near
                    && best.is_none_or(|b| distance < b.distance)
                {
                    let (u, v) = (u.clamp(0.0, 1.0), v.clamp(0.0, 1.0));
                    let s = (u + v).max(1.0);
                    best = Some(RayHit {
                        distance,
                        triangle: t,
                        barycentric: [1.0 - (u + v) / s, u / s, v / s],
                    });
                }
            }
        }
        best
    }

    /// Calls `f` with every triangle whose box comes within `radius` of
    /// `p` (a superset of the triangles within `radius`).
    pub fn near(&self, p: Vec3, radius: f64, mut f: impl FnMut(usize)) {
        if self.nodes.is_empty() {
            return;
        }
        let r2 = radius * radius;
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let node = self.nodes[i];
            if super::box_sq(p, node.min, node.max) > r2 {
                continue;
            }
            match node.children {
                Some((l, r)) => {
                    stack.push(r);
                    stack.push(l);
                }
                None => self.order[node.start..node.end].iter().for_each(|&t| f(t)),
            }
        }
    }

    /// The segments where the plane through `origin` with `normal` cuts
    /// the flat triangles, by the boxes the plane passes through.
    pub fn plane_segments(&self, origin: Vec3, normal: Vec3) -> Vec<(Vec3, Vec3)> {
        let Some(n) = unit(normal) else {
            return Vec::new();
        };
        if self.nodes.is_empty() {
            return Vec::new();
        }
        let tol = 1e-9 * self.diagonal();
        let height = |p: Vec3| (p - origin).dot(n);
        let mut out = Vec::new();
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let node = self.nodes[i];
            let (centre, half) = ((node.min + node.max) * 0.5, (node.max - node.min) * 0.5);
            let reach = half.x * n.x.abs() + half.y * n.y.abs() + half.z * n.z.abs();
            if height(centre).abs() > reach + tol {
                continue;
            }
            if let Some((l, r)) = node.children {
                stack.push(r);
                stack.push(l);
                continue;
            }
            for &t in &self.order[node.start..node.end] {
                let p = self.triangles[t].map(|v| self.vertices[v]);
                let h = p.map(height);
                let mut cross = [Vec3::ZERO; 2];
                let mut found = 0;
                for k in 0..3 {
                    let (a, b) = (k, (k + 1) % 3);
                    if (h[a] > tol) != (h[b] > tol) && found < 2 {
                        cross[found] = p[a] + (p[b] - p[a]) * (h[a] / (h[a] - h[b]));
                        found += 1;
                    }
                }
                if found == 2 && (cross[1] - cross[0]).length() > tol {
                    out.push((cross[0], cross[1]));
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::super::smooth_triangles;
    use super::*;

    /// A closed box of 12 triangles, corners 0 and `s` on every axis.
    fn cube(s: f64) -> TriSurface {
        let v: Vec<Vec3> = (0..8)
            .map(|i| {
                Vec3::new(
                    s * (i & 1) as f64,
                    s * ((i >> 1) & 1) as f64,
                    s * ((i >> 2) & 1) as f64,
                )
            })
            .collect();
        let quads = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ];
        let t = quads
            .iter()
            .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
            .collect();
        smooth_triangles(v, t, 30.0)
    }

    /// Invariant: a ray whose direction has no part along an axis, cast in
    /// the plane of the boxes' faces, still hits. Breaks if the box test
    /// multiplies a zero distance by an infinite slope (round 4 found a
    /// ray along a seam lost that way).
    #[test]
    fn a_ray_in_the_plane_of_a_box_face_hits() {
        let s = cube(1.0);
        let hit = s
            .ray(Vec3::new(0.5, 0.5, 0.0), Vec3::new(1.0, 0.0, 0.0))
            .expect("the face x = 1");
        assert!((hit.distance - 0.5).abs() < 1e-12, "{hit:?}");
        let hit = s
            .ray(Vec3::new(-1.0, 0.25, 0.75), Vec3::new(2.0, 0.0, 0.0))
            .expect("the face x = 0");
        assert!((hit.distance - 0.5).abs() < 1e-12, "{hit:?}");
        assert!(
            s.ray(Vec3::new(-1.0, 2.0, 0.5), Vec3::new(1.0, 0.0, 0.0))
                .is_none()
        );
        assert!(s.ray(Vec3::new(0.5, 0.5, 0.5), Vec3::ZERO).is_none());
    }

    /// Invariant: `near` hands over every triangle with a corner within the
    /// radius, and the plane cut of a cube is its square, four sides long.
    #[test]
    fn near_and_plane_cut_find_what_a_walk_finds() {
        let s = cube(2.0);
        let p = Vec3::new(0.1, 0.1, 0.1);
        let mut found = Vec::new();
        s.near(p, 0.5, |t| found.push(t));
        for (t, tri) in s.triangles().iter().enumerate() {
            if tri.iter().any(|&v| (s.vertices()[v] - p).length() < 0.5) {
                assert!(found.contains(&t), "triangle {t} missed");
            }
        }
        let segs = s.plane_segments(Vec3::new(1.0, 1.0, 0.7), Vec3::new(0.0, 0.0, 3.0));
        let length: f64 = segs.iter().map(|(a, b)| (*b - *a).length()).sum();
        assert!((length - 8.0).abs() < 1e-9, "{length}");
        assert!(
            segs.iter()
                .all(|(a, b)| (a.z - 0.7).abs() < 1e-12 && (b.z - 0.7).abs() < 1e-12)
        );
        assert!((s.diagonal() - 2.0 * 3f64.sqrt()).abs() < 1e-12);
    }
}
