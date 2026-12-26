//! What lies across from a triangle, for the gap finder: the rays of
//! `mesh-query`, which decide exactly whether a ray meets a triangle.

use crate::surface::{Point, Surface, norm, sub};
use mesh_query::{Bvh, Triangle};

pub(crate) struct Rays(Bvh);

fn corners(surface: &Surface) -> impl Iterator<Item = Triangle> {
    (surface.triangles.iter()).map(|t| t.map(|v| surface.points[v as usize]))
}

impl Rays {
    pub(crate) fn new(surface: &Surface) -> Self {
        Self(Bvh::build(mesh_query::SurfaceFaces::of_triangles(corners(
            surface,
        ))))
    }

    /// The nearest triangle a ray meets within `reach`, except `skip`:
    /// its distance (in lengths of `direction`) and number.
    pub(crate) fn nearest(
        &self,
        origin: Point,
        direction: Point,
        reach: f64,
        skip: u32,
    ) -> Option<(f64, u32)> {
        // no farther than past the whole surface
        let bx = self.0.nodes.first()?.bx;
        let far = 1.01 * (norm(sub(bx.hi, bx.lo)) + norm(sub(origin, bx.lo))) / norm(direction);
        let reach = reach.min(far);
        let end = [0, 1, 2].map(|k| origin[k] + reach * direction[k]);
        (self.0.first_hit_except(origin, end, skip as usize)).map(|h| (h.t * reach, h.face as u32))
    }

    /// Fits the tree again after points moved (same triangles).
    pub(crate) fn refit(&mut self, surface: &Surface) {
        self.0.refit(corners(surface));
    }
}
