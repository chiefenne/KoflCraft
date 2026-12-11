//! The exact CAD faces of [`mesh_step`] behind `mesh-core`'s
//! [`ExactSurface`]: the same queries, with the vectors converted.

use std::sync::Arc;

use mesh_core::block::{CadEdge, EdgeChain, ExactCurve, ExactSurface, NEAR_PIECES, NearHint};
use mesh_core::geometry::Vec3;
use mesh_step::exact as ms;

/// `mesh-step`'s vector as `mesh-core`'s.
pub fn to_core(v: mesh_step::Vec3) -> Vec3 {
    Vec3::new(v.x, v.y, v.z)
}

/// `mesh-core`'s vector as `mesh-step`'s.
pub fn to_step(v: Vec3) -> mesh_step::Vec3 {
    mesh_step::Vec3::new(v.x, v.y, v.z)
}

/// Exact faces of `mesh-step` as a `mesh-core` exact surface.
#[derive(Debug)]
pub struct StepExact(pub Arc<dyn ms::ExactSurface>);

impl StepExact {
    pub fn new(surface: impl ms::ExactSurface + 'static) -> Self {
        Self(Arc::new(surface))
    }
}

#[derive(Debug)]
struct StepCurve(Arc<dyn ms::ExactCurve>);

impl ExactCurve for StepCurve {
    fn domain(&self) -> (f64, f64) {
        self.0.domain()
    }

    fn eval(&self, t: f64) -> (Vec3, Vec3) {
        let (p, d) = self.0.eval(t);
        (to_core(p), to_core(d))
    }

    fn closest(&self, p: Vec3) -> f64 {
        self.0.closest(to_step(p))
    }
}

fn pair(r: Option<(mesh_step::Vec3, mesh_step::Vec3)>) -> Option<(Vec3, Vec3)> {
    r.map(|(p, n)| (to_core(p), to_core(n)))
}

impl ExactSurface for StepExact {
    fn closest(&self, p: Vec3) -> Option<(Vec3, Vec3)> {
        pair(self.0.closest(to_step(p)))
    }

    fn hint(&self, p: Vec3, reach: f64) -> Option<NearHint> {
        const _: () = assert!(NEAR_PIECES == ms::NEAR_PIECES);
        self.0.hint(to_step(p), reach).map(|h| NearHint {
            at: to_core(h.at),
            pieces: h.pieces,
            count: h.count,
            clearance: h.clearance,
        })
    }

    fn closest_near(&self, p: Vec3, hint: &NearHint) -> Option<(Vec3, Vec3)> {
        let h = ms::NearHint {
            at: to_step(hint.at),
            pieces: hint.pieces,
            count: hint.count,
            clearance: hint.clearance,
        };
        pair(self.0.closest_near(to_step(p), &h))
    }

    fn edges(&self) -> Vec<CadEdge> {
        self.0
            .edges()
            .into_iter()
            .map(|e| CadEdge {
                id: e.id,
                faces: e.faces,
                angle_deg: e.angle_deg,
                length: e.length,
                same_surface: e.same_surface,
                widths: e.widths,
                ends: e.ends.map(to_core),
                mid: to_core(e.mid),
            })
            .collect()
    }

    fn chains(&self, ids: &[usize]) -> Vec<EdgeChain> {
        self.0.chains(ids)
    }

    fn curve(&self, id: usize) -> Option<Arc<dyn ExactCurve>> {
        self.0
            .curve(id)
            .map(|c| Arc::new(StepCurve(c)) as Arc<dyn ExactCurve>)
    }
}
