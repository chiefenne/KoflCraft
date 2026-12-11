//! The exact-geometry interface of a set of CAD faces: closest points with
//! hints for repeated nearby queries, the edges where two faces meet, and
//! their curves. Plain data with this crate's [`Vec3`], so any mesher can
//! adapt it to its own types.

use std::sync::Arc;

use crate::Vec3;

/// An edge where two faces of an exact surface set meet, with what its
/// keep-or-relax class is decided from (virtual topology).
#[derive(Clone, Debug, PartialEq)]
pub struct CadEdge {
    /// The file's number of the edge (reading order).
    pub id: usize,
    /// The file's numbers of its two faces.
    pub faces: [usize; 2],
    /// The largest angle between the two faces' outward normals along it
    /// (degrees): 0 where they meet tangentially.
    pub angle_deg: f64,
    /// Its length.
    pub length: f64,
    /// Both faces lie on one surface (a split line of a cylinder).
    pub same_surface: bool,
    /// The width of each face, 2 × area / perimeter (the width of a strip).
    pub widths: [f64; 2],
    /// Its ends and its midpoint.
    pub ends: [Vec3; 2],
    pub mid: Vec3,
}

/// A chain of edges by number: each with `true` where the chain runs it
/// from the start of its domain; and whether the chain is closed.
pub type EdgeChain = (Vec<(usize, bool)>, bool);

/// A curve with a parameter: an edge curve of a CAD model.
pub trait ExactCurve: Send + Sync + std::fmt::Debug {
    /// The parameter domain.
    fn domain(&self) -> (f64, f64);
    /// The point and the first derivative at `t`.
    fn eval(&self, t: f64) -> (Vec3, Vec3);
    /// The parameter of the closest point to `p`.
    fn closest(&self, p: Vec3) -> f64;
}

/// Chains of curves, each with its direction, and whether closed.
pub type ExactChain = (Vec<(Arc<dyn ExactCurve>, bool)>, bool);

/// Where the closest point of an [`ExactSurface`] to a point lies, for
/// queries near that point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NearHint {
    /// The point the hint was taken at.
    pub at: Vec3,
    /// The faces nearest to `at`, the first `count` of them.
    pub pieces: [usize; NEAR_PIECES],
    pub count: usize,
    /// No other face comes nearer to `at` than this.
    pub clearance: f64,
}

/// The most pieces a [`NearHint`] holds.
pub const NEAR_PIECES: usize = 4;

/// The trimmed faces of a CAD model as exact geometry.
pub trait ExactSurface: Send + Sync + std::fmt::Debug {
    /// The closest point and the unit outward normal there.
    fn closest(&self, p: Vec3) -> Option<(Vec3, Vec3)>;
    /// A hint for closest points within about `reach` of `p`.
    fn hint(&self, p: Vec3, reach: f64) -> Option<NearHint> {
        let _ = (p, reach);
        None
    }
    /// [`Self::closest`] of a point near the point of `hint`.
    fn closest_near(&self, p: Vec3, hint: &NearHint) -> Option<(Vec3, Vec3)> {
        let _ = hint;
        self.closest(p)
    }
    /// The edges where two faces of the set meet.
    fn edges(&self) -> Vec<CadEdge>;
    /// The edges numbered `ids` chained through the vertices where exactly
    /// two of them meet; other vertices end a chain (corners).
    fn chains(&self, ids: &[usize]) -> Vec<EdgeChain>;
    /// The curve of the edge numbered `id`.
    fn curve(&self, id: usize) -> Option<Arc<dyn ExactCurve>>;
    /// The chains of the edges `ids` as curves (feature curves).
    fn curve_chains(&self, ids: &[usize]) -> Vec<ExactChain> {
        self.chains(ids)
            .into_iter()
            .filter_map(|(edges, closed)| {
                let curves: Option<Vec<_>> = edges
                    .iter()
                    .map(|&(id, fw)| self.curve(id).map(|c| (c, fw)))
                    .collect();
                curves.map(|c| (c, closed))
            })
            .collect()
    }
}
