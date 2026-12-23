//! Periodic pairs of a block topology (BS-26, BC-04): two patches with the
//! role periodic, each naming the other with the motion that carries it
//! there, checked on the blocks: every block face of the first patch, its
//! corners carried by the motion, must be a block face of the second. The
//! grids of the two sides are matched and checked in
//! `mesh_engine::block_periodic`.

use mesh_core::geometry::Vec3;
use mesh_core::patch::{Motion, PatchRole};

use crate::{BlockError, TopologyFile, error::invalid as topology};

/// How far, relative to the topology's size, the motion back of a pair's
/// second side may bring a corner of the first side from where it was: as
/// the patch map's pair check (`mesh_engine::patches::PAIR_TOLERANCE`).
pub const BACK_TOLERANCE: f64 = 1e-5;

/// The share of the shortest edge of the first side within which a
/// corner (a node) of the second side is taken for the image of a corner
/// (a node) of the first, before the two sides are closed: far above the
/// little the smoother moves them apart, or the two cut planes of a
/// faceted part differ, far below the distance to the next one.
pub const NODE_SHARE: f64 = 0.25;

/// A periodic pair of a topology: patch `a` (the first of the two in the
/// file) and patch `b`, and the motion that carries `a` onto `b`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pair {
    pub a: usize,
    pub b: usize,
    pub motion: Motion,
}

fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// The periodic pairs of a topology, checked (BC-04): a patch has a
/// partner exactly when its role is periodic, the partner names it back
/// with the motion back, and every block face of the first side, its
/// corners carried by the motion, is a block face of the second.
pub fn pairs(file: &TopologyFile) -> Result<Vec<Pair>, BlockError> {
    let mut out = Vec::new();
    for (a, p) in file.patches.iter().enumerate() {
        let pairing = match (p.role, &p.periodic) {
            (Some(PatchRole::Periodic), Some(pairing)) => pairing,
            (Some(PatchRole::Periodic), None) => {
                return Err(topology(format!(
                    "patch {} has the role periodic but no partner: give it `periodic` with its partner and motion",
                    p.name
                )));
            }
            (_, Some(_)) => {
                return Err(topology(format!(
                    "patch {} has a periodic partner but not the role periodic",
                    p.name
                )));
            }
            (_, None) => continue,
        };
        if !pairing.motion.is_valid() {
            return Err(topology(format!(
                "patch {}: the periodic motion needs finite numbers and a rotation an axis",
                p.name
            )));
        }
        let Some(b) = file.patches.iter().position(|q| q.name == pairing.partner) else {
            return Err(topology(format!(
                "patch {} names the periodic partner {}, which the topology does not have",
                p.name, pairing.partner
            )));
        };
        if b == a {
            return Err(topology(format!(
                "patch {} cannot be its own periodic partner",
                p.name
            )));
        }
        let back = match &file.patches[b].periodic {
            Some(q) if q.partner == p.name && file.patches[b].role == Some(PatchRole::Periodic) => {
                q.motion
            }
            _ => {
                return Err(topology(format!(
                    "patch {} names {} as its periodic partner, but {} is not periodic with it",
                    p.name, pairing.partner, pairing.partner
                )));
            }
        };
        if b < a {
            continue;
        }
        let pair = Pair {
            a,
            b,
            motion: pairing.motion,
        };
        faces_match(file, &pair, back)?;
        out.push(pair);
    }
    Ok(out)
}

/// The size of a topology: the largest extent of its vertices.
fn size(file: &TopologyFile) -> f64 {
    let inf = f64::INFINITY;
    let (mut lo, mut hi) = (Vec3::new(inf, inf, inf), Vec3::new(-inf, -inf, -inf));
    for &v in &file.vertices {
        let p = v3(v);
        lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    (hi - lo).max_abs_component()
}

/// Every block face of the pair's first side, carried by the motion, is a
/// block face of the second, one for one, and the second side's motion
/// brings the corners back.
fn faces_match(file: &TopologyFile, pair: &Pair, back: Motion) -> Result<(), BlockError> {
    let (pa, pb) = (&file.patches[pair.a], &file.patches[pair.b]);
    let at = |v: usize| file.vertices.get(v).copied().map(v3);
    let back_tol = BACK_TOLERANCE * size(file);
    // a share of the shortest block edge of the first side: the corners
    // of the two sides of a faceted part lie on different facets
    let tol = NODE_SHARE
        * pa.faces
            .iter()
            .flat_map(|f| (0..4).map(move |i| (f[i], f[(i + 1) % 4])))
            .filter_map(|(u, v)| Some((at(u)? - at(v)?).length()))
            .fold(f64::INFINITY, f64::min);
    if !(tol > 0.0 && tol.is_finite()) {
        return Err(topology(format!(
            "patch {} of a periodic pair has a block edge of no length",
            pa.name
        )));
    }
    if pa.faces.len() != pb.faces.len() {
        return Err(topology(format!(
            "the periodic pair {} and {} has {} and {} block faces: the two sides must be alike",
            pa.name,
            pb.name,
            pa.faces.len(),
            pb.faces.len()
        )));
    }
    for face in &pa.faces {
        let mut corners = Vec::with_capacity(4);
        for &v in face {
            let x = at(v).ok_or_else(|| {
                topology(format!(
                    "patch {} names the vertex {v}, which the topology does not have",
                    pa.name
                ))
            })?;
            if (back.apply(pair.motion.apply(x)) - x).length() > back_tol {
                return Err(topology(format!(
                    "the motion of patch {} back from {} does not bring its corners back",
                    pb.name, pa.name
                )));
            }
            corners.push(pair.motion.apply(x));
        }
        // one face at most: the corners of another lie a block edge away
        let found = pb.faces.iter().any(|other| {
            corners.iter().all(|c| {
                other
                    .iter()
                    .any(|&w| at(w).is_some_and(|y| (y - *c).length() <= tol))
            })
        });
        if !found {
            return Err(topology(format!(
                "the block face {face:?} of patch {} carried by its periodic motion is no block face of {}: the two sides of a pair must repeat block for block",
                pa.name, pb.name
            )));
        }
    }
    Ok(())
}
