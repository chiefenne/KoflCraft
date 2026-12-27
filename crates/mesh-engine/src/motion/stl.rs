//! The geometry of an epoch (stage KE2b): the closed STL of the domain
//! moved to an angle of the cycle, so that `kofl mesh` can mesh the
//! domain where the bodies stand at that angle.
//!
//! The four patch lists of the format (section 2 of
//! `docs/motion-bundle.md`) say what a corner of the STL does, as they
//! say it for a mesh node ([`super::weights`]):
//!
//! * a corner on a patch of body b moves with b; on a patch of another
//!   body or on a fixed patch it stays (for b);
//! * a corner on sliding patches only is free for b where the axis of b
//!   lies in every facet around it, else it is held as if the patch were
//!   rigid (0 at rest, 1 on a sliding patch of b itself).
//!
//! The free corners of a sliding wall are stretched along the axis: per
//! connected piece of free corners, the held corners around it at weight
//! 0 and at weight 1 must lie apart along the axis, and a free corner gets
//! the weight that runs linearly along the axis from the last 0 to the
//! first 1. A wall whose facets all contain the axis (a liner, a valve
//! stem, every prism wall) keeps every facet in its plane, so the moved
//! STL bounds the same polyhedron as a mesh of the stored STL whose
//! nodes slid along those walls. A facet whose corners would move apart
//! across its plane is refused.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use mesh_core::geometry::Vec3;
use mesh_geometry::{StlOptions, import_closed_stl};

use super::Body;
use super::measure::PatchKind;
use super::weights::AXIS_IN_WALL;
use crate::EngineError;
use crate::patches::PatchMap;

fn invalid(message: impl std::fmt::Display) -> EngineError {
    super::config_error(message)
}

/// An STL with the weight of every corner for every body: it can be
/// written at any displacement of the bodies.
#[derive(Clone, Debug)]
pub struct StlMotion {
    /// The welded corners of the STL as stored.
    corners: Vec<Vec3>,
    /// Every facet in file order: its three corners as the file winds them.
    facets: Vec<[usize; 3]>,
    /// Per body, per corner.
    weights: Vec<Vec<f64>>,
    axes: Vec<Vec3>,
    map: PatchMap,
}

/// The kind of every patch of the map, by the lists.
fn kinds(
    map: &PatchMap,
    bodies: &[Body],
    sliding: &[String],
    fixed: &[String],
) -> Result<Vec<PatchKind>, EngineError> {
    let mut listed: BTreeMap<&str, PatchKind> = BTreeMap::new();
    let mut entries: Vec<(&str, PatchKind)> = Vec::new();
    for (b, body) in bodies.iter().enumerate() {
        entries.extend(
            body.patches
                .iter()
                .map(|p| (p.as_str(), PatchKind::Rigid(b))),
        );
        entries.extend(
            body.sliding_patches
                .iter()
                .map(|p| (p.as_str(), PatchKind::BodySliding(b))),
        );
    }
    entries.extend(sliding.iter().map(|p| (p.as_str(), PatchKind::Sliding)));
    entries.extend(fixed.iter().map(|p| (p.as_str(), PatchKind::Fixed)));
    for (name, kind) in entries {
        if listed.insert(name, kind).is_some() {
            return Err(invalid(format!(
                "the patch {name} is in more than one patch list"
            )));
        }
    }
    let known: Vec<&str> = map.patches.iter().map(|p| p.name.as_str()).collect();
    if let Some(name) = listed.keys().find(|n| !known.contains(n)) {
        return Err(invalid(format!(
            "the patch {name} is not a patch of the STL's patch map (it has {})",
            known.join(", ")
        )));
    }
    map.patches
        .iter()
        .map(|p| {
            listed.get(p.name.as_str()).copied().ok_or_else(|| {
                invalid(format!(
                    "the patch {} of the STL is in none of the patch lists",
                    p.name
                ))
            })
        })
        .collect()
}

/// What a corner is held at for one body, or free.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Hold {
    Free,
    At(f64),
}

impl StlMotion {
    /// Read the STL and its patch map and give every corner its weights.
    pub fn new(
        stl: &[u8],
        map: &PatchMap,
        bodies: &[Body],
        sliding: &[String],
        fixed: &[String],
    ) -> Result<Self, EngineError> {
        let surface = import_closed_stl(stl, StlOptions::default())
            .map_err(|e| invalid(format!("the STL: {e}")))?;
        let corners = surface.vertices().to_vec();
        let facets: Vec<[usize; 3]> = surface
            .facets()
            .iter()
            .map(|f| f.triangle.vertices)
            .collect();
        if facets.len() != map.facet_patch.len() {
            return Err(invalid(format!(
                "the patch map names {} facets, the STL has {}",
                map.facet_patch.len(),
                facets.len()
            )));
        }
        let kinds = kinds(map, bodies, sliding, fixed)?;
        let facet_kind: Vec<PatchKind> = map
            .facet_patch
            .iter()
            .map(|&p| {
                kinds
                    .get(p)
                    .copied()
                    .ok_or_else(|| invalid("a facet names no patch"))
            })
            .collect::<Result<_, _>>()?;
        let normals: Vec<Vec3> = facets
            .iter()
            .map(|t| {
                let n = (corners[t[1]] - corners[t[0]]).cross(corners[t[2]] - corners[t[0]]);
                let l = n.length();
                if l > 0.0 { n / l } else { n }
            })
            .collect();
        let mut around: Vec<Vec<usize>> = vec![Vec::new(); corners.len()];
        for (f, t) in facets.iter().enumerate() {
            for &c in t {
                around[c].push(f);
            }
        }
        let axes: Vec<Vec3> = bodies
            .iter()
            .map(|b| Vec3::new(b.axis[0], b.axis[1], b.axis[2]))
            .collect();
        let mut weights = Vec::with_capacity(bodies.len());
        for (b, body) in bodies.iter().enumerate() {
            let axis = axes[b];
            let mut hold = vec![Hold::Free; corners.len()];
            for (c, faces) in around.iter().enumerate() {
                hold[c] = corner_hold(b, faces, &facet_kind, &normals, axis).map_err(|e| {
                    invalid(format!(
                        "{} at ({:.6}, {:.6}, {:.6}) m: {e}",
                        body.name, corners[c].x, corners[c].y, corners[c].z
                    ))
                })?;
            }
            let w = stretch(&hold, &facets, &corners, axis)
                .map_err(|e| invalid(format!("the sliding walls of {}: {e}", body.name)))?;
            // a facet whose corners move apart must contain the axis
            for (f, t) in facets.iter().enumerate() {
                let (lo, hi) = t
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &c| {
                        (lo.min(w[c]), hi.max(w[c]))
                    });
                if hi > lo && normals[f].dot(axis).abs() > AXIS_IN_WALL {
                    let name = &map.patches[map.facet_patch[f]].name;
                    let at = corners[t[0]];
                    return Err(invalid(format!(
                        "a facet of {name} at ({:.6}, {:.6}, {:.6}) m would leave its plane when {} moves: its corners move by different amounts and the axis does not lie in it. Put the facet on a patch that moves with the body or stays",
                        at.x, at.y, at.z, body.name
                    )));
                }
            }
            weights.push(w);
        }
        Ok(Self {
            corners,
            facets,
            weights,
            axes,
            map: map.clone(),
        })
    }

    /// The weight of every corner for body `b`.
    pub fn weights(&self, b: usize) -> &[f64] {
        &self.weights[b]
    }

    /// The corners moved by `displacement` (metres along its axis, one
    /// entry per body), in the order of the format's motion rule.
    pub fn corners_at(&self, displacement: &[f64]) -> Vec<Vec3> {
        let steps: Vec<Vec3> = self
            .axes
            .iter()
            .zip(displacement)
            .map(|(a, d)| *a * *d)
            .collect();
        self.corners
            .iter()
            .enumerate()
            .map(|(c, &x)| {
                let mut p = x;
                for (w, step) in self.weights.iter().zip(&steps) {
                    if w[c] != 0.0 {
                        p = p + *step * w[c];
                    }
                }
                p
            })
            .collect()
    }

    /// The ASCII STL (every coordinate written so that it reads back to
    /// the same number) and its patch map at `displacement`.
    pub fn write(&self, displacement: &[f64]) -> (Vec<u8>, PatchMap) {
        let p = self.corners_at(displacement);
        let mut text = String::with_capacity(self.facets.len() * 200);
        text.push_str("solid koflcraft_epoch\n");
        for t in &self.facets {
            let n = (p[t[1]] - p[t[0]]).cross(p[t[2]] - p[t[0]]);
            let l = n.length();
            let n = if l > 0.0 { n / l } else { n };
            let _ = writeln!(text, " facet normal {:?} {:?} {:?}", n.x, n.y, n.z);
            text.push_str("  outer loop\n");
            for &c in t {
                let _ = writeln!(text, "   vertex {:?} {:?} {:?}", p[c].x, p[c].y, p[c].z);
            }
            text.push_str("  endloop\n endfacet\n");
        }
        text.push_str("endsolid koflcraft_epoch\n");
        let bytes = text.into_bytes();
        let mut map = self.map.clone();
        map.source_sha256 = crate::artifact::sha256(&bytes);
        (bytes, map)
    }
}

/// What one corner does for body `b`, from the facets around it.
fn corner_hold(
    b: usize,
    faces: &[usize],
    facet_kind: &[PatchKind],
    normals: &[Vec3],
    axis: Vec3,
) -> Result<Hold, String> {
    let mut rigid = None;
    let mut slides = false;
    let mut held_sliding: Option<f64> = None;
    for &f in faces {
        let value = match facet_kind[f] {
            PatchKind::Rigid(c) => Some(if c == b { 1.0 } else { 0.0 }),
            PatchKind::Fixed => Some(0.0),
            PatchKind::BodySliding(_) | PatchKind::Sliding | PatchKind::Seal => None,
        };
        if let Some(v) = value {
            if rigid.is_some_and(|r| r != v) {
                return Err(
                    "the corner lies on a patch that moves with the body and on one that does not"
                        .to_string(),
                );
            }
            rigid = Some(v);
            continue;
        }
        slides = true;
        if normals[f].dot(axis).abs() > AXIS_IN_WALL {
            // the axis leaves this wall: the corner is held with the wall
            let v = match facet_kind[f] {
                PatchKind::BodySliding(c) if c == b => 1.0,
                _ => 0.0,
            };
            if held_sliding.is_some_and(|h| h != v) {
                return Err("the corner lies on two sliding walls that hold it apart".to_string());
            }
            held_sliding = Some(v);
        }
    }
    Ok(match (rigid, held_sliding) {
        (Some(r), Some(h)) if r != h => {
            return Err(
                "the corner lies on a rigid patch and on a sliding wall that hold it apart"
                    .to_string(),
            );
        }
        (Some(r), _) => Hold::At(r),
        (None, Some(h)) => Hold::At(h),
        (None, None) if slides => Hold::Free,
        (None, None) => Hold::At(0.0),
    })
}

/// The weights of the free corners: per connected piece, linear along the
/// axis between the held corners at 0 and those at 1 around it.
fn stretch(
    hold: &[Hold],
    facets: &[[usize; 3]],
    corners: &[Vec3],
    axis: Vec3,
) -> Result<Vec<f64>, String> {
    let n = hold.len();
    let mut w: Vec<f64> = hold
        .iter()
        .map(|h| match h {
            Hold::At(v) => *v,
            Hold::Free => 0.0,
        })
        .collect();
    // neighbours through facets
    let mut next: Vec<Vec<usize>> = vec![Vec::new(); n];
    for t in facets {
        for i in 0..3 {
            for j in 0..3 {
                if i != j {
                    next[t[i]].push(t[j]);
                }
            }
        }
    }
    let mut piece = vec![usize::MAX; n];
    let mut count = 0;
    for start in 0..n {
        if hold[start] != Hold::Free || piece[start] != usize::MAX {
            continue;
        }
        let mut members = Vec::new();
        let (mut low, mut high) = (Vec::new(), Vec::new());
        let mut stack = vec![start];
        piece[start] = count;
        while let Some(c) = stack.pop() {
            members.push(c);
            for &m in &next[c] {
                match hold[m] {
                    Hold::Free => {
                        if piece[m] == usize::MAX {
                            piece[m] = count;
                            stack.push(m);
                        }
                    }
                    Hold::At(v) => {
                        let t = axis.dot(corners[m]);
                        if v == 0.0 {
                            low.push(t);
                        } else {
                            high.push(t);
                        }
                    }
                }
            }
        }
        count += 1;
        let range = |v: &[f64]| {
            v.iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &t| {
                    (a.min(t), b.max(t))
                })
        };
        let (l0, l1) = range(&low);
        let (h0, h1) = range(&high);
        let value: Box<dyn Fn(f64) -> f64> = if high.is_empty() {
            Box::new(|_| 0.0)
        } else if low.is_empty() {
            Box::new(|_| 1.0)
        } else if l1 < h0 {
            Box::new(move |t| ((t - l1) / (h0 - l1)).clamp(0.0, 1.0))
        } else if h1 < l0 {
            Box::new(move |t| ((l0 - t) / (l0 - h1)).clamp(0.0, 1.0))
        } else {
            let at = corners[start];
            return Err(format!(
                "the wall around ({:.6}, {:.6}, {:.6}) m meets corners that stay and corners that move at the same height along the axis, so it cannot be stretched along the axis",
                at.x, at.y, at.z
            ));
        };
        for &c in &members {
            w[c] = value(axis.dot(corners[c]));
        }
    }
    Ok(w)
}
