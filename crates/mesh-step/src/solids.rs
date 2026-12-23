//! Solids built in code: models whose faces, contacts and volumes are
//! known exactly, for tests and examples of what works on a
//! [`StepBrep`] (the join of bodies in [`crate::assembly`], the wall
//! remesh of an assembly).

use std::collections::HashMap;

use crate::Vec3;
use crate::cad::{CadSurface, Frame, NurbsCurve};
use crate::step::{StepBody, StepBrep, StepEdge, StepFace};

fn line(a: Vec3, b: Vec3) -> Option<NurbsCurve> {
    NurbsCurve::new(1, vec![a, b], vec![1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0])
}

/// Add the block from `min` to `max` as a solid of its own: six plane
/// faces, twelve straight edges. Every plane has its normal along +x, +y
/// or +z, so the three low faces are of the other sense, as in CAD files.
/// Gives the number of the new body; `None`, with nothing added, when
/// `min` is not below `max` along every axis.
pub fn block(brep: &mut StepBrep, name: &str, min: [f64; 3], max: [f64; 3]) -> Option<usize> {
    if (0..3).any(|k| !(max[k] - min[k] > 0.0 && (max[k] - min[k]).is_finite())) {
        return None;
    }
    let body = brep.bodies.len();
    let corner = |i: usize| {
        let c = |k: usize| if i >> k & 1 == 0 { min[k] } else { max[k] };
        Vec3::new(c(0), c(1), c(2))
    };
    let mut edge: HashMap<(usize, usize), usize> = HashMap::new();
    for a in 0..8usize {
        for bit in [1usize, 2, 4] {
            if a & bit == 0 {
                edge.insert((a, a | bit), brep.edges.len());
                brep.edges.push(StepEdge {
                    curve: line(corner(a), corner(a | bit))?,
                    ends: [corner(a), corner(a | bit)],
                    faces: Vec::new(),
                });
            }
        }
    }
    let unit = |k: usize| Vec3::new(f64::from(k == 0), f64::from(k == 1), f64::from(k == 2));
    let mut faces = Vec::new();
    for k in 0..3usize {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        for high in [false, true] {
            let at = |x: usize, y: usize| (usize::from(high) << k) | (x << i) | (y << j);
            // counter-clockwise seen from +k; the low face is seen from −k
            let mut ring = [at(0, 0), at(1, 0), at(1, 1), at(0, 1)];
            if !high {
                ring.reverse();
            }
            let runs: Vec<(usize, bool)> = (0..4)
                .map(|n| {
                    let (c, d) = (ring[n], ring[(n + 1) % 4]);
                    (edge[&(c.min(d), c.max(d))], c < d)
                })
                .collect();
            let number = brep.faces.len();
            for &(e, _) in &runs {
                brep.edges[e].faces.push(number);
            }
            faces.push(number);
            brep.faces.push(StepFace {
                name: String::new(),
                body,
                surface: CadSurface::Plane {
                    frame: Frame::from_axes(corner(ring[0]), unit(k), unit(i))?,
                },
                same_sense: high,
                edges: runs.iter().map(|r| r.0).collect(),
                loops: vec![runs],
                color: None,
            });
        }
    }
    brep.bodies.push(StepBody {
        name: name.into(),
        part: name.into(),
        solid: true,
        faces: faces.clone(),
        shells: vec![faces],
        color: None,
        material: None,
        hidden: false,
    });
    Some(body)
}
