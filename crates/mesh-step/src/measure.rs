//! The volume and the face areas of a STEP model, as its exact faces have
//! them, not as the triangles of one resolution do.

use crate::resolution::{Resolution, model_size};
use crate::step::StepBrep;
use crate::tessellate::{TessOptions, tessellate};

/// The angles of the two sets of triangles the measures are taken from
/// (degrees): the second half of the first, since the edges are halved
/// until they fit, so every edge of the one is two of the other.
const ANGLES: [f64; 2] = [7.5, 3.75];

/// The volume inside the faces (m³) and the area of every face (m²).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Measures {
    pub volume: f64,
    /// The share of every face in the volume, so that the volume inside a
    /// choice of faces, some of them turned, is a sum of shares (the outer
    /// boundary of an assembly, where a cap may face into its space).
    pub shares: Vec<f64>,
    /// Zero for a face that was not asked for.
    pub areas: Vec<f64>,
}

/// The measures of the faces `chosen` of `brep`, all of them without any.
/// Triangles do not hold them: a circle in steps of 15 degrees has an area
/// 1.1 % too small. The error of a polygon falls with the square of its
/// angle, so two resolutions together take it out (Richardson 1911).
pub fn measures(brep: &StepBrep, chosen: &[usize]) -> Result<Measures, String> {
    let normal = Resolution::default().options(model_size(brep))?;
    let at = |angle: f64| {
        let options = TessOptions {
            angle_deg: angle,
            chord: normal.chord * (angle / normal.angle_deg).powi(2),
            ..normal
        };
        let t = tessellate(brep, chosen, &options);
        if let Some((f, why)) = t.refused.first() {
            return Err(format!("face {f} cannot be measured: {why}"));
        }
        let mut m = Measures {
            volume: 0.0,
            shares: vec![0.0; brep.faces.len()],
            areas: vec![0.0; brep.faces.len()],
        };
        for (tri, &f) in t.triangles.iter().zip(&t.face_of) {
            let [a, b, c] = tri.map(|i| t.points[i]);
            let n = (b - a).cross(c - a);
            m.volume += a.dot(n) / 6.0;
            m.shares[f] += a.dot(n) / 6.0;
            m.areas[f] += 0.5 * n.length();
        }
        Ok(m)
    };
    let [coarse, fine] = ANGLES;
    let share = (coarse / fine).powi(2) - 1.0;
    let (a, b) = (at(coarse)?, at(fine)?);
    let limit = |a: f64, b: f64| b + (b - a) / share;
    Ok(Measures {
        volume: limit(a.volume, b.volume),
        shares: a
            .shares
            .iter()
            .zip(&b.shares)
            .map(|(&a, &b)| limit(a, b))
            .collect(),
        areas: a
            .areas
            .iter()
            .zip(&b.areas)
            .map(|(&a, &b)| limit(a, b))
            .collect(),
    })
}
