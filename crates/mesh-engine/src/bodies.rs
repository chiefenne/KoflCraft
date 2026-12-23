//! The bodies of a STEP assembly and how they touch (MD-06, MD-09, MD-10,
//! MD-15, MD-19): the list a multi-region mesh starts from.
//!
//! The bodies are joined on their CAD faces
//! ([`mesh_geometry::assembly`]): where two solids touch, the common area
//! becomes one face with a solid on each side, and the room the solids and
//! the caps (surface bodies over openings) close between them is a space,
//! a fluid of the model. Nothing is closed or moved to make bodies touch:
//! what does not join is listed as a problem.

use std::collections::BTreeMap;

use mesh_geometry::assembly::{Side, Sides, assemble};
use mesh_geometry::resolution::{Resolution, model_size};
use mesh_geometry::step::{StepBrep, read_step};
use mesh_geometry::tessellate::tessellate;
use serde_json::{Value, json};

use crate::flow::file::stem;
use crate::{EngineError, ErrorCode};

fn invalid(e: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, e)
}

/// The names of the spaces of a joined model: the word their caps share
/// (`water` for `water_inlet` and `water_outlet`), else `space_<n>`.
pub fn space_names(brep: &StepBrep, sides: &Sides) -> Vec<String> {
    let name = |b: usize| brep.bodies.get(b).map_or("?", |b| b.name.as_str());
    let mut names: Vec<String> = Vec::new();
    for (k, s) in sides.spaces.iter().enumerate() {
        let caps: Vec<&str> = s.caps.iter().map(|&b| name(b)).collect();
        let wanted = stem(&caps).filter(|w| {
            !names.contains(w) && !brep.bodies.iter().any(|b| b.name.eq_ignore_ascii_case(w))
        });
        names.push(wanted.unwrap_or_else(|| format!("space_{}", k + 1)));
    }
    names
}

/// The mean thickness of a solid of the volume `volume` and the surface
/// area `area`: twice the volume over the area. Of a plate or a tube wall
/// it is the wall thickness (a plate of the area A and the thickness t has
/// the volume A t and, t being small, the surface 2 A); of a cube it is a
/// third of its side. MD-24 calls a solid thin when it is below about four
/// cells; the proposal of a mesher for a region goes by it.
pub fn thickness(volume: f64, area: f64) -> Option<f64> {
    (volume > 0.0 && area > 0.0).then(|| 2.0 * volume / area)
}

/// What a STEP file's bodies are and how they touch (`domain.bodies`):
/// every solid with its volume, box and the solids it touches, every cap
/// (surface body) with its area and the space it closes, every contact
/// with its area, and every closed space between the bodies with its
/// volume, the solids round it and its caps. Areas and volumes are
/// measured on triangles cut at `resolution`.
pub fn list(bytes: &[u8], resolution: Option<Resolution>) -> Result<Value, EngineError> {
    let model = read_step(bytes).map_err(invalid)?;
    if model.faces.is_empty() {
        return Err(invalid("the STEP file has no faces"));
    }
    let resolution = resolution.unwrap_or_default();
    let joined = assemble(&model);
    let options = resolution
        .options(model_size(&joined.brep))
        .map_err(|e| EngineError::new(ErrorCode::InvalidArguments, format!("resolution: {e}")))?;
    let mesh = tessellate(&joined.brep, &[], &options);
    let sides = joined.sides(&mesh);
    let brep = &joined.brep;
    let name = |b: usize| brep.bodies.get(b).map_or("?", |b| b.name.as_str());
    let mut problems: Vec<String> = joined.problems.clone();
    problems.extend(sides.problems.iter().cloned());
    for (f, why) in &mesh.refused {
        problems.push(format!(
            "face {f} of body {} could not be cut into triangles: {why}",
            name(brep.faces[*f].body)
        ));
    }
    // box and area of every body, from the triangles of its faces
    let n = brep.bodies.len();
    let mut low = vec![[f64::INFINITY; 3]; n];
    let mut high = vec![[f64::NEG_INFINITY; 3]; n];
    let mut area = vec![0.0f64; n];
    // the area a solid and a space share: the wall the fluid wets
    let mut wetted: BTreeMap<(usize, usize), f64> = BTreeMap::new();
    for (t, tri) in mesh.triangles.iter().enumerate() {
        let f = mesh.face_of[t];
        let [a, b, c] = tri.map(|i| mesh.points[i]);
        let size = 0.5 * (b - a).cross(c - a).length();
        match sides.of_face.get(f) {
            Some([Side::Body(b), Side::Space(s)] | [Side::Space(s), Side::Body(b)]) => {
                *wetted.entry((*b, *s)).or_default() += size;
            }
            _ => {}
        }
        let owners = [
            Some(brep.faces[f].body),
            joined.front.get(f).copied().flatten(),
        ];
        for body in owners.into_iter().flatten() {
            area[body] += size;
            for p in [a, b, c] {
                for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
                    low[body][k] = low[body][k].min(x);
                    high[body][k] = high[body][k].max(x);
                }
            }
        }
    }
    let space_names = space_names(brep, &sides);
    let mut touches: BTreeMap<usize, Vec<Value>> = BTreeMap::new();
    for c in &sides.contacts {
        for (me, other) in [(c.bodies[0], c.bodies[1]), (c.bodies[1], c.bodies[0])] {
            touches
                .entry(me)
                .or_default()
                .push(json!({"body": name(other), "area": c.area}));
        }
    }
    let spaces_of = |b: usize, caps: bool| -> Vec<&str> {
        sides
            .spaces
            .iter()
            .enumerate()
            .filter(|(_, s)| {
                if caps {
                    s.caps.contains(&b)
                } else {
                    s.bodies.contains(&b)
                }
            })
            .map(|(k, _)| space_names[k].as_str())
            .collect()
    };
    let outside = |b: usize| {
        sides.of_face.iter().enumerate().any(|(f, s)| {
            s.contains(&Side::Outside)
                && (brep.faces[f].body == b || joined.front.get(f).copied().flatten() == Some(b))
        })
    };
    let mut solids = Vec::new();
    let mut caps = Vec::new();
    for (b, body) in brep.bodies.iter().enumerate() {
        let boxed = json!({"min": low[b], "max": high[b]});
        if body.solid {
            solids.push(json!({
                "name": body.name,
                "part": body.part,
                "material": body.material,
                "volume": sides.body_volume[b],
                "area": area[b],
                "thickness": thickness(sides.body_volume[b], area[b]),
                "box": boxed,
                "touches": touches.remove(&b).unwrap_or_default(),
                "spaces": spaces_of(b, false),
                "wetted": wetted
                    .iter()
                    .filter(|((body, _), _)| *body == b)
                    .map(|((_, s), a)| json!({"space": space_names[*s], "area": a}))
                    .collect::<Vec<_>>(),
                "outside": outside(b),
            }));
        } else {
            caps.push(json!({
                "name": body.name,
                "part": body.part,
                "area": area[b],
                "box": boxed,
                "closes": spaces_of(b, true),
            }));
        }
    }
    let contacts: Vec<Value> = sides
        .contacts
        .iter()
        .map(|c| {
            let (a, b) = (name(c.bodies[0]), name(c.bodies[1]));
            json!({
                "bodies": [a, b],
                "area": c.area,
                "faces": c.faces.len(),
                "patches": [format!("{a}_to_{b}"), format!("{b}_to_{a}")],
            })
        })
        .collect();
    let spaces: Vec<Value> = sides
        .spaces
        .iter()
        .enumerate()
        .map(|(k, s)| {
            json!({
                "name": space_names[k],
                "volume": s.volume,
                "faces": s.faces.len(),
                "bodies": s.bodies.iter().map(|&b| name(b)).collect::<Vec<_>>(),
                "walls": wetted
                    .iter()
                    .filter(|((_, space), _)| *space == k)
                    .map(|((b, _), a)| json!({"body": name(*b), "area": a}))
                    .collect::<Vec<_>>(),
                "caps": s.caps.iter().map(|&b| name(b)).collect::<Vec<_>>(),
            })
        })
        .collect();
    problems.sort();
    problems.dedup();
    let mut notes: Vec<&str> = Vec::new();
    if spaces.is_empty() && !solids.is_empty() {
        notes.push(
            "No closed space between the bodies: a fluid that is open to the outside needs a cap over each opening (a surface body in the CAD file) before it is a region.",
        );
    }
    Ok(json!({
        "unit": model.unit,
        "to_metre": model.to_metre,
        "resolution": resolution,
        "summary": {
            "solids": solids.len(),
            "caps": caps.len(),
            "contacts": contacts.len(),
            "spaces": spaces.len(),
            "faces": {"read": model.faces.len(), "joined": brep.faces.len()},
            "triangles": mesh.triangles.len(),
            "joined": problems.is_empty(),
        },
        "solids": solids,
        "caps": caps,
        "contacts": contacts,
        "spaces": spaces,
        "problems": problems,
        "notes": notes,
    }))
}
