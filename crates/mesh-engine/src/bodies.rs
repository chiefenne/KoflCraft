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

use mesh_algorithms::sizing::surface::SurfaceGeometry;
use mesh_algorithms::sizing::thickness::OrientedSet;
use mesh_core::geometry::Vec3;
use mesh_geometry::assembly::{Side, Sides, assemble};
use mesh_geometry::resolution::{Resolution, model_size};
use mesh_geometry::step::{StepBrep, read_step};
use mesh_geometry::step_exact::to_core;
use mesh_geometry::tessellate::tessellate;
use serde_json::{Value, json};

use crate::flow::file::{free_name, stem};
use crate::{EngineError, ErrorCode};

fn invalid(e: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, e)
}

/// The names of the spaces of a joined model: the word their caps share
/// (`water` for `water_inlet` and `water_outlet`), else `space_<n>`. A
/// second space with the same word (the two sides of a closed valve) is
/// `water_2`, as in a flow file; so is a space whose word is the name of a
/// body.
pub fn space_names(brep: &StepBrep, sides: &Sides) -> Vec<String> {
    let name = |b: usize| brep.bodies.get(b).map_or("?", |b| b.name.as_str());
    let mut names: Vec<String> = Vec::new();
    for (k, s) in sides.spaces.iter().enumerate() {
        let caps: Vec<&str> = s.caps.iter().map(|&b| name(b)).collect();
        let wanted = stem(&caps).map(|w| {
            free_name(&w, |n| {
                names.iter().any(|m| m == n)
                    || brep.bodies.iter().any(|b| b.name.eq_ignore_ascii_case(n))
            })
        });
        names.push(wanted.unwrap_or_else(|| format!("space_{}", k + 1)));
    }
    names
}

/// The mean thickness of a solid of the volume `volume` and the surface
/// area `area`: twice the volume over the area. Of a plate or a tube wall
/// it is the wall thickness (a plate of the area A and the thickness t has
/// the volume A t and, t being small, the surface 2 A); of a cube it is
/// only a third of its side, so it tells a thin solid from a bulky one
/// badly and [`Thickness`] is what the proposal of a mesher goes by.
pub fn thickness(volume: f64, area: f64) -> Option<f64> {
    (volume > 0.0 && area > 0.0).then_some(2.0 * volume / area)
}

/// Opposite walls only stop the medial ball of [`Thickness`]: walls whose
/// normals are more than 180° less this angle apart (the default of the
/// thickness size source of the mesher).
const WEDGE_DEGREES: f64 = 45.0;
/// The most wall points one solid is measured at.
const SAMPLES: usize = 4000;

/// The thickness of a solid, measured on its own surface: at a wall point
/// the diameter of the largest ball inside the solid that touches the
/// wall there and is stopped by the wall opposite (the two-sided measure
/// of GRD-04, [`OrientedSet::thickness`]). Of a plate or a tube it is the
/// wall thickness, of a cube its side, of a ball its diameter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Thickness {
    /// Half of the surface is thinner than this, half thicker.
    pub median: f64,
    /// A tenth of the surface is thinner than this.
    pub low: f64,
    /// A tenth of the surface is thicker than this.
    pub high: f64,
}

impl Thickness {
    /// Measure the closed surface `triangles` (outward normals) on
    /// `points`; `None` for a surface without area.
    pub fn of(points: &[Vec3], triangles: &[[usize; 3]]) -> Option<Self> {
        // the points of this solid only
        let mut local: BTreeMap<usize, usize> = BTreeMap::new();
        let mut vertices = Vec::new();
        let own: Vec<[usize; 3]> = triangles
            .iter()
            .map(|t| {
                t.map(|i| {
                    *local.entry(i).or_insert_with(|| {
                        vertices.push(points[i]);
                        vertices.len() - 1
                    })
                })
            })
            .collect();
        let (mut low, mut high) = (*vertices.first()?, *vertices.first()?);
        for &p in &vertices {
            low = Vec3::new(low.x.min(p.x), low.y.min(p.y), low.z.min(p.z));
            high = Vec3::new(high.x.max(p.x), high.y.max(p.y), high.z.max(p.z));
        }
        let cap = (high - low).length();
        let geometry = SurfaceGeometry::from_triangles(vertices, own);
        let set = OrientedSet::new(&geometry);
        let step = geometry.triangles.len().div_ceil(SAMPLES).max(1);
        let mut found: Vec<(f64, f64)> = (0..geometry.triangles.len())
            .step_by(step)
            .filter(|&f| geometry.areas[f] > 0.0 && geometry.normals[f].is_finite())
            .map(|f| {
                let n = geometry.normals[f];
                let t = set
                    .thickness(
                        geometry.centroid(f),
                        n,
                        n * -1.0,
                        WEDGE_DEGREES.to_radians(),
                        cap,
                    )
                    .unwrap_or(cap);
                (t, geometry.areas[f])
            })
            .collect();
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        let total: f64 = found.iter().map(|f| f.1).sum();
        if total.is_nan() || total <= 0.0 {
            return None;
        }
        // the thickness below which the share `q` of the surface lies
        let at = |q: f64| {
            let mut sum = 0.0;
            for &(t, a) in &found {
                sum += a;
                if sum >= q * total {
                    return t;
                }
            }
            found.last().map_or(cap, |f| f.0)
        };
        Some(Self {
            median: at(0.5),
            low: at(0.1),
            high: at(0.9),
        })
    }
}

/// The measured thickness and the longest side of the box of every body
/// of `model` as the file has it, each body by its own faces (`None` for
/// a surface body or one without area).
pub fn sizes_of_bodies(
    model: &StepBrep,
    resolution: Resolution,
) -> Result<Vec<Option<(Thickness, f64)>>, EngineError> {
    let options = resolution
        .options(model_size(model))
        .map_err(|e| EngineError::new(ErrorCode::InvalidArguments, format!("resolution: {e}")))?;
    let mesh = tessellate(model, &[], &options);
    let core: Vec<Vec3> = mesh.points.iter().map(|&p| to_core(p)).collect();
    let mut skins: Vec<Vec<[usize; 3]>> = vec![Vec::new(); model.bodies.len()];
    for (t, tri) in mesh.triangles.iter().enumerate() {
        if let Some(skin) = skins.get_mut(model.faces[mesh.face_of[t]].body) {
            skin.push(*tri);
        }
    }
    Ok(model
        .bodies
        .iter()
        .zip(&skins)
        .map(|(body, skin)| {
            if !body.solid {
                return None;
            }
            let first = core[skin.first()?[0]];
            let (mut low, mut high) = (first, first);
            for &i in skin.iter().flatten() {
                let p = core[i];
                low = Vec3::new(low.x.min(p.x), low.y.min(p.y), low.z.min(p.z));
                high = Vec3::new(high.x.max(p.x), high.y.max(p.y), high.z.max(p.z));
            }
            let side = high - low;
            Some((Thickness::of(&core, skin)?, side.x.max(side.y).max(side.z)))
        })
        .collect())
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
    // the area that faces the surroundings: the hull of the model
    let mut hull_area = 0.0f64;
    // the triangles of every solid, turned so that they face out of it
    let mut skins: Vec<Vec<[usize; 3]>> = vec![Vec::new(); n];
    for (t, tri) in mesh.triangles.iter().enumerate() {
        let f = mesh.face_of[t];
        let [a, b, c] = tri.map(|i| mesh.points[i]);
        let size = 0.5 * (b - a).cross(c - a).length();
        match sides.of_face.get(f) {
            Some([Side::Body(b), Side::Space(s)] | [Side::Space(s), Side::Body(b)]) => {
                *wetted.entry((*b, *s)).or_default() += size;
            }
            Some(s) if s.contains(&Side::Outside) => hull_area += size,
            _ => {}
        }
        let owners = [
            Some(brep.faces[f].body),
            joined.front.get(f).copied().flatten(),
        ];
        // the normal of a face points out of its own body, into the one
        // in front of it
        if let Some(own) = owners[0].filter(|&o| brep.bodies[o].solid) {
            skins[own].push(*tri);
        }
        if let Some(other) = owners[1] {
            skins[other].push([tri[0], tri[2], tri[1]]);
        }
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
    // the names the cell zones get in the mesh
    let regions = crate::step_input::region_names(brep, &sides);
    let region = |side: Side| {
        regions
            .iter()
            .find(|(s, _)| *s == side)
            .map(|(_, name)| name.as_str())
    };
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
    let core: Vec<Vec3> = mesh.points.iter().map(|&p| to_core(p)).collect();
    let mut solids = Vec::new();
    let mut caps = Vec::new();
    for (b, body) in brep.bodies.iter().enumerate() {
        let boxed = json!({"min": low[b], "max": high[b]});
        if body.solid {
            let measured = Thickness::of(&core, &skins[b]);
            solids.push(json!({
                "name": body.name,
                "region": region(Side::Body(b)),
                "part": body.part,
                "material": body.material,
                "volume": sides.body_volume[b],
                "area": area[b],
                "thickness": measured.map(|t| t.median),
                "thickness_range": measured.map(|t| [t.low, t.high]),
                "mean_thickness": thickness(sides.body_volume[b], area[b]),
                // read on the file's own faces: joined faces are cut
                "sweep": model
                    .bodies
                    .iter()
                    .position(|m| m.solid && m.name == body.name)
                    .map(|m| crate::thin::entry(&model, m)),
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
                "region": region(Side::Space(k)),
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
        "hull": {
            "volume": sides.body_volume.iter().sum::<f64>()
                + sides.spaces.iter().map(|s| s.volume).sum::<f64>(),
            "area": hull_area,
        },
        "solids": solids,
        "caps": caps,
        "contacts": contacts,
        "spaces": spaces,
        "problems": problems,
        "notes": notes,
    }))
}
