//! Whether a thin solid can be swept (MD-24): a plate between two
//! parallel planes or a tube wall between two coaxial cylinders, with
//! nothing but side faces between the two.
//!
//! Swept prisms go from one face of a thin solid to the face opposite.
//! That needs two faces that are copies of each other one thickness
//! apart, and side faces that the sweep runs along: for a plate, planes
//! and cylinders that stand upright on it (its rim, its holes); for a
//! tube, its ends and cuts through its axis. A solid with a step, a
//! fillet, a chamfer or a branch (a housing with nozzles) has no such
//! pair; it keeps polyhedral cells, and the reason is said (MD-24: "a
//! part that cannot be swept falls back, and the proposal says why").
//!
//! The test reads the CAD faces only, so it holds at every resolution.

use crate::flow::Vec3;
use mesh_geometry::cad::CadSurface;
use mesh_geometry::step::StepBrep;
use serde::Serialize;

/// The shape of a solid that can be swept.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Shape {
    /// Between two parallel planes.
    Plate,
    /// Between two cylinders about one axis.
    Tube,
}

/// How a solid is swept.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Sweep {
    pub shape: Shape,
    /// The distance between the two faces (metres).
    pub thickness: f64,
    /// The CAD faces of the side the sweep starts from: of a plate the
    /// one [`Sweep::direction`] points away from, of a tube the inner.
    pub from: Vec<usize>,
    /// The CAD faces of the side opposite.
    pub to: Vec<usize>,
    /// The side faces the sweep runs along.
    pub sides: Vec<usize>,
    /// Of a plate its normal, of a tube its axis.
    pub direction: [f64; 3],
    /// A point of the tube's axis; of a plate, a point of the plane the
    /// sweep starts from.
    pub origin: [f64; 3],
}

fn unit(v: Vec3) -> Vec3 {
    v / v.length()
}

fn kind(s: &CadSurface) -> &'static str {
    match s {
        CadSurface::Plane { .. } => "a plane",
        CadSurface::Cylinder { .. } => "a cylinder",
        CadSurface::Cone { .. } => "a cone",
        CadSurface::Sphere { .. } => "a sphere",
        CadSurface::Torus { .. } => "a torus (a fillet)",
        CadSurface::Nurbs(_) => "a free-form face",
    }
}

/// How the solid `body` of `model` is swept, or why it cannot be. Of
/// several ways (a block has three) the thinnest is taken. `tol` is the
/// length below which two planes or two axes are the same (metres).
pub fn sweep(model: &StepBrep, body: usize, tol: f64) -> Result<Sweep, String> {
    let faces = &model
        .bodies
        .get(body)
        .ok_or_else(|| "no such body".to_string())?
        .faces;
    if faces.is_empty() {
        return Err("it has no faces".to_string());
    }
    // directions are the same within this sine
    const TURN: f64 = 1e-6;
    let along = |a: Vec3, b: Vec3| a.cross(b).length() < TURN;
    let across = |a: Vec3, b: Vec3| a.dot(b).abs() < TURN;
    let surface = |f: usize| &model.faces[f].surface;
    let mut best: Option<Sweep> = None;
    let mut closest: Option<(f64, usize, String)> = None;
    let mut keep = |s: Sweep| {
        if best.as_ref().is_none_or(|b| s.thickness < b.thickness) {
            best = Some(s);
        }
    };
    // a way that fails says so through its first face that is in the way;
    // the thinnest way explains the refusal best (the wall of a tank, not
    // the tank from side to side), and of two as thin the one more faces
    // fit
    let mut miss = |thickness: f64, fits: usize, why: String| {
        let better = closest.as_ref().is_none_or(|c: &(f64, usize, String)| {
            thickness < c.0 - tol || (thickness <= c.0 + tol && fits > c.1)
        });
        if better {
            closest = Some((thickness, fits, why));
        }
    };
    for (i, &a) in faces.iter().enumerate() {
        for &b in &faces[i + 1..] {
            match (surface(a), surface(b)) {
                (CadSurface::Plane { frame: fa }, CadSurface::Plane { frame: fb }) => {
                    let n = unit(fa.z);
                    if !along(n, unit(fb.z)) {
                        continue;
                    }
                    let gap = (fb.origin - fa.origin).dot(n);
                    if gap.abs() <= tol {
                        continue;
                    }
                    // from the first plane towards the second
                    let n = if gap > 0.0 { n } else { n * -1.0 };
                    let low = fa.origin;
                    let height = |p: Vec3| (p - low).dot(n);
                    let (mut from, mut to, mut sides) = (Vec::new(), Vec::new(), Vec::new());
                    let mut wrong = None;
                    for &f in faces {
                        match surface(f) {
                            CadSurface::Plane { frame } if along(unit(frame.z), n) => {
                                let h = height(frame.origin);
                                if h.abs() <= tol {
                                    from.push(f);
                                } else if (h - gap.abs()).abs() <= tol {
                                    to.push(f);
                                } else {
                                    wrong = Some((
                                        f,
                                        "is a third plane parallel to its two faces (a step or another wall)",
                                    ));
                                    break;
                                }
                            }
                            CadSurface::Plane { frame } if across(unit(frame.z), n) => {
                                sides.push(f)
                            }
                            CadSurface::Cylinder { frame, .. } if along(unit(frame.z), n) => {
                                sides.push(f);
                            }
                            _ => {
                                wrong = Some((f, "does not stand upright on its two faces"));
                                break;
                            }
                        }
                    }
                    match wrong {
                        None => keep(Sweep {
                            shape: Shape::Plate,
                            thickness: gap.abs(),
                            from,
                            to,
                            sides,
                            direction: [n.x, n.y, n.z],
                            origin: [low.x, low.y, low.z],
                        }),
                        Some((f, why)) => miss(
                            gap.abs(),
                            from.len() + to.len() + sides.len(),
                            format!(
                                "As a plate {} thick it cannot be swept: CAD face {f} ({}) {why}.",
                                millimetres(gap.abs()),
                                kind(surface(f))
                            ),
                        ),
                    }
                }
                (
                    CadSurface::Cylinder {
                        frame: fa,
                        radius: ra,
                    },
                    CadSurface::Cylinder {
                        frame: fb,
                        radius: rb,
                    },
                ) => {
                    let axis = unit(fa.z);
                    let off = |p: Vec3| {
                        let d = p - fa.origin;
                        (d - axis * d.dot(axis)).length()
                    };
                    if !along(axis, unit(fb.z)) || off(fb.origin) > tol || (ra - rb).abs() <= tol {
                        continue;
                    }
                    let (inner, outer) = (ra.min(*rb), ra.max(*rb));
                    let (mut from, mut to, mut sides) = (Vec::new(), Vec::new(), Vec::new());
                    let mut wrong = None;
                    for &f in faces {
                        match surface(f) {
                            CadSurface::Cylinder { frame, radius }
                                if along(unit(frame.z), axis) && off(frame.origin) <= tol =>
                            {
                                if (radius - inner).abs() <= tol {
                                    from.push(f);
                                } else if (radius - outer).abs() <= tol {
                                    to.push(f);
                                } else {
                                    wrong = Some((
                                        f,
                                        "is a third cylinder about its axis (a step or another wall)",
                                    ));
                                    break;
                                }
                            }
                            // an end, or a cut through the axis
                            CadSurface::Plane { frame } if along(unit(frame.z), axis) => {
                                sides.push(f)
                            }
                            CadSurface::Plane { frame }
                                if across(unit(frame.z), axis)
                                    && (fa.origin - frame.origin).dot(unit(frame.z)).abs()
                                        <= tol =>
                            {
                                sides.push(f);
                            }
                            _ => {
                                wrong = Some((f, "is neither an end nor a cut through its axis"));
                                break;
                            }
                        }
                    }
                    match wrong {
                        None => keep(Sweep {
                            shape: Shape::Tube,
                            thickness: outer - inner,
                            from,
                            to,
                            sides,
                            direction: [axis.x, axis.y, axis.z],
                            origin: [fa.origin.x, fa.origin.y, fa.origin.z],
                        }),
                        Some((f, why)) => miss(
                            outer - inner,
                            from.len() + to.len() + sides.len(),
                            format!(
                                "As a tube wall {} thick it cannot be swept: CAD face {f} ({}) {why}.",
                                millimetres(outer - inner),
                                kind(surface(f))
                            ),
                        ),
                    }
                }
                _ => {}
            }
        }
    }
    match (best, closest) {
        (Some(s), _) => Ok(s),
        (None, Some((_, _, why))) => Err(why),
        (None, None) => Err(
            "It has no two parallel planes and no two cylinders about one axis to sweep between."
                .to_string(),
        ),
    }
}

impl Sweep {
    /// What the bodies list says of it (`sweep` of a solid).
    pub fn json(&self) -> serde_json::Value {
        serde_json::json!({
            "shape": self.shape,
            "thickness": self.thickness,
            // no minus zero in the output
            "direction": self.direction.map(|x| x + 0.0),
            "faces": {"from": self.from.len(), "to": self.to.len(), "sides": self.sides.len()},
        })
    }
}

/// The `sweep` entry of a solid in the bodies list: how it is swept, or
/// `refused` with the reason.
pub fn entry(model: &StepBrep, body: usize) -> serde_json::Value {
    // two planes or two axes closer than this are the same
    let tol = model.precision.unwrap_or(0.0).max(1e-9);
    match sweep(model, body, tol) {
        Ok(s) => s.json(),
        Err(why) => serde_json::json!({"refused": why}),
    }
}

/// Reads a `sweep` entry back: the shape, or the reason it was refused.
/// None when the entry is missing.
pub fn verdict(entry: &serde_json::Value) -> Option<Result<Shape, String>> {
    if let Some(why) = entry["refused"].as_str() {
        return Some(Err(why.to_string()));
    }
    match entry["shape"].as_str()? {
        "plate" => Some(Ok(Shape::Plate)),
        "tube" => Some(Ok(Shape::Tube)),
        _ => None,
    }
}

fn millimetres(x: f64) -> String {
    format!("{:.2} mm", 1e3 * x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use mesh_geometry::step::read_step;

    fn fixture(name: &str) -> StepBrep {
        let path = format!("{}/../../test-fixtures/{name}", env!("CARGO_MANIFEST_DIR"));
        read_step(&std::fs::read(path).unwrap()).unwrap()
    }

    fn body(model: &StepBrep, name: &str) -> usize {
        model.bodies.iter().position(|b| b.name == name).unwrap()
    }

    /// Invariant (MD-24): a solid is swept only between two faces that
    /// are copies of each other with nothing but upright side faces
    /// between them. A tube of the heat exchanger goes from its bore
    /// (radius 7.5 mm) to its outside through 3 mm with its two ends as
    /// sides, a tube sheet and a baffle with their seven holes from one
    /// flat face to the other through 6 mm, and the housing with its
    /// nozzles not at all, with the face that is in the way named. A
    /// block takes its thinnest way. Breaks when holes or a cut edge of a
    /// plate count as in the way, when the first pair of parallel faces
    /// is taken (a nozzle's flange for the housing), or when a refusal
    /// names no face. No other test reads the CAD faces of a solid for
    /// this.
    #[test]
    fn tubes_and_plates_are_swept_and_a_housing_is_not() {
        let model = fixture("heat-exchanger/SHELL_TUBE_HX.step");
        let tube = sweep(&model, body(&model, "tube_center"), 1e-7).unwrap();
        assert_eq!(tube.shape, Shape::Tube);
        assert!((tube.thickness - 0.003).abs() < 1e-9, "{tube:?}");
        assert_eq!(
            (tube.from.len(), tube.to.len(), tube.sides.len()),
            (1, 1, 2)
        );
        let CadSurface::Cylinder { radius, .. } = &model.faces[tube.from[0]].surface else {
            panic!(
                "the tube starts from {:?}",
                model.faces[tube.from[0]].surface
            );
        };
        assert!((radius - 0.0075).abs() < 1e-9, "{radius}");
        for name in ["tube_sheet_inlet", "baffle_2"] {
            let plate = sweep(&model, body(&model, name), 1e-7).unwrap();
            assert_eq!(plate.shape, Shape::Plate, "{name}");
            assert!((plate.thickness - 0.006).abs() < 1e-9, "{name}: {plate:?}");
            assert_eq!((plate.from.len(), plate.to.len()), (1, 1), "{name}");
            assert!(plate.sides.len() >= 8, "{name}: {plate:?}");
        }
        let why = sweep(&model, body(&model, "housing"), 1e-7).unwrap_err();
        assert!(
            why.contains("CAD face") && why.contains("cannot be swept"),
            "{why}"
        );

        // a block has three ways and takes the thinnest
        let plates = fixture("step-assemblies/duct.step");
        let s = sweep(&plates, body(&plates, "floor"), 1e-9).unwrap();
        assert_eq!(s.shape, Shape::Plate);
        assert!((s.thickness - 0.2).abs() < 1e-12, "{s:?}");
        assert_eq!(s.direction.map(f64::abs), [0.0, 0.0, 1.0]);
        assert_eq!(s.sides.len(), 4);
    }
}
