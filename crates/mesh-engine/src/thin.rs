//! What the table of regions says of the sweep of a thin solid (MD-24).
//! The check itself reads only CAD faces and lives with them:
//! [`mesh_geometry::sweep`].

use mesh_geometry::step::StepBrep;
pub use mesh_geometry::sweep::{Shape, Sweep, sweep};

/// What the bodies list says of a sweep (`sweep` of a solid).
pub fn json(s: &Sweep) -> serde_json::Value {
    serde_json::json!({
        "shape": s.shape.name(),
        "thickness": s.thickness,
        // no minus zero in the output
        "direction": s.direction.map(|x| x + 0.0),
        "faces": {"from": s.from.len(), "to": s.to.len(), "sides": s.sides.len()},
    })
}

/// The `sweep` entry of a solid in the bodies list: how it is swept, or
/// `refused` with the reason.
pub fn entry(model: &StepBrep, body: usize) -> serde_json::Value {
    // two planes or two axes closer than this are the same
    let tol = model.precision.unwrap_or(0.0).max(1e-9);
    match sweep(model, body, tol) {
        Ok(s) => json(&s),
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
