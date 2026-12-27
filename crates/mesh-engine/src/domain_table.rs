//! The table of regions of a STEP assembly (MD-26): one row per region
//! with its kind, its material, the mesher suggested for it and why.
//!
//! The rows come from the bodies list ([`crate::bodies::list`]): a closed
//! space is a fluid and gets polyhedra with wall layers; a solid gets
//! polyhedra, or swept prisms when it is thin (MD-23, MD-24). Thin is
//! measured, not guessed: the thickness of the solid on its own surface
//! ([`crate::bodies::Thickness`]) against the largest cell of the mesh
//! and against the length of the solid. The
//! engineer changes kind and material of a row with the same list the
//! mesh settings take (`domains.regions`); the table answers with that
//! list filled in, ready for `kofl mesh`.

use mesh_core::patch::{ZoneKind, handoff_name};
use mesh_geometry::resolution::Resolution;
use serde_json::{Value, json};

use crate::domains::{Region, valid_name};
use crate::flow::Mesher;
use crate::settings::Level;
use crate::step_input::{entry_for, glob};
use crate::thin::Shape;
use crate::{EngineError, ErrorCode};

/// A solid thinner than this many cells of the largest size is thin
/// (MD-24: "about 4 cells of its target size").
pub const THIN_BELOW: f64 = 4.0;
/// A thin solid is a sheet: its thickness is under this share of its
/// longest side. A cube a few cells across is coarse, not thin.
pub const SHEET: f64 = 0.25;
/// The cells a thin solid gets across (MD-24: at least 3).
pub const THIN_CELLS: usize = 3;
/// The wall layers a fluid gets where the settings name no count.
pub const LAYERS: usize = 3;

/// What the table is asked with.
#[derive(Clone, Debug, Default)]
pub struct Ask {
    /// How finely areas and volumes are measured.
    pub resolution: Option<Resolution>,
    /// The level of the mesh, for the sizes that are not given.
    pub level: Level,
    /// The smallest cell size (as `size.min` of the mesh settings).
    pub min: Option<f64>,
    /// The largest cell size (as `size.max` of the mesh settings).
    pub max: Option<f64>,
    /// The rows the engineer changed: the `domains.regions` list.
    pub regions: Vec<Region>,
}

fn invalid(e: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, e)
}

/// A length in metres as an engineer reads it: millimetres below a metre.
fn length(x: f64) -> String {
    let (v, unit) = if x.abs() < 1.0 {
        (1e3 * x, "mm")
    } else {
        (x, "m")
    };
    let digits = if v.abs() < 10.0 { 2 } else { 1 };
    format!("{v:.digits$} {unit}")
}

/// The reason of a solid that gets swept prisms along a way of `way`
/// that is not thin (4 cells of `max` or more): a body that is thin
/// between its walls (`thickness`) but can only be swept along its
/// length, as a block with bores along the bores. Its rows are not the
/// three of a thin plate: the sweep gives it as many as the edges of its
/// ends ask for (`mesh_algorithms::assembly_sweep::ROW_ASPECT`). None for
/// a sweep across a thin way.
pub fn long_sweep(thickness: Option<f64>, way: f64, max: f64) -> Option<String> {
    if way.is_nan() || way / max < THIN_BELOW {
        return None;
    }
    let thin = thickness.map_or(String::new(), |t| {
        format!(" Between its other walls it is about {} thick.", length(t))
    });
    Some(format!(
        "A solid that is swept along {}, {:.1} cells of the largest size ({}): swept prisms in rows along that way, as many as the edges of its two ends ask for, not {THIN_CELLS}.{thin}",
        length(way),
        way / max,
        length(max)
    ))
}

/// The mesher of a region of the kind `kind`, the thickness `thickness`,
/// the longest side `extent` and the largest cell `max`: its name in the
/// menu of MD-23, the cells the solid has across at `max`, and the reason
/// in a sentence. `sweep` is what [`crate::thin::sweep`] found for a
/// solid (None when it was not looked at): a thin solid that cannot be
/// swept keeps polyhedral cells, and the reason says why (MD-24).
pub fn mesher(
    kind: ZoneKind,
    thickness: Option<f64>,
    extent: f64,
    max: f64,
    sweep: Option<&Result<Shape, String>>,
) -> (Mesher, Option<f64>, String) {
    match kind {
        ZoneKind::Fluid => (
            Mesher::PolyhedralLayers,
            None,
            format!("A fluid: polyhedral cells with {LAYERS} layers on its walls."),
        ),
        ZoneKind::Porous => (
            Mesher::Polyhedral,
            None,
            "A porous region: polyhedral cells without layers.".to_string(),
        ),
        ZoneKind::Solid => {
            let Some(t) = thickness else {
                return (
                    Mesher::Polyhedral,
                    None,
                    "A solid whose thickness could not be measured: polyhedral cells without layers.".to_string(),
                );
            };
            let across = t / max;
            if across < THIN_BELOW && t >= SHEET * extent {
                (
                    Mesher::Polyhedral,
                    Some(across),
                    format!(
                        "A compact solid: about {} thick and {} long, {:.1} cells of the largest size ({}). Polyhedral cells without layers; a smaller size.max resolves it better.",
                        length(t),
                        length(extent),
                        across,
                        length(max)
                    ),
                )
            } else if let (true, Some(Err(why))) = (across < THIN_BELOW, sweep) {
                (
                    Mesher::Polyhedral,
                    Some(across),
                    format!(
                        "A thin solid that cannot be swept: about {} thick, {:.1} cells of the largest size ({}), under {THIN_BELOW:.0}. Polyhedral cells without layers; a smaller size.max resolves it better. {why}",
                        length(t),
                        across,
                        length(max)
                    ),
                )
            } else if across < THIN_BELOW {
                let shape = match sweep {
                    Some(Ok(Shape::Plate)) => " A plate: swept from one flat face to the other.",
                    Some(Ok(Shape::Tube)) => " A tube wall: swept from the bore to the outside.",
                    _ => "",
                };
                (
                    Mesher::ThinPrisms,
                    Some(across),
                    format!(
                        "A thin solid: about {} thick, {:.1} cells of the largest size ({}), under {THIN_BELOW:.0}. Swept prisms with {THIN_CELLS} cells across resolve the wall without small cells along it.{shape}",
                        length(t),
                        across,
                        length(max)
                    ),
                )
            } else {
                (
                    Mesher::Polyhedral,
                    Some(across),
                    format!(
                        "A bulky solid: about {} thick, {:.1} cells of the largest size ({}). Polyhedral cells without layers.",
                        length(t),
                        across,
                        length(max)
                    ),
                )
            }
        }
    }
}

/// The table of regions of the STEP file `bytes` (`domain.propose`): one
/// row per region with name, kind, material, suggested mesher, layers,
/// interfaces and the reason, the sizes the suggestion went by, and the
/// `domains.regions` list for the mesh settings.
pub fn propose(bytes: &[u8], ask: &Ask) -> Result<Value, EngineError> {
    for (key, v) in [("size.min", ask.min), ("size.max", ask.max)] {
        if v.is_some_and(|v| !(v.is_finite() && v > 0.0)) {
            return Err(EngineError::new(
                ErrorCode::InvalidArguments,
                format!("{key} must be positive"),
            ));
        }
    }
    let listed = crate::bodies::list(bytes, ask.resolution)?;
    let rows = |key: &str| listed[key].as_array().cloned().unwrap_or_default();
    if let Some(p) = listed["problems"].as_array().and_then(|p| p.first()) {
        return Err(invalid(format!(
            "the bodies of the STEP file do not join: {} (kofl call domain.bodies lists every problem)",
            p.as_str().unwrap_or("?")
        )));
    }
    let (solids, spaces, caps) = (rows("solids"), rows("spaces"), rows("caps"));
    if solids.is_empty() {
        return Err(invalid("the STEP file has no solid body"));
    }
    // the sizes: given, else as `kofl mesh` takes them (duct::setup): a
    // fraction of the equivalent radius of the smallest opening, or of
    // 3 V / A of the hull where nothing is open
    let smallest = caps
        .iter()
        .filter_map(|c| c["area"].as_f64())
        .filter(|a| *a > 0.0)
        .fold(f64::INFINITY, f64::min);
    let (basis, from) = if smallest.is_finite() {
        (
            (smallest / std::f64::consts::PI).sqrt(),
            "the equivalent radius of the smallest opening, sqrt(A / pi)",
        )
    } else {
        let (v, a) = (
            listed["hull"]["volume"].as_f64().unwrap_or(0.0),
            listed["hull"]["area"].as_f64().unwrap_or(0.0),
        );
        if !(v > 0.0 && a > 0.0) {
            return Err(invalid(
                "the model has neither an opening nor a volume to size the cells from",
            ));
        }
        (3.0 * v / a, "the model, 3 V / A (no opening)")
    };
    let (own_min, own_max) = crate::duct::wall_sizes(basis * ask.level.factor());
    let (min, max) = (ask.min.unwrap_or(own_min), ask.max.unwrap_or(own_max));
    if min > max {
        return Err(EngineError::new(
            ErrorCode::InvalidArguments,
            format!("size.min ({min}) is above size.max ({max})"),
        ));
    }
    // the rows the engineer changed
    let name_of = |v: &Value| v["region"].as_str().unwrap_or("?").to_string();
    let names: Vec<String> = solids.iter().chain(&spaces).map(name_of).collect();
    for (i, entry) in ask.regions.iter().enumerate() {
        let name = &entry.name;
        if !valid_name(&name.replace('*', "x")) {
            return Err(invalid(format!(
                "regions: the name {name:?} must be letters, digits, _ and - (at most 64), with * for any run of characters"
            )));
        }
        if entry.point.is_some() {
            return Err(invalid(format!(
                "regions, {name}: a body of a STEP file is found by its name; leave point out"
            )));
        }
        if entry.material.as_ref().is_some_and(|m| !valid_name(m)) {
            return Err(invalid(format!(
                "regions, {name}: the material tag must be letters, digits, _ and - (at most 64)"
            )));
        }
        if ask.regions[..i].iter().any(|o| o.name == *name) {
            return Err(invalid(format!("regions names {name:?} twice")));
        }
        if !names.iter().any(|n| glob(name, n)) {
            return Err(invalid(format!(
                "regions: the STEP file has no body or space named {name:?}; it has: {}",
                names.join(", ")
            )));
        }
    }
    let mut table = Vec::new();
    let mut list = Vec::new();
    let mut swept = 0usize;
    let mut tubes = 0usize;
    let mut long = 0usize;
    let mut unnamed: Vec<String> = Vec::new();
    let mut file_materials: Vec<String> = Vec::new();
    let pairs = |v: &Value, key: &str, with: &str| -> Vec<Value> {
        v[key]
            .as_array()
            .into_iter()
            .flatten()
            .map(|w| {
                // a body is named as its region is
                let other = w[with].as_str().unwrap_or("?");
                let other = solids
                    .iter()
                    .chain(&spaces)
                    .find(|s| s["name"] == other)
                    .map_or(other.to_string(), name_of);
                json!({"with": other, "area": w["area"], "connection": "conformal"})
            })
            .collect()
    };
    for (v, is_solid) in solids
        .iter()
        .map(|s| (s, true))
        .chain(spaces.iter().map(|s| (s, false)))
    {
        let name = name_of(v);
        let entry = entry_for(&ask.regions, &name);
        let from_file = v["material"].as_str().map(handoff_name);
        if let Some(m) = &from_file {
            file_materials.push(m.clone());
        }
        // a space is named after the word its caps share, the fluid in it
        let caps_word = (!is_solid && !name.starts_with("space_")).then(|| name.clone());
        let kind = entry.and_then(|e| e.kind).unwrap_or(if is_solid {
            ZoneKind::Solid
        } else {
            ZoneKind::Fluid
        });
        let (material, material_from) = match entry.and_then(|e| e.material.clone()) {
            Some(m) => (Some(m), "the regions list"),
            None if is_solid => (from_file, "the STEP file"),
            None => (caps_word, "the name of its openings"),
        };
        if material.is_none() {
            unnamed.push(name.clone());
        }
        let thickness = v["thickness"].as_f64();
        let side = |k: usize| {
            let at = |end: &str| v["box"][end][k].as_f64().unwrap_or(0.0);
            at("max") - at("min")
        };
        let extent = side(0).max(side(1)).max(side(2));
        let sweep = crate::thin::verdict(&v["sweep"]);
        let (mut mesher, across, mut reason) = mesher(kind, thickness, extent, max, sweep.as_ref());
        let along = (v["sweep"]["thickness"].as_f64())
            .filter(|_| mesher == Mesher::ThinPrisms)
            .and_then(|way| long_sweep(thickness, way, max));
        let is_long = (v["sweep"]["thickness"].as_f64()).is_some_and(|way| way / max >= THIN_BELOW);
        if let Some(text) = along {
            reason = text;
        }
        // the engineer's own pick in the list wins
        let picked = entry.and_then(|e| e.mesher).filter(|m| *m != mesher);
        if let Some(m) = picked {
            let fits = match kind {
                ZoneKind::Fluid => m == Mesher::PolyhedralLayers,
                _ => m != Mesher::PolyhedralLayers,
            };
            if !fits {
                return Err(invalid(format!(
                    "regions, {name}: the mesher does not fit the kind; a fluid takes polyhedral_layers, a solid or a porous region polyhedral or thin_prisms"
                )));
            }
            if m == Mesher::ThinPrisms {
                match &sweep {
                    Some(Ok(_)) => {}
                    Some(Err(why)) => {
                        return Err(invalid(format!(
                            "regions, {name}: thin_prisms needs a body that can be swept. {why}"
                        )));
                    }
                    None => {
                        return Err(invalid(format!(
                            "regions, {name}: thin_prisms is for a solid body"
                        )));
                    }
                }
            }
            reason = format!("Set in the regions list. The table's own pick: {reason}");
            mesher = m;
        }
        if mesher == Mesher::ThinPrisms && is_long {
            long += 1;
        } else if mesher == Mesher::ThinPrisms {
            swept += 1;
            tubes += usize::from(matches!(sweep, Some(Ok(Shape::Tube))));
        }
        let interfaces: Vec<Value> = if is_solid {
            let mut i = pairs(v, "touches", "body");
            i.extend(pairs(v, "wetted", "space"));
            i
        } else {
            pairs(v, "walls", "body")
        };
        let mut row = json!({
            "name": name,
            "kind": kind.name(),
            "material": material,
            "material_from": material.as_ref().map(|_| material_from),
            "mesher": mesher,
            "meshed_as": mesher,
            "layers": if kind == ZoneKind::Fluid { LAYERS } else { 0 },
            "volume": v["volume"],
            "interfaces": interfaces,
            "reason": reason,
            "changed": entry.is_some(),
        });
        if is_solid {
            row["thickness"] = json!(thickness);
            row["thickness_range"] = v["thickness_range"].clone();
            row["cells_across"] = json!({
                "at_largest_size": across,
                "at_smallest_size": thickness.map(|t| t / min),
            });
            row["outside"] = v["outside"].clone();
            row["sweep"] = v["sweep"].clone();
        } else {
            row["openings"] = v["caps"].clone();
        }
        table.push(row);
        let mut line = json!({"name": name, "kind": kind.name()});
        if let Some(m) = &material {
            line["material"] = json!(m);
        }
        if picked.is_some() || mesher == Mesher::ThinPrisms {
            line["mesher"] = json!(mesher);
        }
        list.push(line);
    }
    let mut notes: Vec<String> = Vec::new();
    if swept > 0 {
        let what = match (swept - tubes, tubes) {
            (plates, 0) => format!("{plates} thin plate{}", if plates == 1 { "" } else { "s" }),
            (0, tubes) => format!(
                "{tubes} thin tube wall{}",
                if tubes == 1 { "" } else { "s" }
            ),
            (plates, tubes) => format!(
                "{plates} thin plate{} and {tubes} thin tube wall{}",
                if plates == 1 { "" } else { "s" },
                if tubes == 1 { "" } else { "s" }
            ),
        };
        notes.push(format!(
            "{what} {} swept prisms: {THIN_CELLS} cells across, as columns of prisms over the points of one of the two large faces (`mesher: thin_prisms` in `settings`). Set `mesher: polyhedral` for a row in `regions` to fill it with polyhedral cells instead.",
            if swept == 1 { "gets" } else { "get" }
        ));
    }
    if long > 0 {
        notes.push(format!(
            "{long} solid{} swept along {} length {} swept prisms in rows along it, as many as the edges of its ends ask for (`mesher: thin_prisms` in `settings`). Set `mesher: polyhedral` for a row in `regions` to fill it with polyhedral cells instead.",
            if long == 1 { " that is" } else { "s that are" },
            if long == 1 { "its" } else { "their" },
            if long == 1 { "gets" } else { "get" }
        ));
    }
    file_materials.sort();
    file_materials.dedup();
    if solids.len() > 1
        && file_materials.len() == 1
        && !ask.regions.iter().any(|e| e.material.is_some())
    {
        notes.push(format!(
            "The file gives every body the material {:?}. CAD exports often lose the real materials: set them per row with `regions`.",
            file_materials[0]
        ));
    }
    if !unnamed.is_empty() {
        notes.push(format!(
            "No material for: {}. Set it with `regions`.",
            unnamed.join(", ")
        ));
    }
    Ok(json!({
        "unit": listed["unit"],
        "to_metre": listed["to_metre"],
        "resolution": listed["resolution"],
        "size": {
            "min": min,
            "max": max,
            "level": ask.level,
            "from": if ask.max.is_some() { "size.max as given" } else { from },
            "thin_below": THIN_BELOW * max,
        },
        "summary": {
            "regions": table.len(),
            "fluids": table.iter().filter(|r| r["kind"] == "fluid").count(),
            "solids": table.iter().filter(|r| r["kind"] == "solid").count(),
            "thin": swept,
            "swept": swept + long,
        },
        "regions": table,
        "settings": {"domains": {"regions": list}},
        "notes": notes,
    }))
}
