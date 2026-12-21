//! The porous structure tools (`porous.*`, PS-01, PS-42, PS-43, PS-49, PS-54): write
//! a starter file, read and check a file, and make a zone's periodic unit
//! cell as a closed STL with its report. The structures themselves live in
//! the shared crate `mesh-porous` (through `mesh_engine::porous`), which
//! MurmelCraft uses too.

use mesh_engine::porous::{self, CellRequest, Generator, Structure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::Context;
use crate::diag::Diagnostic;
use crate::mesh::{Run, decode};

pub const POROUS_RESULT_FORMAT: &str = "koflcraft.porous-result";

fn result(kind: &str, extra: Value) -> Value {
    let mut r = json!({
        "format": POROUS_RESULT_FORMAT,
        "format_version": crate::FORMAT_VERSION,
        "kind": kind,
    });
    if let (Some(r), Some(e)) = (r.as_object_mut(), extra.as_object()) {
        for (k, v) in e {
            r.insert(k.clone(), v.clone());
        }
    }
    r
}

fn read_structure(ctx: &Context, path: &str) -> Result<Structure, Diagnostic> {
    let bytes = ctx.read(path)?;
    let text = String::from_utf8(bytes).map_err(|_| {
        Diagnostic::new("invalid_porous_structure", "the file is not UTF-8 text").with_path(path)
    })?;
    porous::read(&text).map_err(|issues| {
        let lines: Vec<String> = issues.iter().map(ToString::to_string).collect();
        Diagnostic::new(
            "invalid_porous_structure",
            format!("{} problem(s): {}", issues.len(), lines.join("; ")),
        )
        .with_path(path)
        .with_report(json!({ "issues": issues }))
    })
}

fn write_new(ctx: &Context, path: &str, bytes: &[u8]) -> Result<Value, Diagnostic> {
    let (dir, name) = ctx.target(path)?;
    dir.write_new(&name, bytes)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(path))?;
    Ok(json!({ "path": path, "blake3": mesh_engine::file_digest(bytes) }))
}

fn ends_with(path: &str, suffix: &str, what: &str) -> Result<(), Diagnostic> {
    if path.to_ascii_lowercase().ends_with(suffix) {
        Ok(())
    } else {
        Err(Diagnostic::new(
            "invalid_arguments",
            format!("the {what} is written as {suffix}: give it a name that ends in {suffix}"),
        )
        .with_path(path))
    }
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct NewInput {
    pub family: String,
    pub output: String,
}

/// Write a starter structure file with comments (PS-01).
pub(crate) fn new(input: Value, ctx: &Context) -> Run {
    let i: NewInput = decode(input)?;
    ends_with(&i.output, ".toml", "structure file")?;
    let text = porous::starter(&i.family).ok_or_else(|| {
        Diagnostic::new(
            "invalid_arguments",
            format!(
                "no starter for family \"{}\"; use tpms or honeycomb",
                i.family
            ),
        )
    })?;
    let file = write_new(ctx, &i.output, text.as_bytes())?;
    Ok(result(
        "new",
        json!({"output": i.output, "family": i.family, "files": [file],
               "next": "edit the file, then porous.inspect checks it and porous.cell makes a unit cell"}),
    ))
}

/// One zone as `porous.inspect` lists it.
fn zone_listing(z: &porous::Zone, units: porous::Units) -> Value {
    let period = z.generator.period();
    let mut v = json!({
        "name": z.name,
        "family": z.generator.family(),
        "frame": { "origin": z.frame.origin, "axes": z.frame.axes },
        "period": period,
    });
    match &z.generator {
        Generator::Tpms(t) => {
            v["type"] = json!(t.kind.name());
            v["form"] = json!(t.form.name());
            v["cell"] = json!(t.cell);
            match t.form {
                porous::Form::Sheet { wall } => v["wall"] = json!(wall),
                porous::Form::Network { level } => v["level"] = json!(level),
                porous::Form::Surface => {}
            }
            if let Some(f) = &t.formula {
                v["formula"] = json!(f.text());
            }
        }
        Generator::Honeycomb(h) => {
            v["shape"] = json!(h.shape.name());
            v["pitch"] = json!(h.pitch);
            v["wall"] = json!(h.wall);
            v["fillet"] = json!(h.fillet);
            v["closed_form"] = json!(h.numbers(units.mm()));
        }
    }
    v
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct InspectInput {
    pub structure: String,
}

/// Read and check a structure file and list its zones (PS-01).
pub(crate) fn inspect(input: Value, ctx: &Context) -> Run {
    let i: InspectInput = decode(input)?;
    let s = read_structure(ctx, &i.structure)?;
    let zones: Vec<Value> = s.zones.iter().map(|z| zone_listing(z, s.units)).collect();
    Ok(result(
        "inspect",
        json!({"structure": i.structure, "units": s.units.name(), "zones": zones,
               "checked": "every field of the file: names, ranges, walls against cells, fillets against channels, formulas parse and repeat after 2π"}),
    ))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct CellInput {
    pub structure: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub zone: Option<String>,
    /// Periods along each lattice axis: one number for all, or three.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells: Option<Value>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
    pub output: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub report: Option<String>,
}

fn cells_of(v: Option<&Value>) -> Result<[usize; 3], Diagnostic> {
    let bad = || {
        Diagnostic::new(
            "invalid_arguments",
            "cells is a whole number or three of them",
        )
    };
    match v {
        None => Ok([1, 1, 1]),
        Some(Value::Number(n)) => {
            let n = n.as_u64().ok_or_else(bad)? as usize;
            Ok([n; 3])
        }
        Some(Value::Array(a)) if a.len() == 3 => {
            let mut c = [0; 3];
            for (d, s) in c.iter_mut().zip(a) {
                *d = s.as_u64().ok_or_else(bad)? as usize;
            }
            Ok(c)
        }
        _ => Err(bad()),
    }
}

/// Make the periodic unit cell of a zone: a closed STL of the solid in
/// the lattice frame and its report (PS-42, PS-43, PS-49).
pub(crate) fn cell(input: Value, ctx: &Context) -> Run {
    let i: CellInput = decode(input)?;
    ends_with(&i.output, ".stl", "unit cell")?;
    if let Some(r) = &i.report {
        ends_with(r, ".toml", "report")?;
    }
    let s = read_structure(ctx, &i.structure)?;
    let zone = match &i.zone {
        Some(name) => s.zone(name).ok_or_else(|| {
            let names: Vec<&str> = s.zones.iter().map(|z| z.name.as_str()).collect();
            Diagnostic::new(
                "invalid_arguments",
                format!("no zone \"{name}\"; the file has {}", names.join(", ")),
            )
        })?,
        None if s.zones.len() == 1 => &s.zones[0],
        None => {
            let names: Vec<&str> = s.zones.iter().map(|z| z.name.as_str()).collect();
            return Err(Diagnostic::new(
                "invalid_arguments",
                format!(
                    "the file has several zones; pick one with zone: {}",
                    names.join(", ")
                ),
            ));
        }
    };
    let request = CellRequest {
        cells: cells_of(i.cells.as_ref())?,
        resolution: i.resolution.unwrap_or(porous::unit::DEFAULT_RESOLUTION),
        length: i.length,
    };
    let cell = porous::unit_cell(zone, s.units, &request).map_err(|e| match e {
        porous::CellError::TooLarge { .. } => Diagnostic::new("limit_exceeded", e),
        porous::CellError::Request(_) => Diagnostic::new("invalid_arguments", e),
    })?;
    let report = &cell.report;
    let report_json =
        serde_json::to_value(report).map_err(|e| Diagnostic::new("serialization_failed", e))?;
    if report.form != "surface" && !report.closed {
        return Err(Diagnostic::new(
            "porous_cell_open",
            format!(
                "{} edges are not used exactly twice in opposite directions",
                report.open_edges
            ),
        )
        .with_report(json!({ "report": report_json })));
    }
    let header = format!(
        "KoflCraft porous unit cell, zone {}, {}",
        zone.name,
        s.units.name()
    );
    let stl = cell.surface.stl(&header, 1.0);
    let report_text = report.to_toml();
    // Both names must be free before anything is written.
    if i.report.as_deref() == Some(i.output.as_str()) {
        return Err(Diagnostic::new(
            "invalid_arguments",
            "output and report need two names",
        ));
    }
    for path in std::iter::once(&i.output).chain(i.report.as_ref()) {
        ctx.target(path)?;
        if ctx.resolve(path).exists() {
            return Err(Diagnostic::new("io_error", "the output exists already").with_path(path));
        }
    }
    let mut files = vec![write_new(ctx, &i.output, &stl)?];
    if let Some(r) = &i.report {
        files.push(write_new(ctx, r, report_text.as_bytes())?);
    }
    Ok(result(
        "cell",
        json!({"structure": i.structure, "zone": zone.name, "output": i.output,
               "files": files, "report": report_json,
               "checked": "the solid is closed: every edge is used by two triangles in opposite directions; volume by the divergence theorem",
               "note": "The cell is in the lattice frame of the zone, in file units; the STL holds the walls and the caps on the box faces."}),
    ))
}
