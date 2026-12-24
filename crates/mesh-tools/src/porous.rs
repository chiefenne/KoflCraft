//! The porous structure tools (`porous.*`, PS-01, PS-28 to PS-34, PS-41 to
//! PS-43, PS-49, PS-54): write a starter file, read and check a file, make
//! a zone's periodic unit cell as a closed STL with its report, put a
//! structure into a housing, change how its walls and cells grow across
//! the part (PS-07, PS-10, PS-23, PS-24, PS-27), and make it and its
//! housing one closed solid. The structures themselves live in the shared
//! crate `mesh-porous` (through `mesh_engine::porous`), which MurmelCraft
//! uses too.

use std::path::Path;

use mesh_engine::porous::{
    self, Body, BodyRequest, CellRequest, Generator, GradeChange, HouseOptions, Housed, Kind,
    Lattice, PorousFile, Shell, Structure,
};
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

fn read_file(ctx: &Context, path: &str) -> Result<PorousFile, Diagnostic> {
    let bytes = ctx.read(path)?;
    let text = String::from_utf8(bytes).map_err(|_| {
        Diagnostic::new("invalid_porous_structure", "the file is not UTF-8 text").with_path(path)
    })?;
    porous::parse(&text).map_err(|issues| refused(&issues, path))
}

fn refused(issues: &[porous::Issue], path: &str) -> Diagnostic {
    let lines: Vec<String> = issues.iter().map(ToString::to_string).collect();
    Diagnostic::new(
        "invalid_porous_structure",
        format!("{} problem(s): {}", issues.len(), lines.join("; ")),
    )
    .with_path(path)
    .with_report(json!({ "issues": issues }))
}

fn read_structure(ctx: &Context, path: &str) -> Result<Structure, Diagnostic> {
    porous::check(&read_file(ctx, path)?).map_err(|issues| refused(&issues, path))
}

/// The path of a structure's housing: its file is written relative to the
/// structure file.
fn housing_path(structure: &str, file: &str) -> String {
    let parent = Path::new(structure).parent().unwrap_or(Path::new(""));
    parent.join(file).to_string_lossy().into_owned()
}

fn housing_refused(message: impl std::fmt::Display, path: &str) -> Diagnostic {
    Diagnostic::new("invalid_porous_housing", message).with_path(path)
}

type Triangles = Vec<[[f64; 3]; 3]>;

/// The triangles of a housing's file and the file's digest.
fn housing_triangles(ctx: &Context, path: &str) -> Result<(Triangles, String), Diagnostic> {
    let bytes = ctx.read(path)?;
    let t = mesh_engine::porous_housing::triangles(&bytes).map_err(|e| housing_refused(e, path))?;
    Ok((t, mesh_engine::file_digest(&bytes)))
}

/// The housing of a structure file, read and with its inside found.
fn read_shell(
    ctx: &Context,
    structure: &str,
    s: &Structure,
    nodes: Option<f64>,
) -> Result<Option<(Shell, String)>, Diagnostic> {
    let Some(h) = &s.housing else {
        return Ok(None);
    };
    let path = housing_path(structure, &h.file);
    let (soup, digest) = housing_triangles(ctx, &path)?;
    let body = Body::new(&soup, h.scale(s.units)).map_err(|e| housing_refused(e, &path))?;
    let shell = Shell::new(h.clone(), body, nodes).map_err(|e| housing_refused(e, &path))?;
    Ok(Some((shell, digest)))
}

fn body_listing(b: &Body) -> Value {
    let (lo, hi) = b.bounds();
    json!({
        "triangles": b.triangle_count(),
        "open_edges": b.open_edges(),
        "volume": b.volume(),
        "bounds": { "lo": lo, "hi": hi },
    })
}

fn write_new(ctx: &Context, path: &str, bytes: &[u8]) -> Result<Value, Diagnostic> {
    let (dir, name) = ctx.target(path)?;
    dir.write_new(&name, bytes)
        .map_err(|e| Diagnostic::new("io_error", e).with_path(path))?;
    Ok(json!({ "path": path, "blake3": mesh_engine::file_digest(bytes) }))
}

/// Write an STL and its report; both names must be free before anything is
/// written.
fn write_pair(
    ctx: &Context,
    output: &str,
    stl: &[u8],
    report: Option<&str>,
    text: &str,
) -> Result<Vec<Value>, Diagnostic> {
    names_free(ctx, output, report)?;
    let mut files = vec![write_new(ctx, output, stl)?];
    if let Some(r) = report {
        files.push(write_new(ctx, r, text.as_bytes())?);
    }
    Ok(files)
}

fn names_free(ctx: &Context, output: &str, report: Option<&str>) -> Result<(), Diagnostic> {
    if report == Some(output) {
        return Err(Diagnostic::new(
            "invalid_arguments",
            "output and report need two names",
        ));
    }
    for path in std::iter::once(output).chain(report) {
        ctx.target(path)?;
        if ctx.resolve(path).exists() {
            return Err(Diagnostic::new("io_error", "the output exists already").with_path(path));
        }
    }
    Ok(())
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
    if let Some(n) = z.around {
        v["around"] = json!(n);
    }
    let j = &z.join;
    v["join"] = json!({ "fillet": j.fillet, "ramp_band": j.ramp_band, "ramp_extra": j.ramp_extra,
        "skin": j.skin, "fill_below": j.fill_below });
    v
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct InspectInput {
    pub structure: String,
}

/// Grid nodes with which `porous.inspect` tries a housing.
const INSPECT_NODES: f64 = 2.0e5;

/// Read and check a structure file and its housing, and list its zones
/// (PS-01, PS-28).
pub(crate) fn inspect(input: Value, ctx: &Context) -> Run {
    let i: InspectInput = decode(input)?;
    let file = read_file(ctx, &i.structure)?;
    let s = porous::check(&file).map_err(|e| refused(&e, &i.structure))?;
    let mut zones: Vec<Value> = s.zones.iter().map(|z| zone_listing(z, s.units)).collect();
    let read = read_shell(ctx, &i.structure, &s, Some(INSPECT_NODES))?;
    for ((listing, z), spec) in zones.iter_mut().zip(&s.zones).zip(&file.zones) {
        if z.is_plain() {
            continue;
        }
        listing["grade"] = json!(spec.grade);
        if let Some((shell, _)) = &read {
            let l = Lattice::in_housing(z, shell).map_err(|e| refused(&[e], &i.structure))?;
            listing["graded"] = json!(l.report);
        }
    }
    let housing = read.map(|(shell, digest)| {
        let h = &shell.housing;
        let ports: Vec<Value> = h
            .ports
            .iter()
            .map(|p| {
                json!({ "name": p.name, "at": p.at, "out": p.out, "radius": p.radius,
                    "passage": p.passage.name(), "clear": p.clear, "seal": p.seal })
            })
            .collect();
        json!({ "file": h.file, "blake3": digest, "kind": h.kind.name(), "wall": h.wall,
            "ports": ports, "surface": body_listing(&shell.body) })
    });
    Ok(result(
        "inspect",
        json!({"structure": i.structure, "units": s.units.name(), "zones": zones, "housing": housing,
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

fn pick_zone<'a>(s: &'a Structure, name: Option<&str>) -> Result<&'a porous::Zone, Diagnostic> {
    match name {
        Some(name) => s.zone(name).ok_or_else(|| {
            let names: Vec<&str> = s.zones.iter().map(|z| z.name.as_str()).collect();
            Diagnostic::new(
                "invalid_arguments",
                format!("no zone \"{name}\"; the file has {}", names.join(", ")),
            )
        }),
        None if s.zones.len() == 1 => Ok(&s.zones[0]),
        None => {
            let names: Vec<&str> = s.zones.iter().map(|z| z.name.as_str()).collect();
            Err(Diagnostic::new(
                "invalid_arguments",
                format!(
                    "the file has several zones; pick one with zone: {}",
                    names.join(", ")
                ),
            ))
        }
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
    let zone = pick_zone(&s, i.zone.as_deref())?;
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
    let files = write_pair(ctx, &i.output, &stl, i.report.as_deref(), &report_text)?;
    Ok(result(
        "cell",
        json!({"structure": i.structure, "zone": zone.name, "output": i.output,
               "files": files, "report": report_json,
               "checked": "the solid is closed: every edge is used by two triangles in opposite directions; volume by the divergence theorem",
               "note": "The cell is in the lattice frame of the zone, in file units; the STL holds the walls and the caps on the box faces."}),
    ))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct HouseInput {
    pub structure: String,
    /// The housing's surface, STL or STEP.
    pub housing: String,
    pub output: String,
    /// The unit of an STL: `mm` (default), `cm`, `m` or `in`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub units: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<Kind>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall: Option<f64>,
}

/// Put a structure into a housing: find what the surface is and its
/// openings, and write the structure file with the housing, its ports and
/// the join (PS-28 to PS-31).
pub(crate) fn house(input: Value, ctx: &Context) -> Run {
    let i: HouseInput = decode(input)?;
    ends_with(&i.output, ".toml", "structure file")?;
    let file = read_file(ctx, &i.structure)?;
    let (soup, digest) = housing_triangles(ctx, &i.housing)?;
    let name = porous::seen_from(&ctx.resolve(&i.output), &ctx.resolve(&i.housing));
    let options = HouseOptions {
        units: i.units.clone(),
        kind: i.kind,
        wall: i.wall,
    };
    let placed =
        porous::house(&file, &name, &soup, &options).map_err(|e| refused(&e, &i.structure))?;
    let s = porous::check(&placed.file).map_err(|e| refused(&e, &i.structure))?;
    let text = porous::write(&placed.file).map_err(|e| refused(&[e], &i.structure))?;
    let surface = body_listing(&placed.body);
    let housing = s
        .housing
        .clone()
        .ok_or_else(|| housing_refused("the file has no housing", &i.output))?;
    // What cannot be used is still written, for the engineer to correct
    // the ports in, with the reason beside it.
    let problem = Shell::new(housing, placed.body, Some(INSPECT_NODES))
        .err()
        .map(|e| e.to_string());
    let written = write_new(ctx, &i.output, text.as_bytes())?;
    let openings: Vec<Value> = placed
        .openings
        .iter()
        .map(|o| {
            json!({ "at": o.at, "out": o.out, "radius": o.radius, "area": o.area,
                "port": o.likely })
        })
        .collect();
    let spec = placed.file.housing.as_ref();
    let mut surface = surface;
    surface["blake3"] = json!(digest);
    Ok(result(
        "house",
        json!({"structure": i.structure, "output": i.output, "files": [written],
               "kind": spec.map(|h| h.kind), "ports": spec.map(|h| &h.ports),
               "join": placed.file.zones.iter().map(|z| &z.join).collect::<Vec<_>>(),
               "surface": surface, "openings": openings, "problem": problem,
               "next": "check kind and ports (kind = \"solid\": the file is the metal; \"flow\": the space inside it), then porous.body makes the solid"}),
    ))
}

#[derive(Deserialize, Serialize)]
pub struct GradeInput {
    pub structure: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub zone: Option<String>,
    pub output: String,
    /// `thickness`, `cell`, `blend`, `around` and `datums`, as in the file.
    #[serde(flatten)]
    pub change: GradeChange,
}

/// Change how the walls and cells of a zone grow across the part and
/// write the file anew (PS-07, PS-10, PS-23, PS-24).
pub(crate) fn grade(input: Value, ctx: &Context) -> Run {
    let i: GradeInput = decode(input)?;
    ends_with(&i.output, ".toml", "structure file")?;
    let mut file = read_file(ctx, &i.structure)?;
    let s = porous::check(&file).map_err(|e| refused(&e, &i.structure))?;
    let name = pick_zone(&s, i.zone.as_deref())?.name.clone();
    let at = file.zones.iter().position(|z| z.name == name).unwrap_or(0);
    file.regrade(at, &i.change);
    let s = porous::check(&file).map_err(|e| refused(&e, &i.structure))?;
    // The housing is named as seen from the structure file.
    if let Some(h) = &mut file.housing {
        let path = housing_path(&i.structure, &h.file);
        h.file = porous::seen_from(&ctx.resolve(&i.output), &ctx.resolve(&path));
    }
    let text = porous::write(&file).map_err(|e| refused(&[e], &i.structure))?;
    let written = write_new(ctx, &i.output, text.as_bytes())?;
    Ok(result(
        "grade",
        json!({"structure": i.structure, "zone": name, "output": i.output, "files": [written],
               "format_version": file.format_version, "grade": file.zones[at].grade,
               "around": s.zones[at].around, "datums": file.datums,
               "next": "porous.inspect says what walls and cells the grading gives in the housing, porous.cell and porous.body make them"}),
    ))
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BodyInput {
    pub structure: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub zone: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution: Option<usize>,
    pub output: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub report: Option<String>,
}

/// Make a zone and its housing one closed solid: an STL and its report
/// (PS-31, PS-32, PS-34, PS-41, PS-42).
pub(crate) fn body(input: Value, ctx: &Context) -> Run {
    let i: BodyInput = decode(input)?;
    ends_with(&i.output, ".stl", "solid")?;
    if let Some(r) = &i.report {
        ends_with(r, ".toml", "report")?;
    }
    let s = read_structure(ctx, &i.structure)?;
    let zone = pick_zone(&s, i.zone.as_deref())?;
    names_free(ctx, &i.output, i.report.as_deref())?;
    let no_housing = || {
        Diagnostic::new(
            "invalid_arguments",
            "the structure has no housing; porous.house puts it into one, porous.cell makes a piece of it alone",
        )
        .with_path(&i.structure)
    };
    let (shell, digest) = read_shell(ctx, &i.structure, &s, None)?.ok_or_else(no_housing)?;
    let lattice = Lattice::in_housing(zone, &shell).map_err(|e| refused(&[e], &i.structure))?;
    let housed = Housed::new(&s, &lattice, &shell).ok_or_else(no_housing)?;
    let request = BodyRequest {
        resolution: i.resolution,
    };
    let fused = porous::fused_body(&housed, s.units, &request).map_err(|e| match e {
        porous::CellError::TooLarge { .. } => Diagnostic::new("limit_exceeded", e),
        porous::CellError::Request(_) => Diagnostic::new("invalid_arguments", e),
    })?;
    let report = serde_json::to_value(&fused.report)
        .map_err(|e| Diagnostic::new("serialization_failed", e))?;
    if !fused.report.closed {
        return Err(Diagnostic::new(
            "porous_cell_open",
            format!(
                "{} edges are not used exactly twice in opposite directions",
                fused.report.open_edges
            ),
        )
        .with_report(json!({ "report": report })));
    }
    let header = format!(
        "KoflCraft porous body, zone {}, {}",
        zone.name,
        s.units.name()
    );
    let files = write_pair(
        ctx,
        &i.output,
        &fused.surface.stl(&header, 1.0),
        i.report.as_deref(),
        &fused.report.to_toml(),
    )?;
    Ok(result(
        "body",
        json!({"structure": i.structure, "zone": zone.name, "output": i.output, "files": files,
               "housing_blake3": digest, "report": report,
               "checked": "the solid is closed; its parts and the fluid's spaces are counted on the same grid, with the ports each space reaches",
               "note": "In file units and the housing's coordinates. `report.ok` is false when something in `report.problems` needs a look."}),
    ))
}
