//! The flow space of a CAD file for the tools (`flow.*`, FS-09 to FS-16,
//! FS-18): what openings its parts have and why, the gaps between them, a
//! flow space file with the likely openings named, and what such a file
//! makes. The search and the file live in the shared crate `mesh-flow`,
//! which MurmelCraft uses too.

use mesh_geometry::measure::measures;
use mesh_geometry::resolution::{Resolution, model_size};
use mesh_geometry::step::{StepBrep, read_step};
use mesh_geometry::tessellate::tessellate;
use serde_json::{Value, json};

use crate::flow::{
    Domain, FlowFile, Fluid, Found, Gap, GapChoice, GapState, Kind, Mesher, Openings, Part,
    Refusal, Rim, Source, SourceFile, Vec3, gaps, propose, solid_parts, solids,
};
use crate::{EngineError, ErrorCode};

fn invalid(e: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, e)
}

fn point(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn rim_listing(rim: &Rim) -> Value {
    json!({
        "edges": rim.edges(),
        "centre": point(rim.centre),
        "out": point(rim.out),
        "diameter": rim.diameter(),
        "area": rim.area,
        "flat": rim.uneven < 1e-3 * rim.diameter(),
        "ring": rim.is_ring(),
    })
}

fn found_listing(f: &Found) -> Value {
    let mut v = rim_listing(&f.rim);
    v["rank"] = json!(f.rank);
    v["reason"] = json!(f.reason);
    v["space"] = json!(f.space);
    v["end_face"] = json!(f.face);
    v["cad_name"] = json!(f.named);
    v
}

fn openings_listing(part: &Part, o: &Openings) -> Value {
    json!({
        "part": part.name(),
        "openings": o.all.iter().map(found_listing).collect::<Vec<_>>(),
        "spaces": o.spaces.iter().map(|s| json!({
            "volume": s.volume,
            "faces": s.faces,
            "openings": s.openings,
        })).collect::<Vec<_>>(),
        "gaps": gaps_listing(part),
    })
}

/// The gaps between the parts, with what is done with each. A gap nobody
/// has decided is taken for closed until then, where it can be.
fn gaps_listing(part: &Part) -> Value {
    let one = |g: &Gap| {
        json!({
            "parts": g.parts,
            "faces": g.faces,
            "width": g.width,
            "area": g.area,
            "at": point(g.centre),
            "state": g.state,
            "cannot_close": g.open_for_good(),
        })
    };
    part.gaps().iter().map(one).collect()
}

/// What a caller points at in place of a search: a CAD edge of the opening,
/// or a CAD face with it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum At {
    Edge(usize),
    Face(usize),
}

/// The parts a call is about: some of a file's solids by name, none for all
/// it shows, and the widest gap between them that is looked for (metres).
#[derive(Clone, Debug, Default)]
pub struct Parts {
    pub names: Vec<String>,
    pub gap_limit: Option<f64>,
    /// What is done with every gap.
    pub gaps: GapState,
}

fn part_of(step: &[u8], parts: &Parts) -> Result<(StepBrep, Part), EngineError> {
    let brep = read_step(step).map_err(invalid)?;
    let names: Vec<&str> = parts.names.iter().map(String::as_str).collect();
    let mut found = gaps(&brep, &names, parts.gap_limit).map_err(invalid)?;
    for g in &mut found {
        g.state = parts.gaps;
    }
    let part = Part::with_gaps(&brep, &names, found).map_err(invalid)?;
    Ok((brep, part))
}

/// The openings of the parts with a rank and a reason each, the spaces
/// behind them and the gaps between the parts; with `at` the one opening
/// there, `near` a point where another part cuts that edge or face in
/// pieces. Lengths are in metres.
pub fn find(
    step: &[u8],
    parts: &Parts,
    at: Option<At>,
    near: Option<[f64; 3]>,
) -> Result<Value, EngineError> {
    let (brep, part) = part_of(step, parts)?;
    let near = near.map(|[x, y, z]| Vec3::new(x, y, z));
    let mut v = match at {
        None => openings_listing(&part, &part.openings()),
        Some(at) => {
            let rim = match at {
                At::Edge(e) => part.rim_at_edge(e, near),
                At::Face(f) => part.rim_at_face(f, near),
            }
            .map_err(invalid)?;
            json!({ "part": part.name(), "openings": [rim_listing(&rim)] })
        }
    };
    v["chosen"] = json!(part.names());
    v["parts"] = json!(solids(&brep));
    Ok(v)
}

/// The proposed flow space file of the parts, and what it makes: `file` is
/// the name of the STEP file with the bytes `step`. With `solids` every
/// solid row says `meshed = true`: the parts are meshed with the fluid.
pub fn propose_file(
    file: &str,
    step: &[u8],
    parts: &Parts,
    resolution: Option<Resolution>,
    solids: bool,
) -> Result<(String, Value), EngineError> {
    let (brep, part) = part_of(step, parts)?;
    let found = part.openings();
    let (openings, inside) = propose(&part, &found);
    if openings.is_empty() {
        return Err(invalid(format!(
            "no likely opening in {:?}{}",
            part.name(),
            if found.all.is_empty() {
                ": it has no hole that leads into it, so it may be the flow space itself; then mesh the STEP file".to_string()
            } else {
                format!(
                    ", {} less likely; `flow.find` lists them with the reason",
                    found.all.len()
                )
            }
        )));
    }
    let names: Vec<&str> = part.names().iter().map(String::as_str).collect();
    let several = names.len() > 1;
    let mut flow = FlowFile {
        source: SourceFile::of(file, step, part.names()),
        resolution: resolution.unwrap_or_default(),
        inside,
        openings,
        gap_limit: parts.gap_limit,
        wall_per_part: several,
        gaps: part.gaps().iter().map(GapChoice::of).collect(),
        solids: solid_parts(&brep, &names).map_err(invalid)?,
        ..FlowFile::default()
    };
    let mut report = match flow.domain_of(&part) {
        Ok(d) => {
            table(&mut flow, &brep, &d)?;
            json!({ "result": domain_listing(&flow, &part, &d)? })
        }
        Err(e) => json!({ "problem": problem(&e) }),
    };
    for s in &mut flow.solids {
        s.meshed = solids;
    }
    report["found"] = openings_listing(&part, &found);
    report["solids"] = solids_listing(&flow);
    report["fluids"] = fluids_listing(&flow);
    Ok((flow.write(), report))
}

/// Fill in the table of regions of a proposed file (MD-26): the mesher of
/// every solid with its measured thickness and the reason, and a row for
/// every fluid. Thin is judged at the sizes `kofl mesh` takes at its
/// coarse level, from the smallest opening
/// ([`crate::domain_table::mesher`]).
fn table(flow: &mut FlowFile, model: &StepBrep, d: &Domain) -> Result<(), EngineError> {
    let smallest = (d.space.rims.iter())
        .map(|r| r.area)
        .filter(|a| *a > 0.0)
        .fold(f64::INFINITY, f64::min);
    if !smallest.is_finite() {
        return Ok(());
    }
    let basis = (smallest / std::f64::consts::PI).sqrt();
    let level = crate::settings::Level::default();
    let (_, max) = crate::duct::wall_sizes(basis * level.factor());
    let sizes = crate::bodies::sizes_of_bodies(model, flow.resolution)?;
    for s in &mut flow.solids {
        let found = (model.bodies.iter())
            .position(|b| b.solid && b.name == s.name)
            .and_then(|b| sizes[b]);
        let kind = match s.kind {
            Kind::Solid => mesh_core::patch::ZoneKind::Solid,
            Kind::Porous => mesh_core::patch::ZoneKind::Porous,
            Kind::Fluid => mesh_core::patch::ZoneKind::Fluid,
        };
        let (thickness, extent) = found.map_or((None, 0.0), |(t, e)| (Some(t.median), e));
        let entry = (model.bodies.iter())
            .position(|b| b.solid && b.name == s.name)
            .map(|b| crate::thin::entry(model, b));
        let sweep = entry.as_ref().and_then(crate::thin::verdict);
        let (mesher, _, mut note) =
            crate::domain_table::mesher(kind, thickness, extent, max, sweep.as_ref());
        // swept along a way that is not thin: rows as its edges ask for
        let along = (entry.as_ref())
            .filter(|_| mesher == Mesher::ThinPrisms)
            .and_then(|e| e["thickness"].as_f64())
            .and_then(|way| crate::domain_table::long_sweep(thickness, way, max));
        if let Some(text) = along {
            note = text;
        }
        s.mesher = Some(mesher);
        // the prisms go through the distance of the two CAD faces, which
        // the measure on the triangles only comes close to
        let swept = entry
            .as_ref()
            .filter(|_| mesher == Mesher::ThinPrisms)
            .and_then(|e| e["thickness"].as_f64());
        s.thickness = swept.or(thickness);
        s.note = note;
    }
    flow.fluids = (d.space.brep.bodies.iter())
        .map(|b| Fluid {
            name: b.name.clone(),
            // a space named by its openings is named after the fluid in it
            material: if b.name == "fluid" || b.name.starts_with("fluid_") {
                String::new()
            } else {
                b.name.clone()
            },
            mesher: Some(Mesher::PolyhedralLayers),
            note: crate::domain_table::mesher(
                mesh_core::patch::ZoneKind::Fluid,
                None,
                0.0,
                max,
                None,
            )
            .2,
        })
        .collect();
    Ok(())
}

/// The solid rows of the table of regions of a file.
fn solids_listing(flow: &FlowFile) -> Value {
    (flow.solids.iter())
        .map(|s| {
            json!({
                "name": s.name,
                "kind": s.kind,
                "material": s.material,
                "meshed": s.meshed,
                "mesher": s.mesher,
                "thickness": s.thickness,
                "note": s.note,
            })
        })
        .collect()
}

/// The fluid rows of the table of regions of a file.
fn fluids_listing(flow: &FlowFile) -> Value {
    (flow.fluids.iter())
        .map(|f| {
            json!({
                "name": f.name,
                "material": f.material,
                "mesher": f.mesher,
                "note": f.note,
            })
        })
        .collect()
}

/// Why there is no flow space, with the holes one gets outside through, or
/// the way from one space into another.
fn problem(e: &Refusal) -> Value {
    let mut v = json!({ "message": e.to_string() });
    match e {
        Refusal::Leak(l) => {
            v["holes"] = l.holes.iter().map(rim_listing).collect();
            v["at"] = json!(point(l.at));
            v["faces"] = json!(l.path);
            v["gap"] = json!(l.gap);
        }
        Refusal::Mixed(m) => {
            v["spaces"] = json!(m.names);
            v["at"] = json!(point(m.at));
            v["faces"] = json!(m.path);
            v["gap"] = json!(m.gap);
        }
        Refusal::Other(_) => {}
    }
    v
}

fn domain_listing(flow: &FlowFile, part: &Part, d: &Domain) -> Result<Value, EngineError> {
    let s = &d.space;
    let mut spaces = Vec::new();
    for (b, openings) in s.brep.bodies.iter().zip(&s.openings) {
        let mut faces: Vec<usize> = (b.faces.iter())
            .filter_map(|&f| match s.source[f] {
                Source::Cad(c) => Some(c),
                _ => None,
            })
            .collect();
        faces.sort_unstable();
        faces.dedup();
        spaces.push(json!({
            "name": b.name,
            "volume": measures(&s.brep, &b.faces).map_err(invalid)?.volume,
            "cad_faces": faces,
            "openings": openings
                .iter()
                .map(|&i| flow.openings[i].opening.name.as_str())
                .collect::<Vec<_>>(),
        }));
    }
    Ok(json!({
        "spaces": spaces,
        "patches": d.patches.iter().enumerate().map(|(k, p)| json!({
            "name": p.name,
            "role": p.role,
            "faces": d.patch_of.iter().filter(|&&q| q == k).count(),
        })).collect::<Vec<_>>(),
        "gaps_to_decide": d.undecided(part),
    }))
}

/// What a flow space file (`text`) makes of the STEP file `step` it names:
/// its spaces with their volumes (cubic metres), its patches, the gaps
/// between the parts and which of them are still to be decided, the solid
/// parts, and the triangles of the start mesh; `problem` instead where it is
/// not closed.
pub fn check_file(text: &str, step: &[u8]) -> Result<Value, EngineError> {
    let flow = FlowFile::read(text).map_err(invalid)?;
    flow.source.check(step).map_err(invalid)?;
    let brep = read_step(step).map_err(invalid)?;
    let part = flow.part(&brep).map_err(invalid)?;
    let mut v = match flow.domain_of(&part) {
        Ok(d) => {
            let mut v = domain_listing(&flow, &part, &d)?;
            let options = (flow.resolution)
                .options(model_size(&d.space.brep))
                .map_err(invalid)?;
            let mesh = tessellate(&d.space.brep, &[], &options);
            v["triangles"] = json!(mesh.triangles.len());
            v["resolution"] = json!(flow.resolution);
            if let [one] = v["spaces"]
                .as_array()
                .map(Vec::as_slice)
                .unwrap_or_default()
            {
                let volume = one["volume"].clone();
                v["volume"] = volume;
            }
            v
        }
        Err(e) => json!({ "problem": problem(&e) }),
    };
    v["part"] = json!(part.name());
    v["parts"] = json!(part.names());
    v["gaps"] = gaps_listing(&part);
    v["solids"] = solids_listing(&flow);
    v["fluids"] = fluids_listing(&flow);
    // rows of the table that name no space, where all spaces are taken
    if let (Some(spaces), true) = (v["spaces"].as_array(), flow.keep.is_empty()) {
        let lost: Vec<&str> = (flow.fluids.iter())
            .map(|f| f.name.as_str())
            .filter(|n| !spaces.iter().any(|s| s["name"] == *n))
            .collect();
        if !lost.is_empty() {
            v["fluids_without_space"] = json!(lost);
        }
    }
    Ok(v)
}
