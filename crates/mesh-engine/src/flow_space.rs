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
    Domain, FlowFile, Found, Gap, GapChoice, GapState, Openings, Part, Refusal, Rim, Source,
    SourceFile, Vec3, gaps, propose, solid_parts, solids,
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
/// the name of the STEP file with the bytes `step`.
pub fn propose_file(
    file: &str,
    step: &[u8],
    parts: &Parts,
    resolution: Option<Resolution>,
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
    let flow = FlowFile {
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
        Ok(d) => json!({ "result": domain_listing(&flow, &part, &d)? }),
        Err(e) => json!({ "problem": problem(&e) }),
    };
    report["found"] = openings_listing(&part, &found);
    Ok((flow.write(), report))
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
    v["solids"] = (flow.solids.iter())
        .map(|s| json!({ "name": s.name, "kind": s.kind, "material": s.material }))
        .collect();
    Ok(v)
}
