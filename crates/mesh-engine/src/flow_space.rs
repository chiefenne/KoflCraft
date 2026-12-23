//! The flow space of a CAD part for the tools (`flow.*`, FS-08 to FS-16):
//! what openings a part has and why, a flow space file with the likely ones
//! named, and what such a file makes. The search and the file live in the
//! shared crate `mesh-flow`, which MurmelCraft uses too.

use mesh_geometry::resolution::Resolution;
use mesh_geometry::step::{StepBrep, read_step};
use serde_json::{Value, json};

use crate::flow::{
    Domain, FlowFile, Found, Openings, Part, Refusal, Rim, Source, SourceFile, propose, solids,
};
use crate::step_input::{StepInput, flow_input};
use crate::{EngineError, ErrorCode};

fn invalid(e: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, e)
}

fn rim_listing(rim: &Rim) -> Value {
    let point = |v: crate::flow::Vec3| [v.x, v.y, v.z];
    json!({
        "edges": rim.edges(),
        "centre": point(rim.centre),
        "out": point(rim.out),
        "diameter": rim.diameter(),
        "area": rim.area,
        "flat": rim.uneven < 1e-3 * rim.diameter(),
        "ring": rim.loops.len() > 1,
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
    })
}

/// What a caller points at in place of a search: a CAD edge of the opening,
/// or a CAD face with it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum At {
    Edge(usize),
    Face(usize),
}

fn part_of(step: &[u8], part: Option<&str>) -> Result<(StepBrep, Part), EngineError> {
    let brep = read_step(step).map_err(invalid)?;
    let part = Part::new(&brep, part).map_err(invalid)?;
    Ok((brep, part))
}

/// The openings of a part with a rank and a reason each, and the spaces
/// behind them; with `at` the one opening there. Lengths are in metres.
pub fn find(step: &[u8], part: Option<&str>, at: Option<At>) -> Result<Value, EngineError> {
    let (brep, part) = part_of(step, part)?;
    let mut v = match at {
        None => openings_listing(&part, &part.openings()),
        Some(at) => {
            let rim = match at {
                At::Edge(e) => part.rim_at_edge(e),
                At::Face(f) => part.rim_at_face(f, None),
            }
            .map_err(invalid)?;
            json!({ "part": part.name(), "openings": [rim_listing(&rim)] })
        }
    };
    v["parts"] = json!(solids(&brep));
    Ok(v)
}

/// The proposed flow space file of a part, and what it makes: `file` is the
/// name of the STEP file with the bytes `step`.
pub fn propose_file(
    file: &str,
    step: &[u8],
    part: Option<&str>,
    resolution: Option<Resolution>,
) -> Result<(String, Value), EngineError> {
    let (_, part) = part_of(step, part)?;
    let found = part.openings();
    let (openings, inside) = propose(&part, &found);
    if openings.is_empty() {
        return Err(invalid(format!(
            "no likely opening in the part {:?}{}",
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
    let flow = FlowFile {
        source: SourceFile::of(file, step, part.name()),
        resolution: resolution.unwrap_or_default(),
        inside,
        openings,
        walls: Vec::new(),
    };
    let mut report = match flow.domain_of(&part) {
        Ok(d) => json!({ "result": domain_listing(&flow, &d) }),
        Err(e) => json!({ "problem": problem(&e) }),
    };
    report["found"] = openings_listing(&part, &found);
    Ok((flow.write(), report))
}

/// Why there is no flow space, with the holes one gets outside through.
fn problem(e: &Refusal) -> Value {
    let mut v = json!({ "message": e.to_string() });
    if let Refusal::Leak(l) = e {
        v["holes"] = l.holes.iter().map(rim_listing).collect();
        v["at"] = json!([l.at.x, l.at.y, l.at.z]);
        v["faces"] = json!(l.path);
    }
    v
}

fn domain_listing(flow: &FlowFile, d: &Domain) -> Value {
    let s = &d.space;
    let spaces: Vec<Value> = s
        .brep
        .bodies
        .iter()
        .zip(&s.openings)
        .map(|(b, openings)| {
            let of = |f: &usize| match s.source[*f] {
                Source::Cad(c) => Some(c),
                _ => None,
            };
            json!({
                "cad_faces": b.faces.iter().filter_map(of).collect::<Vec<_>>(),
                "openings": openings
                    .iter()
                    .map(|&i| flow.openings[i].opening.name.as_str())
                    .collect::<Vec<_>>(),
            })
        })
        .collect();
    json!({
        "spaces": spaces,
        "patches": d.patches.iter().enumerate().map(|(k, p)| json!({
            "name": p.name,
            "role": p.role,
            "faces": d.patch_of.iter().filter(|&&q| q == k).count(),
        })).collect::<Vec<_>>(),
    })
}

/// What a flow space file (`text`) makes of the STEP file `step` it names:
/// its spaces and patches, and for one space the volume of its start mesh
/// (cubic metres); `problem` instead where it is not closed.
pub fn check_file(text: &str, step: &[u8]) -> Result<Value, EngineError> {
    let flow = FlowFile::read(text).map_err(invalid)?;
    flow.source.check(step).map_err(invalid)?;
    let brep = read_step(step).map_err(invalid)?;
    let domain = match flow.domain(&brep) {
        Ok(d) => d,
        Err(e) => return Ok(json!({ "part": flow.source.part, "problem": problem(&e) })),
    };
    let mut v = domain_listing(&flow, &domain);
    v["part"] = json!(flow.source.part);
    v["resolution"] = json!(flow.resolution);
    if domain.space.openings.len() == 1 {
        let input = StepInput::read(&flow_input(text, step), flow.resolution)?;
        let t = &input.wall;
        let volume: f64 = t
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| input.wall.vertices[i]);
                a.dot(b.cross(c)) / 6.0
            })
            .sum();
        v["volume"] = json!(volume);
        v["triangles"] = json!(t.triangles.len());
    }
    Ok(v)
}
