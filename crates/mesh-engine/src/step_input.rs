//! A STEP file as the input of `kofl mesh` and the patch tools (route 2
//! of the STEP hand-over, STP-05): the start mesh of its faces stands in
//! for the STL everywhere (patch maps name its facets, ports are detected
//! on it), every patch is snapped to whole CAD faces, and the wall remesh
//! projects onto the exact faces and the curves of the CAD edges it
//! follows instead of onto the start mesh.
//!
//! The flow space of a CAD part, or of several parts joined
//! (`housing.flow.toml`, FS-15, FS-18), is such an input too: its faces are
//! the CAD faces the fluid touches, turned round, and the caps and ducts of
//! its openings. One input holds one space. The tools read that file and the
//! STEP file beside it and hand both on as one ([`flow_input`]), so nothing
//! after them needs to know.
//!
//! A file with two or more solids is an assembly (MD-06, MD-10, MD-19):
//! its bodies are joined on their CAD faces ([`mesh_geometry::assembly`]),
//! every solid and every closed space between them is a region, and the
//! start mesh is the outer boundary of all of them. The faces inside (the
//! contacts of two solids, the walls between a solid and a space) are
//! meshed with the boundary as one surface ([`StepInput::joined_wall`]).

use std::collections::BTreeSet;

use mesh_algorithms::assembly_sweep::{START_SHARE, SweepAsk, Swept, start_stretch, sweep_walls};
use mesh_algorithms::assembly_wall::{FaceAsk, assembly_wall_of};
use mesh_algorithms::exact_source::{ExactCurves, ExactFaces, StepWall, step_wall};
use mesh_algorithms::remesh::{RemeshOptions, RemeshStats};
use mesh_algorithms::sizing::SizeField;
use mesh_core::patch::{ZoneKind, handoff_name};
use mesh_geometry::ClosedSurface;
use mesh_geometry::assembly::{Assembly, Side, Sides, assemble};
use mesh_geometry::measure::{Measures, measures};
use mesh_geometry::resolution::{Resolution, model_size};
use mesh_geometry::step::{StepBrep, read_step};
use mesh_geometry::step_exact::to_core;
use mesh_geometry::tessellate::tessellate;
use mesh_geometry::trimmed::FaceSet;

use crate::flow::{Domain, FlowFile, Refusal, Role};
use crate::patches::{PatchDef, PatchMap, PatchRole, version_of};
use crate::{EngineError, ErrorCode};

fn invalid(e: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::InvalidDomain, e)
}

/// The start of a flow space file and its STEP file held as one.
const FLOW_INPUT: &[u8] = b"koflcraft flow space file and STEP file\n";

/// The flow space file `text` and the STEP file `step` it names as one
/// input, in memory only; with `space` only the space of that name.
pub fn flow_input(text: &str, space: Option<&str>, step: &[u8]) -> Vec<u8> {
    let space = space.map_or_else(String::new, |s| format!("\nspace {s}"));
    let mut out = Vec::with_capacity(FLOW_INPUT.len() + 16 + text.len() + space.len() + step.len());
    out.extend_from_slice(FLOW_INPUT);
    for part in [text, &space] {
        out.extend_from_slice(&(part.len() as u64).to_le_bytes());
    }
    for part in [text.as_bytes(), space.as_bytes(), step] {
        out.extend_from_slice(part);
    }
    out
}

/// What [`flow_input`] put together.
struct FlowParts<'a> {
    text: &'a str,
    space: Option<&'a str>,
    /// The text and the choice of the space.
    named: &'a [u8],
    step: &'a [u8],
}

fn flow_parts(data: &[u8]) -> Option<FlowParts<'_>> {
    let rest = data.strip_prefix(FLOW_INPUT)?;
    let (n, rest) = rest.split_first_chunk::<8>()?;
    let (m, rest) = rest.split_first_chunk::<8>()?;
    let size = |x: &[u8; 8]| usize::try_from(u64::from_le_bytes(*x)).ok();
    let (n, m) = (size(n)?, size(m)?);
    let (named, step) = rest.split_at_checked(n.checked_add(m)?)?;
    let (text, space) = named.split_at_checked(n)?;
    let space = std::str::from_utf8(space).ok()?;
    Some(FlowParts {
        text: std::str::from_utf8(text).ok()?,
        space: space.strip_prefix("\nspace "),
        named,
        step,
    })
}

/// Whether `data` is the flow space of a CAD part ([`flow_input`]).
pub fn is_flow_space(data: &[u8]) -> bool {
    data.starts_with(FLOW_INPUT)
}

/// The bytes whose digest names the geometry in `data`: the file itself,
/// and of a flow space the text of its file, which holds the BLAKE3 of the
/// STEP file, with the name of the space where one of several is taken.
pub fn named_by(data: &[u8]) -> &[u8] {
    flow_parts(data).map_or(data, |p| p.named)
}

/// The resolution a flow space file asks for; `None` for another file.
pub fn own_resolution(data: &[u8]) -> Result<Option<Resolution>, EngineError> {
    let Some(p) = flow_parts(data) else {
        return Ok(None);
    };
    Ok(Some(FlowFile::read(p.text).map_err(invalid)?.resolution))
}

/// The patch role of an opening or a named wall.
pub fn patch_role(role: Role) -> PatchRole {
    match role {
        Role::Inlet => PatchRole::Inlet,
        Role::Outlet => PatchRole::Outlet,
        Role::Wall => PatchRole::Wall,
        Role::Symmetry => PatchRole::Symmetry,
    }
}

/// A flow space file with its STEP model and the flow space its choices
/// make.
struct Flow {
    file: FlowFile,
    step: StepBrep,
    domain: Domain,
    /// The solids that fill the gaps the file closes.
    fills: Vec<Fill>,
}

impl Flow {
    /// Whether the file is meshed as an assembly, its spaces and its
    /// meshed solids the regions of one mesh: with a solid that is
    /// meshed, or with more than one space (they touch nowhere, each is a
    /// region for itself). One space alone is one body.
    fn in_regions(&self) -> bool {
        self.file.solids.iter().any(|s| s.meshed) || self.domain.space.brep.bodies.len() > 1
    }
}

/// The filling of a gap between two parts that is closed.
struct Fill {
    /// The number of the gap among the gaps of the part.
    gap: usize,
    parts: [String; 2],
    /// The CAD faces of each part that look at the other across it.
    faces: [Vec<usize>; 2],
    solid: StepBrep,
}

/// The STEP model in `data`, or the flow space file with it.
fn model(data: &[u8]) -> Result<(StepBrep, Option<Flow>), EngineError> {
    let Some(p) = flow_parts(data) else {
        return Ok((read_step(data).map_err(invalid)?, None));
    };
    let mut file = FlowFile::read(p.text).map_err(invalid)?;
    if let Some(space) = p.space {
        file.keep = vec![space.to_string()];
    }
    file.source.check(p.step).map_err(invalid)?;
    let brep = read_step(p.step).map_err(invalid)?;
    let refused = |e: Refusal| invalid(format!("the flow space: {e}"));
    let part = file.part(&brep).map_err(|e| refused(Refusal::Other(e)))?;
    let domain = file.domain_of(&part).map_err(refused)?;
    let open = domain.undecided(&part);
    if !open.is_empty() {
        let list: Vec<String> = (open.iter().take(5))
            .map(|&g| part.gaps()[g].words())
            .collect();
        return Err(invalid(format!(
            "{} along this flow space {} not decided yet: {}{}. Write state = \"close\" or \"keep\" in the [[gap]] of each (kofl flow check FILE.flow.toml lists them)",
            if open.len() == 1 {
                "a gap between two parts".to_string()
            } else {
                format!("{} gaps between parts", open.len())
            },
            if open.len() == 1 { "is" } else { "are" },
            list.join("; "),
            if open.len() > 5 { "; and more" } else { "" }
        )));
    }
    let space = domain.space.brep.clone();
    let fills = (part.gaps().iter().enumerate())
        .filter_map(|(gap, g)| {
            Some(Fill {
                gap,
                parts: g.parts.clone(),
                faces: g.faces.clone(),
                solid: g.filling()?.clone(),
            })
        })
        .collect();
    Ok((
        space,
        Some(Flow {
            file,
            step: brep,
            domain,
            fills,
        }),
    ))
}

/// The first of the group `i` is in (union-find with path halving).
fn root_of(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// What a flow space file says about the assembly made of its solids and
/// its spaces ([`flow_assembly`]).
#[derive(Default)]
struct FlowNames {
    /// The space behind every surface body, by the body's name.
    space_of: std::collections::BTreeMap<String, String>,
    /// The role of every patch a surface body makes.
    roles: std::collections::BTreeMap<String, PatchRole>,
    /// Kind, material and mesher of the regions the file has rows for.
    rows: Vec<crate::domains::Region>,
    /// The solid parts that are left out of the mesh, by name.
    left: BTreeSet<String>,
    /// The fillings of closed gaps that are part of a meshed part: the
    /// name of the filling's body and of the part.
    joined: Vec<(String, String)>,
    /// The patch of the faces of those parts that the fluid touches, by
    /// the face's number in the assembly's model.
    wall_of: std::collections::BTreeMap<usize, String>,
}

/// The solids of a flow space file and its spaces as one assembly
/// (MD-06, FS-16): the solid parts of the file as they are in the STEP
/// model, and every face that closes a space without being a face of one
/// of them (the cap of an opening, the wall of a duct in front of it, the
/// end of a closed gap) as a surface body named after its patch. The
/// spaces are then the closed spaces between the solids and those
/// surfaces, as in a STEP file that has its caps drawn. A part whose row
/// does not call it meshed is in the assembly all the same, so that the
/// parts beside it are cut where they touch it; [`FlowNames::left`] says
/// that it gets no cells.
fn flow_assembly(flow: &Flow) -> Result<(StepBrep, FlowNames), EngineError> {
    use crate::flow::{Kind, Source};
    use mesh_geometry::step::{StepBody, StepEdge};
    use std::collections::BTreeMap;
    let (model, file, d) = (&flow.step, &flow.file, &flow.domain);
    let mut out = StepBrep {
        bodies: Vec::new(),
        faces: Vec::new(),
        edges: Vec::new(),
        ..model.clone()
    };
    // a face of `from` with its edges, into `out` as a face of `body`
    fn copy(
        out: &mut StepBrep,
        from: &StepBrep,
        edges: &mut BTreeMap<usize, usize>,
        f: usize,
        body: usize,
    ) -> usize {
        let mut face = from.faces[f].clone();
        let mut at = |e: usize| {
            *edges.entry(e).or_insert_with(|| {
                out.edges.push(StepEdge {
                    faces: Vec::new(),
                    ..from.edges[e].clone()
                });
                out.edges.len() - 1
            })
        };
        face.edges = face.edges.iter().map(|&e| at(e)).collect();
        for l in &mut face.loops {
            for r in l.iter_mut() {
                r.0 = at(r.0);
            }
        }
        face.body = body;
        let new = out.faces.len();
        for &e in &face.edges {
            out.edges[e].faces.push(new);
        }
        out.faces.push(face);
        new
    }
    let mut names = FlowNames::default();
    // the solid parts, as the STEP file has them
    let mut edges = BTreeMap::new();
    let meshed = |name: &str| file.solids.iter().any(|s| s.meshed && s.name == name);
    // where every face of the STEP model is in the assembly's model
    let mut moved_to: BTreeMap<usize, usize> = BTreeMap::new();
    for body in &model.bodies {
        if !body.solid || !file.source.parts.contains(&body.name) {
            continue;
        }
        if !meshed(&body.name) {
            names.left.insert(body.name.clone());
        }
        let b = out.bodies.len();
        let mut at = BTreeMap::new();
        for &f in &body.faces {
            at.insert(f, copy(&mut out, model, &mut edges, f, b));
        }
        moved_to.extend(at.iter().map(|(&f, &new)| (f, new)));
        let moved = |l: &Vec<usize>| l.iter().filter_map(|f| at.get(f).copied()).collect();
        out.bodies.push(StepBody {
            faces: moved(&body.faces),
            shells: body.shells.iter().map(moved).collect(),
            ..body.clone()
        });
    }
    // the fillings of the gaps that are closed: they keep the fluid in
    // and are never meshed
    let mut filled: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let facing: Vec<usize> = (flow.fills.iter())
        .flat_map(|f| f.faces.iter().flatten().copied())
        .collect();
    let areas = if facing.is_empty() {
        Vec::new()
    } else {
        measures(model, &facing).map_err(invalid)?.areas
    };
    for fill in &flow.fills {
        // between two parts that are meshed the filling is part of one
        // of them, so that the two touch: of the one whose faces at the
        // gap are the smaller. Its faces beside the gap then run on over
        // the ends of the filling (the wall of a hole over the ring round
        // the pipe in it), and no narrow strip is left between two
        // regions. Of two alike, the one that is not swept.
        let [a, b] = &fill.parts;
        let swept = |name: &str| {
            (file.solids.iter())
                .any(|s| s.name == name && s.mesher == Some(crate::flow::Mesher::ThinPrisms))
        };
        let facing = |k: usize| -> f64 {
            (fill.faces[k].iter())
                .map(|&f| areas.get(f).copied().unwrap_or(0.0))
                .sum()
        };
        let owner = (meshed(a) && meshed(b)).then(|| {
            let (of_a, of_b) = (facing(0), facing(1));
            if of_b < 0.99 * of_a {
                b
            } else if of_a < 0.99 * of_b {
                a
            } else if swept(a) && !swept(b) {
                b
            } else {
                a
            }
        });
        let mut edges = BTreeMap::new();
        for body in &fill.solid.bodies {
            let b = out.bodies.len();
            let name = format!(
                "gap {} between {} and {}",
                fill.gap + 1,
                fill.parts[0],
                fill.parts[1]
            );
            let at: Vec<usize> = (body.faces.iter())
                .map(|&f| copy(&mut out, &fill.solid, &mut edges, f, b))
                .collect();
            filled.entry(fill.gap).or_default().extend(&at);
            names.left.insert(name.clone());
            if let Some(owner) = owner {
                names.joined.push((name.clone(), owner.clone()));
            }
            out.bodies.push(StepBody {
                name: name.clone(),
                part: name,
                shells: vec![at.clone()],
                faces: at,
                ..body.clone()
            });
        }
    }
    // the faces that close the spaces and are no face of a solid
    let space = &d.space.brep;
    let mut edges = BTreeMap::new();
    let mut sheet: BTreeMap<usize, usize> = BTreeMap::new();
    for (f, source) in d.space.source.iter().enumerate() {
        let (Some(&p), Some(face)) = (d.patch_of.get(f), space.faces.get(f)) else {
            continue;
        };
        let Some(patch) = d.patches.get(p) else {
            continue;
        };
        // a face of a part is there already; of a part that is left out
        // it is a wall of the fluid, with the patch its file gives it
        if let Source::Cad(c) = source {
            if let Some(&new) = moved_to.get(c) {
                names.wall_of.insert(new, patch.name.clone());
                names
                    .roles
                    .insert(patch.name.clone(), patch_role(patch.role));
            }
            continue;
        }
        // the end of a closed gap is a face of its filling
        if let Source::Gap(g) = source {
            for &new in filled.get(g).into_iter().flatten() {
                names.wall_of.insert(new, patch.name.clone());
            }
            names
                .roles
                .insert(patch.name.clone(), patch_role(patch.role));
            continue;
        }
        let b = *sheet.entry(p).or_insert_with(|| {
            out.bodies.push(StepBody {
                name: patch.name.clone(),
                part: patch.name.clone(),
                solid: false,
                faces: Vec::new(),
                shells: vec![Vec::new()],
                color: None,
                material: None,
                hidden: false,
            });
            out.bodies.len() - 1
        });
        if out.bodies[..b].iter().any(|o| o.name == patch.name) {
            return Err(invalid(format!(
                "the flow space file names a patch {:?}, which is the name of a part as well: give one of them another name",
                patch.name
            )));
        }
        let new = copy(&mut out, space, &mut edges, f, b);
        out.bodies[b].faces.push(new);
        if let Some(shell) = out.bodies[b].shells.first_mut() {
            shell.push(new);
        }
        names
            .roles
            .insert(patch.name.clone(), patch_role(patch.role));
        if let Some(of) = space.bodies.get(face.body) {
            names
                .space_of
                .entry(patch.name.clone())
                .or_insert_with(|| of.name.clone());
        }
    }
    // the rows of the table of regions
    let tag = |m: &str| (!m.is_empty()).then(|| handoff_name(m));
    for s in file.solids.iter().filter(|s| s.meshed) {
        names.rows.push(crate::domains::Region {
            name: handoff_name(&s.name),
            kind: Some(match s.kind {
                Kind::Solid => ZoneKind::Solid,
                Kind::Porous => ZoneKind::Porous,
                Kind::Fluid => ZoneKind::Fluid,
            }),
            material: tag(&s.material),
            point: None,
            mesher: s.mesher,
        });
    }
    for s in &file.fluids {
        names.rows.push(crate::domains::Region {
            name: handoff_name(&s.name),
            kind: Some(ZoneKind::Fluid),
            material: tag(&s.material),
            point: None,
            mesher: s.mesher,
        });
    }
    Ok((out, names))
}

/// Whether `data` is a STEP file (ISO 10303-21) or the flow space of a part
/// in one ([`flow_input`]).
pub fn is_step(data: &[u8]) -> bool {
    if is_flow_space(data) {
        return true;
    }
    let start = data
        .iter()
        .position(|b| !b.is_ascii_whitespace())
        .unwrap_or(data.len());
    data[start..].starts_with(b"ISO-10303-21")
}

/// The `resolution` a caller gives for `data`: a STEP file's; an STL and a
/// surface file are triangles already.
pub fn resolution_for(
    data: &[u8],
    resolution: Option<Resolution>,
) -> Result<Resolution, EngineError> {
    if resolution.is_some() && !is_step(data) {
        return Err(EngineError::new(
            ErrorCode::InvalidArguments,
            "a resolution cuts the faces of a STEP file into triangles; this file holds triangles already",
        ));
    }
    Ok(resolution.unwrap_or_default())
}

/// A region of an assembly: a solid body or a closed space between the
/// bodies.
#[derive(Clone, Debug, PartialEq)]
pub struct JoinedRegion {
    /// The name of its cell zone: the body's name, or the word the caps
    /// of the space share (`water` for `water_inlet` and `water_outlet`).
    pub name: String,
    pub side: Side,
    /// A solid body is `solid`, a space `fluid`.
    pub kind: ZoneKind,
    /// The material the file names for the body.
    pub material: Option<String>,
    /// The mesher a flow space file names for it.
    pub mesher: Option<crate::flow::Mesher>,
    /// More bodies of the same region: the fillings of the closed gaps
    /// that are taken to this part.
    pub also: Vec<Side>,
}

/// The joined bodies of a STEP file with two or more solids.
pub struct Joined {
    /// The bodies as the file has them, before the join.
    pub model: StepBrep,
    pub assembly: Assembly,
    /// What lies on the two sides of every face of the joined model.
    pub sides: Sides,
    /// Every solid, then every closed space.
    pub regions: Vec<JoinedRegion>,
    /// The pairs of regions that touch, the lower number first: each is
    /// one inner surface of the volume mesh.
    pub pairs: Vec<(usize, usize)>,
    /// For every face on the outer boundary, its patch name: the name of
    /// its cap, or `<body>_wall`.
    patch: Vec<Option<String>>,
    /// Of the assembly of a flow space file: the role of the patches its
    /// file names (the others are walls).
    roles: Option<std::collections::BTreeMap<String, PatchRole>>,
    /// The solids that are not swept although their row asks for it,
    /// each with the reason.
    held: Vec<(String, String)>,
    /// The regions in groups that hang together: two regions of one
    /// group are joined by a chain of contacts, two of different groups
    /// touch nowhere. One group is the rule.
    pub groups: Vec<Vec<usize>>,
}

impl Joined {
    /// The regions as the mesher takes them: each with the kind and
    /// material of the file, or those that `list` (the settings key
    /// `domains`) gives for its name. An entry of the list names one
    /// region, or with `*` every region its pattern fits; the exact name
    /// goes before a pattern and a longer pattern before a shorter one.
    /// The contacts are the faces between the bodies, so the list names
    /// none, and no region takes a point.
    pub fn domains(
        &self,
        list: Option<&crate::domains::DomainsConfig>,
    ) -> Result<crate::domains::DomainsConfig, EngineError> {
        use crate::domains::valid_name;
        let mut regions: Vec<crate::domains::Region> = self
            .regions
            .iter()
            .map(|r| crate::domains::Region {
                name: r.name.clone(),
                kind: Some(r.kind),
                material: r.material.clone(),
                point: None,
                mesher: r.mesher,
            })
            .collect();
        let Some(list) = list else {
            return Ok(crate::domains::DomainsConfig {
                regions,
                contacts: Vec::new(),
                interface: crate::zones::InterfaceMode::Internal,
            });
        };
        if !list.contacts.is_empty() {
            return Err(invalid(
                "domains.contacts: the contacts of a STEP assembly are the faces its bodies share; leave contacts out",
            ));
        }
        let names = || {
            self.regions
                .iter()
                .map(|r| r.name.as_str())
                .collect::<Vec<_>>()
                .join(", ")
        };
        for (i, entry) in list.regions.iter().enumerate() {
            let name = &entry.name;
            if !valid_name(&name.replace('*', "x")) {
                return Err(invalid(format!(
                    "domains.regions: the name {name:?} must be letters, digits, _ and - (at most 64), with * for any run of characters"
                )));
            }
            if entry.point.is_some() {
                return Err(invalid(format!(
                    "domains.regions, {name}: a body of a STEP file is found by its name; leave point out"
                )));
            }
            if entry.material.as_ref().is_some_and(|m| !valid_name(m)) {
                return Err(invalid(format!(
                    "domains.regions, {name}: the material tag must be letters, digits, _ and - (at most 64)"
                )));
            }
            if list.regions[..i].iter().any(|o| o.name == *name) {
                return Err(invalid(format!("domains.regions names {name:?} twice")));
            }
            if !self.regions.iter().any(|r| glob(name, &r.name)) {
                return Err(invalid(format!(
                    "domains.regions: the STEP file has no body or space named {name:?}; it has: {}",
                    names()
                )));
            }
        }
        for region in &mut regions {
            if let Some(e) = entry_for(&list.regions, &region.name) {
                if e.kind.is_some() {
                    region.kind = e.kind;
                }
                if e.material.is_some() {
                    region.material = e.material.clone();
                }
                region.mesher = e.mesher;
            }
            use crate::flow::Mesher;
            let fits = match (region.kind, region.mesher) {
                (_, None) => true,
                (Some(ZoneKind::Fluid), Some(m)) => m == Mesher::PolyhedralLayers,
                (_, Some(m)) => m != Mesher::PolyhedralLayers,
            };
            if !fits {
                return Err(invalid(format!(
                    "domains.regions, {}: the mesher does not fit the kind; a fluid takes polyhedral_layers, a solid or a porous region polyhedral or thin_prisms",
                    region.name
                )));
            }
        }
        Ok(crate::domains::DomainsConfig {
            regions,
            contacts: Vec::new(),
            interface: list.interface,
        })
    }

    /// The region on `side` of a face (`None` for the open surroundings).
    pub fn region_of(&self, side: Side) -> Option<usize> {
        (self.regions.iter()).position(|r| r.side == side || r.also.contains(&side))
    }

    /// The chord tolerance face `f` has of its own by `finer`: the
    /// smallest of the regions on its two sides and, on the outer
    /// boundary, of its patch (`by_face`).
    fn own_tolerance(&self, f: usize, by_face: &[usize], finer: &FinerWalls) -> Option<f64> {
        if finer.is_empty() {
            return None;
        }
        let around = self.sides.of_face.get(f)?.map(|s| self.region_of(s));
        let outer = around[0].is_some() != around[1].is_some();
        let patch =
            (by_face.get(f).filter(|_| outer)).map(|&t| mesh_algorithms::duct::patch_index(t));
        (around.iter().flatten())
            .filter_map(|r| finer.regions.get(r))
            .chain(patch.and_then(|p| finer.patches.get(&p)))
            .copied()
            .reduce(f64::min)
    }

    /// The solids that are not swept although their row asks for it, each
    /// with the reason.
    pub fn held(&self) -> &[(String, String)] {
        &self.held
    }
}

/// Vertices on a CAD edge curve lie within this share of an edge's length
/// of it (the remesh puts them on the curve to rounding).
pub(crate) const END_ON_CURVE: f64 = 1e-6;

/// The volume of every region (`regions` of them) as the polyhedral cells
/// will hold it, from the surface mesh alone. `parting` are the triangles
/// between two regions or a region and the surroundings, each with the
/// region behind it and the one its normal points into.
///
/// The triangles themselves say too little on a curved contact, and too
/// much: the cells' corners there are the triangles' centres and the
/// middles of their edges, moved onto the exact faces by `lift`
/// ([`mesh_algorithms::exact_source::wall_lift`]), which adds what the
/// flat triangles cut off; but the pieces between the two cells at one
/// vertex of a contact are written as one face, a ring round the vertex
/// that leaves the vertex out, which takes a part of it away again. (On
/// the outer boundary the pieces stay apart where the wall is curved.)
/// The solver measures a face as a fan from the mean of its corners, so
/// this does.
/// The area every patch of an assembly's outer boundary will have in the
/// mesh, by its id, from the surface mesh alone (`hull`, with the patch
/// tag of every triangle).
///
/// The triangles say too little: the faces of the cells on the boundary
/// have the triangles' centres and the middles of their edges as corners
/// beside the vertices, moved onto the exact faces and edge curves by
/// `lift`. The rim of a round cap so has twice the points of the surface
/// mesh, all on its circle, and the cap misses a quarter of what its
/// triangles miss. Every triangle gives three pieces, one at each vertex
/// (the vertex, the middle of the edge after it, the centre, the middle
/// of the edge before it).
fn cell_areas(
    p: &[mesh_core::geometry::Vec3],
    hull: &[[usize; 3]],
    tags: &[usize],
    lift: &mesh_algorithms::duct::WallLift,
) -> std::collections::BTreeMap<usize, f64> {
    use mesh_core::geometry::Vec3;
    let middle = |a: usize, b: usize| {
        let moved = lift.edges.get(&[a.min(b), a.max(b)]).copied();
        (p[a] + p[b]) * 0.5 + moved.unwrap_or(Vec3::ZERO)
    };
    let mut out = std::collections::BTreeMap::new();
    for (t, &tag) in hull.iter().zip(tags) {
        let mut key = *t;
        key.sort_unstable();
        let moved = lift.faces.get(&key).copied();
        let g = (p[t[0]] + p[t[1]] + p[t[2]]) / 3.0 + moved.unwrap_or(Vec3::ZERO);
        let mut area = 0.0;
        for k in 0..3 {
            let (v, next, before) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
            let ring = [p[v], middle(v, next), g, middle(before, v)];
            // two triangles at the vertex, as the cells have them where
            // the wall is curved (on a flat patch any cut gives the same)
            area += 0.5 * ((ring[1] - ring[0]).cross(ring[2] - ring[0])).length();
            area += 0.5 * ((ring[2] - ring[0]).cross(ring[3] - ring[0])).length();
        }
        *out.entry(mesh_algorithms::duct::patch_index(tag))
            .or_insert(0.0) += area;
    }
    out
}

fn cell_volumes(
    p: &[mesh_core::geometry::Vec3],
    parting: &[([usize; 3], [Option<usize>; 2])],
    lift: &mesh_algorithms::duct::WallLift,
    regions: usize,
) -> Vec<f64> {
    use mesh_core::geometry::Vec3;
    let middle = |a: usize, b: usize| {
        let moved = lift.edges.get(&[a.min(b), a.max(b)]).copied();
        (p[a] + p[b]) * 0.5 + moved.unwrap_or(Vec3::ZERO)
    };
    let centre = |t: [usize; 3]| {
        let mut key = t;
        key.sort_unstable();
        let moved = lift.faces.get(&key).copied();
        (p[t[0]] + p[t[1]] + p[t[2]]) / 3.0 + moved.unwrap_or(Vec3::ZERO)
    };
    let mut out = vec![0.0; regions];
    let mut add = |sides: [Option<usize>; 2], share: f64| {
        if let Some(r) = sides[0] {
            out[r] += share;
        }
        if let Some(r) = sides[1] {
            out[r] -= share;
        }
    };
    let fan = |c: Vec3, ring: &[Vec3]| -> f64 {
        (0..ring.len())
            .map(|i| c.dot(ring[i].cross(ring[(i + 1) % ring.len()])))
            .sum::<f64>()
            / 6.0
    };
    // A piece of a contact: its triangle's other two vertices (the one
    // after the vertex and the one before it), its three corners beside
    // the vertex in that order, the triangle's normal and its sides.
    struct Piece {
        ends: [usize; 2],
        corners: [Vec3; 3],
        normal: Vec3,
        sides: [Option<usize>; 2],
    }
    // the pieces at one vertex between one pair of regions
    let mut at: std::collections::BTreeMap<(usize, usize, usize), Vec<Piece>> = Default::default();
    for &(t, sides) in parting {
        let g = centre(t);
        let n = (p[t[1]] - p[t[0]]).cross(p[t[2]] - p[t[0]]);
        for k in 0..3 {
            let (v, next, before) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
            let corners = [middle(v, next), g, middle(before, v)];
            let [Some(a), Some(b)] = sides else {
                // on the outer boundary: a face of its own
                let ring = [p[v], corners[0], corners[1], corners[2]];
                add(
                    sides,
                    fan((ring[0] + ring[1] + ring[2] + ring[3]) * 0.25, &ring),
                );
                continue;
            };
            at.entry((v, a.min(b), a.max(b))).or_default().push(Piece {
                ends: [next, before],
                corners,
                // as seen from the lower region
                normal: n * (if a < b { 1.0 } else { -1.0 } / n.length()),
                sides,
            });
        }
    }
    for ((v, _, _), pieces) in &at {
        // as the wall layers part at a vertex: two pieces are of one face
        // where their triangles share an edge and turn by less than 30°
        let mut face: Vec<usize> = (0..pieces.len()).collect();
        let mut across: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
        for (i, piece) in pieces.iter().enumerate() {
            for end in piece.ends {
                across.entry(end).or_default().push(i);
            }
        }
        for pair in across.values() {
            if let [i, j] = pair[..]
                && pieces[i].normal.dot(pieces[j].normal) >= SMOOTH_COS
            {
                let (a, b) = (face[i], face[j]);
                for f in &mut face {
                    if *f == a.max(b) {
                        *f = a.min(b);
                    }
                }
            }
        }
        for f in 0..pieces.len() {
            let of: Vec<&Piece> = (0..pieces.len())
                .filter(|&i| face[i] == f)
                .map(|i| &pieces[i])
                .collect();
            if of.is_empty() {
                continue;
            }
            // the corners of the ring: the middle of every edge once, the
            // centres, and the vertex where the face ends at it
            let mut middles: std::collections::BTreeMap<usize, (usize, Vec3)> = Default::default();
            for piece in &of {
                middles
                    .entry(piece.ends[0])
                    .or_insert((0, piece.corners[0]))
                    .0 += 1;
                middles
                    .entry(piece.ends[1])
                    .or_insert((0, piece.corners[2]))
                    .0 += 1;
            }
            let open = middles.values().any(|m| m.0 == 1);
            let mut sum = if open { p[*v] } else { Vec3::ZERO };
            for x in (middles.values().map(|m| m.1)).chain(of.iter().map(|x| x.corners[1])) {
                sum = sum + x;
            }
            let c = sum * (1.0 / (usize::from(open) + middles.len() + of.len()) as f64);
            for piece in of {
                let [after, g, ahead] = piece.corners;
                add(piece.sides, fan(c, &[p[*v], after, g, ahead]));
            }
        }
    }
    out
}

/// Two triangles of a contact at one vertex are of one face of its cells
/// where they turn by no more than this (cosine of 30°), as the wall
/// layers part (`mesh_algorithms::duct::prism_sectors`).
const SMOOTH_COS: f64 = 0.866_025_403_784_438_6;

/// How many points [`points_inside`] gives of a region.
const POINTS_INSIDE: usize = 3;

/// For every region of `triangles` (boundary triangles wound outward,
/// each with its region): points just inside the region, behind its
/// [`POINTS_INSIDE`] largest triangles, a hundredth of the triangle's
/// shortest edge below its centre.
fn points_inside(
    p: &[mesh_core::geometry::Vec3],
    mut triangles: Vec<(usize, [usize; 3])>,
) -> Vec<(mesh_core::geometry::Vec3, usize)> {
    let area = |t: &[usize; 3]| (p[t[1]] - p[t[0]]).cross(p[t[2]] - p[t[0]]).length();
    triangles.sort_by(|a, b| (a.0.cmp(&b.0)).then(area(&b.1).total_cmp(&area(&a.1))));
    let mut out = Vec::new();
    for of_region in triangles.chunk_by(|a, b| a.0 == b.0) {
        for &(region, t) in of_region.iter().take(POINTS_INSIDE) {
            let [a, b, c] = t.map(|v| p[v]);
            let normal = (b - a).cross(c - a);
            let twice = normal.length();
            if twice.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
                continue;
            }
            let shortest = ((b - a).length())
                .min((c - b).length())
                .min((a - c).length());
            let centre = (a + b + c) * (1.0 / 3.0);
            out.push((centre - normal * (0.01 * shortest / twice), region));
        }
    }
    out
}

/// The parts of an assembly's surface with a chord tolerance of their
/// own, smaller than that of the rest: the faces of a region (by its
/// number) and the faces of a patch of the outer boundary (by its id).
/// A face takes the smallest that holds for it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FinerWalls {
    pub regions: std::collections::BTreeMap<usize, f64>,
    pub patches: std::collections::BTreeMap<usize, f64>,
}

impl FinerWalls {
    pub fn is_empty(&self) -> bool {
        self.regions.is_empty() && self.patches.is_empty()
    }

    /// The smallest tolerance in it.
    pub fn smallest(&self) -> Option<f64> {
        (self.regions.values().chain(self.patches.values()))
            .copied()
            .reduce(f64::min)
    }
}

/// The surface mesh of an assembly for the volume mesh (see
/// [`StepInput::joined_wall`]).
pub struct JoinedWall {
    pub vertices: Vec<mesh_core::geometry::Vec3>,
    /// The outer boundary, wound outward, with the patch tag of every
    /// triangle.
    pub hull: Vec<[usize; 3]>,
    pub tags: Vec<usize>,
    /// For every region that touches no other region (a group for
    /// itself, [`Joined::groups`]): points just inside it with its
    /// number, behind its largest boundary triangles. No inner surface
    /// names such a region, so the volume mesh finds it by these.
    pub alone: Vec<(mesh_core::geometry::Vec3, usize)>,
    /// The volume of every region ([`Joined::regions`]) as its cells will
    /// hold it ([`cell_volumes`]).
    pub volumes: Vec<f64>,
    /// The same where the cells' corners stay on the flat triangles
    /// (`advanced.flat_wall_faces`).
    pub flat_volumes: Vec<f64>,
    /// The area every patch of the outer boundary will have as the
    /// cells hold it, by its id ([`cell_areas`]).
    pub areas: std::collections::BTreeMap<usize, f64>,
    /// The triangles inside, each with the number of its pair of regions
    /// ([`Joined::pairs`]); its normal points into the pair's second
    /// region.
    pub inner: Vec<([usize; 3], usize)>,
    pub stats: RemeshStats,
    /// The exact faces and the curves of the followed edges behind the
    /// mesh.
    pub exact: std::sync::Arc<mesh_algorithms::exact_source::Exact>,
    /// What became of the solids that were to be swept, one per ask: the
    /// surface as built, or why the solid kept its free triangles.
    pub swept: Vec<Result<Swept, String>>,
    /// For every ask, where its start end was meshed in a measure of its
    /// own (a tube wall, [`start_stretch`]): the lengths its edges were
    /// aimed at along the axis and round it, as shares of the free size.
    pub start_edges: Vec<Option<[f64; 2]>>,
}

/// A STEP model and its start mesh.
pub struct StepInput {
    /// The model; of an assembly, its joined bodies.
    pub brep: StepBrep,
    /// How finely the start mesh is cut.
    pub resolution: Resolution,
    /// The start mesh with every face in its own patch; its triangles are
    /// the facets of [`StepInput::surface`], in the same order. Of an
    /// assembly: the faces of its outer boundary only.
    pub wall: StepWall,
    /// Of a flow space: its patches and where every face comes from.
    pub domain: Option<Domain>,
    /// The bodies of an assembly and their regions.
    pub joined: Option<Joined>,
}

/// `name` as a zone or patch name no other of `taken` has.
fn free_name(name: &str, taken: &[String]) -> String {
    let base: String = handoff_name(name).chars().take(56).collect();
    let mut out = base.clone();
    let mut n = 2;
    while taken.contains(&out) {
        out = format!("{base}_{n}");
        n += 1;
    }
    out
}

/// The regions of a joined model and the names their cell zones get:
/// every solid by its body's name, then every closed space
/// ([`crate::bodies::space_names`]), each made a name the hand-off takes
/// and told apart from the ones before it.
pub(crate) fn region_names(brep: &StepBrep, sides: &Sides) -> Vec<(Side, String)> {
    let mut names: Vec<String> = Vec::new();
    let mut out = Vec::new();
    let solids = brep
        .bodies
        .iter()
        .enumerate()
        .filter(|(_, body)| body.solid)
        .map(|(b, body)| (Side::Body(b), body.name.clone()));
    let spaces = crate::bodies::space_names(brep, sides)
        .into_iter()
        .enumerate()
        .map(|(k, name)| (Side::Space(k), name));
    for (side, name) in solids.chain(spaces) {
        let name = free_name(&name, &names);
        names.push(name.clone());
        out.push((side, name));
    }
    out
}

/// The entry of a `domains.regions` list that speaks for the region
/// `name`: the one with its exact name, else the longest pattern that
/// fits.
pub(crate) fn entry_for<'a>(
    list: &'a [crate::domains::Region],
    name: &str,
) -> Option<&'a crate::domains::Region> {
    list.iter().find(|e| e.name == name).or_else(|| {
        list.iter()
            .filter(|e| glob(&e.name, name))
            .max_by_key(|e| e.name.len())
    })
}

/// Whether `text` fits `pattern`, in which `*` stands for any run of
/// characters.
pub(crate) fn glob(pattern: &str, text: &str) -> bool {
    let mut parts = pattern.split('*');
    let first = parts.next().unwrap_or("");
    let Some(mut rest) = text.strip_prefix(first) else {
        return false;
    };
    let mut parts: Vec<&str> = parts.collect();
    let Some(last) = parts.pop() else {
        return rest.is_empty();
    };
    for mid in parts {
        match rest.find(mid) {
            Some(k) => rest = &rest[k + mid.len()..],
            None => return false,
        }
    }
    rest.ends_with(last)
}

impl StepInput {
    /// Read a STEP file and cut all its faces into triangles at
    /// `resolution`: the same file at the same resolution gives the same
    /// facet numbers in every tool (FS-06).
    pub fn read(data: &[u8], resolution: Resolution) -> Result<Self, EngineError> {
        let (brep, flow) = model(data)?;
        if brep.faces.is_empty() {
            return Err(invalid("the STEP file has no faces"));
        }
        // a flow space file with solids that are meshed, or with several
        // spaces: an assembly
        if let Some(flow) = flow.as_ref().filter(|f| f.in_regions()) {
            let (joined, names) = flow_assembly(flow)?;
            return Self::join(&joined, resolution, Some(&names));
        }
        let domain = flow.map(|f| f.domain);
        // the flow space of one part is one body, never an assembly
        if domain.is_none() && joins(&brep) {
            return Self::join(&brep, resolution, None);
        }
        let options = resolution.options(model_size(&brep)).map_err(|e| {
            EngineError::new(ErrorCode::InvalidArguments, format!("resolution: {e}"))
        })?;
        let wall = step_wall(&brep, &[], &options, 1.0, &|f| f, &[], &[])
            .map_err(|e| invalid(format!("the STEP file cannot be meshed: {e}")))?;
        Ok(Self {
            brep,
            resolution,
            wall,
            domain,
            joined: None,
        })
    }

    /// The patches a flow space file names and the patch of every facet.
    pub fn named_patches(&self) -> Option<(Vec<PatchDef>, Vec<usize>)> {
        if let Some((j, roles)) = (self.joined.as_ref()).and_then(|j| Some((j, j.roles.as_ref()?)))
        {
            // the patches of the start mesh in the order it has them, each
            // with the role its file gives it
            let mut patches: Vec<PatchDef> = Vec::new();
            let mut of = Vec::with_capacity(self.wall.face_of.len());
            for &f in &self.wall.face_of {
                let name = (j.patch.get(f))
                    .and_then(|p| p.as_deref())
                    .unwrap_or("wall");
                let at = patches.iter().position(|p| p.name == name);
                of.push(at.unwrap_or(patches.len()));
                if at.is_none() {
                    patches.push(PatchDef {
                        name: name.to_string(),
                        role: roles.get(name).copied().unwrap_or(PatchRole::Wall),
                        source_name: None,
                        periodic: None,
                    });
                }
            }
            return Some((patches, of));
        }
        let d = self.domain.as_ref()?;
        let patches = d
            .patches
            .iter()
            .map(|p| PatchDef {
                name: p.name.clone(),
                role: patch_role(p.role),
                source_name: None,
                periodic: None,
            })
            .collect();
        let of = self.wall.face_of.iter().map(|&f| d.patch_of[f]).collect();
        Some((patches, of))
    }

    /// An assembly: join the bodies of `model`, name the regions and cut
    /// the outer boundary into the start mesh.
    fn join(
        model: &StepBrep,
        resolution: Resolution,
        flow: Option<&FlowNames>,
    ) -> Result<Self, EngineError> {
        const LIST: &str =
            "kofl call domain.bodies lists the bodies, how they touch and every problem";
        let assembly = assemble(model);
        if let Some(p) = assembly.problems.first() {
            return Err(invalid(format!(
                "the bodies of the STEP file do not join: {p} ({LIST})"
            )));
        }
        let brep = &assembly.brep;
        let options = resolution.options(model_size(brep)).map_err(|e| {
            EngineError::new(ErrorCode::InvalidArguments, format!("resolution: {e}"))
        })?;
        let mesh = tessellate(brep, &[], &options);
        if let Some((f, why)) = mesh.refused.first() {
            return Err(invalid(format!(
                "face {f} of the STEP file cannot be cut into triangles: {why}"
            )));
        }
        let sides = assembly.sides(&mesh);
        if let Some(p) = sides.problems.first() {
            return Err(invalid(format!(
                "the bodies of the STEP file do not close their spaces: {p} ({LIST})"
            )));
        }
        // the regions: every solid, then every closed space
        let mut held: Vec<(String, String)> = Vec::new();
        let mut regions: Vec<JoinedRegion> = region_names(brep, &sides)
            .into_iter()
            .map(|(side, name)| match side {
                Side::Body(b) => JoinedRegion {
                    name,
                    side,
                    kind: ZoneKind::Solid,
                    material: brep.bodies[b].material.as_deref().map(handoff_name),
                    mesher: None,
                    also: Vec::new(),
                },
                _ => JoinedRegion {
                    name,
                    side,
                    kind: ZoneKind::Fluid,
                    material: None,
                    mesher: None,
                    also: Vec::new(),
                },
            })
            .collect();
        if let Some(flow) = flow {
            // a part that is left out is no region
            regions.retain(
                |r| !matches!(r.side, Side::Body(b) if flow.left.contains(&brep.bodies[b].name)),
            );
            // a space has the name its file gives it, not the one its
            // caps would
            for (f, face) in brep.faces.iter().enumerate() {
                let Some(space) = (brep.bodies.get(face.body))
                    .filter(|b| !b.solid)
                    .and_then(|b| flow.space_of.get(&b.name))
                else {
                    continue;
                };
                let around = sides.of_face.get(f).copied().unwrap_or([Side::Outside; 2]);
                for side in around {
                    if !matches!(side, Side::Space(_)) {
                        continue;
                    }
                    let taken: Vec<String> = (regions.iter())
                        .filter(|r| r.side != side)
                        .map(|r| r.name.clone())
                        .collect();
                    if let Some(r) = regions.iter_mut().find(|r| r.side == side) {
                        r.name = free_name(space, &taken);
                    }
                }
            }
            for r in &mut regions {
                if let Some(row) = flow.rows.iter().find(|row| row.name == r.name) {
                    r.kind = row.kind.unwrap_or(r.kind);
                    r.material = row.material.clone();
                    r.mesher = row.mesher;
                }
            }
            // the filling of a closed gap between two meshed parts is
            // part of one of them: the two then touch
            let body = |name: &str| brep.bodies.iter().position(|b| b.name == name);
            for (filling, part) in &flow.joined {
                let (Some(f), Some(p)) = (body(filling), body(part)) else {
                    continue;
                };
                let Some(r) = regions.iter_mut().find(|r| r.side == Side::Body(p)) else {
                    continue;
                };
                r.also.push(Side::Body(f));
                // swept prisms fill the part as it is drawn, not what is
                // added to it
                if r.mesher == Some(crate::flow::Mesher::ThinPrisms) {
                    r.mesher = Some(crate::flow::Mesher::Polyhedral);
                    held.push((
                        r.name.clone(),
                        format!(
                            "the filling of the closed {filling} is part of it, which swept prisms do not fill, so it is filled with polyhedral cells"
                        ),
                    ));
                }
            }
        }
        if regions.len() > crate::domains::MAX_REGIONS {
            return Err(invalid(format!(
                "the STEP file has {} solids and spaces; one mesh takes at most {}",
                regions.len(),
                crate::domains::MAX_REGIONS
            )));
        }
        let region_of =
            |side: Side| (regions.iter()).position(|r| r.side == side || r.also.contains(&side));
        let body_name = |f: usize| {
            brep.bodies
                .get(brep.faces[f].body)
                .map_or("?", |b| b.name.as_str())
        };
        // the faces: on the outer boundary, or between two regions
        let mut hull: Vec<usize> = Vec::new();
        let mut turned = vec![false; brep.faces.len()];
        let mut patch: Vec<Option<String>> = vec![None; brep.faces.len()];
        let mut patch_names: Vec<String> = Vec::new();
        let mut cap_patch: std::collections::BTreeMap<usize, String> = Default::default();
        let mut pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
        for (f, face) in brep.faces.iter().enumerate() {
            let [behind, front] = sides.of_face.get(f).copied().unwrap_or([Side::Outside; 2]);
            let cap = brep.bodies.get(face.body).is_some_and(|b| !b.solid);
            match (region_of(behind), region_of(front)) {
                // a face of a part that is left out, away from all that
                // is meshed
                (None, None) if !cap => {}
                (None, None) => {
                    return Err(invalid(format!(
                        "the surface body {} closes no space: a cap lies over an opening of a space that the solids close but for their openings ({LIST})",
                        body_name(f)
                    )));
                }
                // between a part and a filling that is taken to it
                (Some(a), Some(b)) if a == b && !cap => {}
                (Some(a), Some(b)) if a == b => {
                    return Err(invalid(format!(
                        "the surface body {} lies inside {}: a sheet inside a region is not meshed from a STEP file yet (a zero-thickness shell is set with shells in the settings)",
                        body_name(f),
                        regions[a].name
                    )));
                }
                (Some(a), Some(b)) => {
                    pairs.insert((a.min(b), a.max(b)));
                }
                (inside, outside) => {
                    hull.push(f);
                    turned[f] = outside.is_some();
                    let region = inside.or(outside).unwrap_or(0);
                    let name = if cap {
                        cap_patch
                            .entry(face.body)
                            .or_insert_with(|| {
                                let n = free_name(body_name(f), &patch_names);
                                patch_names.push(n.clone());
                                n
                            })
                            .clone()
                    } else {
                        // against a part that is left out, a space has the
                        // wall its file names there
                        let named = flow
                            .filter(|_| regions[region].kind == ZoneKind::Fluid)
                            .and_then(|flow| {
                                (assembly.source.get(f)?.iter()).find_map(|s| flow.wall_of.get(s))
                            });
                        match named {
                            Some(name) => name.clone(),
                            None => format!("{}_wall", regions[region].name),
                        }
                    };
                    patch[f] = Some(name);
                }
            }
        }
        // regions that touch hang together; a mesh holds every such
        // group, also where nothing is meshed between two of them (the
        // parts between are left out, or the file has bodies apart)
        let mut group: Vec<usize> = (0..regions.len()).collect();
        for &(a, b) in &pairs {
            let (x, y) = (root_of(&mut group, a), root_of(&mut group, b));
            group[x.max(y)] = x.min(y);
        }
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut at: std::collections::BTreeMap<usize, usize> = Default::default();
        for r in 0..regions.len() {
            let g = *at.entry(root_of(&mut group, r)).or_insert(groups.len());
            if g == groups.len() {
                groups.push(Vec::new());
            }
            groups[g].push(r);
        }
        if pairs.len() > crate::domains::MAX_REGIONS {
            return Err(invalid(format!(
                "the STEP file has {} pairs of regions that touch; one mesh takes at most {}",
                pairs.len(),
                crate::domains::MAX_REGIONS
            )));
        }
        let mut wall = step_wall(brep, &hull, &options, 1.0, &|f| f, &[], &[])
            .map_err(|e| invalid(format!("the STEP file cannot be meshed: {e}")))?;
        // outward: a cap may face into its space
        for (t, &f) in wall.triangles.iter_mut().zip(&wall.face_of) {
            if turned.get(f).copied().unwrap_or(false) {
                t.swap(1, 2);
            }
        }
        Ok(Self {
            brep: brep.clone(),
            resolution,
            wall,
            domain: None,
            joined: Some(Joined {
                model: model.clone(),
                assembly,
                sides,
                regions,
                pairs: pairs.into_iter().collect(),
                patch,
                roles: flow.map(|f| f.roles.clone()),
                held,
                groups,
            }),
        })
    }

    /// The surface mesh of an assembly for the volume mesh: all faces of
    /// the joined bodies meshed as one surface on their exact CAD faces,
    /// so the two regions of a contact share its triangles. `by_face` is
    /// the patch tag of every face on the outer boundary
    /// ([`StepInput::face_patches`]). The faces of the regions and
    /// patches in `finer` are meshed at their own chord tolerance, the
    /// others at that of `opts`. `None` for a single body.
    pub fn joined_wall(
        &self,
        by_face: &[usize],
        opts: RemeshOptions,
        finer: &FinerWalls,
        field: Option<&SizeField>,
        swept: &[SweepAsk],
    ) -> Result<Option<JoinedWall>, EngineError> {
        let Some(j) = &self.joined else {
            return Ok(None);
        };
        let failed = |e: String| EngineError::new(ErrorCode::ValidationFailed, e);
        let options = self.resolution.options(self.size()).map_err(invalid)?;
        // a face of a solid that is swept is meshed apart from its
        // neighbours (a part of its own), so that its triangles can be
        // told from theirs; `tag_of` leads back to the patch tag
        let own: std::collections::HashSet<usize> = swept
            .iter()
            .flat_map(|a| a.ends.iter().flatten().chain(&a.sides))
            .copied()
            .collect();
        let mut tag_of: Vec<usize> = Vec::new();
        let mut part_of: std::collections::BTreeMap<(usize, Option<usize>), usize> =
            Default::default();
        let parts: Vec<usize> = (0..j.assembly.brep.faces.len())
            .map(|f| {
                let tag = by_face.get(f).copied().unwrap_or(0);
                let key = (tag, own.contains(&f).then_some(f));
                *part_of.entry(key).or_insert_with(|| {
                    tag_of.push(tag);
                    tag_of.len() - 1
                })
            })
            .collect();
        // the start end of a tube wall is meshed for a radius between its
        // two, so that its image on the far end is not squeezed alone
        let stretch = start_stretch(swept, START_SHARE);
        let start_edges = (swept.iter())
            .map(|a| {
                (a.ends.iter().flatten())
                    .find_map(|f| stretch.get(f))
                    .map(|s| [1.0 / s.along, 1.0 / s.across])
            })
            .collect();
        let mut wall = assembly_wall_of(
            &j.assembly,
            &options,
            opts,
            &|f| parts.get(f).copied().unwrap_or(0),
            field,
            &|side| (j.region_of(side)).map_or(Side::Outside, |r| j.regions[r].side),
            &|f| FaceAsk {
                stretch: stretch.get(&f).copied(),
                tolerance: j.own_tolerance(f, by_face, finer),
            },
        )
        .map_err(|e| failed(format!("the surface mesh of the joined bodies: {e}")))?;
        let outcomes = sweep_walls(&mut wall, swept);
        for class in &mut wall.classes {
            class.part = tag_of.get(class.part).copied().unwrap_or(0);
        }
        let mut out = JoinedWall {
            vertices: wall.vertices,
            hull: Vec::new(),
            tags: Vec::new(),
            alone: Vec::new(),
            volumes: Vec::new(),
            flat_volumes: Vec::new(),
            areas: Default::default(),
            inner: Vec::new(),
            stats: wall.stats,
            exact: wall.exact,
            swept: outcomes,
            start_edges,
        };
        // the boundary triangles of the regions that touch no other
        let lone = |r: usize| j.groups.iter().any(|g| g == &[r]);
        let mut of_lone: Vec<(usize, [usize; 3])> = Vec::new();
        let mut parting: Vec<([usize; 3], [Option<usize>; 2])> = Vec::new();
        for (t, &c) in wall.triangles.iter().zip(&wall.class) {
            let Some(class) = wall.classes.get(c) else {
                return Err(failed("a triangle of the surface mesh has no class".into()));
            };
            let over = [t[0], t[2], t[1]];
            let sides = (j.region_of(class.behind), j.region_of(class.front));
            if sides.0 != sides.1 {
                // the triangle's normal points out of the region behind it
                parting.push((*t, [sides.0, sides.1]));
            }
            match sides {
                (Some(r), None) => {
                    out.hull.push(*t);
                    out.tags.push(class.part);
                    if lone(r) {
                        of_lone.push((r, *t));
                    }
                }
                (None, Some(r)) => {
                    out.hull.push(over);
                    out.tags.push(class.part);
                    if lone(r) {
                        of_lone.push((r, over));
                    }
                }
                (Some(a), Some(b)) if a == b => {}
                (Some(a), Some(b)) => {
                    let Some(k) = j.pairs.iter().position(|&p| p == (a.min(b), a.max(b))) else {
                        return Err(failed(
                            "the surface mesh has a contact the start mesh has not".into(),
                        ));
                    };
                    out.inner.push((if a < b { *t } else { over }, k));
                }
                (None, None) => {
                    return Err(failed(
                        "a face of the surface mesh has the open surroundings on both sides".into(),
                    ));
                }
            }
        }
        out.alone = points_inside(&out.vertices, of_lone);
        let triangles: Vec<[usize; 3]> = parting.iter().map(|x| x.0).collect();
        let (lift, _) = mesh_algorithms::exact_source::wall_lift(
            &out.exact.faces,
            &out.exact.curves,
            &out.vertices,
            &triangles,
            END_ON_CURVE,
        );
        out.volumes = cell_volumes(&out.vertices, &parting, &lift, j.regions.len());
        let flat = mesh_algorithms::duct::WallLift::default();
        out.flat_volumes = cell_volumes(&out.vertices, &parting, &flat, j.regions.len());
        out.areas = cell_areas(&out.vertices, &out.hull, &out.tags, &lift);
        Ok(Some(out))
    }

    /// The solids `domains` asks swept prisms for (`mesher: thin_prisms`),
    /// each with its motion and faces. Refused with the reason when such
    /// a solid cannot be swept ([`mesh_geometry::sweep::sweep`]).
    pub fn swept(
        &self,
        domains: &crate::domains::DomainsConfig,
    ) -> Result<Vec<SweepAsk>, EngineError> {
        let Some(j) = &self.joined else {
            return Ok(Vec::new());
        };
        let tol = j.model.precision.unwrap_or(0.0).max(1e-9);
        let mut asks = Vec::new();
        for (region, set) in j.regions.iter().zip(&domains.regions) {
            if set.mesher != Some(crate::flow::Mesher::ThinPrisms) {
                continue;
            }
            let Side::Body(b) = region.side else {
                return Err(invalid(format!(
                    "domains.regions, {}: thin_prisms is for a solid body, not for a space",
                    region.name
                )));
            };
            if !region.also.is_empty() {
                return Err(invalid(format!(
                    "domains.regions, {}: thin_prisms is not possible here: the filling of a closed gap is part of this region, and swept prisms fill the part as it is drawn. Take polyhedral for it",
                    region.name
                )));
            }
            let found = mesh_geometry::sweep::sweep(&j.model, b, tol).map_err(|why| {
                invalid(format!(
                    "domains.regions, {}: thin_prisms needs a body that can be swept. {why} Take polyhedral for it (kofl call domain.propose says which bodies can be swept)",
                    region.name
                ))
            })?;
            let ask = SweepAsk::of(
                &j.model,
                &j.assembly,
                b,
                &found,
                crate::domain_table::THIN_CELLS,
            )
            .map_err(|why| invalid(format!("domains.regions, {}: {why}", region.name)))?;
            asks.push(ask);
        }
        Ok(asks)
    }

    /// The start mesh as a closed shell, one facet per start triangle.
    pub fn surface(&self, facet_limit: Option<usize>) -> Result<ClosedSurface, EngineError> {
        let w = &self.wall;
        // an assembly: a patch per cap and per body's outside
        let name = |f: usize| {
            self.joined
                .as_ref()
                .and_then(|j| j.patch.get(f))
                .and_then(|p| p.as_deref())
                .unwrap_or("wall")
        };
        let facets = (w.triangles.iter())
            .zip(&w.face_of)
            .map(|(t, &f)| (t.map(|i| w.vertices[i]), name(f)));
        // groups of regions that touch nowhere: a closed shell round each
        let apart = self.joined.as_ref().is_some_and(|j| j.groups.len() > 1);
        if apart {
            mesh_geometry::domains_from_facets(facets, facet_limit)
        } else {
            mesh_geometry::domain_from_facets(facets, facet_limit)
        }
        .map_err(|e| {
            invalid(format!(
                "the start mesh of the STEP file is not a closed shell: {e}"
            ))
        })
    }

    /// The patch of every CAD face: the patch most of its facets carry
    /// (ties to the lower patch), so a patch is a set of whole faces.
    pub fn face_patches(&self, patches: &[usize]) -> Vec<usize> {
        let n = self.brep.faces.len();
        let mut votes: Vec<std::collections::BTreeMap<usize, usize>> = vec![Default::default(); n];
        for (&f, &p) in self.wall.face_of.iter().zip(patches) {
            if let Some(v) = votes.get_mut(f) {
                *v.entry(p).or_insert(0) += 1;
            }
        }
        votes
            .iter()
            .map(|v| {
                v.iter()
                    .max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))
                    .map_or(0, |(&p, _)| p)
            })
            .collect()
    }

    /// `patches` (one per facet) with every face given whole to its
    /// patch (see [`StepInput::face_patches`]).
    pub fn snap(&self, patches: &mut [usize]) {
        let by_face = self.face_patches(patches);
        for (p, &f) in patches.iter_mut().zip(&self.wall.face_of) {
            *p = by_face[f];
        }
    }

    /// The start mesh again, with CAD face `f` in patch `by_face[f]`: the
    /// edges between patches are followed (projected onto their curves)
    /// besides the kept sharp edges, by the rules for cells of `cell`.
    pub fn wall_for(&self, by_face: &[usize], cell: f64) -> Result<StepWall, EngineError> {
        let options = self.resolution.options(self.size()).map_err(invalid)?;
        step_wall(
            &self.brep,
            &[],
            &options,
            cell,
            &|f| by_face.get(f).copied().unwrap_or(0),
            &[],
            &[],
        )
        .map_err(invalid)
    }

    /// The walls of the model without the faces of the patches `moved` and
    /// the curves of their rims: what is left of the exact geometry where
    /// those openings moved in along the flow.
    pub fn walls_without(
        &self,
        wall: &StepWall,
        by_face: &[usize],
        moved: &[usize],
    ) -> (ExactFaces, ExactCurves) {
        let gone = |f: &usize| moved.contains(&by_face[*f]);
        let curves = wall
            .followed
            .iter()
            .map(|&e| &self.brep.edges[e])
            .filter(|e| !e.faces.iter().any(gone))
            .map(|e| e.curve.clone())
            .collect();
        (self.faces_of(|f| !gone(&f)), ExactCurves::new(curves))
    }

    /// The exact faces that `chosen` picks, by CAD face.
    pub fn faces_of(&self, chosen: impl Fn(usize) -> bool) -> ExactFaces {
        let faces: Vec<usize> = (0..self.brep.faces.len()).filter(|&f| chosen(f)).collect();
        ExactFaces(FaceSet::new(&self.brep, &faces))
    }

    /// The size of the model (metres).
    pub fn size(&self) -> f64 {
        model_size(&self.brep)
    }

    /// How finely the start mesh is cut, for `report.json`.
    pub fn report(&self) -> serde_json::Value {
        let t = &self.wall.tessellation;
        let options = self.resolution.options(self.size()).ok();
        let above = |d: f64| options.is_some_and(|o| d > o.chord * (1.0 + 1e-9));
        serde_json::json!({
            "resolution": self.resolution,
            "words": self.resolution.words(),
            "start_triangles": t.triangles.len(),
            "largest_distance": t.deviation.iter().copied().fold(0.0, f64::max),
            "asked_distance": options.map(|o| o.chord),
            "coarser_faces": (0..t.deviation.len()).filter(|&f| above(t.deviation[f])).collect::<Vec<_>>(),
        })
    }
}

/// Whether the bodies of a STEP file are an assembly: two or more solids,
/// or one solid with surface bodies beside it (a pipe with a cap on each
/// end: the pipe and the space the caps close are two regions).
fn joins(brep: &StepBrep) -> bool {
    let solids = brep.bodies.iter().filter(|b| b.solid).count();
    solids >= 2 || (solids == 1 && brep.bodies.iter().any(|b| !b.solid))
}

/// Whether `data` is an assembly, whose bodies are the regions of the
/// mesh: a STEP file with two or more solids or with one solid and caps
/// ([`joins`]), or a flow space file with a solid that is meshed or with
/// more than one space. One flow space alone is not.
pub fn is_assembly(data: &[u8]) -> Result<bool, EngineError> {
    if !is_step(data) {
        return Ok(false);
    }
    if let Some(p) = flow_parts(data) {
        let file = FlowFile::read(p.text).map_err(invalid)?;
        if file.solids.iter().any(|s| s.meshed) {
            return Ok(true);
        }
        // how many spaces the openings lead to is known from the model
        return Ok(model(data)?.1.is_some_and(|flow| flow.in_regions()));
    }
    Ok(joins(&read_step(data).map_err(invalid)?))
}

/// The STEP model in `data` at `resolution`, or `None` for an STL or a
/// surface file.
pub fn read(data: &[u8], resolution: Option<Resolution>) -> Result<Option<StepInput>, EngineError> {
    let resolution = resolution_for(data, resolution)?;
    if is_step(data) {
        StepInput::read(data, resolution).map(Some)
    } else {
        Ok(None)
    }
}

impl StepInput {
    /// The volume and the face areas of the exact faces
    /// ([`mesh_geometry::measure`]); of an assembly, the volume inside its
    /// outer boundary and the areas of the faces on it. The start mesh does not hold them: a
    /// circle in steps of 15 degrees has an area 1.1 % too small, five
    /// times what a mesh on the exact faces may miss, which would refine
    /// such a mesh in vain.
    pub fn exact_measures(&self) -> Result<Measures, EngineError> {
        Ok(self.exact_with_regions()?.0)
    }

    /// [`StepInput::exact_measures`], and of an assembly the volume of
    /// every region ([`Joined::regions`]) inside its exact faces as well:
    /// a small part inside the others is a small share of the whole, so
    /// the volume inside the outer boundary says little about it.
    pub fn exact_with_regions(&self) -> Result<(Measures, Vec<f64>), EngineError> {
        let Some(j) = &self.joined else {
            return Ok((measures(&self.brep, &[]).map_err(invalid)?, Vec::new()));
        };
        // the faces between two regions and those of the outer boundary:
        // a face with a region on one side alone, turned where that
        // region lies in front of it (a cap that faces into its space)
        let parting: Vec<(usize, [Option<usize>; 2])> = (0..self.brep.faces.len())
            .filter_map(|f| {
                let sides = j.sides.of_face.get(f)?.map(|s| j.region_of(s));
                (sides[0] != sides[1]).then_some((f, sides))
            })
            .collect();
        let chosen: Vec<usize> = parting.iter().map(|o| o.0).collect();
        let mut m = measures(&self.brep, &chosen).map_err(invalid)?;
        m.volume = 0.0;
        let mut regions = vec![0.0; j.regions.len()];
        for &(f, [behind, front]) in &parting {
            match (behind, front) {
                (Some(_), None) => m.volume += m.shares[f],
                (None, Some(_)) => m.volume -= m.shares[f],
                // a contact is no part of the outer boundary
                _ => m.areas[f] = 0.0,
            }
            if let Some(r) = behind {
                regions[r] += m.shares[f];
            }
            if let Some(r) = front {
                regions[r] -= m.shares[f];
            }
        }
        Ok((m, regions))
    }
}

/// The patch map `kofl mesh` works with in place of `map`: of a STEP file
/// at a resolution coarser than the normal one, the same patches on its
/// start mesh at the normal one. The remesher reads the curvature of the
/// wall off that mesh and fails or sizes the wall wrongly on a coarser one,
/// and a patch of a STEP file is a set of CAD faces, whatever triangles it
/// was named on. `None`: `map` itself will do.
pub fn map_for_meshing(data: &[u8], map: &PatchMap) -> Result<Option<PatchMap>, EngineError> {
    let Some(resolution) = map.resolution.filter(|_| is_step(data)) else {
        return Ok(None);
    };
    let model = StepInput::read(data, resolution)?;
    let least = resolution.no_coarser_than_normal(model.size());
    if least == resolution || map.facet_patch.len() != model.wall.triangles.len() {
        return Ok(None);
    }
    let by_face = model.face_patches(&map.facet_patch);
    let fine = StepInput::read(data, least)?;
    let resolution = least.unusual();
    Ok(Some(PatchMap {
        format_version: version_of(&map.patches, resolution).into(),
        resolution,
        facet_count: fine.wall.triangles.len(),
        facet_patch: fine.wall.face_of.iter().map(|&f| by_face[f]).collect(),
        ..map.clone()
    }))
}

/// Sample points on the exact faces (for the deviation from the wall).
pub fn face_samples(input: &StepInput) -> Vec<mesh_core::geometry::Vec3> {
    input
        .wall
        .faces
        .0
        .sample_points()
        .into_iter()
        .map(to_core)
        .collect()
}

#[cfg(test)]
mod tests {
    use mesh_geometry::resolution::Preset;

    use super::*;
    use crate::patches::PatchSurface;

    const ELBOW: &[u8] = include_bytes!("../../../test-fixtures/block-bench/elbow.step");

    // Keep rule (MD-14). Invariant: the area of a patch is forecast as
    // the cells will hold it: the middles of the surface edges are corners
    // of the cells' faces, so a round cap of 12 triangles has the area of
    // the polygon of 24 corners on its circle once its rim middles are
    // lifted, a quarter of the miss of its triangles; with no lift it is
    // the area of the triangles, and a second patch is summed apart.
    // Breaks when the forecast measures the triangles (a small cap then
    // asks for a finer surface that its cells do not need), or when the
    // pieces of two patches are mixed. The assembly tests see only
    // whether a cap asked, not the area that decided it.
    #[test]
    fn the_area_of_a_patch_is_forecast_with_the_middles_of_its_edges() {
        use mesh_algorithms::duct;
        use mesh_core::geometry::Vec3;
        let n = 12;
        let turn = std::f64::consts::TAU / n as f64;
        let on = |a: f64| Vec3::new(a.cos(), a.sin(), 0.0);
        let mut p: Vec<Vec3> = (0..n).map(|k| on(k as f64 * turn)).collect();
        p.push(Vec3::ZERO);
        let mut hull: Vec<[usize; 3]> = (0..n).map(|k| [n, k, (k + 1) % n]).collect();
        let mut tags = vec![duct::WALL + 1; n];
        // a square of another patch, away from the cap
        let at = p.len();
        p.extend(
            [[3.0, 0.0], [4.0, 0.0], [4.0, 1.0], [3.0, 1.0]].map(|[x, y]| Vec3::new(x, y, 0.0)),
        );
        hull.extend([[at, at + 1, at + 2], [at, at + 2, at + 3]]);
        tags.extend([duct::WALL + 2; 2]);
        let mut lift = duct::WallLift::default();
        for k in 0..n {
            let (a, b) = (k, (k + 1) % n);
            let middle = (p[a] + p[b]) * 0.5;
            let moved = on((k as f64 + 0.5) * turn) - middle;
            lift.edges.insert([a.min(b), a.max(b)], moved);
        }
        let polygon = |n: usize| 0.5 * n as f64 * (std::f64::consts::TAU / n as f64).sin();
        let flat = cell_areas(&p, &hull, &tags, &duct::WallLift::default());
        assert!(
            (flat[&(duct::WALL + 1)] - polygon(n)).abs() < 1e-12,
            "{flat:?}"
        );
        let cells = cell_areas(&p, &hull, &tags, &lift);
        let cap = cells[&(duct::WALL + 1)];
        assert!((cap - polygon(2 * n)).abs() < 1e-12, "{cap}");
        let pi = std::f64::consts::PI;
        assert!((pi - cap) < 0.26 * (pi - polygon(n)), "{cap}");
        for areas in [&flat, &cells] {
            assert_eq!(areas.len(), 2, "{areas:?}");
            assert!((areas[&(duct::WALL + 2)] - 1.0).abs() < 1e-12, "{areas:?}");
        }
    }

    // Keep rule (FS-06). Invariant: a patch map says at which resolution
    // its triangles were cut, unless that is the normal one (so the maps
    // and the programs of before go on), it is refused for the same file at
    // another resolution, and a mesher gets the patches of a coarse map on
    // the normal start mesh, face for face. Breaks when the map forgets
    // the resolution (its triangle numbers then mean other triangles), or
    // when patches are carried over by triangle number. The end-to-end test
    // meshes with one such map only.
    #[test]
    fn a_patch_map_keeps_its_resolution_and_its_faces() {
        let at = |r: Preset| PatchSurface::import_at(ELBOW, Some(r.into()), None).unwrap();
        let (normal, coarse) = (at(Preset::Normal), at(Preset::Coarse));
        let map = normal.initial_map();
        assert_eq!((map.format_version.as_str(), map.resolution), ("1.0", None));
        assert!(map_for_meshing(ELBOW, &map).unwrap().is_none());
        let mut map = coarse.initial_map();
        assert_eq!(map.format_version, "1.2");
        assert_eq!(map.resolution, Some(Preset::Coarse.into()));
        assert!(coarse.facet_count() < normal.facet_count());
        coarse.check(&map).unwrap();
        let e = normal.check(&map).unwrap_err();
        assert!(
            e.message.contains("at the resolution coarse, not normal"),
            "{e:?}"
        );
        // one CAD face to a patch of its own
        let faces = |r: Preset| StepInput::read(ELBOW, r.into()).unwrap().wall.face_of;
        map.patches.push(map.patches[0].clone());
        map.patches[1].name = "end".into();
        let end = |f: &usize| usize::from(*f == 1);
        map.facet_patch = faces(Preset::Coarse).iter().map(end).collect();
        coarse.check(&map).unwrap();
        let fine = map_for_meshing(ELBOW, &map).unwrap().unwrap();
        normal.check(&fine).unwrap();
        let expect: Vec<usize> = faces(Preset::Normal).iter().map(end).collect();
        assert_eq!(fine.facet_patch, expect);
    }

    // Keep rule (MD-24). Invariant: of the solids the settings ask swept
    // prisms for, every plate and every tube wall becomes an ask of the
    // sweep with three cells across, and a body that cannot be swept is
    // refused with the face in the way. Breaks when a kind of solid the
    // sweep handles is left out of the asks (it would be filled with
    // polyhedral cells without a word) or when a body that cannot be
    // swept gets through to the surface mesh. The small assemblies have
    // no body that is refused.
    #[test]
    fn the_solids_asked_swept_become_asks_of_the_sweep_or_are_refused() {
        const EXCHANGER: &[u8] = include_bytes!(
            "../../../test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step"
        );
        let input = StepInput::read(EXCHANGER, Preset::Coarse.into()).unwrap();
        let swept = |names: &[&str]| {
            let regions: Vec<serde_json::Value> = (names.iter())
                .map(|n| serde_json::json!({"name": n, "mesher": "thin_prisms"}))
                .collect();
            let list = serde_json::from_value(serde_json::json!({"regions": regions})).unwrap();
            let joined = input.joined.as_ref().unwrap();
            input.swept(&joined.domains(Some(&list)).unwrap())
        };
        let found = swept(&["tube_*", "tube_sheet_*", "baffle_*"]).unwrap();
        assert_eq!(found.len(), 12);
        assert!(found.iter().all(|a| a.layers == 3));
        let e = swept(&["housing"]).err().unwrap();
        assert!(
            e.message
                .contains("domains.regions, housing: thin_prisms needs a body that can be swept"),
            "{e:?}"
        );
    }

    // Keep rule (FS-05): a resolution for a file of triangles is refused,
    // not ignored: nothing would change and nothing would say so. No other
    // test gives one to an STL.
    #[test]
    fn a_resolution_for_an_stl_is_refused() {
        let stl = b"solid a\nendsolid a\n";
        let e = PatchSurface::import_at(stl, Some(Preset::Fine.into()), None)
            .err()
            .unwrap();
        assert_eq!(e.code, ErrorCode::InvalidArguments);
        assert!(e.message.contains("holds triangles already"), "{e:?}");
    }
}
