//! The flow space file (`housing.flow.toml`, FS-16): every choice that
//! makes a flow space out of a CAD part, in lines one can read and change.
//! It names CAD faces and edges by their number in the STEP file beside it
//! and holds that file's BLAKE3, so it never means another model.

use std::collections::{BTreeMap, BTreeSet};

use mesh_step::Vec3;
use mesh_step::resolution::{Preset, Resolution};
use mesh_step::step::StepBrep;
use serde::Deserialize;

use crate::openings::{Openings, Rank};
use crate::part::{Part, Rim, place};
use crate::space::{FlowSpace, Opening, Refusal, Role, Source};

pub const FORMAT: &str = "koflcraft.flow-space";
pub const FORMAT_VERSION: &str = "1.0";
/// How the name of a flow space file ends.
pub const SUFFIX: &str = ".flow.toml";
/// The patch of every wall without a name of its own.
pub const WALL: &str = "wall";

/// The CAD file a flow space is taken out of.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SourceFile {
    /// Its name; it lies beside the flow space file.
    pub file: String,
    pub blake3: String,
    /// The solid part.
    pub part: String,
}

impl SourceFile {
    /// The part called `part` of the file `file` that holds `bytes`.
    pub fn of(file: &str, bytes: &[u8], part: &str) -> Self {
        Self {
            file: file.into(),
            blake3: blake3::hash(bytes).to_hex().to_string(),
            part: part.into(),
        }
    }

    /// Whether `bytes` are the file the choices were made for.
    pub fn check(&self, bytes: &[u8]) -> Result<(), String> {
        if blake3::hash(bytes).to_hex().as_str() == self.blake3 {
            return Ok(());
        }
        Err(format!(
            "{} is not the file this flow space was made from (its BLAKE3 differs): its CAD faces and edges may have other numbers now, so mark the openings of the changed file again",
            self.file
        ))
    }
}

/// An opening of the file with what is written beside it for the reader.
#[derive(Clone, Debug, PartialEq)]
pub struct Marked {
    pub opening: Opening,
    /// Where it is and how wide; checked against its edges.
    pub centre: Option<Vec3>,
    pub diameter: Option<f64>,
    /// Why it was proposed, or whatever one wants to say about it.
    pub note: String,
}

impl Marked {
    /// `opening` with the numbers of its rim beside it.
    pub fn new(opening: Opening, rim: &Rim, note: impl Into<String>) -> Self {
        Self {
            opening: Opening {
                edges: rim.edges(),
                out: Some(rim.out),
                ..opening
            },
            centre: Some(rim.centre),
            diameter: Some(rim.diameter()),
            note: note.into(),
        }
    }
}

/// CAD faces with a patch of their own.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NamedWall {
    pub name: String,
    pub role: Role,
    /// The CAD faces, by number.
    pub faces: Vec<usize>,
}

/// Everything a flow space file holds.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FlowFile {
    pub source: SourceFile,
    pub resolution: Resolution,
    /// CAD faces the fluid touches; empty: every space behind the openings.
    pub inside: Vec<usize>,
    pub openings: Vec<Marked>,
    pub walls: Vec<NamedWall>,
}

/// A patch of the flow space.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Patch {
    pub name: String,
    pub role: Role,
}

/// A flow space with the patch of every face.
#[derive(Clone, Debug)]
pub struct Domain {
    pub space: FlowSpace,
    /// The openings first, then the walls of ducts, the named walls and the
    /// rest.
    pub patches: Vec<Patch>,
    /// The patch of every face of the flow space.
    pub patch_of: Vec<usize>,
}

// What the file looks like to the TOML reader: lengths in millimetres.

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawFile {
    format: String,
    format_version: String,
    #[serde(default)]
    inside: Vec<usize>,
    source: RawSource,
    #[serde(default)]
    resolution: RawResolution,
    #[serde(default)]
    opening: Vec<RawOpening>,
    #[serde(default)]
    patch: Vec<RawPatch>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawSource {
    file: String,
    blake3: String,
    part: String,
}

#[derive(Default, Deserialize)]
#[serde(deny_unknown_fields, default)]
struct RawResolution {
    preset: Preset,
    distance_mm: Option<f64>,
    angle_deg: Option<f64>,
    edge_mm: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawOpening {
    name: String,
    role: Role,
    edges: Vec<usize>,
    #[serde(default)]
    out: Option<[f64; 3]>,
    #[serde(default)]
    extend_mm: f64,
    #[serde(default)]
    centre_mm: Option<[f64; 3]>,
    #[serde(default)]
    diameter_mm: Option<f64>,
    #[serde(default)]
    note: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawPatch {
    name: String,
    role: Role,
    faces: Vec<usize>,
}

fn vec3([x, y, z]: [f64; 3]) -> Vec3 {
    Vec3::new(x, y, z)
}

/// Whether `text` is a flow space file, by its `format` line.
pub fn is_flow_file(text: &str) -> bool {
    text.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .take_while(|l| !l.starts_with('['))
        .any(|l| l.starts_with("format") && l.contains(FORMAT))
}

/// Check that a patch name can be handed on: 1 to 64 ASCII letters,
/// digits, `_` or `-`.
pub fn check_name(name: &str) -> Result<(), String> {
    let good = |c: char| c.is_ascii_alphanumeric() || c == '_' || c == '-';
    if (1..=64).contains(&name.len()) && name.chars().all(good) {
        return Ok(());
    }
    Err(format!(
        "the name {name:?} must be 1 to 64 letters (a to z), digits, `_` or `-`"
    ))
}

/// `name` with what a patch name cannot hold replaced.
pub fn clean_name(name: &str) -> String {
    let s: String = name
        .trim()
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' {
                c
            } else {
                '_'
            }
        })
        .take(48)
        .collect();
    if s.is_empty() { "opening".into() } else { s }
}

/// A new name: `base`, or `base_2`, `base_3` ... where it is taken.
pub fn free_name(base: &str, taken: impl Fn(&str) -> bool) -> String {
    if !taken(base) {
        return base.into();
    }
    (2..)
        .map(|k| format!("{base}_{k}"))
        .find(|n| !taken(n))
        .unwrap_or_else(|| base.into())
}

/// The role a name says, if any.
pub fn role_of_name(name: &str) -> Option<Role> {
    let n = name.to_ascii_lowercase();
    Role::ALL.into_iter().find(|r| n.contains(r.name()))
}

/// The openings proposed for a part (FS-09): the likely ones with a name
/// and a role each, small holes in the same walls closed. The widest is
/// taken for the inlet, unless the CAD file names its openings. With several
/// separate spaces a face of the largest is returned to keep to it.
pub fn propose(part: &Part, found: &Openings) -> (Vec<Marked>, Vec<usize>) {
    let mut names: BTreeSet<String> = BTreeSet::new();
    names.insert(WALL.into());
    let mut out: Vec<Marked> = Vec::new();
    let likely = |space: usize| {
        found
            .all
            .iter()
            .any(|f| f.space == space && f.rank == Rank::Likely)
    };
    let mut spaces = Vec::new();
    for space in (0..found.spaces.len()).filter(|&s| likely(s)) {
        spaces.push(space);
        let mine = || found.all.iter().filter(move |f| f.space == space);
        let has_inlet = mine().any(|f| {
            f.named.as_deref().and_then(role_of_name) == Some(Role::Inlet)
        });
        let mut inlet = has_inlet;
        for f in mine() {
            let role = if f.rank != Rank::Likely {
                Role::Wall
            } else if let Some(r) = f.named.as_deref().and_then(role_of_name) {
                r
            } else if inlet {
                Role::Outlet
            } else {
                Role::Inlet
            };
            inlet |= role == Role::Inlet;
            let base = match (&f.named, role) {
                (Some(n), _) => clean_name(n),
                (None, Role::Wall) => "closed".into(),
                (None, r) => r.name().into(),
            };
            let name = free_name(&base, |n| names.contains(n));
            names.insert(name.clone());
            out.push(Marked::new(
                Opening {
                    name,
                    role,
                    edges: Vec::new(),
                    out: None,
                    extend: 0.0,
                },
                &f.rim,
                f.reason.clone(),
            ));
        }
    }
    let inside = match spaces[..] {
        [first, _, ..] => part
            .largest_face(&found.spaces[first].faces)
            .into_iter()
            .collect(),
        _ => Vec::new(),
    };
    (out, inside)
}

impl FlowFile {
    /// Read a flow space file, or say what is wrong in it and where.
    pub fn read(text: &str) -> Result<Self, String> {
        let raw: RawFile = toml::from_str(text).map_err(|e| {
            let e = e.to_string();
            format!("the flow space file cannot be read: {}", e.trim_end())
        })?;
        if raw.format != FORMAT {
            return Err(format!(
                "expected format = {FORMAT:?}, got {:?}",
                raw.format
            ));
        }
        if raw.format_version != FORMAT_VERSION {
            return Err(format!(
                "the flow space file has format_version {:?}; this program reads {FORMAT_VERSION}",
                raw.format_version
            ));
        }
        let metres = |x: Option<f64>| x.map(|x| x * 1e-3);
        let file = Self {
            source: SourceFile {
                file: raw.source.file,
                blake3: raw.source.blake3,
                part: raw.source.part,
            },
            resolution: Resolution {
                preset: raw.resolution.preset,
                chord: metres(raw.resolution.distance_mm),
                angle_deg: raw.resolution.angle_deg,
                max_edge: metres(raw.resolution.edge_mm),
            },
            inside: raw.inside,
            openings: raw
                .opening
                .into_iter()
                .map(|o| Marked {
                    opening: Opening {
                        name: o.name,
                        role: o.role,
                        edges: o.edges,
                        out: o.out.map(vec3),
                        extend: o.extend_mm * 1e-3,
                    },
                    centre: o.centre_mm.map(|c| vec3(c) * 1e-3),
                    diameter: metres(o.diameter_mm),
                    note: o.note,
                })
                .collect(),
            walls: raw
                .patch
                .into_iter()
                .map(|p| NamedWall {
                    name: p.name,
                    role: p.role,
                    faces: p.faces,
                })
                .collect(),
        };
        file.check_names()?;
        if file.source.file.is_empty()
            || file.source.file.contains(['/', '\\'])
            || file.source.file == ".."
        {
            return Err(format!(
                "source.file = {:?} must be the name of a STEP file beside this file",
                file.source.file
            ));
        }
        Ok(file)
    }

    fn check_names(&self) -> Result<(), String> {
        let mut names: BTreeMap<String, &str> = BTreeMap::new();
        let mut add = |name: String, what: &'static str| -> Result<(), String> {
            check_name(&name)?;
            match names.insert(name.clone(), what) {
                Some(other) => Err(format!("{name:?} is the name of {other} and of {what}")),
                None => Ok(()),
            }
        };
        for m in &self.openings {
            let o = &m.opening;
            if o.name == WALL && o.role != Role::Wall {
                return Err(format!(
                    "an opening with the role {} cannot be named {WALL:?}: that is the patch of all other walls",
                    o.role.name()
                ));
            }
            add(o.name.clone(), "an opening")?;
            if o.extend > 0.0 {
                add(duct_name(&o.name), "the wall of a duct")?;
            }
        }
        for w in &self.walls {
            add(w.name.clone(), "a [[patch]]")?;
        }
        Ok(())
    }

    /// The flow space of `model` these choices make, with its patches.
    pub fn domain(&self, model: &StepBrep) -> Result<Domain, Refusal> {
        let part = Part::new(model, Some(&self.source.part)).map_err(Refusal::Other)?;
        self.domain_of(&part)
    }

    /// [`Self::domain`] of a part that is ready.
    pub fn domain_of(&self, part: &Part) -> Result<Domain, Refusal> {
        let other = |s: String| Err(Refusal::Other(s));
        if let Err(e) = self.check_names() {
            return other(e);
        }
        let openings: Vec<Opening> = self.openings.iter().map(|m| m.opening.clone()).collect();
        let space = part.flow_space(&openings, &self.inside)?;
        for (m, rim) in self.openings.iter().zip(&space.rims) {
            if let Some(c) = m.centre
                && (c - rim.centre).length() > 0.01 * rim.diameter().max(part.tol)
            {
                return other(format!(
                    "the edges of opening {:?} lie round {}, and its centre_mm says {}: correct its edges, or delete centre_mm",
                    m.opening.name,
                    place(rim.centre),
                    place(c)
                ));
            }
        }
        let mut wall_of: BTreeMap<usize, usize> = BTreeMap::new();
        for (k, w) in self.walls.iter().enumerate() {
            for &f in &w.faces {
                if !part.faces().contains(&f) {
                    return other(format!(
                        "patch {:?} names CAD face {f}, which does not belong to the part {:?}",
                        w.name,
                        part.name()
                    ));
                }
                if let Some(o) = wall_of.insert(f, k)
                    && o != k
                {
                    return other(format!(
                        "CAD face {f} is in the patches {:?} and {:?}",
                        self.walls[o].name, w.name
                    ));
                }
            }
        }
        let n = self.openings.len();
        let key = |s: &Source| match *s {
            Source::Cap(i) => i,
            Source::Duct(i) => n + i,
            Source::Cad(f) => wall_of
                .get(&f)
                .map_or(2 * n + self.walls.len(), |&k| 2 * n + k),
        };
        let patch = |k: usize| {
            if k < n {
                let o = &self.openings[k].opening;
                (o.name.clone(), o.role)
            } else if k < 2 * n {
                (duct_name(&self.openings[k - n].opening.name), Role::Wall)
            } else if let Some(w) = self.walls.get(k - 2 * n) {
                (w.name.clone(), w.role)
            } else {
                (WALL.to_string(), Role::Wall)
            }
        };
        let used: BTreeSet<usize> = space.source.iter().map(key).collect();
        let mut patches: Vec<Patch> = Vec::new();
        let mut number = BTreeMap::new();
        for k in used {
            let (name, role) = patch(k);
            let at = patches
                .iter()
                .position(|p| p.name == name)
                .unwrap_or_else(|| {
                    patches.push(Patch { name, role });
                    patches.len() - 1
                });
            number.insert(k, at);
        }
        let patch_of = space.source.iter().map(|s| number[&key(s)]).collect();
        Ok(Domain {
            space,
            patches,
            patch_of,
        })
    }

    /// The file as text, with a line on what each part of it is for.
    pub fn write(&self) -> String {
        let mut t = String::new();
        let mut line = |s: String| {
            t.push_str(&s);
            t.push('\n');
        };
        let numbers = |v: &[usize]| {
            let v: Vec<String> = v.iter().map(ToString::to_string).collect();
            format!("[{}]", v.join(", "))
        };
        let own = |name: &str, dir: &str| format!("#     kofl mesh {name} {dir}");
        let stem = self
            .source
            .file
            .rsplit_once('.')
            .map_or(self.source.file.as_str(), |s| s.0);
        line("# The flow space of a CAD part, for KoflCraft and MurmelCraft.".into());
        line("# Lengths are in millimetres. Change a value and mesh it again:".into());
        line(own(&format!("{stem}{SUFFIX}"), "out"));
        line(format!("format = {}", quoted(FORMAT)));
        line(format!("format_version = {}", quoted(FORMAT_VERSION)));
        line(String::new());
        line("# CAD faces the fluid touches. Empty: every space behind the openings.".into());
        line(format!("inside = {}", numbers(&self.inside)));
        line(String::new());
        line("# The STEP file beside this one; its BLAKE3 says it is still the same.".into());
        line("[source]".into());
        line(format!("file = {}", quoted(&self.source.file)));
        line(format!("part = {}", quoted(&self.source.part)));
        line(format!("blake3 = {}", quoted(&self.source.blake3)));
        line(String::new());
        line("# How finely the faces are cut into triangles: coarse, normal or fine;".into());
        line("# distance_mm, angle_deg and edge_mm set a value of one's own.".into());
        line("[resolution]".into());
        let r = &self.resolution;
        line(format!("preset = {}", quoted(r.preset.name())));
        for (key, value) in [
            ("distance_mm", r.chord.map(|x| x * 1e3)),
            ("angle_deg", r.angle_deg),
            ("edge_mm", r.max_edge.map(|x| x * 1e3)),
        ] {
            if let Some(x) = value {
                line(format!("{key} = {}", number(x)));
            }
        }
        line(String::new());
        line("# The openings: the CAD edges round each are closed with a cap.".into());
        line("# role: inlet, outlet, wall (closed) or symmetry.".into());
        line("# extend_mm: the length of a straight duct in front of it, 0 for none.".into());
        for m in &self.openings {
            let o = &m.opening;
            line(String::new());
            line("[[opening]]".into());
            line(format!("name = {}", quoted(&o.name)));
            line(format!("role = {}", quoted(o.role.name())));
            line(format!("extend_mm = {}", number(o.extend * 1e3)));
            line(format!("edges = {}", numbers(&o.edges)));
            if let Some(out) = o.out {
                line(format!("out = {}", triple(out)));
            }
            if let Some(c) = m.centre {
                line(format!("centre_mm = {}", triple(rounded(c * 1e3))));
            }
            if let Some(d) = m.diameter {
                line(format!("diameter_mm = {}", number(round6(d * 1e3))));
            }
            if !m.note.is_empty() {
                line(format!("note = {}", quoted(&m.note)));
            }
        }
        line(String::new());
        if self.walls.is_empty() {
            line("# Walls with a patch of their own; all others are the patch \"wall\".".into());
            line("# [[patch]]".into());
            line("# name = \"heated\"".into());
            line("# role = \"wall\"".into());
            line("# faces = [12, 13]          # CAD faces".into());
        } else {
            line("# Walls with a patch of their own; all others are the patch \"wall\".".into());
        }
        for w in &self.walls {
            line("[[patch]]".into());
            line(format!("name = {}", quoted(&w.name)));
            line(format!("role = {}", quoted(w.role.name())));
            line(format!("faces = {}", numbers(&w.faces)));
            line(String::new());
        }
        let end = t.trim_end().len();
        t.truncate(end);
        t.push('\n');
        t
    }
}

/// The patch of the walls of the duct in front of an opening.
pub fn duct_name(opening: &str) -> String {
    format!("{opening}_duct")
}

/// A number with at most nine places, no exponent, always with a point.
fn number(x: f64) -> String {
    let s = format!("{:.9}", if x.abs() < 5e-10 { 0.0 } else { x });
    let s = s.trim_end_matches('0');
    if s.ends_with('.') {
        format!("{s}0")
    } else {
        s.to_string()
    }
}

/// Six places are enough for what is there to be read.
fn round6(x: f64) -> f64 {
    (x * 1e6).round() / 1e6
}

fn rounded(v: Vec3) -> Vec3 {
    Vec3::new(round6(v.x), round6(v.y), round6(v.z))
}

fn triple(v: Vec3) -> String {
    format!("[{}, {}, {}]", number(v.x), number(v.y), number(v.z))
}

fn quoted(s: &str) -> String {
    toml::Value::String(s.into()).to_string()
}
