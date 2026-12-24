//! The flow space file (`housing.flow.toml`, FS-18): every choice that
//! makes a flow space out of the parts of a CAD file, in lines one can read
//! and change. It names CAD faces and edges by their number in the STEP
//! file beside it and holds that file's BLAKE3, so it never means another
//! model. Version 1.1 knows several parts, the gaps between them, spaces by
//! name and the solids beside the flow (FS-15, FS-16). Version 1.2 is the
//! table of regions (KoflCraft MD-26): every solid has its mesher, its
//! measured thickness and a note, and every fluid a row with its material
//! and mesher. 1.0 and 1.1 are read too; their solids have no mesher yet.

use std::collections::{BTreeMap, BTreeSet};

use mesh_step::Vec3;
use mesh_step::resolution::{Preset, Resolution};
use mesh_step::step::StepBrep;
use serde::Deserialize;

use crate::gaps::{Gap, GapState, gaps};
use crate::openings::{Openings, Rank};
use crate::part::{Part, Rim, chosen_solids, place};
use crate::space::{FlowSpace, Opening, Refusal, Role, Source};

pub const FORMAT: &str = "koflcraft.flow-space";
pub const FORMAT_VERSION: &str = "1.3";
/// The versions this program reads.
const READS: [&str; 4] = ["1.0", "1.1", "1.2", FORMAT_VERSION];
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
    /// The solid parts by name; empty: all the file shows.
    pub parts: Vec<String>,
}

impl SourceFile {
    /// The parts `parts` of the file `file` that holds `bytes`.
    pub fn of(file: &str, bytes: &[u8], parts: &[String]) -> Self {
        Self {
            file: file.into(),
            blake3: blake3::hash(bytes).to_hex().to_string(),
            parts: parts.to_vec(),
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
    /// Its middle ([`Opening::centre`]) is checked against its edges.
    pub opening: Opening,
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
                centre: Some(rim.centre),
                ..opening
            },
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

/// What is done with one gap between two parts.
#[derive(Clone, Debug, PartialEq)]
pub struct GapChoice {
    /// The two parts, and the CAD faces of each along the gap.
    pub parts: [String; 2],
    pub faces: [Vec<usize>; 2],
    pub state: GapState,
    /// Its middle (metres): of several gaps between the same faces, it says
    /// which.
    pub centre: Option<Vec3>,
    /// Its smallest and largest width (metres), to be read.
    pub width: Option<[f64; 2]>,
}

impl GapChoice {
    pub fn of(gap: &Gap) -> Self {
        Self {
            parts: gap.parts.clone(),
            faces: gap.faces.clone(),
            state: gap.state,
            centre: Some(gap.centre),
            width: Some(gap.width),
        }
    }
}

/// What a solid part is for a solver (KoflCraft MD-07).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    #[default]
    Solid,
    Porous,
    Fluid,
}

impl Kind {
    pub const ALL: [Self; 3] = [Self::Solid, Self::Porous, Self::Fluid];

    pub fn name(self) -> &'static str {
        match self {
            Self::Solid => "solid",
            Self::Porous => "porous",
            Self::Fluid => "fluid",
        }
    }
}

/// The mesher of a region (KoflCraft MD-23).
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Mesher {
    /// Polyhedral cells with layers on the walls: the default of a fluid.
    PolyhedralLayers,
    /// Polyhedral cells without layers: the default of a solid.
    Polyhedral,
    /// Prisms swept through a thin solid from one side to the other.
    ThinPrisms,
}

impl Mesher {
    pub const ALL: [Self; 3] = [Self::PolyhedralLayers, Self::Polyhedral, Self::ThinPrisms];

    pub fn name(self) -> &'static str {
        match self {
            Self::PolyhedralLayers => "polyhedral_layers",
            Self::Polyhedral => "polyhedral",
            Self::ThinPrisms => "thin_prisms",
        }
    }
}

/// A solid part beside the flow space (FS-16), a row of the table of
/// regions: it is kept for the heat transfer in it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Solid {
    /// The part, by its name in the CAD file.
    pub name: String,
    pub kind: Kind,
    /// The name of its material; empty: none is known.
    pub material: String,
    /// Whether the part is meshed with the fluid, as its own region
    /// (KoflCraft MD-06). `false`, and in every file before 1.3: it is
    /// left out, and the faces of it the fluid touches are walls.
    pub meshed: bool,
    /// The mesher chosen for it; `None`: not said (a file before 1.2).
    pub mesher: Option<Mesher>,
    /// Its thickness as measured when the file was written (metres).
    pub thickness: Option<f64>,
    /// Why this mesher was suggested, in a sentence; empty: nothing said.
    pub note: String,
}

/// A fluid of the flow space, a row of the table of regions.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Fluid {
    /// The space, by the name its openings give it.
    pub name: String,
    /// The name of its material; empty: none is known.
    pub material: String,
    /// The mesher chosen for it; `None`: not said.
    pub mesher: Option<Mesher>,
    /// Why this mesher was suggested; empty: nothing said.
    pub note: String,
}

/// The solids `names` of `model` (without names all the file shows) with
/// the materials the file gives them.
pub fn solid_parts(model: &StepBrep, names: &[&str]) -> Result<Vec<Solid>, String> {
    Ok(chosen_solids(model, names)?
        .into_iter()
        .map(|b| &model.bodies[b])
        .map(|b| Solid {
            name: b.name.clone(),
            kind: Kind::Solid,
            material: b.material.clone().unwrap_or_default(),
            ..Solid::default()
        })
        .collect())
}

/// Everything a flow space file holds.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FlowFile {
    pub source: SourceFile,
    pub resolution: Resolution,
    /// CAD faces the fluid touches; empty: every space behind the openings.
    pub inside: Vec<usize>,
    /// The spaces that are taken, by name ([`Opening::space`]); empty: all.
    pub keep: Vec<String>,
    /// The widest gap between two parts that is looked for (metres);
    /// without a value [`crate::gaps::default_limit`].
    pub gap_limit: Option<f64>,
    /// Whether the walls of every part are a patch of their own,
    /// `<part>_wall`.
    pub wall_per_part: bool,
    pub openings: Vec<Marked>,
    pub gaps: Vec<GapChoice>,
    pub solids: Vec<Solid>,
    /// The fluids with what is said about them; a space without a row is
    /// a fluid all the same, and a row whose space is not taken (or is
    /// gone since a gap was closed) is kept and says nothing.
    pub fluids: Vec<Fluid>,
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
    /// The gaps between the parts that make a difference to it, by their
    /// place in [`Part::gaps`]: the fluid runs along them.
    pub gaps: Vec<usize>,
}

impl Domain {
    /// The gaps nobody has said close or keep to.
    pub fn undecided(&self, part: &Part) -> Vec<usize> {
        (self.gaps.iter().copied())
            .filter(|&g| part.gaps()[g].state == GapState::Ask)
            .collect()
    }
}

// What the file looks like to the TOML reader: lengths in millimetres.

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawFile {
    format: String,
    format_version: String,
    #[serde(default)]
    inside: Vec<usize>,
    #[serde(default)]
    keep: Vec<String>,
    #[serde(default)]
    gap_limit_mm: Option<f64>,
    #[serde(default)]
    wall_per_part: bool,
    source: RawSource,
    #[serde(default)]
    resolution: RawResolution,
    #[serde(default)]
    opening: Vec<RawOpening>,
    #[serde(default)]
    gap: Vec<RawGap>,
    #[serde(default)]
    solid: Vec<RawSolid>,
    #[serde(default)]
    fluid: Vec<RawFluid>,
    #[serde(default)]
    patch: Vec<RawPatch>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawSource {
    file: String,
    blake3: String,
    #[serde(default)]
    part: Option<String>,
    #[serde(default)]
    parts: Vec<String>,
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
    #[serde(default)]
    space: String,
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
struct RawGap {
    parts: [String; 2],
    faces: [Vec<usize>; 2],
    #[serde(default)]
    state: GapState,
    #[serde(default)]
    at_mm: Option<[f64; 3]>,
    #[serde(default)]
    width_mm: Option<[f64; 2]>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawSolid {
    name: String,
    #[serde(default)]
    kind: Kind,
    #[serde(default)]
    material: String,
    #[serde(default)]
    meshed: bool,
    #[serde(default)]
    mesher: Option<Mesher>,
    #[serde(default)]
    thickness_mm: Option<f64>,
    #[serde(default)]
    note: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawFluid {
    name: String,
    #[serde(default)]
    material: String,
    #[serde(default)]
    mesher: Option<Mesher>,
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

/// The word the caps of one space share: `water` for `water_inlet` and
/// `water_outlet`; `None` where they share none. A cap may count its kind
/// after the word for its role: `water_outlet_a` and `water_outlet_2`
/// are caps of `water` too.
pub fn stem(caps: &[&str]) -> Option<String> {
    // what may follow the role: nothing, a number, or a mark of up to
    // three letters or digits after `_` or `-`
    let mark = |tail: &str| -> bool {
        let rest = tail.strip_prefix(['_', '-']).unwrap_or(tail);
        let plain = rest.len() <= 3 && rest.chars().all(|c| c.is_ascii_alphanumeric());
        tail.is_empty()
            || (rest.len() < tail.len() && !rest.is_empty() && plain)
            || (plain && rest.chars().all(|c| c.is_ascii_digit()))
    };
    let cut = |name: &str| -> String {
        let lower = name.to_ascii_lowercase();
        for role in ["_inlet", "_outlet", "-inlet", "-outlet", "_in", "_out"] {
            if let Some(at) = lower.rfind(role)
                && mark(&lower[at + role.len()..])
            {
                return lower[..at].to_string();
            }
        }
        lower
    };
    let first = cut(caps.first()?);
    (!first.is_empty() && caps.iter().all(|c| cut(c) == first)).then_some(first)
}

/// The openings proposed for a part (FS-09): the likely ones with a name
/// and a role each, small holes in the same walls closed. The widest is
/// taken for the inlet, unless the CAD file names its openings. With several
/// separate spaces in one part, a face of the largest is returned to keep to
/// it; of several parts every space is kept and named, for each is one
/// fluid: `water` where the CAD file calls its openings `water_inlet` and
/// `water_outlet`, else `fluid_1`, `fluid_2` ...
pub fn propose(part: &Part, found: &Openings) -> (Vec<Marked>, Vec<usize>) {
    let mut names: BTreeSet<String> = BTreeSet::new();
    names.insert(WALL.into());
    let mut out: Vec<Marked> = Vec::new();
    let several = part.names().len() > 1;
    let likely = |space: usize| {
        found
            .all
            .iter()
            .any(|f| f.space == space && f.rank == Rank::Likely)
    };
    let spaces: Vec<usize> = (0..found.spaces.len()).filter(|&s| likely(s)).collect();
    let mut fluids: BTreeSet<String> = BTreeSet::new();
    for (k, &space) in spaces.iter().enumerate() {
        let mine = || found.all.iter().filter(move |f| f.space == space);
        let fluid = if several {
            let caps: Vec<&str> = mine().filter_map(|f| f.named.as_deref()).collect();
            stem(&caps)
                .map(|w| clean_name(&w))
                .or_else(|| (spaces.len() > 1).then(|| format!("fluid_{}", k + 1)))
                .map(|w| free_name(&w, |n| fluids.contains(n)))
                .unwrap_or_default()
        } else {
            String::new()
        };
        fluids.insert(fluid.clone());
        let has_inlet =
            mine().any(|f| f.named.as_deref().and_then(role_of_name) == Some(Role::Inlet));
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
            let word = match role {
                Role::Wall => "closed",
                r => r.name(),
            };
            let base = match &f.named {
                Some(n) => clean_name(n),
                None if fluid.is_empty() => word.into(),
                None => format!("{fluid}_{word}"),
            };
            let name = free_name(&base, |n| names.contains(n));
            names.insert(name.clone());
            let opening = Opening {
                space: fluid.clone(),
                ..Opening::new(name, role, Vec::new())
            };
            out.push(Marked::new(opening, &f.rim, f.reason.clone()));
        }
    }
    let inside = match spaces[..] {
        [first, _, ..] if !several => found.spaces[first].wall.into_iter().collect(),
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
        if !READS.contains(&raw.format_version.as_str()) {
            return Err(format!(
                "the flow space file has format_version {:?}; this program reads {}",
                raw.format_version,
                READS.join(" and ")
            ));
        }
        let metres = |x: Option<f64>| x.map(|x| x * 1e-3);
        let point = |x: Option<[f64; 3]>| x.map(|c| vec3(c) * 1e-3);
        let parts = match (raw.source.part, raw.source.parts) {
            (Some(one), more) if more.is_empty() => vec![one],
            (None, more) => more,
            _ => {
                return Err(
                    "[source] names its parts twice: use part for one, parts for several".into(),
                );
            }
        };
        let file = Self {
            source: SourceFile {
                file: raw.source.file,
                blake3: raw.source.blake3,
                parts,
            },
            resolution: Resolution {
                preset: raw.resolution.preset,
                chord: metres(raw.resolution.distance_mm),
                angle_deg: raw.resolution.angle_deg,
                max_edge: metres(raw.resolution.edge_mm),
            },
            inside: raw.inside,
            keep: raw.keep,
            gap_limit: metres(raw.gap_limit_mm),
            wall_per_part: raw.wall_per_part,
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
                        centre: point(o.centre_mm),
                        space: o.space,
                    },
                    diameter: metres(o.diameter_mm),
                    note: o.note,
                })
                .collect(),
            gaps: raw
                .gap
                .into_iter()
                .map(|g| GapChoice {
                    parts: g.parts,
                    faces: g.faces,
                    state: g.state,
                    centre: point(g.at_mm),
                    width: g.width_mm.map(|w| w.map(|x| x * 1e-3)),
                })
                .collect(),
            solids: raw
                .solid
                .into_iter()
                .map(|s| Solid {
                    name: s.name,
                    kind: s.kind,
                    material: s.material,
                    meshed: s.meshed,
                    mesher: s.mesher,
                    thickness: s.thickness_mm.map(|t| t * 1e-3),
                    note: s.note,
                })
                .collect(),
            fluids: raw
                .fluid
                .into_iter()
                .map(|f| Fluid {
                    name: f.name,
                    material: f.material,
                    mesher: f.mesher,
                    note: f.note,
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
        for m in &self.openings {
            if !m.opening.space.is_empty() {
                check_name(&m.opening.space)?;
            }
        }
        for (k, s) in self.solids.iter().enumerate() {
            if self.solids[..k].iter().any(|o| o.name == s.name) {
                return Err(format!("two [[solid]] entries name the part {:?}", s.name));
            }
            if s.thickness.is_some_and(|t| !(t.is_finite() && t > 0.0)) {
                return Err(format!(
                    "[[solid]] {:?}: thickness_mm must be positive",
                    s.name
                ));
            }
            // a part made a fluid is meshed as a fluid, any other as a solid
            let fits = match (s.kind, s.mesher) {
                (_, None) => true,
                (Kind::Fluid, Some(m)) => m == Mesher::PolyhedralLayers,
                (_, Some(m)) => m != Mesher::PolyhedralLayers,
            };
            if !fits {
                return Err(format!(
                    "[[solid]] {:?}: the mesher {:?} does not go with the kind {:?} (a fluid takes \"polyhedral_layers\", a solid or porous part \"polyhedral\" or \"thin_prisms\")",
                    s.name,
                    s.mesher.map_or("", Mesher::name),
                    s.kind.name()
                ));
            }
        }
        for (k, f) in self.fluids.iter().enumerate() {
            check_name(&f.name)?;
            if self.fluids[..k].iter().any(|o| o.name == f.name) {
                return Err(format!("two [[fluid]] entries name the space {:?}", f.name));
            }
            if f.mesher.is_some_and(|m| m != Mesher::PolyhedralLayers) {
                return Err(format!(
                    "[[fluid]] {:?}: a fluid takes the mesher \"polyhedral_layers\"",
                    f.name
                ));
            }
        }
        Ok(())
    }

    /// The parts of `model` the file names, joined, with its gaps closed as
    /// it says; the gaps it does not name yet are still to be asked.
    pub fn part(&self, model: &StepBrep) -> Result<Part, String> {
        let names: Vec<&str> = self.source.parts.iter().map(String::as_str).collect();
        let mut found = gaps(model, &names, self.gap_limit)?;
        self.decide(&mut found)?;
        Part::with_gaps(model, &names, found)
    }

    /// Give every gap of `found` the state the file has for it.
    pub fn decide(&self, found: &mut [Gap]) -> Result<(), String> {
        for c in &self.gaps {
            let far = |g: &Gap| c.centre.map_or(0.0, |p| (g.centre - p).length());
            let hit = found
                .iter_mut()
                .filter(|g| g.parts == c.parts && g.faces == c.faces)
                .min_by(|a, b| far(a).total_cmp(&far(b)));
            match hit {
                Some(g) => g.state = c.state,
                None => {
                    return Err(format!(
                        "there is no gap between {} and {} along the CAD faces {:?} and {:?}{}: delete that [[gap]], or correct it",
                        c.parts[0],
                        c.parts[1],
                        c.faces[0],
                        c.faces[1],
                        self.gap_limit.map_or_else(String::new, |l| format!(
                            " that is at most {} mm wide",
                            number(l * 1e3)
                        ))
                    ));
                }
            }
        }
        Ok(())
    }

    /// The flow space of `model` these choices make, with its patches.
    pub fn domain(&self, model: &StepBrep) -> Result<Domain, Refusal> {
        self.domain_of(&self.part(model).map_err(Refusal::Other)?)
    }

    /// [`Self::domain`] of parts that are ready.
    pub fn domain_of(&self, part: &Part) -> Result<Domain, Refusal> {
        let other = |s: String| Err(Refusal::Other(s));
        if let Err(e) = self.check_names() {
            return other(e);
        }
        if let Some(s) = (self.solids.iter()).find(|s| !part.names().contains(&s.name)) {
            return other(format!(
                "[[solid]] names {:?}, which is not one of the parts the flow space is taken out of",
                s.name
            ));
        }
        let openings: Vec<Opening> = self.openings.iter().map(|m| m.opening.clone()).collect();
        let space = part.flow_space(&openings, &self.inside, &self.keep)?;
        for (m, rim) in self.openings.iter().zip(&space.rims) {
            if let Some(c) = m.opening.centre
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
        // the caps, the ducts, the named walls, the walls of every part
        let n = self.openings.len();
        let plain = |part_no: Option<usize>| {
            2 * n + self.walls.len() + part_no.filter(|_| self.wall_per_part).unwrap_or(0)
        };
        let key = |s: &Source| match *s {
            Source::Cap(i) => i,
            Source::Duct(i) => n + i,
            Source::Cad(f) => match wall_of.get(&f) {
                Some(&k) => 2 * n + k,
                None => plain(part.part_of(f)),
            },
            Source::Gap(g) => {
                let first = &part.gaps()[g].parts[0];
                plain(part.names().iter().position(|p| p == first))
            }
        };
        let patch = |k: usize| {
            if k < n {
                let o = &self.openings[k].opening;
                (o.name.clone(), o.role)
            } else if k < 2 * n {
                (duct_name(&self.openings[k - n].opening.name), Role::Wall)
            } else if let Some(w) = self.walls.get(k - 2 * n) {
                (w.name.clone(), w.role)
            } else if self.wall_per_part {
                let name = &part.names()[k - 2 * n - self.walls.len()];
                (wall_name(name), Role::Wall)
            } else {
                (WALL.to_string(), Role::Wall)
            }
        };
        let used: BTreeSet<usize> = space.source.iter().map(key).collect();
        let mut patches: Vec<Patch> = Vec::new();
        let mut number = BTreeMap::new();
        for k in used {
            let (name, role) = patch(k);
            if let Some(p) = patches.iter().find(|p| p.name == name && p.role != role) {
                return other(format!(
                    "{name:?} is the name of the walls of a part and of an opening with the role {}: name the opening differently",
                    p.role.name()
                ));
            }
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
        let wet: BTreeSet<usize> = (space.source.iter())
            .filter_map(|s| match s {
                Source::Cad(f) => Some(*f),
                _ => None,
            })
            .collect();
        let at = |s: &Vec<usize>| s.iter().any(|f| wet.contains(f));
        let gaps = (part.gaps().iter().enumerate())
            .filter(|(k, g)| {
                if g.is_filled() {
                    g.faces.iter().any(at) || space.source.contains(&Source::Gap(*k))
                } else {
                    g.faces.iter().all(at)
                }
            })
            .map(|(k, _)| k)
            .collect();
        Ok(Domain {
            space,
            patches,
            patch_of,
            gaps,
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
        let texts = |v: &[String]| {
            let v: Vec<String> = v.iter().map(|s| quoted(s)).collect();
            format!("[{}]", v.join(", "))
        };
        line("# The flow space of a CAD file, for KoflCraft and MurmelCraft.".into());
        line("# Lengths are in millimetres. Change a value and mesh it again:".into());
        line(own(&format!("{stem}{SUFFIX}"), "out"));
        line(format!("format = {}", quoted(FORMAT)));
        line(format!("format_version = {}", quoted(FORMAT_VERSION)));
        line(String::new());
        line("# CAD faces the fluid touches. Empty: every space behind the openings.".into());
        line(format!("inside = {}", numbers(&self.inside)));
        line("# The spaces to take, by the name their openings give them. Empty: all.".into());
        line(format!("keep = {}", texts(&self.keep)));
        line("# Whether the walls of every part are a patch of their own, <part>_wall.".into());
        line(format!("wall_per_part = {}", self.wall_per_part));
        if let Some(l) = self.gap_limit {
            line("# The widest gap between two parts that is asked about.".into());
            line(format!("gap_limit_mm = {}", number(l * 1e3)));
        }
        line(String::new());
        line("# The STEP file beside this one; its BLAKE3 says it is still the same.".into());
        line("[source]".into());
        line(format!("file = {}", quoted(&self.source.file)));
        match &self.source.parts[..] {
            [one] => line(format!("part = {}", quoted(one))),
            [] => line("# parts = [\"housing\", \"pipe\"]   # without: all the file shows".into()),
            many => {
                line("parts = [".into());
                for p in many {
                    line(format!("  {},", quoted(p)));
                }
                line("]".into());
            }
        }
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
        line("# space: the name of the space it leads into; two spaces with different".into());
        line("# names must not meet.".into());
        for m in &self.openings {
            let o = &m.opening;
            line(String::new());
            line("[[opening]]".into());
            line(format!("name = {}", quoted(&o.name)));
            line(format!("role = {}", quoted(o.role.name())));
            if !o.space.is_empty() {
                line(format!("space = {}", quoted(&o.space)));
            }
            line(format!("extend_mm = {}", number(o.extend * 1e3)));
            line(format!("edges = {}", numbers(&o.edges)));
            if let Some(out) = o.out {
                line(format!("out = {}", triple(out)));
            }
            if let Some(c) = o.centre {
                line(format!("centre_mm = {}", triple(rounded(c * 1e3))));
            }
            if let Some(d) = m.diameter {
                line(format!("diameter_mm = {}", number(round6(d * 1e3))));
            }
            if !m.note.is_empty() {
                line(format!("note = {}", quoted(&m.note)));
            }
        }
        if !self.gaps.is_empty() {
            line(String::new());
            line(
                "# Where two parts run along each other and do not touch. state: ask (nobody"
                    .into(),
            );
            line("# has said yet), close (filled), or keep (the fluid is in it).".into());
        }
        for g in &self.gaps {
            line(String::new());
            line("[[gap]]".into());
            line(format!("parts = {}", texts(&g.parts)));
            line(format!("state = {}", quoted(g.state.name())));
            if let Some([a, b]) = g.width {
                line(format!(
                    "width_mm = [{}, {}]",
                    number(round6(a * 1e3)),
                    number(round6(b * 1e3))
                ));
            }
            if let Some(c) = g.centre {
                line(format!("at_mm = {}", triple(rounded(c * 1e3))));
            }
            let [a, b] = &g.faces;
            line(format!("faces = [{}, {}]", numbers(a), numbers(b)));
        }
        if !self.solids.is_empty() {
            line(String::new());
            line("# The table of regions. First the solid parts. meshed: true builds the".into());
            line("# part with the fluid, as a region of its own, for the heat transfer in".into());
            line("# it; false leaves it out, and its faces are walls of the fluid.".into());
            line("# kind: solid, porous or fluid. mesher: polyhedral, or thin_prisms for a".into());
            line("# thin solid (polyhedral_layers for a part made a fluid).".into());
            line("# thickness_mm is measured and note says why the mesher was suggested;".into());
            line("# both are written by the program.".into());
        }
        for s in &self.solids {
            line(String::new());
            line("[[solid]]".into());
            line(format!("name = {}", quoted(&s.name)));
            line(format!("kind = {}", quoted(s.kind.name())));
            line(format!("material = {}", quoted(&s.material)));
            line(format!("meshed = {}", s.meshed));
            if let Some(m) = s.mesher {
                line(format!("mesher = {}", quoted(m.name())));
            }
            if let Some(t) = s.thickness {
                line(format!(
                    "thickness_mm = {}",
                    number((t * 1e6).round() / 1e3)
                ));
            }
            if !s.note.is_empty() {
                line(format!("note = {}", quoted(&s.note)));
            }
        }
        if !self.fluids.is_empty() {
            line(String::new());
            line("# The fluids, by the name of their space. mesher: polyhedral_layers.".into());
        }
        for f in &self.fluids {
            line(String::new());
            line("[[fluid]]".into());
            line(format!("name = {}", quoted(&f.name)));
            line(format!("material = {}", quoted(&f.material)));
            if let Some(m) = f.mesher {
                line(format!("mesher = {}", quoted(m.name())));
            }
            if !f.note.is_empty() {
                line(format!("note = {}", quoted(&f.note)));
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

/// The patch of the walls of the part `part` where every part has its own.
pub fn wall_name(part: &str) -> String {
    format!("{}_{WALL}", clean_name(part))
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

#[cfg(test)]
mod tests {
    use super::stem;

    /// Invariant: a space is named by the word its caps share and by
    /// nothing else: `water_inlet` and `water_outlet` give `water`, caps of
    /// two fluids or none give no name. A name taken from the first cap
    /// alone would call a space closed by `air_inlet` and `water_outlet`
    /// (a leak between the two fluids) `air`.
    #[test]
    fn a_space_is_named_by_the_word_its_caps_share() {
        assert_eq!(
            stem(&["water_inlet", "water_outlet"]).as_deref(),
            Some("water")
        );
        assert_eq!(stem(&["Air_In", "air_out"]).as_deref(), Some("air"));
        assert_eq!(stem(&["air_inlet", "water_outlet"]), None);
        assert_eq!(stem(&[]), None);
        assert_eq!(stem(&["_inlet"]), None);
    }

    /// Invariant: caps that count their kind after the role are caps of
    /// one fluid: a T-piece with `water_inlet`, `water_outlet_a` and
    /// `water_outlet_b` holds `water`. Breaks when the role must be the
    /// end of the name again (the fluid was `space_1` then), or when any
    /// tail is cut (`air_inlet_pipe` is a name of its own, and a word that
    /// only holds `_in`, as `main_intake`, is no role).
    #[test]
    fn caps_that_are_counted_after_their_role_share_their_word() {
        let tee = ["water_inlet", "water_outlet_a", "water_outlet_b"];
        assert_eq!(stem(&tee).as_deref(), Some("water"));
        assert_eq!(
            stem(&["oil_in_1", "oil_out_2", "oil_outlet3"]).as_deref(),
            Some("oil")
        );
        assert_eq!(stem(&["air_inlet_pipe", "air_outlet"]), None);
        assert_eq!(
            stem(&["main_intake_in", "main_intake_out"]).as_deref(),
            Some("main_intake")
        );
        assert_eq!(stem(&["main_intake", "main_outlet"]), None);
    }
}
