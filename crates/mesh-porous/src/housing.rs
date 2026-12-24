//! A porous structure in a housing (PS-28 to PS-34): the housing's
//! surface with its ports, the part of its inside a zone fills, how the
//! structure meets the housing's wall, and which passage each port feeds.
//!
//! Everything is one solid field, below zero in the metal: the housing's
//! own metal joined with the structure cut to the housing's inside. No
//! triangle is cut against another, so any closed housing works and the
//! joint has no seam.
//!
//! - The wall and the structure's walls are joined by a round union: with
//!   two distances `a` and `b` and a radius `r`,
//!   `max(r, min(a, b)) - |max(r - a, 0), max(r - b, 0)|` is the exact
//!   fillet of radius `r` between walls that meet at a right angle (the
//!   blends of implicit solids: Ricci 1973; Hart, "Sphere tracing", 1996).
//! - A ramp thickens the structure's walls over a band before the wall.
//! - A skin is a closed inner layer on the wall; honeycomb channels the
//!   wall cuts to a sliver can be filled.
//! - A port cuts the structure flat, leaves free space if asked, and can
//!   seal one of the two passages with a layer of a set thickness.
//!
//! The housing's inside, when only its solid is given, is what remains
//! once its ports are closed: a flood from the outside that may not pass
//! a port marks the outside, and the rest is the inside.

use std::path::{Component, Path, PathBuf};

use serde::{Deserialize, Serialize};

use crate::body::{Body, Point, Tree, along, cross, dot, length, sub, unit};
use crate::file::{
    FrameSpec, Generator, Issue, PorousFile, Structure, Units, Zone, check, issue, positive,
};
use crate::grade::CylindricalSpec;
use crate::lattice::Lattice;
use crate::tpms::Form;

/// The most ports of a housing (the preview's uniform holds them all).
pub const MAX_PORTS: usize = 8;
/// The most volumes a zone keeps free.
pub const MAX_KEEP_OUT: usize = 8;

/// The housing as written.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HousingSpec {
    /// An STL or STEP file, relative to this file.
    pub file: String,
    /// The STL's unit (`mm` unless given). A STEP file carries its own.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub units: Option<String>,
    pub kind: Kind,
    /// `flow` only: the thickness of a wall put round the flow space.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall: Option<f64>,
    #[serde(default, rename = "port", skip_serializing_if = "Vec::is_empty")]
    pub ports: Vec<PortSpec>,
}

/// What the housing's file is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    /// The housing itself, a solid with openings.
    Solid,
    /// The space inside it, where the fluid is.
    Flow,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Self::Solid => "solid",
            Self::Flow => "flow",
        }
    }
}

/// A port as written.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PortSpec {
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub role: Option<Role>,
    /// The middle of the opening.
    pub at: Point,
    /// Out of the housing.
    pub out: Point,
    /// From the middle to the farthest point of its rim.
    pub radius: f64,
    /// The passage it feeds.
    #[serde(default, skip_serializing_if = "Passage::is_both")]
    pub passage: Passage,
    /// Free space between the port and the structure.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub clear: Option<f64>,
    /// How wide that free space is.
    #[serde(default, skip_serializing_if = "Across::is_housing")]
    pub across: Across,
    /// The thickness of the layer that closes the other passage.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seal: Option<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Role {
    Inlet,
    Outlet,
}

/// Which of a structure's two passage systems: the two sides of a TPMS
/// sheet, or the two sets of honeycomb channels.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Passage {
    #[default]
    Both,
    A,
    B,
}

impl Passage {
    fn is_both(&self) -> bool {
        *self == Self::Both
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Both => "both",
            Self::A => "a",
            Self::B => "b",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Across {
    /// The whole width of the housing.
    #[default]
    Housing,
    /// As wide as the port.
    Port,
}

impl Across {
    fn is_housing(&self) -> bool {
        *self == Self::Housing
    }
}

/// The join as written.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct JoinSpec {
    /// Radius of the fillet where the walls meet.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fillet: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ramp: Option<RampSpec>,
    /// Thickness of a closed layer on the housing's wall.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub skin: Option<f64>,
    /// Honeycombs: channels of which less than this share stays open at
    /// the wall are filled.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fill_below: Option<f64>,
}

/// Walls that grow thicker towards the housing.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RampSpec {
    /// Over this distance from the housing's wall.
    pub band: f64,
    /// Sheets and honeycombs: the wall's thickness at the housing.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub to: Option<f64>,
    /// Networks: by how much the struts grow at the housing.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub add: Option<f64>,
}

/// A box or a cylinder as written.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum VolumeSpec {
    Box { min: Point, max: Point },
    Cylinder { from: Point, to: Point, radius: f64 },
}

/// A checked port.
#[derive(Clone, Debug, PartialEq)]
pub struct Port {
    pub name: String,
    pub role: Option<Role>,
    pub at: Point,
    /// Of length 1.
    pub out: Point,
    pub radius: f64,
    pub passage: Passage,
    pub clear: f64,
    pub across: Across,
    pub seal: f64,
}

impl Port {
    /// How far `p` lies outside the port's plane.
    fn beyond(&self, p: Point) -> f64 {
        dot(sub(p, self.at), self.out)
    }

    /// The distance of `p` from the port's axis.
    fn aside(&self, p: Point) -> f64 {
        length(cross(sub(p, self.at), self.out))
    }
}

/// A checked housing.
#[derive(Clone, Debug, PartialEq)]
pub struct Housing {
    pub file: String,
    /// Millimetres in one unit of an STL; `None` for a STEP file, which
    /// is read in metres.
    pub stl_mm: Option<f64>,
    pub kind: Kind,
    /// Thickness of the wall round a flow space; 0 without one.
    pub wall: f64,
    pub ports: Vec<Port>,
}

impl Housing {
    /// The factor from the coordinates read from the housing's file (a
    /// STEP file's in metres) to the structure file's units.
    pub fn scale(&self, units: Units) -> f64 {
        self.stl_mm.unwrap_or(1000.0) / units.mm()
    }
}

/// A checked join; zeros where nothing was asked.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Join {
    pub fillet: f64,
    pub ramp_band: f64,
    /// By how much a wall is thicker at the housing.
    pub ramp_extra: f64,
    pub skin: f64,
    pub fill_below: f64,
}

/// A checked box or cylinder.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Volume {
    Box { min: Point, max: Point },
    Cylinder { from: Point, to: Point, radius: f64 },
}

impl Volume {
    /// Its signed distance, below zero inside (a lower bound outside).
    pub fn signed(&self, p: Point) -> f64 {
        match *self {
            Self::Box { min, max } => (0..3)
                .map(|k| (min[k] - p[k]).max(p[k] - max[k]))
                .fold(f64::NEG_INFINITY, f64::max),
            Self::Cylinder { from, to, radius } => {
                let d = sub(to, from);
                let l = length(d);
                let axis = d.map(|x| x / l);
                let r = sub(p, from);
                let t = dot(r, axis);
                (-t).max(t - l).max(length(cross(r, axis)) - radius)
            }
        }
    }
}

/// Whether a housing's file name is a STEP file's.
pub fn is_step(file: &str) -> bool {
    let f = file.to_ascii_lowercase();
    f.ends_with(".step") || f.ends_with(".stp")
}

fn finite(p: &Point) -> bool {
    p.iter().all(|x| x.is_finite())
}

pub(crate) fn check_housing(h: &HousingSpec, issues: &mut Vec<Issue>) -> Option<Housing> {
    let before = issues.len();
    if h.file.trim().is_empty() {
        issues.push(issue("housing.file", "is empty"));
    }
    let step = is_step(&h.file);
    let stl_mm = match (step, h.units.as_deref()) {
        (true, None) => None,
        (true, Some(_)) => {
            issues.push(issue(
                "housing.units",
                "a STEP file carries its own units; leave this out",
            ));
            None
        }
        (false, None | Some("mm")) => Some(1.0),
        (false, Some("cm")) => Some(10.0),
        (false, Some("m")) => Some(1000.0),
        (false, Some("in")) => Some(25.4),
        (false, Some(other)) => {
            issues.push(issue(
                "housing.units",
                format!("is \"{other}\", use \"mm\", \"cm\", \"m\" or \"in\""),
            ));
            None
        }
    };
    if h.kind == Kind::Solid && h.wall.is_some() {
        issues.push(issue(
            "housing.wall",
            "only with kind = \"flow\": a solid housing has its own wall",
        ));
    }
    if h.wall.is_some_and(|w| !(w.is_finite() && w >= 0.0)) {
        issues.push(issue("housing.wall", "must be zero or positive"));
    }
    if h.ports.len() > MAX_PORTS {
        issues.push(issue(
            "housing.port",
            format!("more than {MAX_PORTS} ports"),
        ));
    }
    let mut ports = Vec::new();
    for (i, p) in h.ports.iter().enumerate() {
        let at = format!("housing.port[{i}]");
        if p.name.trim().is_empty() {
            issues.push(issue(format!("{at}.name"), "is empty"));
        } else if h.ports[..i].iter().any(|o| o.name == p.name) {
            issues.push(issue(
                format!("{at}.name"),
                format!("\"{}\" is used twice", p.name),
            ));
        }
        if !finite(&p.at) {
            issues.push(issue(format!("{at}.at"), "must be finite numbers"));
        }
        let out = finite(&p.out).then(|| unit(p.out)).flatten();
        if out.is_none() {
            issues.push(issue(
                format!("{at}.out"),
                "needs a direction with a length",
            ));
        }
        if !positive(p.radius) {
            issues.push(issue(format!("{at}.radius"), "must be positive"));
        }
        if p.clear.is_some_and(|c| !(c.is_finite() && c >= 0.0)) {
            issues.push(issue(format!("{at}.clear"), "must be zero or positive"));
        }
        if p.passage != Passage::Both && !p.seal.is_some_and(positive) {
            issues.push(issue(
                format!("{at}.seal"),
                format!(
                    "passage = \"{}\" needs a positive seal, the thickness of the layer that closes the other passage",
                    p.passage.name()
                ),
            ));
        }
        if p.passage == Passage::Both && p.seal.is_some() {
            issues.push(issue(
                format!("{at}.seal"),
                "only with passage = \"a\" or \"b\"",
            ));
        }
        ports.push(Port {
            name: p.name.clone(),
            role: p.role,
            at: p.at,
            out: out.unwrap_or([0.0, 0.0, 1.0]),
            radius: p.radius,
            passage: p.passage,
            clear: p.clear.unwrap_or(0.0),
            across: p.across,
            seal: p.seal.unwrap_or(0.0),
        });
    }
    (issues.len() == before).then(|| Housing {
        file: h.file.clone(),
        stl_mm,
        kind: h.kind,
        wall: h.wall.unwrap_or(0.0),
        ports,
    })
}

pub(crate) fn check_generator(
    g: &Generator,
    housing: &Option<HousingSpec>,
    at: &str,
    issues: &mut Vec<Issue>,
) {
    let Generator::Tpms(t) = g else {
        return;
    };
    if t.form == Form::Surface {
        issues.push(issue(
            format!("{at}.generator.form"),
            "a surface has no thickness to join to a housing; use \"sheet\" or \"network\"",
        ));
    }
    let sealed = housing
        .iter()
        .flat_map(|h| &h.ports)
        .any(|p| p.passage != Passage::Both);
    if sealed && matches!(t.form, Form::Network { .. }) {
        issues.push(issue(
            format!("{at}.generator.form"),
            "a network has one passage only, so no port can feed passage a or b; use \"sheet\"",
        ));
    }
}

pub(crate) fn check_join(
    j: Option<&JoinSpec>,
    g: &Generator,
    at: &str,
    issues: &mut Vec<Issue>,
) -> Join {
    let mut join = Join::default();
    let Some(j) = j else {
        return join;
    };
    let mut length_of = |v: Option<f64>, name: &str| {
        let v = v.unwrap_or(0.0);
        if !(v.is_finite() && v >= 0.0) {
            issues.push(issue(
                format!("{at}.join.{name}"),
                "must be zero or positive",
            ));
        }
        v
    };
    join.fillet = length_of(j.fillet, "fillet");
    join.skin = length_of(j.skin, "skin");
    let wall = match g {
        Generator::Tpms(t) => match t.form {
            Form::Sheet { wall } => Some(wall),
            _ => None,
        },
        Generator::Honeycomb(h) => Some(h.wall),
    };
    if let Some(r) = &j.ramp {
        if !positive(r.band) {
            issues.push(issue(format!("{at}.join.ramp.band"), "must be positive"));
        }
        join.ramp_band = r.band;
        match (wall, r.to, r.add) {
            (Some(w), Some(to), None) if to.is_finite() && to >= w => join.ramp_extra = to - w,
            (Some(w), Some(_), None) => issues.push(issue(
                format!("{at}.join.ramp.to"),
                format!("must not be thinner than the wall ({w})"),
            )),
            (Some(_), _, _) => issues.push(issue(
                format!("{at}.join.ramp"),
                "needs to, the wall's thickness at the housing (add is for networks)",
            )),
            (None, None, Some(add)) if add.is_finite() && add >= 0.0 => join.ramp_extra = add,
            (None, _, _) => issues.push(issue(
                format!("{at}.join.ramp"),
                "a network needs add, zero or positive: by how much its struts grow (to is for walls)",
            )),
        }
    }
    if let Some(f) = j.fill_below {
        if !matches!(g, Generator::Honeycomb(_)) {
            issues.push(issue(
                format!("{at}.join.fill_below"),
                "only for honeycombs",
            ));
        }
        if !(0.0..=1.0).contains(&f) {
            issues.push(issue(
                format!("{at}.join.fill_below"),
                "is a share, from 0 to 1",
            ));
        }
        join.fill_below = f;
    }
    join
}

pub(crate) fn check_volume(v: &VolumeSpec, at: &str, issues: &mut Vec<Issue>) -> Option<Volume> {
    match v {
        VolumeSpec::Box { min, max } => {
            let ok = finite(min) && finite(max) && (0..3).all(|k| min[k] < max[k]);
            if !ok {
                issues.push(issue(at, "a box needs min below max on every axis"));
            }
            ok.then_some(Volume::Box {
                min: *min,
                max: *max,
            })
        }
        VolumeSpec::Cylinder { from, to, radius } => {
            let ok =
                finite(from) && finite(to) && unit(sub(*to, *from)).is_some() && positive(*radius);
            if !ok {
                issues.push(issue(
                    at,
                    "a cylinder needs two different points and a positive radius",
                ));
            }
            ok.then_some(Volume::Cylinder {
                from: *from,
                to: *to,
                radius: *radius,
            })
        }
    }
}

/// What a housing's surface looks like to be: the solid when one can look
/// out through holes in its flat faces from free space, else the flow
/// space. With it, its openings.
pub fn propose(body: &Body) -> (Kind, Vec<crate::body::Opening>) {
    let holes = body.openings_of_solid();
    let deep = 1e-3 * body.diagonal();
    if holes
        .iter()
        .any(|o| o.likely && !body.inside(along(o.at, o.out, -deep)))
    {
        (Kind::Solid, holes)
    } else {
        (Kind::Flow, body.openings_of_flow())
    }
}

/// The ports for the likely openings, named `inlet` and `outlet` (or
/// `port_1` on when there are more than two).
pub fn ports_for(openings: &[crate::body::Opening]) -> Vec<PortSpec> {
    let likely: Vec<_> = openings
        .iter()
        .filter(|o| o.likely)
        .take(MAX_PORTS)
        .collect();
    likely
        .iter()
        .enumerate()
        .map(|(i, o)| {
            let (name, role) = match (likely.len(), i) {
                (2, 0) => ("inlet".to_string(), Some(Role::Inlet)),
                (2, _) => ("outlet".to_string(), Some(Role::Outlet)),
                _ => (format!("port_{}", i + 1), None),
            };
            // Six digits of the radius, so the file stays readable.
            let digits = 10f64.powf(5.0 - o.radius.log10().floor());
            let r = |x: f64| (x * digits).round() / digits + 0.0;
            PortSpec {
                name,
                role,
                at: o.at.map(r),
                out: o.out.map(|x| (x * 1e9).round() / 1e9 + 0.0),
                radius: r(o.radius),
                passage: Passage::Both,
                clear: None,
                across: Across::Housing,
                seal: None,
            }
        })
        .collect()
}

/// The join a zone gets when nothing else is said (card 10): a fillet and
/// a ramp for lattices, a skin for honeycombs.
pub fn default_join(g: &Generator) -> JoinSpec {
    let r = |x: f64| (x * 1000.0).round() / 1000.0;
    match g {
        Generator::Honeycomb(h) => JoinSpec {
            skin: Some(r(3.0 * h.wall).max(1e-6)),
            fill_below: Some(0.3),
            ..JoinSpec::default()
        },
        Generator::Tpms(t) => {
            let cell = t.cell[0].min(t.cell[1]).min(t.cell[2]);
            let ramp = |to, add| {
                Some(RampSpec {
                    band: r(0.5 * cell),
                    to,
                    add,
                })
            };
            JoinSpec {
                fillet: Some(r(0.1 * cell)),
                ramp: match t.form {
                    Form::Sheet { wall } => ramp(Some(r(2.0 * wall).max(wall)), None),
                    _ => ramp(None, Some(r(0.08 * cell))),
                },
                ..JoinSpec::default()
            }
        }
    }
}

/// What [`house`] is told; what is left out is found from the surface.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct HouseOptions {
    /// The unit of an STL (`mm`, `cm`, `m`, `in`).
    pub units: Option<String>,
    pub kind: Option<Kind>,
    /// The wall put round a flow space.
    pub wall: Option<f64>,
}

/// A file with a housing set, and what was read from its surface.
#[derive(Debug)]
pub struct Placed {
    pub file: PorousFile,
    pub body: Body,
    pub openings: Vec<crate::body::Opening>,
}

/// `target` as seen from the directory of `file`, with `/` between names
/// on every system (how a file names its housing); `target` itself when the two share no root.
pub fn seen_from(file: &Path, target: &Path) -> String {
    let plain = |p: &Path| -> PathBuf {
        let mut out = PathBuf::new();
        for c in p.components() {
            match c {
                Component::CurDir => {}
                Component::ParentDir if out.file_name().is_some() => {
                    out.pop();
                }
                c => out.push(c),
            }
        }
        out
    };
    let (file, target) = (plain(file), plain(target));
    let from: Vec<Component> = file
        .parent()
        .map(|p| p.components().collect())
        .unwrap_or_default();
    let to: Vec<Component> = target.components().collect();
    let same = from.iter().zip(&to).take_while(|(a, b)| a == b).count();
    if same == 0 && target.is_absolute() {
        return target.to_string_lossy().into_owned();
    }
    let up = from.len() - same;
    std::iter::repeat_n("..".to_string(), up)
        .chain(
            to[same..]
                .iter()
                .map(|c| c.as_os_str().to_string_lossy().into_owned()),
        )
        .collect::<Vec<_>>()
        .join("/")
}

/// Where a structure starts in a housing: in the middle of the first
/// port, a honeycomb's channels and the axis of cells round one along the
/// way in.
pub fn frame_for(
    g: &Generator,
    ports: &[PortSpec],
    cylindrical: Option<CylindricalSpec>,
) -> Option<FrameSpec> {
    let q = ports.first()?;
    let along = matches!(g, Generator::Honeycomb(_)) || cylindrical.is_some();
    Some(FrameSpec {
        origin: Some(q.at),
        rotate: None,
        align_z: along.then(|| q.out.map(|x| 0.0 - x)),
        cylindrical,
    })
}

/// Put the structure of `file` into the housing `name` with the surface
/// `soup` (as read from its file). Its kind and ports are found
/// ([`propose`], [`ports_for`]); every zone gets the usual join unless it
/// has one, and starts at the first port unless it was placed by hand.
pub fn house(
    file: &PorousFile,
    name: &str,
    soup: &[[Point; 3]],
    options: &HouseOptions,
) -> Result<Placed, Vec<Issue>> {
    let mut out = file.clone();
    let mut spec = HousingSpec {
        file: name.to_string(),
        units: options.units.clone(),
        kind: options.kind.unwrap_or(Kind::Flow),
        wall: None,
        ports: Vec::new(),
    };
    out.housing = Some(spec.clone());
    out.format_version = out.version().to_string();
    let checked = check(&out)?;
    let scale = checked
        .housing
        .as_ref()
        .map_or(1.0, |h| h.scale(checked.units));
    let refuse = |m: String| vec![issue("housing.file", m)];
    let body = Body::new(soup, scale).map_err(refuse)?;
    let (kind, openings) = match options.kind {
        None => propose(&body),
        Some(Kind::Solid) => (Kind::Solid, body.openings_of_solid()),
        Some(Kind::Flow) => (Kind::Flow, body.openings_of_flow()),
    };
    spec.kind = kind;
    spec.wall = options.wall;
    spec.ports = ports_for(&openings);
    if kind == Kind::Solid && spec.ports.is_empty() {
        return Err(refuse(
            "no opening was found: a solid housing needs openings in flat faces, or give kind = \"flow\" if the file is the space inside"
                .into(),
        ));
    }
    let old = file.housing.as_ref().map(|h| h.ports.as_slice());
    for (z, checked) in out.zones.iter_mut().zip(&checked.zones) {
        let g = &checked.generator;
        if z.join.is_none() {
            z.join = Some(default_join(g));
        }
        // A place given by the housing before goes with it.
        let round = z.frame.as_ref().and_then(|f| f.cylindrical);
        let unplaced = FrameSpec {
            cylindrical: round,
            ..FrameSpec::default()
        };
        if z.frame.as_ref().is_none_or(|f| *f == unplaced)
            || old.is_some_and(|p| z.frame == frame_for(g, p, round))
        {
            z.frame = frame_for(g, &spec.ports, round).or(z.frame.take());
        }
    }
    out.housing = Some(spec);
    check(&out)?;
    Ok(Placed {
        file: out,
        body,
        openings,
    })
}

/// Grid values of a housing, one per node: what the preview samples and
/// what a solid housing's inside is known from.
#[derive(Clone, Debug, PartialEq)]
pub struct Baked {
    pub lo: Point,
    /// The spacing of the nodes, the same along every axis.
    pub step: f64,
    /// Nodes along each axis.
    pub nodes: [usize; 3],
    /// Per node, x fastest: `[wall, room, shell, front]` (see [`Sample`]).
    pub values: Vec<[f32; 4]>,
}

/// What is known of the housing at a point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sample {
    /// The distance to the housing's wall, below zero in the metal (for a
    /// flow space: outside it).
    pub wall: f64,
    /// Below zero where the structure may be: the inside, reaching into
    /// the metal.
    pub room: f64,
    /// Flow spaces: the distance to its walls (its surface without the
    /// ports) from either side.
    pub shell: f64,
    /// Flow spaces: above zero in front of a port, where the wall put
    /// round the space ends flat.
    pub front: f64,
}

/// The front of a housing without a wall of its own.
const NO_FRONT: f64 = -1.0e9;

/// Grid steps from the housing's surface beyond which its grid is exact
/// enough: no surface of the solid lies there but the structure's own.
const AWAY: f64 = 4.0;

/// Nodes of the grid, about.
const BAKE_NODES: f64 = 1.0e6;

/// Why a housing cannot be used.
#[derive(Clone, Debug, PartialEq)]
pub struct HousingError(pub String);

impl std::fmt::Display for HousingError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

/// A housing with its surface read and its inside found.
#[derive(Clone, Debug)]
pub struct Shell {
    pub housing: Housing,
    pub body: Body,
    pub baked: Baked,
    /// The flow space's walls, without the triangles of its ports.
    walls: Tree,
}

const OUTSIDE: u8 = 1;
const INSIDE: u8 = 2;

impl Shell {
    /// Read the housing from its surface (in the structure file's units).
    /// `nodes` sets the grid's size; `None` takes about a million.
    pub fn new(housing: Housing, body: Body, nodes: Option<f64>) -> Result<Self, HousingError> {
        if housing.kind == Kind::Solid && housing.ports.is_empty() {
            return Err(HousingError(
                "the housing is a solid, so its openings must be given as ports: without them its inside is not known"
                    .into(),
            ));
        }
        let nodes = nodes.unwrap_or(BAKE_NODES);
        let (lo, hi) = body.bounds();
        // Room for the wall round a flow space and two free cells.
        let grown = |h: f64| {
            let pad = housing.wall + 3.0 * h;
            [0, 1, 2].map(|k| hi[k] - lo[k] + 2.0 * pad)
        };
        let count = |h: f64| {
            grown(h)
                .iter()
                .map(|s| (s / h).ceil() + 1.0)
                .product::<f64>()
        };
        let mut h = body.diagonal() / 8.0;
        while count(h) < nodes {
            h *= 0.95;
        }
        // Not a round number, so flat faces miss the nodes.
        let pad = housing.wall + 2.71 * h;
        let mut baked = Baked {
            lo: lo.map(|x| x - pad),
            step: h,
            nodes: grown(h).map(|s| (s / h).ceil() as usize + 1),
            values: Vec::new(),
        };
        let walls = match housing.kind {
            Kind::Solid => Tree::new(Vec::new()),
            Kind::Flow => flow_walls(&housing, &body)?,
        };
        let distance = baked.distances(&body.tree, f64::INFINITY);
        let inside = baked.sides(&body, &distance);
        let mut values = vec![[0.0f32; 4]; distance.len()];
        match housing.kind {
            Kind::Flow => {
                let shell = baked.distances(&walls, f64::INFINITY);
                for (n, v) in values.iter_mut().enumerate() {
                    let p = baked.point(n);
                    let s = flow_sample(&housing, p, distance[n], inside[n], shell[n]);
                    *v = [s.wall as f32, s.room as f32, s.shell as f32, s.front as f32];
                }
            }
            Kind::Solid => {
                let wall: Vec<f64> = distance
                    .iter()
                    .zip(&inside)
                    .map(|(d, i)| if *i { -d } else { *d })
                    .collect();
                let room = solid_room(&housing, &body, &baked, &wall)?;
                for (n, v) in values.iter_mut().enumerate() {
                    *v = [
                        wall[n] as f32,
                        room[n] as f32,
                        wall[n] as f32,
                        NO_FRONT as f32,
                    ];
                }
            }
        }
        baked.values = values;
        Ok(Self {
            housing,
            body,
            baked,
            walls,
        })
    }

    /// Take over a changed housing of the same surface where its inside
    /// stays the same: only the file's name and what a port is called,
    /// feeds, keeps free and seals may differ. For
    /// anything else `false`, and the shell stays as it was.
    pub fn rehouse(&mut self, housing: Housing) -> bool {
        let place = |h: &Housing| Housing {
            file: String::new(),
            ports: h
                .ports
                .iter()
                .map(|q| Port {
                    name: String::new(),
                    role: None,
                    passage: Passage::Both,
                    clear: 0.0,
                    across: Across::Housing,
                    seal: 0.0,
                    ..q.clone()
                })
                .collect(),
            ..h.clone()
        };
        let same = place(&housing) == place(&self.housing);
        if same {
            self.housing = housing;
        }
        same
    }

    /// The housing at a point, from its exact surface; well away from it
    /// from the grid, whose values are the distances at its nodes.
    pub fn sample(&self, p: Point) -> Sample {
        let grid = self.baked.sample(p);
        let away = match self.housing.kind {
            Kind::Solid => grid.wall.abs(),
            Kind::Flow => grid
                .shell
                .min((grid.room + 0.5 * self.housing.wall).abs())
                .min(-grid.front),
        };
        if away > AWAY * self.baked.step {
            return grid;
        }
        let d = self.body.distance(p);
        // The side is needed near the surface only by the exact winding;
        // far from it the grid knows it.
        let sure = d > 2.0 * self.baked.step;
        match self.housing.kind {
            Kind::Solid => {
                let metal = if sure {
                    grid.wall < 0.0
                } else {
                    self.body.inside(p)
                };
                let wall = if metal { -d } else { d };
                Sample {
                    wall,
                    room: grid.room,
                    shell: wall,
                    front: NO_FRONT,
                }
            }
            Kind::Flow => {
                let inside = if sure {
                    grid.room < -0.5 * self.housing.wall
                } else {
                    self.body.inside(p)
                };
                let shell = self.walls.distance(p, f64::INFINITY);
                flow_sample(&self.housing, p, d, inside, shell)
            }
        }
    }
}

/// The walls of a flow space: its triangles except those lying in a port.
fn flow_walls(housing: &Housing, body: &Body) -> Result<Tree, HousingError> {
    let tol = 1e-4 * body.diagonal();
    let mut of_port = vec![0usize; housing.ports.len()];
    let mut walls = Vec::with_capacity(body.triangle_count());
    for t in 0..body.triangle_count() {
        let c = body.corners(t);
        let port = housing.ports.iter().position(|q| {
            c.iter()
                .all(|p| q.beyond(*p).abs() < tol && q.aside(*p) < q.radius * 1.001 + tol)
        });
        match port {
            Some(k) => of_port[k] += 1,
            None => walls.push(c),
        }
    }
    if let Some(k) = of_port.iter().position(|&n| n == 0) {
        return Err(HousingError(format!(
            "port \"{}\" does not lie on a flat face of the housing's flow space",
            housing.ports[k].name
        )));
    }
    if walls.is_empty() {
        return Err(HousingError("the ports leave no wall".into()));
    }
    Ok(Tree::new(walls))
}

/// The sample of a flow space from the distance to its surface, the side
/// and the distance to its walls.
fn flow_sample(housing: &Housing, p: Point, d: f64, inside: bool, shell: f64) -> Sample {
    // Outside the port's plane a point belongs to the wall where that lies
    // straight below it, and to the port where the nearest wall is the
    // port's rim: `rim` is the way to it along the plane.
    let front = housing.ports.iter().fold(NO_FRONT, |front, q| {
        let beyond = q.beyond(p);
        let rim = (shell * shell - beyond * beyond).max(0.0).sqrt() - 1e-4 * q.radius;
        let reach = q.radius * 1.02 + 2.0 * housing.wall - q.aside(p);
        front.max(beyond.min(rim).min(reach))
    });
    Sample {
        wall: if inside || front > 0.0 { shell } else { -shell },
        room: if inside { -d } else { d } - 0.5 * housing.wall,
        shell,
        front,
    }
}

/// The room of a solid housing at every node: half the difference of the
/// distances to the surface seen from its inside and from outside, so it
/// changes sign in the middle of the metal; above zero outside.
fn solid_room(
    housing: &Housing,
    body: &Body,
    grid: &Baked,
    wall: &[f64],
) -> Result<Vec<f64>, HousingError> {
    let side = flood(housing, body, grid, wall)?;
    let (mut within, mut without) = (Vec::new(), Vec::new());
    for t in 0..body.triangle_count() {
        let c = body.corners(t);
        let m = [0, 1, 2].map(|k| (c[0][k] + c[1][k] + c[2][k]) / 3.0);
        let n = unit(cross(sub(c[1], c[0]), sub(c[2], c[0]))).unwrap_or([0.0; 3]);
        // The nodes one sees from just off the triangle say which side it
        // faces.
        let faces = [0.01, 0.5, 1.0, 1.7]
            .iter()
            .map(|f| grid.vote(along(m, n, f * grid.step), body, &side))
            .find(|v| *v != 0)
            .unwrap_or(-1);
        if faces > 0 {
            within.push(c);
        } else {
            without.push(c);
        }
    }
    if within.is_empty() {
        return Err(HousingError(
            "no wall of the housing faces its inside; check the ports".into(),
        ));
    }
    let (within, without) = (Tree::new(within), Tree::new(without));
    let far = grid.step * grid.nodes.iter().max().copied().unwrap_or(1) as f64;
    let (a, b) = (grid.distances(&within, far), grid.distances(&without, far));
    Ok((0..wall.len())
        .map(|n| {
            let r = 0.5 * (a[n] - b[n]);
            // With the distance to the wall as its size on free nodes, the
            // sign changes within the metal also where that is thinner
            // than the grid.
            match side[n] {
                INSIDE => r.min(-wall[n]),
                _ if wall[n] >= 0.0 => r.max(wall[n]),
                _ => r,
            }
        })
        .collect())
}

/// Mark every free node as outside or inside. The outside is what a walk
/// from the grid's rim reaches without passing a port.
fn flood(
    housing: &Housing,
    body: &Body,
    grid: &Baked,
    wall: &[f64],
) -> Result<Vec<u8>, HousingError> {
    let [nx, ny, nz] = grid.nodes;
    let mut side = vec![0u8; wall.len()];
    let passes_port = |a: Point, b: Point| {
        housing.ports.iter().any(|q| {
            let (da, db) = (q.beyond(a), q.beyond(b));
            (da > 0.0) != (db > 0.0) && {
                let t = da / (da - db);
                let m = [0, 1, 2].map(|k| a[k] + t * (b[k] - a[k]));
                q.aside(m) < q.radius + grid.step
            }
        })
    };
    let walk = |starts: Vec<usize>, mark: u8, side: &mut Vec<u8>| {
        let mut stack = starts;
        while let Some(n) = stack.pop() {
            let ijk = [n % nx, (n / nx) % ny, n / (nx * ny)];
            let p = grid.point(n);
            for (axis, stride) in [(0, 1), (1, nx), (2, nx * ny)] {
                for up in [false, true] {
                    if if up {
                        ijk[axis] + 1 >= grid.nodes[axis]
                    } else {
                        ijk[axis] == 0
                    } {
                        continue;
                    }
                    let m = if up { n + stride } else { n - stride };
                    if side[m] != 0 || wall[m] <= 0.0 {
                        continue;
                    }
                    let q = grid.point(m);
                    // Metal thinner than the grid lies between two free
                    // nodes.
                    let clear = wall[n] + wall[m] > grid.step || !body.tree.hit(p, sub(q, p), 1.0);
                    if clear && !passes_port(p, q) {
                        side[m] = mark;
                        stack.push(m);
                    }
                }
            }
        }
    };
    let rim: Vec<usize> = (0..wall.len())
        .filter(|n| {
            let (i, j, k) = (n % nx, (n / nx) % ny, n / (nx * ny));
            i == 0 || j == 0 || k == 0 || i + 1 == nx || j + 1 == ny || k + 1 == nz
        })
        .collect();
    for &n in &rim {
        side[n] = OUTSIDE;
    }
    walk(rim, OUTSIDE, &mut side);
    for q in &housing.ports {
        // Just inside the port, a few depths in case its middle is narrow.
        let start = (1..=6)
            .map(|d| grid.near(along(q.at, q.out, -(d as f64) * grid.step)))
            .find(|&n| wall[n] > 0.0);
        let Some(n) = start else {
            return Err(HousingError(format!(
                "behind port \"{}\" there is metal, not free space: is `at` in the opening, does `out` point out of the housing, and is the file the solid (not the flow space)?",
                q.name
            )));
        };
        match side[n] {
            OUTSIDE => {
                return Err(HousingError(format!(
                    "from port \"{}\" one gets outside without passing a port: the housing has another opening that is not given as a port, or a port's radius is too small",
                    q.name
                )));
            }
            0 => {
                side[n] = INSIDE;
                walk(vec![n], INSIDE, &mut side);
            }
            _ => {}
        }
    }
    Ok(side)
}

impl Baked {
    pub fn point(&self, n: usize) -> Point {
        let [nx, ny, _] = self.nodes;
        let ijk = [n % nx, (n / nx) % ny, n / (nx * ny)];
        [0, 1, 2].map(|k| self.lo[k] + ijk[k] as f64 * self.step)
    }

    /// The node nearest `p`.
    fn near(&self, p: Point) -> usize {
        let [i, j, k] = [0, 1, 2].map(|a| {
            let x = ((p[a] - self.lo[a]) / self.step).round();
            x.clamp(0.0, (self.nodes[a] - 1) as f64) as usize
        });
        i + self.nodes[0] * (j + self.nodes[1] * k)
    }

    /// The distance to the triangles, at most `cap`, at every node, on all
    /// cores. From one node to the next it changes by a step at most.
    fn distances(&self, tree: &Tree, cap: f64) -> Vec<f64> {
        let mut values = vec![0.0; self.nodes.iter().product()];
        let nx = self.nodes[0];
        in_rows(&mut values, nx, |row, line| {
            let mut most = cap;
            for (i, v) in line.iter_mut().enumerate() {
                *v = tree.distance(self.point(row * nx + i), most);
                most = cap.min(*v + 1.001 * self.step);
            }
        });
        values
    }

    /// Whether each node lies inside the body. A node keeps the side of
    /// the one before when the surface is too far to lie between them.
    fn sides(&self, body: &Body, distance: &[f64]) -> Vec<bool> {
        let mut out = vec![false; distance.len()];
        let nx = self.nodes[0];
        let h = self.step;
        in_rows(&mut out, nx, |row, line| {
            for i in 0..line.len() {
                let n = row * nx + i;
                line[i] = if i > 0 && distance[n] + distance[n - 1] > 1.001 * h {
                    line[i - 1]
                } else {
                    body.inside(self.point(n))
                };
            }
        });
        out
    }

    /// The corner nodes of the cell `p` lies in, with their weights.
    fn cell(&self, p: Point) -> [(usize, f64); 8] {
        let mut base = [0usize; 3];
        let mut t = [0.0f64; 3];
        for a in 0..3 {
            let x = ((p[a] - self.lo[a]) / self.step).clamp(0.0, (self.nodes[a] - 1) as f64);
            base[a] = (x.floor() as usize).min(self.nodes[a] - 2);
            t[a] = x - base[a] as f64;
        }
        std::array::from_fn(|c| {
            let bit = [c & 1, c >> 1 & 1, c >> 2 & 1];
            let w = (0..3)
                .map(|a| if bit[a] == 1 { t[a] } else { 1.0 - t[a] })
                .product();
            let n = base[0]
                + bit[0]
                + self.nodes[0] * (base[1] + bit[1] + self.nodes[1] * (base[2] + bit[2]));
            (n, w)
        })
    }

    /// The values between the nodes.
    pub fn sample(&self, p: Point) -> Sample {
        let mut v = [0.0f64; 4];
        for (n, w) in self.cell(p) {
            for (k, x) in v.iter_mut().enumerate() {
                *x += w * f64::from(self.values[n][k]);
            }
        }
        Sample {
            wall: v[0],
            room: v[1],
            shell: v[2],
            front: v[3],
        }
    }

    /// Inside nodes round `p` in its sight minus outside nodes.
    fn vote(&self, p: Point, body: &Body, side: &[u8]) -> i32 {
        self.cell(p)
            .iter()
            .filter(|(n, _)| side[*n] != 0 && !body.tree.hit(p, sub(self.point(*n), p), 1.0))
            .map(|(n, _)| match side[*n] {
                INSIDE => 1,
                OUTSIDE => -1,
                _ => 0,
            })
            .sum()
    }
}

/// Call `f` with every index and its slot, on all cores.
pub(crate) fn in_parallel<T: Send, F: Fn(usize, &mut T) + Sync>(values: &mut [T], f: F) {
    in_rows(values, 4096, |row, line| {
        for (i, v) in line.iter_mut().enumerate() {
            f(row * 4096 + i, v);
        }
    });
}

/// Call `f` with every row of `width` slots, on all cores.
pub(crate) fn in_rows<T: Send, F: Fn(usize, &mut [T]) + Sync>(
    values: &mut [T],
    width: usize,
    f: F,
) {
    let threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    let rows = std::sync::Mutex::new(values.chunks_mut(width.max(1)).enumerate());
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| {
                loop {
                    let next = rows
                        .lock()
                        .unwrap_or_else(std::sync::PoisonError::into_inner)
                        .next();
                    let Some((row, line)) = next else {
                        break;
                    };
                    f(row, line);
                }
            });
        }
    });
}

/// A zone in its housing.
#[derive(Clone, Copy, Debug)]
pub struct Housed<'a> {
    pub zone: &'a Zone,
    pub lattice: &'a Lattice,
    pub shell: &'a Shell,
}

/// The exact round union of two distances (see the module's notes).
fn round_union(a: f64, b: f64, r: f64) -> f64 {
    let (u, v) = ((r - a).max(0.0), (r - b).max(0.0));
    r.max(a.min(b)) - (u * u + v * v).sqrt()
}

impl<'a> Housed<'a> {
    /// `lattice` is the zone's for this housing ([`Lattice::in_housing`]).
    pub fn new(structure: &'a Structure, lattice: &'a Lattice, shell: &'a Shell) -> Option<Self> {
        (structure.housing.as_ref() == Some(&shell.housing)).then_some(Self {
            zone: &lattice.zone,
            lattice,
            shell,
        })
    }

    /// The solid field at a point: the housing and the structure as one,
    /// below zero in the solid.
    pub fn solid(&self, p: Point) -> f64 {
        self.solid_from(p, &self.shell.sample(p))
    }

    /// The same from the housing's grid, as the preview draws it.
    pub fn solid_baked(&self, p: Point) -> f64 {
        self.solid_from(p, &self.shell.baked.sample(p))
    }

    /// The housing's own metal at a point.
    pub fn metal(&self, s: &Sample) -> f64 {
        let h = &self.shell.housing;
        match h.kind {
            Kind::Solid => s.wall,
            Kind::Flow if h.wall > 0.0 => (s.shell - h.wall).max(s.wall).max(s.front),
            Kind::Flow => f64::INFINITY,
        }
    }

    /// Where the structure may be, below zero: the housing's inside
    /// without the space its ports keep free, in the zone's own volume,
    /// without what is kept out.
    pub(crate) fn room(&self, p: Point, s: &Sample) -> f64 {
        let mut room = s.room.max(s.front);
        for q in &self.shell.housing.ports {
            let mut free = -(q.beyond(p) + q.clear);
            if q.across == Across::Port || q.clear == 0.0 {
                free = free.max(q.aside(p) - q.radius * 1.02);
            }
            room = room.max(-free);
        }
        if let Some(v) = &self.zone.fill {
            room = room.max(v.signed(p));
        }
        for v in &self.zone.keep_out {
            room = room.max(-v.signed(p));
        }
        room
    }

    /// Below zero in the housing's inside, up to its ports.
    pub fn flow(&self, p: Point, s: &Sample) -> f64 {
        let h = &self.shell.housing;
        let mut v = match h.kind {
            Kind::Solid => s.room.max(-s.wall),
            Kind::Flow => s.room + 0.5 * h.wall,
        };
        for q in &h.ports {
            v = v.max(-(-q.beyond(p)).max(q.aside(p) - q.radius * 1.02));
        }
        v
    }

    /// Which passage a point lies in: above zero in a, below in b.
    pub fn side(&self, p: Point) -> f64 {
        let q = self.zone.frame.to_local(p);
        self.lattice.walls(q, Some(&self.shell.baked)).side
    }

    pub(crate) fn solid_from(&self, p: Point, s: &Sample) -> f64 {
        let metal = self.metal(s);
        let room = self.room(p, s);
        if room >= 0.0 {
            return metal.min(room.max(1e-30));
        }
        let j = &self.zone.join;
        let wall = s.wall - j.skin;
        let q = self.zone.frame.to_local(p);
        let here = self.lattice.walls(q, Some(&self.shell.baked));
        let (mut walls, side) = (here.solid, here.side);
        if let (true, Some((centre, half, own))) = (j.fill_below > 0.0, here.channel) {
            let centre = self.zone.frame.to_world(centre);
            let open = self.shell.baked.sample(centre).wall - j.skin;
            if open < (2.0 * j.fill_below - 1.0) * half {
                walls = walls.min(-0.5 * own);
            }
        }
        if j.ramp_band > 0.0 {
            // The ramp ends at a thickness; a network's struts grow by it.
            let extra = match self.lattice.wall() {
                Some(_) => (j.ramp_extra - here.grown).max(0.0),
                None => j.ramp_extra,
            };
            let t = (wall / j.ramp_band).clamp(0.0, 1.0);
            walls -= 0.5 * extra * (1.0 - t * t * (3.0 - 2.0 * t));
        }
        let mut solid = if j.fillet > 0.0 {
            round_union(wall, walls, j.fillet)
        } else {
            wall.min(walls)
        };
        for q in &self.shell.housing.ports {
            let other = match q.passage {
                Passage::Both => continue,
                Passage::A => side,
                Passage::B => -side,
            };
            // A layer round the space the port keeps free.
            let mut free = -(q.beyond(p) + q.clear);
            if q.across == Across::Port {
                free = free.max(q.aside(p) - q.radius * 1.02);
            }
            let layer = (free - 0.5 * q.seal).abs() - 0.5 * q.seal;
            solid = solid.min(layer.max(other));
        }
        metal.min(solid.max(room))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: the housing's file is written as seen from the
    /// structure file, so the two can be moved together.
    #[test]
    fn housings_are_named_as_seen_from_the_structure() {
        let see = |a: &str, b: &str| seen_from(Path::new(a), Path::new(b));
        assert_eq!(see("/w/a.toml", "/w/can.stl"), "can.stl");
        assert_eq!(see("/w/x/a.toml", "/w/./cad/can.stl"), "../cad/can.stl");
        assert_eq!(see("a.toml", "cad/can.stl"), "cad/can.stl");
    }
}
