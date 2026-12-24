//! Grading (PS-07, PS-10, PS-23, PS-24, PS-27): walls and cells that
//! change across the part, and a blend from one TPMS type to another.
//!
//! Three quantities can be graded, each by the same means ([`Curves`]): a
//! profile along x, y, z and the distance r from the lattice z axis, and
//! a typed formula of x, y, z, r and named distances (to the housing, a
//! port, a datum). `combine` says whether they are factors on the
//! generator's own value or lengths added to it. Places are those of the
//! lattice frame, in file units.
//!
//! - `thickness`: the wall of a sheet or a honeycomb; for a network, by
//!   how much its struts grow.
//! - `cell`: the cell sizes. A profile changes the size along its own
//!   axis only, for which the phase is an integral; a formula changes any
//!   of them anywhere ([`crate::phase`]).
//! - `blend`: the weight of a second TPMS type, 0 to 1.
//!
//! Nothing is limited to what can be made: a wall that vanishes or fills
//! its cell is reported with its place ([`crate::lattice::GradeReport`]).

use serde::{Deserialize, Serialize};

use crate::body::{Point, along, cross, dot, length, sub, unit};
use crate::dual::Dual;
use crate::expr::Formula;
use crate::file::{FrameSpec, Generator, Issue, PorousFile, check_periodic, issue, positive};
use crate::frame::Frame;
use crate::housing::{Housing, MAX_PORTS};
use crate::tpms::{Form, Tpms, TpmsType};

/// The most points of a table.
pub const MAX_POINTS: usize = 16;
/// The most datums of a file.
pub const MAX_DATUMS: usize = 8;
/// The most distances a formula can name beside the housing's.
pub const MAX_DISTANCES: usize = MAX_PORTS + MAX_DATUMS;
/// The profiles' names in the file.
pub const AXES: [&str; 4] = ["x", "y", "z", "r"];

/// The number of the variable `d_housing`, after `x y z r`.
pub(crate) const D_HOUSING: usize = 4;

/// The grading as written.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GradeSpec {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness: Option<CurvesSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell: Option<CurvesSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blend: Option<BlendSpec>,
}

/// How the profiles and the formula act.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Combine {
    /// Factors on the generator's value.
    #[default]
    Product,
    /// Lengths added to it.
    Sum,
}

impl Combine {
    fn is_product(&self) -> bool {
        *self == Self::Product
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Product => "product",
            Self::Sum => "sum",
        }
    }
}

/// One graded quantity as written.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CurvesSpec {
    #[serde(default, skip_serializing_if = "Combine::is_product")]
    pub combine: Combine,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<FormulaSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub x: Option<ProfileSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y: Option<ProfileSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z: Option<ProfileSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub r: Option<ProfileSpec>,
}

impl CurvesSpec {
    /// The profiles along x, y, z and r.
    pub fn profiles(&self) -> [Option<&ProfileSpec>; 4] {
        [
            self.x.as_ref(),
            self.y.as_ref(),
            self.z.as_ref(),
            self.r.as_ref(),
        ]
    }

    /// The place of the profile along axis `i` (x, y, z, r).
    pub fn profile_mut(&mut self, i: usize) -> &mut Option<ProfileSpec> {
        match i {
            0 => &mut self.x,
            1 => &mut self.y,
            2 => &mut self.z,
            _ => &mut self.r,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.formula.is_none() && self.profiles().iter().all(Option::is_none)
    }
}

/// A formula for all, or for the cells one along each axis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum FormulaSpec {
    One(String),
    Each(EachSpec),
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EachSpec {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub x: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub r: Option<String>,
}

/// A profile as written: a value along one axis, constant beyond its
/// range.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum ProfileSpec {
    Constant(ConstantSpec),
    Linear(RangeSpec),
    /// `from + (to - from) t ^ exponent`.
    Power(PowerSpec),
    /// `from + (to - from) t² (3 - 2 t)`.
    Smooth(RangeSpec),
    /// Straight between the points.
    Table(TableSpec),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConstantSpec {
    pub value: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RangeSpec {
    /// Where it starts and ends.
    pub over: [f64; 2],
    pub from: f64,
    pub to: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PowerSpec {
    pub over: [f64; 2],
    pub from: f64,
    pub to: f64,
    pub exponent: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TableSpec {
    /// `[place, value]`, the places rising.
    pub points: Vec<[f64; 2]>,
}

/// The blend as written: a second type, and its weight.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BlendSpec {
    #[serde(rename = "type")]
    pub kind: TpmsType,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    /// Networks: the second type's level.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub level: Option<f64>,
    pub weight: CurvesSpec,
}

/// A named place distances are measured from: a point, a line or a plane,
/// in file coordinates.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DatumSpec {
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub point: Option<Point>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis: Option<AxisSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plane: Option<PlaneSpec>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AxisSpec {
    pub through: Point,
    pub along: Point,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PlaneSpec {
    pub through: Point,
    pub normal: Point,
}

/// Cells round an axis as written (`frame.cylindrical`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CylindricalSpec {
    /// How many cells go round the lattice z axis.
    pub around: u32,
}

/// A change of a zone's grading (the tool `porous.grade` of both
/// programs): what is given takes the place of what is there, `null`
/// takes it away, what is left out stays.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GradeChange {
    #[serde(
        default,
        deserialize_with = "given",
        skip_serializing_if = "Option::is_none"
    )]
    pub thickness: Option<Option<CurvesSpec>>,
    #[serde(
        default,
        deserialize_with = "given",
        skip_serializing_if = "Option::is_none"
    )]
    pub cell: Option<Option<CurvesSpec>>,
    #[serde(
        default,
        deserialize_with = "given",
        skip_serializing_if = "Option::is_none"
    )]
    pub blend: Option<Option<BlendSpec>>,
    /// Whole cells round the lattice z axis.
    #[serde(
        default,
        deserialize_with = "given",
        skip_serializing_if = "Option::is_none"
    )]
    pub around: Option<Option<u32>>,
    /// The file's datums, all of them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub datums: Option<Vec<DatumSpec>>,
}

/// A field that is there, also as `null`.
fn given<'de, D, T>(d: D) -> Result<Option<Option<T>>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: Deserialize<'de>,
{
    Option::<T>::deserialize(d).map(Some)
}

impl PorousFile {
    /// Change the grading of zone `zone` and give the file the version it
    /// then needs. `false`: there is no such zone.
    pub fn regrade(&mut self, zone: usize, change: &GradeChange) -> bool {
        let Some(z) = self.zones.get_mut(zone) else {
            return false;
        };
        let mut g = z.grade.take().unwrap_or_default();
        if let Some(c) = &change.thickness {
            g.thickness.clone_from(c);
        }
        if let Some(c) = &change.cell {
            g.cell.clone_from(c);
        }
        if let Some(b) = &change.blend {
            g.blend.clone_from(b);
        }
        let empty = |c: &Option<CurvesSpec>| c.as_ref().is_none_or(CurvesSpec::is_empty);
        if !(empty(&g.thickness) && empty(&g.cell) && g.blend.is_none()) {
            z.grade = Some(g);
        }
        if let Some(n) = change.around {
            let mut f = z.frame.take().unwrap_or_default();
            f.cylindrical = n.map(|around| CylindricalSpec { around });
            if f != FrameSpec::default() {
                z.frame = Some(f);
            }
        }
        if let Some(d) = &change.datums {
            self.datums.clone_from(d);
        }
        self.format_version = self.version().to_string();
        true
    }
}

/// The most cells round an axis.
pub const MAX_AROUND: u32 = 100_000;

/// The form of a profile.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    Linear,
    Power,
    Smooth,
    Table,
}

/// A checked profile.
#[derive(Clone, Debug, PartialEq)]
pub struct Profile {
    pub shape: Shape,
    pub over: [f64; 2],
    pub from: f64,
    pub to: f64,
    pub exponent: f64,
    pub points: Vec<[f64; 2]>,
}

impl ProfileSpec {
    /// The profile as written, not checked.
    pub fn profile(&self) -> Profile {
        let ranged = |shape, over: [f64; 2], from, to, exponent| Profile {
            shape,
            over,
            from,
            to,
            exponent,
            points: Vec::new(),
        };
        match self {
            ProfileSpec::Constant(c) => ranged(Shape::Linear, [0.0, 1.0], c.value, c.value, 1.0),
            ProfileSpec::Linear(l) => ranged(Shape::Linear, l.over, l.from, l.to, 1.0),
            ProfileSpec::Smooth(l) => ranged(Shape::Smooth, l.over, l.from, l.to, 1.0),
            ProfileSpec::Power(l) => ranged(Shape::Power, l.over, l.from, l.to, l.exponent),
            ProfileSpec::Table(t) => Profile {
                points: t.points.clone(),
                ..ranged(Shape::Table, [0.0, 1.0], 0.0, 0.0, 1.0)
            },
        }
    }
}

impl Profile {
    pub fn at(&self, v: f64) -> f64 {
        if self.shape == Shape::Table {
            let p = &self.points;
            let i = p.partition_point(|q| q[0] <= v);
            return match (i.checked_sub(1).and_then(|i| p.get(i)), p.get(i)) {
                (Some(a), Some(b)) => a[1] + (b[1] - a[1]) * (v - a[0]) / (b[0] - a[0]),
                (Some(a), None) => a[1],
                (None, Some(b)) => b[1],
                (None, None) => 0.0,
            };
        }
        let t = ((v - self.over[0]) / (self.over[1] - self.over[0])).clamp(0.0, 1.0);
        let t = match self.shape {
            Shape::Smooth => t * t * (3.0 - 2.0 * t),
            Shape::Power => t.powf(self.exponent),
            _ => t,
        };
        self.from + (self.to - self.from) * t
    }

    /// Its lowest and highest value.
    pub fn range(&self) -> [f64; 2] {
        // Every shape runs one way between its ends or points.
        let ends = [self.from, self.to];
        let values = self.points.iter().map(|p| p[1]);
        let values: Vec<f64> = if self.shape == Shape::Table {
            values.collect()
        } else {
            ends.to_vec()
        };
        values
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |a, v| {
                [a[0].min(*v), a[1].max(*v)]
            })
    }
}

/// A checked graded quantity.
#[derive(Clone, Debug, PartialEq)]
pub struct Curves {
    pub combine: Combine,
    /// Along x, y, z and r.
    pub profiles: [Option<Profile>; 4],
    /// For the cells one along each axis; else the first.
    pub formulas: [Option<Formula>; 3],
}

impl Curves {
    fn join(&self, base: f64, v: f64) -> f64 {
        match self.combine {
            Combine::Product => base * v,
            Combine::Sum => base + v,
        }
    }

    /// `base` with all profiles and the first formula.
    pub(crate) fn value(&self, base: f64, vars: &Vars) -> f64 {
        let mut v = base;
        for (p, x) in self.profiles.iter().zip(&vars.0) {
            if let Some(p) = p {
                v = self.join(v, p.at(x.v));
            }
        }
        match &self.formulas[0] {
            Some(f) => self.join(v, f.value(&vars.0)),
            None => v,
        }
    }

    /// The size along lattice axis `axis` at `v` on it by the profile
    /// alone; `profile` names it (r in place of x in a cylindrical frame).
    pub(crate) fn along(&self, base: f64, profile: usize, v: f64) -> f64 {
        match &self.profiles[profile] {
            Some(p) => self.join(base, p.at(v)),
            None => base,
        }
    }

    /// The same with the axis's formula.
    pub(crate) fn size(&self, base: f64, axis: usize, profile: usize, vars: &Vars) -> f64 {
        let v = self.along(base, profile, vars.0[profile].v);
        match &self.formulas[axis] {
            Some(f) => self.join(v, f.value(&vars.0)),
            None => v,
        }
    }

    pub(crate) fn has_formula(&self) -> bool {
        self.formulas.iter().any(Option::is_some)
    }
}

/// The second type of a blend and its weight.
#[derive(Clone, Debug, PartialEq)]
pub struct Blend {
    /// Its cells are the first type's.
    pub tpms: Tpms,
    pub weight: Curves,
}

/// What a named distance is measured from, in the lattice frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum From {
    Point,
    Line,
    Plane,
    /// A disc of this radius (a port).
    Disc(f64),
}

/// A named distance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Distance {
    pub from: From,
    pub at: Point,
    /// The line's direction or the plane's normal, of length 1.
    pub dir: Point,
}

impl Distance {
    pub fn at(&self, q: Point) -> f64 {
        let d = sub(q, self.at);
        match self.from {
            From::Point => length(d),
            From::Line => length(cross(d, self.dir)),
            From::Plane => dot(d, self.dir).abs(),
            From::Disc(radius) => {
                let out = (length(cross(d, self.dir)) - radius).max(0.0);
                out.hypot(dot(d, self.dir))
            }
        }
    }
}

/// A checked grading.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Grade {
    pub thickness: Option<Curves>,
    pub cell: Option<Curves>,
    pub blend: Option<Blend>,
    /// What the formulas may name after `x y z r d_housing`.
    pub distances: Vec<Distance>,
}

/// The values of a formula's variables at a point.
pub(crate) struct Vars(pub [Dual; D_HOUSING + 1 + MAX_DISTANCES]);

impl Grade {
    fn curves(&self) -> impl Iterator<Item = &Curves> {
        self.thickness
            .iter()
            .chain(&self.cell)
            .chain(self.blend.as_ref().map(|b| &b.weight))
    }

    /// Whether a formula names variable `i`.
    pub(crate) fn uses(&self, i: usize) -> bool {
        self.curves()
            .flat_map(|c| c.formulas.iter().flatten())
            .any(|f| f.uses(i))
    }

    /// Whether the distance to the housing is needed.
    pub fn needs_housing(&self) -> bool {
        self.uses(D_HOUSING)
    }
}

/// The name of a distance in formulas: `d_` and the port's or datum's
/// name in small letters, `_` for all but letters and digits.
pub fn distance_name(name: &str) -> String {
    let plain = |c: char| {
        if c.is_ascii_alphanumeric() {
            c.to_ascii_lowercase()
        } else {
            '_'
        }
    };
    format!("d_{}", name.trim().chars().map(plain).collect::<String>())
}

/// The variables of a grading's formulas, in their order.
pub fn variables(housing: Option<&Housing>, datums: &[DatumSpec]) -> Vec<String> {
    let ports = housing.iter().flat_map(|h| &h.ports).map(|p| &p.name);
    AXES.iter()
        .map(ToString::to_string)
        .chain(std::iter::once("d_housing".to_string()))
        .chain(
            ports
                .chain(datums.iter().map(|d| &d.name))
                .map(|n| distance_name(n)),
        )
        .collect()
}

/// The datums and the housing's ports as distances in file coordinates,
/// in the order of [`variables`].
pub(crate) fn check_datums(
    datums: &[DatumSpec],
    housing: Option<&Housing>,
    issues: &mut Vec<Issue>,
) -> Vec<Distance> {
    let mut out: Vec<Distance> = housing
        .iter()
        .flat_map(|h| &h.ports)
        .map(|p| Distance {
            from: From::Disc(p.radius),
            at: p.at,
            dir: p.out,
        })
        .collect();
    if datums.len() > MAX_DATUMS {
        issues.push(issue("datum", format!("more than {MAX_DATUMS} datums")));
    }
    let names = variables(housing, datums);
    let first = names.len() - datums.len();
    for (i, d) in datums.iter().take(MAX_DATUMS).enumerate() {
        let at = format!("datum[{i}]");
        if d.name.trim().is_empty() {
            issues.push(issue(format!("{at}.name"), "is empty"));
        } else if names[..first + i].contains(&names[first + i]) {
            issues.push(issue(
                format!("{at}.name"),
                format!(
                    "gives {}, which a formula could not tell from another",
                    names[first + i]
                ),
            ));
        }
        let checked = match (&d.point, &d.axis, &d.plane) {
            (Some(p), None, None) => Some((From::Point, *p, Some([0.0, 0.0, 1.0]))),
            (None, Some(a), None) => Some((From::Line, a.through, unit(a.along))),
            (None, None, Some(p)) => Some((From::Plane, p.through, unit(p.normal))),
            _ => {
                issues.push(issue(&at, "give one of point, axis and plane"));
                None
            }
        };
        match checked {
            Some((from, p, Some(dir))) if p.iter().chain(&dir).all(|x| x.is_finite()) => {
                out.push(Distance { from, at: p, dir });
            }
            Some(_) => issues.push(issue(
                &at,
                "needs finite numbers and a direction with a length",
            )),
            None => {}
        }
    }
    out
}

/// What a grading is checked against.
pub(crate) struct Around<'a> {
    pub generator: &'a Generator,
    pub frame: &'a Frame,
    pub around: Option<u32>,
    /// Whether the file has a housing.
    pub housed: bool,
    pub names: &'a [String],
    /// In file coordinates.
    pub distances: &'a [Distance],
}

fn check_profile(p: &ProfileSpec, at: &str, issues: &mut Vec<Issue>) -> Option<Profile> {
    let out = p.profile();
    let before = issues.len();
    if ![out.from, out.to]
        .iter()
        .chain(&out.over)
        .chain(out.points.iter().flatten())
        .all(|v| v.is_finite())
    {
        issues.push(issue(at, "must hold finite numbers"));
    }
    if out.over[0].partial_cmp(&out.over[1]) != Some(std::cmp::Ordering::Less) {
        issues.push(issue(format!("{at}.over"), "must start before it ends"));
    }
    if !positive(out.exponent) {
        issues.push(issue(format!("{at}.exponent"), "must be positive"));
    }
    if out.shape == Shape::Table {
        if !(2..=MAX_POINTS).contains(&out.points.len()) {
            issues.push(issue(
                format!("{at}.points"),
                format!("needs 2 to {MAX_POINTS} points"),
            ));
        }
        if out.points.windows(2).any(|w| w[0][0] >= w[1][0]) {
            issues.push(issue(
                format!("{at}.points"),
                "the places must rise from point to point",
            ));
        }
    }
    (issues.len() == before).then_some(out)
}

fn check_formula(text: &str, at: &str, a: &Around, issues: &mut Vec<Issue>) -> Option<Formula> {
    match Formula::parse_with(text, a.names) {
        Ok(f) => {
            if f.uses(D_HOUSING) && !a.housed {
                issues.push(issue(at, "d_housing needs a [housing]"));
            }
            Some(f)
        }
        Err(e) => {
            issues.push(issue(at, e.to_string()));
            None
        }
    }
}

fn check_curves(c: &CurvesSpec, at: &str, a: &Around, issues: &mut Vec<Issue>) -> Curves {
    let mut out = Curves {
        combine: c.combine,
        profiles: Default::default(),
        formulas: Default::default(),
    };
    for ((spec, slot), axis) in c.profiles().iter().zip(&mut out.profiles).zip(AXES) {
        *slot = spec.and_then(|p| check_profile(p, &format!("{at}.{axis}"), issues));
    }
    if let Some(FormulaSpec::One(text)) = &c.formula {
        out.formulas[0] = check_formula(text, &format!("{at}.formula"), a, issues);
    }
    out
}

/// The profile that changes the cells along lattice axis `axis`: r in
/// place of x in a cylindrical frame, where the cells round the axis are
/// a whole number.
pub(crate) fn profile_of(axis: usize, around: bool) -> Option<usize> {
    match (axis, around) {
        (0, true) => Some(3),
        (1, true) => None,
        _ => Some(axis),
    }
}

/// The profiles that change the cells of `generator`, each with the
/// lattice axis it changes: along x, y and z, in a cylindrical frame along
/// r and z; a honeycomb's channels have no size along z.
pub fn cell_profiles(generator: &Generator, around: bool) -> Vec<(usize, usize)> {
    let comb = matches!(generator, Generator::Honeycomb(_));
    (0..3)
        .filter(|&i| !(comb && i == 2))
        .filter_map(|i| profile_of(i, around).map(|p| (i, p)))
        .collect()
}

fn check_cell(c: &CurvesSpec, at: &str, a: &Around, issues: &mut Vec<Issue>) -> Curves {
    let round = a.around.is_some();
    let mut out = check_curves(c, at, a, issues);
    let axes = cell_profiles(a.generator, round);
    let refuse = |i: usize, name: &str| {
        let why = match (i, round) {
            (2, _) => "a honeycomb's channels run along z, so its cells have no size there",
            (3, false) => {
                "cells change with r in a cylindrical frame only; in this one use a formula of r"
            }
            _ => {
                "in a cylindrical frame cells change along r and z; round the axis their number is fixed"
            }
        };
        issue(format!("{at}.{name}"), why)
    };
    for (i, name) in AXES.iter().enumerate() {
        if c.profiles()[i].is_some() && !axes.iter().any(|a| a.1 == i) {
            issues.push(refuse(i, name));
        }
    }
    match &c.formula {
        Some(FormulaSpec::One(_)) => {
            let one = out.formulas[0].take();
            for (i, _) in &axes {
                out.formulas[*i] = one.clone();
            }
        }
        Some(FormulaSpec::Each(e)) => {
            for (i, text) in [&e.x, &e.y, &e.z, &e.r].iter().enumerate() {
                let Some(text) = text else { continue };
                let name = format!("formula.{}", AXES[i]);
                match axes.iter().find(|a| a.1 == i) {
                    Some((axis, _)) => {
                        out.formulas[*axis] =
                            check_formula(text, &format!("{at}.{name}"), a, issues);
                    }
                    None => issues.push(refuse(i, &name)),
                }
            }
        }
        None => {}
    }
    let period = a.generator.period();
    for (axis, p) in &axes {
        let (Some(profile), Some(cell)) = (&out.profiles[*p], period[*axis]) else {
            continue;
        };
        let least = out.join(cell, profile.range()[0]);
        if least <= 0.0 {
            issues.push(issue(
                format!("{at}.{}", AXES[*p]),
                format!("gives a cell size of {least:.6}; it must stay above zero"),
            ));
        }
    }
    out
}

pub(crate) fn check_grade(
    g: &GradeSpec,
    at: &str,
    a: &Around,
    issues: &mut Vec<Issue>,
) -> Option<Grade> {
    let before = issues.len();
    let at = format!("{at}.grade");
    let form = match a.generator {
        Generator::Tpms(t) => Some(t.form),
        Generator::Honeycomb(_) => None,
    };
    let only_one = |c: &CurvesSpec, at: &str, issues: &mut Vec<Issue>| {
        if matches!(c.formula, Some(FormulaSpec::Each(_))) {
            issues.push(issue(
                format!("{at}.formula"),
                "is one formula; one for each axis is for the cells",
            ));
        }
    };
    let mut out = Grade::default();
    if let Some(c) = g.thickness.as_ref().filter(|c| !c.is_empty()) {
        let at = format!("{at}.thickness");
        only_one(c, &at, issues);
        match form {
            Some(Form::Surface) => {
                issues.push(issue(&at, "a surface has no thickness to grade"));
            }
            Some(Form::Network { .. }) if c.combine == Combine::Product => issues.push(issue(
                format!("{at}.combine"),
                "a network has no wall to multiply; use \"sum\": by how much its struts grow",
            )),
            _ => {}
        }
        let c = check_curves(c, &at, a, issues);
        if c.combine == Combine::Product {
            for (p, name) in c.profiles.iter().zip(AXES) {
                if p.as_ref().is_some_and(|p| p.range()[0] <= 0.0) {
                    issues.push(issue(
                        format!("{at}.{name}"),
                        "is a factor on the wall and must stay above zero",
                    ));
                }
            }
        }
        out.thickness = Some(c);
    }
    if let Some(c) = g.cell.as_ref().filter(|c| !c.is_empty()) {
        out.cell = Some(check_cell(c, &format!("{at}.cell"), a, issues));
    }
    if let Some(b) = &g.blend {
        out.blend = check_blend(b, &format!("{at}.blend"), a, issues);
        only_one(&b.weight, &format!("{at}.blend.weight"), issues);
    }
    // The lattice frame turns with the zone.
    out.distances = a
        .distances
        .iter()
        .map(|d| {
            let at = a.frame.to_local(d.at);
            Distance {
                from: d.from,
                at,
                dir: sub(a.frame.to_local(along(d.at, d.dir, 1.0)), at),
            }
        })
        .collect();
    (issues.len() == before).then_some(out)
}

fn check_blend(b: &BlendSpec, at: &str, a: &Around, issues: &mut Vec<Issue>) -> Option<Blend> {
    let Generator::Tpms(first) = a.generator else {
        issues.push(issue(at, "only TPMS types blend into one another"));
        return None;
    };
    let formula = match (b.kind, &b.formula) {
        (TpmsType::Formula, Some(text)) => match Formula::parse(text) {
            Ok(f) => {
                if let Err(why) = check_periodic(&f) {
                    issues.push(issue(format!("{at}.formula"), why));
                }
                Some(f)
            }
            Err(e) => {
                issues.push(issue(format!("{at}.formula"), e.to_string()));
                None
            }
        },
        (TpmsType::Formula, None) => {
            issues.push(issue(
                format!("{at}.formula"),
                "type = \"formula\" needs a formula",
            ));
            None
        }
        (_, Some(_)) => {
            issues.push(issue(
                format!("{at}.formula"),
                "only with type = \"formula\"",
            ));
            None
        }
        (_, None) => None,
    };
    let form = match first.form {
        Form::Network { .. } => Form::Network {
            level: b.level.unwrap_or(0.0),
        },
        other => {
            if b.level.is_some() {
                issues.push(issue(format!("{at}.level"), "only with form = \"network\""));
            }
            other
        }
    };
    if b.level.is_some_and(|l| !l.is_finite()) {
        issues.push(issue(format!("{at}.level"), "must be a finite number"));
    }
    if b.weight.is_empty() {
        issues.push(issue(
            format!("{at}.weight"),
            "needs a profile or a formula: 0 is the first type, 1 this one",
        ));
    }
    Some(Blend {
        tpms: Tpms {
            kind: b.kind,
            formula,
            cell: first.cell,
            form,
        },
        weight: check_curves(&b.weight, &format!("{at}.weight"), a, issues),
    })
}
