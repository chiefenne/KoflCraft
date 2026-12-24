//! The `koflcraft.porous` file (PS-01): TOML, one or more zones, each
//! with a lattice frame and a generator. Version 1.1 adds the housing
//! with its ports, and what of it a zone fills and how it is joined to
//! the wall ([`crate::housing`]); version 1.2 adds grading, cells round
//! an axis and datums ([`crate::grade`]). A file has the lowest version
//! that holds what is in it ([`PorousFile::version`]). Reading checks every field and reports all problems at once, each with its
//! place in the file (`zone[0].generator.wall`).

use serde::{Deserialize, Serialize};

use crate::expr::Formula;
use crate::frame::Frame;
use crate::grade::{self, Around, CylindricalSpec, DatumSpec, Grade, GradeSpec, MAX_AROUND};
use crate::honeycomb::{CellShape, Honeycomb, MM_PER_MIL, MM2_PER_IN2};
use crate::housing::{self, Housing, HousingSpec, Join, JoinSpec, Volume, VolumeSpec};
use crate::tpms::{Form, Tpms, TpmsType};

pub const FORMAT: &str = "koflcraft.porous";
/// The version a file without a housing has.
pub const FORMAT_VERSION: &str = "1.0";
/// The version a file with a housing has.
pub const HOUSING_VERSION: &str = "1.1";
/// The version a file with a grading, cells round an axis or a datum has.
pub const GRADE_VERSION: &str = "1.2";
/// The largest file accepted, in bytes.
pub const MAX_FILE_BYTES: usize = 1 << 20;
/// The most zones in one file.
pub const MAX_ZONES: usize = 256;

/// One problem in a file.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Issue {
    /// Where: `zone[1].generator.cell`, or `file` for the whole file.
    pub place: String,
    pub message: String,
}

impl std::fmt::Display for Issue {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.place, self.message)
    }
}

/// A number or three numbers (`cell = 5` or `cell = [5, 5, 8]`).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Size3 {
    One(f64),
    Three([f64; 3]),
}

impl Size3 {
    pub fn get(self) -> [f64; 3] {
        match self {
            Self::One(v) => [v; 3],
            Self::Three(v) => v,
        }
    }
}

/// A number or two numbers (`pitch = 1.27` or `pitch = [2.0, 1.0]`).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Size2 {
    One(f64),
    Two([f64; 2]),
}

/// The file as written.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PorousFile {
    pub format: String,
    pub format_version: String,
    #[serde(default = "default_units")]
    pub units: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub housing: Option<HousingSpec>,
    /// Places the gradings' formulas measure from.
    #[serde(default, rename = "datum", skip_serializing_if = "Vec::is_empty")]
    pub datums: Vec<DatumSpec>,
    #[serde(default, rename = "zone")]
    pub zones: Vec<ZoneSpec>,
}

impl PorousFile {
    /// The lowest format version that holds what is in the file.
    pub fn version(&self) -> &'static str {
        let graded = |z: &ZoneSpec| {
            z.grade.is_some() || z.frame.as_ref().is_some_and(|f| f.cylindrical.is_some())
        };
        if !self.datums.is_empty() || self.zones.iter().any(graded) {
            GRADE_VERSION
        } else if self.housing.is_some() {
            HOUSING_VERSION
        } else {
            FORMAT_VERSION
        }
    }
}

fn default_units() -> String {
    "mm".to_string()
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ZoneSpec {
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frame: Option<FrameSpec>,
    pub generator: GeneratorSpec,
    /// How walls and cells change across the part.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grade: Option<GradeSpec>,
    /// How the structure meets the housing's wall; plainly cut and fused
    /// without it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub join: Option<JoinSpec>,
    /// The part of the housing's inside the structure fills; all of it
    /// without one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fill: Option<VolumeSpec>,
    /// Volumes that stay free of the structure.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub keep_out: Vec<VolumeSpec>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FrameSpec {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub origin: Option<[f64; 3]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rotate: Option<RotateSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub align_z: Option<[f64; 3]>,
    /// Cells round the lattice z axis: x becomes the distance from it, y
    /// the way round.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cylindrical: Option<CylindricalSpec>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RotateSpec {
    pub axis: [f64; 3],
    pub angle_deg: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "family", rename_all = "snake_case")]
pub enum GeneratorSpec {
    Tpms(TpmsSpec),
    Honeycomb(HoneycombSpec),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TpmsSpec {
    #[serde(rename = "type")]
    pub kind: TpmsType,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    pub form: FormName,
    pub cell: Size3,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub level: Option<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FormName {
    Sheet,
    Network,
    Surface,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HoneycombSpec {
    pub shape: CellShape,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cpsi: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pitch: Option<Size2>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aspect: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_mil: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fillet: Option<f64>,
}

/// File units.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Units {
    Mm,
    M,
}

impl Units {
    /// Millimetres in one file unit.
    pub fn mm(self) -> f64 {
        match self {
            Self::Mm => 1.0,
            Self::M => 1000.0,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Mm => "mm",
            Self::M => "m",
        }
    }
}

/// A checked generator.
#[derive(Clone, Debug, PartialEq)]
pub enum Generator {
    Tpms(Tpms),
    Honeycomb(Honeycomb),
}

impl Generator {
    /// The solid field at a point of the lattice frame (below zero in the
    /// solid).
    pub fn solid(&self, p: [f64; 3]) -> f64 {
        match self {
            Self::Tpms(t) => t.solid(p),
            Self::Honeycomb(h) => h.solid(p),
        }
    }

    /// The period along each lattice axis; `None` along a honeycomb's
    /// channels (it does not change along them).
    pub fn period(&self) -> [Option<f64>; 3] {
        match self {
            Self::Tpms(t) => t.cell.map(Some),
            Self::Honeycomb(h) => {
                let p = h.period();
                [Some(p[0]), Some(p[1]), None]
            }
        }
    }

    pub fn family(&self) -> &'static str {
        match self {
            Self::Tpms(_) => "tpms",
            Self::Honeycomb(_) => "honeycomb",
        }
    }
}

/// A checked zone.
#[derive(Clone, Debug, PartialEq)]
pub struct Zone {
    pub name: String,
    pub frame: Frame,
    /// Whole cells round the lattice z axis; `None` in a Cartesian frame.
    pub around: Option<u32>,
    pub generator: Generator,
    pub grade: Option<Grade>,
    pub join: Join,
    pub fill: Option<Volume>,
    pub keep_out: Vec<Volume>,
}

impl Zone {
    /// A zone of its own, without a housing.
    pub fn new(name: impl Into<String>, frame: Frame, generator: Generator) -> Self {
        Self {
            name: name.into(),
            frame,
            around: None,
            generator,
            grade: None,
            join: Join::default(),
            fill: None,
            keep_out: Vec::new(),
        }
    }

    /// Whether the generator alone gives the structure: cells of one size
    /// along straight axes and walls of one thickness.
    pub fn is_plain(&self) -> bool {
        self.around.is_none() && self.grade.is_none()
    }
}

/// A checked structure: what the file describes.
#[derive(Clone, Debug, PartialEq)]
pub struct Structure {
    pub units: Units,
    pub housing: Option<Housing>,
    pub zones: Vec<Zone>,
}

impl Structure {
    pub fn zone(&self, name: &str) -> Option<&Zone> {
        self.zones.iter().find(|z| z.name == name)
    }
}

/// Read and check a file. All problems come back at once.
pub fn read(text: &str) -> Result<Structure, Vec<Issue>> {
    check(&parse(text)?)
}

/// Read a file as written, without the checks (an editor keeps this and
/// checks it after every change with [`check`]).
pub fn parse(text: &str) -> Result<PorousFile, Vec<Issue>> {
    if text.len() > MAX_FILE_BYTES {
        return Err(vec![issue(
            "file",
            format!("the file is larger than {MAX_FILE_BYTES} bytes"),
        )]);
    }
    toml::from_str(text).map_err(|e| {
        vec![issue(
            "file",
            format!("not a readable {FORMAT} file: {}", e.message()),
        )]
    })
}

/// The file as TOML text (no comments: an editor that saves writes this).
pub fn write(file: &PorousFile) -> Result<String, Issue> {
    toml::to_string(file).map_err(|e| issue("file", format!("cannot be written: {e}")))
}

pub(crate) fn issue(place: impl Into<String>, message: impl Into<String>) -> Issue {
    Issue {
        place: place.into(),
        message: message.into(),
    }
}

pub(crate) fn positive(v: f64) -> bool {
    v.is_finite() && v > 0.0
}

/// Check a parsed file.
pub fn check(file: &PorousFile) -> Result<Structure, Vec<Issue>> {
    let mut issues = Vec::new();
    if file.format != FORMAT {
        issues.push(issue(
            "format",
            format!("is \"{}\", expected \"{FORMAT}\"", file.format),
        ));
    }
    let known = [FORMAT_VERSION, HOUSING_VERSION, GRADE_VERSION];
    match known.iter().position(|v| *v == file.format_version) {
        None => issues.push(issue(
            "format_version",
            format!(
                "is \"{}\"; this program reads versions {}",
                file.format_version,
                known.join(", ")
            ),
        )),
        Some(given) => {
            let needed = file.version();
            if known.iter().position(|v| *v == needed) > Some(given) {
                let what = if needed == GRADE_VERSION {
                    "a grading, a cylindrical frame or a datum"
                } else {
                    "a housing"
                };
                issues.push(issue(
                    "format_version",
                    format!("a file with {what} has format_version = \"{needed}\""),
                ));
            }
        }
    }
    let units = match file.units.as_str() {
        "mm" => Units::Mm,
        "m" => Units::M,
        other => {
            issues.push(issue(
                "units",
                format!("is \"{other}\", use \"mm\" or \"m\""),
            ));
            Units::Mm
        }
    };
    if file.zones.is_empty() {
        issues.push(issue("zone", "the file has no [[zone]]"));
    }
    if file.zones.len() > MAX_ZONES {
        issues.push(issue("zone", format!("more than {MAX_ZONES} zones")));
    }
    let housing = file
        .housing
        .as_ref()
        .and_then(|h| housing::check_housing(h, &mut issues));
    let distances = grade::check_datums(&file.datums, housing.as_ref(), &mut issues);
    let names = grade::variables(housing.as_ref(), &file.datums);
    let mut zones = Vec::new();
    for (i, z) in file.zones.iter().enumerate().take(MAX_ZONES) {
        let at = format!("zone[{i}]");
        if z.name.trim().is_empty() {
            issues.push(issue(format!("{at}.name"), "is empty"));
        } else if file.zones[..i].iter().any(|o| o.name == z.name) {
            issues.push(issue(
                format!("{at}.name"),
                format!("\"{}\" is used twice", z.name),
            ));
        }
        let frame = check_frame(z.frame.as_ref(), &at, &mut issues);
        let generator = match &z.generator {
            GeneratorSpec::Tpms(t) => check_tpms(t, &at, &mut issues).map(Generator::Tpms),
            GeneratorSpec::Honeycomb(h) => {
                check_honeycomb(h, units, &at, &mut issues).map(Generator::Honeycomb)
            }
        };
        if file.housing.is_none()
            && (z.join.is_some() || z.fill.is_some() || !z.keep_out.is_empty())
        {
            issues.push(issue(
                at.clone(),
                "join, fill and keep_out need a [housing]",
            ));
        }
        let fill = z
            .fill
            .as_ref()
            .and_then(|v| housing::check_volume(v, &format!("{at}.fill"), &mut issues));
        if z.keep_out.len() > housing::MAX_KEEP_OUT {
            issues.push(issue(
                format!("{at}.keep_out"),
                format!("more than {}", housing::MAX_KEEP_OUT),
            ));
        }
        let keep_out = z
            .keep_out
            .iter()
            .enumerate()
            .filter_map(|(k, v)| {
                housing::check_volume(v, &format!("{at}.keep_out[{k}]"), &mut issues)
            })
            .collect();
        if let (Some(frame), Some(generator)) = (frame, generator) {
            if file.housing.is_some() {
                housing::check_generator(&generator, &file.housing, &at, &mut issues);
            }
            let join = housing::check_join(z.join.as_ref(), &generator, &at, &mut issues);
            let around = check_around(z, &generator, file.housing.as_ref(), &at, &mut issues);
            let context = Around {
                generator: &generator,
                frame: &frame,
                around,
                housed: file.housing.is_some(),
                names: &names,
                distances: &distances,
            };
            let grade = z
                .grade
                .as_ref()
                .and_then(|g| grade::check_grade(g, &at, &context, &mut issues))
                .filter(|g| g.thickness.is_some() || g.cell.is_some() || g.blend.is_some());
            zones.push(Zone {
                name: z.name.clone(),
                frame,
                around,
                generator,
                grade,
                join,
                fill,
                keep_out,
            });
        }
    }
    if issues.is_empty() {
        Ok(Structure {
            units,
            housing,
            zones,
        })
    } else {
        Err(issues)
    }
}

/// The cells round the axis of a cylindrical frame.
fn check_around(
    z: &ZoneSpec,
    g: &Generator,
    housing: Option<&HousingSpec>,
    at: &str,
    issues: &mut Vec<Issue>,
) -> Option<u32> {
    let n = z.frame.as_ref()?.cylindrical?.around;
    let at = format!("{at}.frame.cylindrical.around");
    if !(3..=MAX_AROUND).contains(&n) {
        issues.push(issue(at, format!("must be 3 to {MAX_AROUND} cells")));
        return None;
    }
    let plugged =
        housing.is_some_and(|h| h.ports.iter().any(|p| p.passage != housing::Passage::Both));
    if let (Generator::Honeycomb(h), true) = (g, plugged) {
        let (turn, what) = match h.shape {
            CellShape::Hexagon => (3, "a multiple of 3"),
            CellShape::Triangle => (1, ""),
            _ => (2, "even"),
        };
        if n % turn != 0 {
            issues.push(issue(
                at,
                format!("must be {what}, so that channels plugged by turns meet all the way round"),
            ));
        }
    }
    Some(n)
}

fn check_frame(spec: Option<&FrameSpec>, at: &str, issues: &mut Vec<Issue>) -> Option<Frame> {
    let Some(spec) = spec else {
        return Some(Frame::default());
    };
    let origin = spec.origin.unwrap_or([0.0; 3]);
    if origin.iter().any(|v| !v.is_finite()) {
        issues.push(issue(
            format!("{at}.frame.origin"),
            "must be finite numbers",
        ));
        return None;
    }
    match (&spec.rotate, spec.align_z) {
        (Some(_), Some(_)) => {
            issues.push(issue(
                format!("{at}.frame"),
                "give either rotate or align_z, not both",
            ));
            None
        }
        (Some(r), None) => {
            let f = r
                .angle_deg
                .is_finite()
                .then(|| Frame::rotated(origin, r.axis, r.angle_deg))
                .flatten();
            if f.is_none() {
                issues.push(issue(
                    format!("{at}.frame.rotate"),
                    "needs an axis with a length and a finite angle_deg",
                ));
            }
            f
        }
        (None, Some(dir)) => {
            let f = Frame::aligned_z(origin, dir);
            if f.is_none() {
                issues.push(issue(
                    format!("{at}.frame.align_z"),
                    "needs a direction with a length",
                ));
            }
            f
        }
        (None, None) => Some(Frame {
            origin,
            ..Frame::default()
        }),
    }
}

fn check_tpms(t: &TpmsSpec, at: &str, issues: &mut Vec<Issue>) -> Option<Tpms> {
    let at = format!("{at}.generator");
    let before = issues.len();
    let cell = t.cell.get();
    if !cell.iter().all(|&c| positive(c)) {
        issues.push(issue(format!("{at}.cell"), "must be positive numbers"));
    }
    let formula = match (t.kind, &t.formula) {
        (TpmsType::Formula, None) => {
            issues.push(issue(
                format!("{at}.formula"),
                "type = \"formula\" needs a formula",
            ));
            None
        }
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
        (_, Some(_)) => {
            issues.push(issue(
                format!("{at}.formula"),
                "only with type = \"formula\"",
            ));
            None
        }
        (_, None) => None,
    };
    let min_cell = cell[0].min(cell[1]).min(cell[2]);
    let form = match t.form {
        FormName::Sheet => {
            if t.level.is_some() {
                issues.push(issue(format!("{at}.level"), "only with form = \"network\""));
            }
            match t.wall {
                Some(w) if positive(w) && w < 0.5 * min_cell => Some(Form::Sheet { wall: w }),
                Some(w) if positive(w) => {
                    issues.push(issue(
                        format!("{at}.wall"),
                        format!(
                            "{w} is not below half the smallest cell size ({})",
                            0.5 * min_cell
                        ),
                    ));
                    None
                }
                Some(_) => {
                    issues.push(issue(format!("{at}.wall"), "must be a positive number"));
                    None
                }
                None => {
                    issues.push(issue(format!("{at}.wall"), "form = \"sheet\" needs a wall"));
                    None
                }
            }
        }
        FormName::Network => {
            if t.wall.is_some() {
                issues.push(issue(
                    format!("{at}.wall"),
                    "a network has no wall; use level to make it thicker or thinner",
                ));
            }
            let level = t.level.unwrap_or(0.0);
            if level.is_finite() {
                Some(Form::Network { level })
            } else {
                issues.push(issue(format!("{at}.level"), "must be a finite number"));
                None
            }
        }
        FormName::Surface => {
            if t.wall.is_some() || t.level.is_some() {
                issues.push(issue(
                    format!("{at}.form"),
                    "a surface has neither wall nor level",
                ));
            }
            Some(Form::Surface)
        }
    };
    if issues.len() > before {
        return None;
    }
    Some(Tpms {
        kind: t.kind,
        formula,
        cell,
        form: form?,
    })
}

/// A typed formula must repeat with period 2π in X, Y and Z (so the
/// lattice tiles) and change sign (so it has a surface).
pub fn check_periodic(f: &Formula) -> Result<(), String> {
    use crate::dual::Dual;
    let at = |p: [f64; 3]| {
        f.eval([Dual::var(p[0], 0), Dual::var(p[1], 1), Dual::var(p[2], 2)])
            .v
    };
    let (mut neg, mut pos) = (false, false);
    for i in 0..97 {
        let t = i as f64;
        let p = [
            (t * 0.618_034) % 1.0 * std::f64::consts::TAU,
            (t * 0.754_878) % 1.0 * std::f64::consts::TAU,
            (t * 0.569_840) % 1.0 * std::f64::consts::TAU,
        ];
        let v = at(p);
        if !v.is_finite() {
            return Err(format!(
                "is not a finite number at X = {:.3}, Y = {:.3}, Z = {:.3}",
                p[0], p[1], p[2]
            ));
        }
        let scale = 1.0 + v.abs();
        for (axis, name) in ["X", "Y", "Z"].iter().enumerate() {
            let mut q = p;
            q[axis] += std::f64::consts::TAU;
            if (at(q) - v).abs() > 1e-9 * scale {
                return Err(format!(
                    "does not repeat after 2π in {name}; a lattice needs a periodic formula"
                ));
            }
        }
        neg |= v < 0.0;
        pos |= v > 0.0;
    }
    if neg && pos {
        Ok(())
    } else {
        Err("never changes sign, so it has no surface".to_string())
    }
}

fn check_honeycomb(
    h: &HoneycombSpec,
    units: Units,
    at: &str,
    issues: &mut Vec<Issue>,
) -> Option<Honeycomb> {
    let at = format!("{at}.generator");
    let before = issues.len();
    let mm = units.mm();
    let rect = h.shape == CellShape::Rectangle;
    if h.aspect.is_some() && !(rect && h.cpsi.is_some()) {
        issues.push(issue(
            format!("{at}.aspect"),
            "only for shape = \"rectangle\" given by cpsi",
        ));
    }
    let pitch = match (h.cpsi, h.pitch) {
        (Some(_), Some(_)) => {
            issues.push(issue(at.clone(), "give either cpsi or pitch, not both"));
            None
        }
        (None, None) => {
            issues.push(issue(at.clone(), "needs cpsi or pitch"));
            None
        }
        (Some(c), None) => {
            let aspect = h.aspect.unwrap_or(1.0);
            if !positive(c) || !positive(aspect) {
                issues.push(issue(
                    format!("{at}.cpsi"),
                    "cpsi and aspect must be positive",
                ));
                None
            } else {
                let area = MM2_PER_IN2 / c / (mm * mm);
                Some(Honeycomb::pitch_for_area(h.shape, area, aspect))
            }
        }
        (None, Some(Size2::One(p))) => {
            if rect {
                issues.push(issue(
                    format!("{at}.pitch"),
                    "a rectangle needs pitch = [x, y]",
                ));
                None
            } else if positive(p) {
                Some([p, p])
            } else {
                issues.push(issue(format!("{at}.pitch"), "must be positive"));
                None
            }
        }
        (None, Some(Size2::Two(p))) => {
            if !rect {
                issues.push(issue(
                    format!("{at}.pitch"),
                    "two numbers only for shape = \"rectangle\"",
                ));
                None
            } else if positive(p[0]) && positive(p[1]) {
                Some(p)
            } else {
                issues.push(issue(format!("{at}.pitch"), "must be positive"));
                None
            }
        }
    };
    let wall = match (h.wall, h.wall_mil) {
        (Some(_), Some(_)) => {
            issues.push(issue(at.clone(), "give either wall or wall_mil, not both"));
            None
        }
        (None, None) => {
            issues.push(issue(at.clone(), "needs wall or wall_mil"));
            None
        }
        (Some(w), None) | (None, Some(w)) if !positive(w) => {
            issues.push(issue(format!("{at}.wall"), "must be positive"));
            None
        }
        (Some(w), None) => Some(w),
        (None, Some(mil)) => Some(mil * MM_PER_MIL / mm),
    };
    let fillet = h.fillet.unwrap_or(0.0);
    if !(fillet.is_finite() && fillet >= 0.0) {
        issues.push(issue(format!("{at}.fillet"), "must be zero or positive"));
    }
    if issues.len() > before {
        return None;
    }
    let comb = Honeycomb {
        shape: h.shape,
        pitch: pitch?,
        wall: wall?,
        fillet,
    };
    let channel = comb.channel_apothem();
    if channel <= 0.0 {
        issues.push(issue(
            format!("{at}.wall"),
            format!(
                "the wall ({:.6} {}) fills the cell; it must be thinner than {:.6}",
                comb.wall,
                units.name(),
                2.0 * comb.cell_apothem()
            ),
        ));
        return None;
    }
    if fillet >= channel {
        issues.push(issue(
            format!("{at}.fillet"),
            format!("{fillet} must be smaller than the channel's half width {channel:.6}"),
        ));
        return None;
    }
    Some(comb)
}

/// A starter file for a family, with comments (`porous.new`).
pub fn starter(family: &str) -> Option<&'static str> {
    match family {
        "tpms" => Some(STARTER_TPMS),
        "honeycomb" => Some(STARTER_HONEYCOMB),
        _ => None,
    }
}

const STARTER_TPMS: &str = r#"# A porous structure for KoflCraft and MurmelCraft (docs/porous.md).
format = "koflcraft.porous"
format_version = "1.0"
units = "mm"                 # "mm" or "m"

[[zone]]
name = "core"

# Optional: where the lattice sits and how it is turned.
# [zone.frame]
# origin = [0.0, 0.0, 0.0]
# rotate = { axis = [0.0, 0.0, 1.0], angle_deg = 0.0 }   # or align_z = [dx, dy, dz]

[zone.generator]
family = "tpms"
# gyroid, schwarz_p, schwarz_d, iwp, neovius, fischer_koch_s, frd,
# lidinoid, split_p, or formula (then: formula = "sin(X)*cos(Y) + ...")
type = "gyroid"
form = "sheet"               # sheet (wall between two fluids), network, surface
cell = 5.0                   # cell size, or [x, y, z]
wall = 0.4                   # sheet only: wall thickness
# level = 0.0                # network only: shifts the solid fraction

# Optional: walls and cells that change across the part (docs/porous.md,
# "Grading"; the file is then format_version = "1.2").
# [zone.grade.thickness]     # factors on the wall along x, y, z, r
# z = { kind = "linear", over = [0.0, 40.0], from = 1.0, to = 2.0 }
# [zone.grade.cell]          # factors on the cell sizes
# x = { kind = "smooth", over = [0.0, 40.0], from = 1.0, to = 1.5 }
"#;

const STARTER_HONEYCOMB: &str = r#"# A porous structure for KoflCraft and MurmelCraft (docs/porous.md).
format = "koflcraft.porous"
format_version = "1.0"
units = "mm"                 # "mm" or "m"

[[zone]]
name = "substrate"

# Optional: the channels run along the lattice z axis.
# [zone.frame]
# origin = [0.0, 0.0, 0.0]
# align_z = [1.0, 0.0, 0.0]  # channels along world x

[zone.generator]
family = "honeycomb"
shape = "square"             # square, rectangle, hexagon, triangle
cpsi = 400.0                 # cells per square inch, or pitch = 1.27 (rectangle: [x, y])
# aspect = 2.0               # rectangle given by cpsi: x side over y side
wall_mil = 4.0               # wall in mil (0.0254 mm), or wall = 0.1016
fillet = 0.0                 # corner radius in the channels

# Optional: walls and cells that change across the part (docs/porous.md,
# "Grading"; the file is then format_version = "1.2").
# [zone.grade.thickness]     # factors on the wall along x, y, z, r
# r = { kind = "linear", over = [0.0, 50.0], from = 1.0, to = 1.5 }
"#;

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: both starter files read without a problem, so
    /// `porous.new` never hands out a file `porous.cell` refuses. A field
    /// renamed in the model but not in the starter text breaks this; the
    /// tool test only writes the text.
    #[test]
    fn starter_files_read() {
        for family in ["tpms", "honeycomb"] {
            let text = starter(family).expect("family");
            let s = read(text).unwrap_or_else(|e| panic!("{family}: {e:?}"));
            assert_eq!(s.zones.len(), 1);
            assert_eq!(s.zones[0].generator.family(), family);
        }
    }

    /// Invariant: unknown fields are refused, also inside the tagged
    /// generator table (serde's internally tagged enums can let them
    /// through), and every problem names its place. A misspelt `wal`
    /// read as "no wall given" would silently change the structure.
    #[test]
    fn unknown_and_wrong_fields_are_refused_with_their_place() {
        let base = starter("tpms").expect("tpms");
        let typo = base.replace("wall = 0.4", "wall = 0.4\nwal = 0.3");
        let e = read(&typo).expect_err("typo");
        assert!(e[0].message.contains("wal"), "{e:?}");
        let housing = format!("{base}\n[housing]\nfile = \"x.stl\"\n");
        assert!(read(&housing).is_err());
        let bad = base.replace("wall = 0.4", "wall = 4.0").replace(
            "type = \"gyroid\"",
            "type = \"gyroid\"\nformula = \"sin(X)\"",
        );
        let e = read(&bad).expect_err("two problems");
        let places: Vec<_> = e.iter().map(|i| i.place.as_str()).collect();
        assert!(places.contains(&"zone[0].generator.wall"), "{places:?}");
        assert!(places.contains(&"zone[0].generator.formula"), "{places:?}");
    }

    /// Invariant: a typed formula must tile (period 2π in X, Y, Z) and
    /// have a surface; the gyroid typed by hand is accepted. A check that
    /// only looked at one axis would let `sin(X) + Y` through and give a
    /// lattice that does not repeat.
    #[test]
    fn typed_formulas_must_be_periodic() {
        let ok = Formula::parse("sin(X)*cos(Y) + sin(Y)*cos(Z) + sin(Z)*cos(X)").expect("parse");
        assert!(check_periodic(&ok).is_ok());
        let drift = Formula::parse("sin(X) + 0.1*Z").expect("parse");
        assert!(check_periodic(&drift).unwrap_err().contains("Z"));
        let flat = Formula::parse("2 + cos(X)").expect("parse");
        assert!(check_periodic(&flat).unwrap_err().contains("sign"));
    }

    /// Invariant: a file written by [`write`] reads back as the same file,
    /// for both families, with three cell sizes and a frame. An editor
    /// (MurmelCraft's panel) saves through this; a field that serialises
    /// under another name, or the generator's tag lost, would make a saved
    /// file refuse to open.
    #[test]
    fn written_files_read_back_the_same() {
        for family in ["tpms", "honeycomb"] {
            let mut f = parse(starter(family).expect("family")).expect("parses");
            if let GeneratorSpec::Tpms(t) = &mut f.zones[0].generator {
                t.cell = Size3::Three([1.0, 2.0, 3.5]);
            }
            f.zones[0].frame = Some(FrameSpec {
                origin: Some([1.0, 0.0, 0.0]),
                rotate: None,
                align_z: Some([0.0, 1.0, 0.0]),
                cylindrical: None,
            });
            let text = write(&f).expect("writes");
            assert_eq!(parse(&text).expect("reads back"), f, "{text}");
            assert!(check(&f).is_ok());
        }
    }

    /// Invariant: honeycomb units: cpsi in a metre file gives the pitch
    /// in metres and wall_mil turns into metres too. Forgetting the unit
    /// factor makes a metre file a thousand times too coarse.
    #[test]
    fn honeycomb_units_follow_the_file() {
        let text = starter("honeycomb")
            .expect("honeycomb")
            .replace("units = \"mm\"", "units = \"m\"");
        let s = read(&text).expect("reads");
        let Generator::Honeycomb(h) = &s.zones[0].generator else {
            panic!("honeycomb");
        };
        assert!((h.pitch[0] - 1.27e-3).abs() < 1e-15);
        assert!((h.wall - 1.016e-4).abs() < 1e-15);
        let thick = starter("honeycomb")
            .expect("honeycomb")
            .replace("wall_mil = 4.0", "wall_mil = 60.0");
        let e = read(&thick).expect_err("wall too thick");
        assert_eq!(e[0].place, "zone[0].generator.wall");
    }
}
