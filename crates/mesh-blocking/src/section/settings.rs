//! The settings of the 2D mesher: the key `dimension` and the object
//! `mesh2d` of the settings file, and what they come to for one section.
//!
//! The sizes follow the level as in 3D, each level √2 finer: the largest
//! cell is an eighth of the narrowest open end at `coarse` (of the
//! hydraulic diameter 4 A / P of the section when it has no open end), the
//! smallest a fiftieth of the largest. Walls get quad layers unless told
//! otherwise (PL-09).

use std::collections::BTreeMap;

use mesh_algorithms::mesh2d::size::{Shape, SizeOptions, Zone};
use mesh_algorithms::mesh2d::{Curve, LayerSpec, P2};
use mesh_core::patch::PatchRole;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use super::{Section, invalid};
use crate::BlockError;

/// How fine the mesh is: each level is √2 finer than the one before.
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum Level {
    #[default]
    Coarse,
    Medium,
    Fine,
}

impl Level {
    /// The `size_factor` of the duct mesher: `fine` is its default sizing.
    pub fn factor(self) -> f64 {
        match self {
            Self::Coarse => 2.0,
            Self::Medium => std::f64::consts::SQRT_2,
            Self::Fine => 1.0,
        }
    }

    /// Cells around a swept section (`mesher.default: auto`): 16, 24, 32
    /// (maintainer, 2026-11-30; 32 is the fill's own default).
    pub fn cells_around(self) -> usize {
        match self {
            Self::Coarse => 16,
            Self::Medium => 24,
            Self::Fine => 32,
        }
    }
}

/// `dimension` of the settings: what `kofl mesh` finds out itself when it
/// is absent (PL-01).
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq, Eq)]
pub enum Dimension {
    #[serde(rename = "2d")]
    Two,
    #[serde(rename = "3d")]
    Three,
}

/// `mesh2d.cells`: the cells of the section.
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Cells {
    /// Triangles, with quad layers at the walls (the default).
    #[default]
    Triangles,
    /// Quads only (PL-17): quad layers at the walls, quads in the rest.
    Quads,
}

/// `mesh2d.quads`: how the inside of a mesh of quads only is made.
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Quads {
    /// In blocks along the centre lines of the inside (PL-19); free
    /// quads only in the places where a block cannot be made or misses
    /// the quality limit (PL-17). The default.
    #[default]
    Blocks,
    /// Free quads, without trying blocks.
    Free,
}

/// `mesh2d.layout`: the lines the blocks of the inside are laid along
/// (PL-19, PL-22). Left out it is the centre lines, and the cross field
/// only for a part whose centre lines give no block at all (maintainer
/// cards, 2026-12-29): a mesh with blocks changes its layout only when
/// somebody picks it.
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum BlockLayout {
    /// Along the centre lines of the inside. The default.
    #[default]
    CentreLines,
    /// Between the lines of its cross field.
    CrossField,
}

impl BlockLayout {
    /// As the settings and `blocks.json` name it.
    pub fn name(self) -> &'static str {
        match self {
            Self::CentreLines => "centre_lines",
            Self::CrossField => "cross_field",
        }
    }

    /// In words.
    pub fn words(self) -> &'static str {
        match self {
            Self::CentreLines => "centre lines",
            Self::CrossField => "cross field",
        }
    }

    pub fn other(self) -> Self {
        match self {
            Self::CentreLines => Self::CrossField,
            Self::CrossField => Self::CentreLines,
        }
    }
}

/// The object `mesh2d` of the settings.
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Mesh2dSettings {
    /// `triangles` (the default) or `quads`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells: Option<Cells>,
    /// With `cells: quads`: `blocks` (the default) or `free`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quads: Option<Quads>,
    /// With `quads: blocks`: `centre_lines` or `cross_field`. Left out:
    /// `centre_lines`, and `cross_field` where those give no block.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub layout: Option<BlockLayout>,
    /// The layers of single boundaries, by name; they replace `layers`
    /// there. `count: 0` grows none.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub walls: BTreeMap<String, WallLayers>,
    /// The first layer's height from a y+ (PL-10).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y_plus: Option<YPlus>,
    /// Zones with their own cell size (PL-15).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub zones: Vec<ZoneSettings>,
    /// Cells on a full circle (24, 34, 48 by level).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells_per_circle: Option<f64>,
    /// Cells across a gap, beside the layers (4, 6, 8 by level).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells_across_gap: Option<f64>,
    /// The factor from one cell to the next (1.2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth: Option<f64>,
    /// A corner of a wall that points into the flow and turns by more
    /// than this (degrees, default 60) gets a fan of layer columns.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fan_above: Option<f64>,
    #[serde(default, skip_serializing_if = "is_default")]
    pub extrude: ExtrudeSettings,
}

fn is_default<T: Default + PartialEq>(value: &T) -> bool {
    *value == T::default()
}

#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct WallLayers {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub count: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_height: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth: Option<f64>,
    /// The y+ of this wall, with the speed and the fluid of `y_plus`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y_plus: Option<f64>,
}

/// The first layer's height from a y+: an estimate from the friction of a
/// flat plate, to be checked against the solved flow.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct YPlus {
    /// The y+ at the centre of the wall cell (the walls without one of
    /// their own).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target: Option<f64>,
    /// The speed of the flow, m/s.
    pub speed: f64,
    /// `air` or `water` at 20 °C, in place of density and viscosity.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fluid: Option<String>,
    /// kg/m³.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density: Option<f64>,
    /// The dynamic viscosity, Pa s.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viscosity: Option<f64>,
    /// The length the flow has run along the wall, in the unit of the
    /// part (default: the length the sizes are taken from).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
}

/// A zone with its own cell size.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(tag = "shape", rename_all = "snake_case", deny_unknown_fields)]
pub enum ZoneSettings {
    Box {
        min: P2,
        max: P2,
        size: f64,
    },
    Circle {
        centre: P2,
        radius: f64,
        size: f64,
    },
    /// Everything within half the width of the line.
    Line {
        from: P2,
        to: P2,
        width: f64,
        size: f64,
    },
    /// The wake of a body: from the body along `direction` (default +x)
    /// for `length`, as wide as the body is across the direction (or
    /// `width`).
    Wake {
        behind: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        direction: Option<P2>,
        length: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        width: Option<f64>,
        size: f64,
    },
}

/// What the two sides of the extruded mesh are.
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Sides {
    /// Symmetry planes: a 2D flow (the default).
    #[default]
    Symmetry,
    /// Walls: the flow of the part with its real thickness.
    Walls,
}

#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ExtrudeSettings {
    /// Cell layers over the thickness (default 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub layers: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sides: Option<Sides>,
    /// The thickness, for a flat part or in place of the part's own.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness: Option<f64>,
    /// The height of the cells at the two sides: the layers grow from
    /// both sides to the middle. Uniform layers when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_height: Option<f64>,
}

/// The settings of one section, every number found.
#[derive(Clone, Debug)]
pub struct Plan {
    pub level: Level,
    pub cells: Cells,
    /// How the inside is made when the cells are quads only.
    pub quads: Quads,
    /// The layout of the blocks that was picked, when the inside is made
    /// of blocks; none leaves it to the default.
    pub layout: Option<BlockLayout>,
    /// Blocks that are given in place of a layout (PL-23).
    pub given: Option<mesh_algorithms::mesh2d::given::Given>,
    pub size: SizeOptions,
    /// The layers of each boundary of the section.
    pub layers: Vec<Option<LayerSpec>>,
    /// Radians.
    pub fan_above: f64,
    /// The same in degrees, as the settings say it.
    pub fan_above_deg: f64,
    /// The layers of a wall that has no settings of its own: count, first
    /// height (none when it comes from a y+) and growth.
    pub wall_layers: (usize, Option<f64>, f64),
    /// The heights of the nodes over the thickness, from 0.
    pub levels: Vec<f64>,
    pub sides: Sides,
    /// What the sizes were taken from, for the report.
    pub basis: Value,
    /// The y+ estimates, for the report.
    pub y_plus: Vec<Value>,
    /// What the engineer is told about the choices.
    pub notes: Vec<String>,
}

fn positive(name: &str, v: Option<f64>) -> Result<(), BlockError> {
    match v {
        Some(x) if !(x.is_finite() && x > 0.0) => Err(invalid(format!("{name} must be positive"))),
        _ => Ok(()),
    }
}

/// The length the sizes are taken from: the narrowest open end, else the
/// hydraulic diameter of the section.
fn basis(section: &Section, curves: &[Vec<Curve>]) -> (f64, &'static str) {
    let narrowest = section
        .boundaries
        .iter()
        .filter(|b| matches!(b.role, PatchRole::Inlet | PatchRole::Outlet))
        .map(|b| {
            b.edges
                .iter()
                .map(|&[l, e]| curves[l][e].length())
                .sum::<f64>()
        })
        .fold(f64::INFINITY, f64::min);
    if narrowest.is_finite() && narrowest > 0.0 {
        return (narrowest, "the narrowest open end");
    }
    let (mut area, mut round) = (0.0, 0.0);
    for l in curves {
        let mut points = Vec::new();
        for c in l {
            round += c.length();
            let ts = c.sample(1e-4 * c.length(), 0.0);
            points.extend(ts[..ts.len() - 1].iter().map(|&t| c.point(t)));
        }
        let n = points.len();
        area += (0..n)
            .map(|i| {
                let (p, q) = (points[i], points[(i + 1) % n]);
                0.5 * (p[0] * q[1] - q[0] * p[1])
            })
            .sum::<f64>();
    }
    (
        4.0 * area.abs() / round,
        "the hydraulic diameter of the section, 4 A / P",
    )
}

/// The height of the wall cell whose centre is at `y_plus`: the friction
/// of a turbulent flat plate, c_f = 0.026 / Re^(1/7), at the length
/// `length` (metres). Returns the height in metres and the Reynolds number.
pub fn wall_height(
    y_plus: f64,
    speed: f64,
    density: f64,
    viscosity: f64,
    length: f64,
) -> (f64, f64) {
    let re = density * speed * length / viscosity;
    let cf = 0.026 / re.powf(1.0 / 7.0);
    let friction_speed = (0.5 * cf).sqrt() * speed;
    (2.0 * y_plus * viscosity / (density * friction_speed), re)
}

/// The heights of the nodes of `count` layers over `thickness`: uniform, or
/// growing from `first` at both sides to the middle.
pub fn levels(thickness: f64, count: usize, first: Option<f64>) -> Result<Vec<f64>, BlockError> {
    let uniform: Vec<f64> = (0..=count)
        .map(|k| thickness * k as f64 / count as f64)
        .collect();
    let Some(first) = first else {
        return Ok(uniform);
    };
    if count < 3 {
        return Err(invalid(
            "mesh2d.extrude.first_height needs at least 3 layers over the thickness",
        ));
    }
    if first >= thickness / count as f64 {
        return Err(invalid(format!(
            "mesh2d.extrude.first_height {first} is not below the uniform layer height {}",
            thickness / count as f64
        )));
    }
    // heights first r^k from each side; the sum over all layers is the
    // thickness for one r > 1, found by bisection
    let half = count / 2;
    let total = |r: f64| {
        let side: f64 = (0..half).map(|k| first * r.powi(k as i32)).sum();
        let middle = if count % 2 == 1 {
            first * r.powi(half as i32)
        } else {
            0.0
        };
        2.0 * side + middle
    };
    let (mut lo, mut hi) = (1.0, 2.0);
    while total(hi) < thickness {
        hi *= 2.0;
        if hi > 1e6 {
            return Err(invalid(
                "mesh2d.extrude.first_height is too small for this many layers",
            ));
        }
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if total(mid) < thickness {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let r = 0.5 * (lo + hi);
    let mut heights: Vec<f64> = (0..count)
        .map(|k| first * r.powi(k.min(count - 1 - k) as i32))
        .collect();
    let sum: f64 = heights.iter().sum();
    for h in &mut heights {
        *h *= thickness / sum;
    }
    let mut out = vec![0.0];
    for h in heights {
        out.push(out[out.len() - 1] + h);
    }
    if let Some(last) = out.last_mut() {
        *last = thickness;
    }
    Ok(out)
}

/// The keys of a settings file (`koflcraft.mesh-settings`) that the 2D
/// mesher takes.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SectionSettings {
    pub size: Sizes,
    pub layers: Layers,
    pub mesh2d: Mesh2dSettings,
}

/// `size` of the settings, the keys of the 2D mesher.
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct Sizes {
    pub level: Option<Level>,
    pub min: Option<f64>,
    pub max: Option<f64>,
}

/// `layers` of the settings, the keys of the 2D mesher.
#[derive(Clone, Debug, Default, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct Layers {
    pub count: Option<usize>,
    pub first_height: Option<f64>,
    pub growth: Option<f64>,
    pub none_on: Vec<String>,
}

const SETTINGS_FORMAT: &str = "koflcraft.mesh-settings";
/// The newest version of the settings file that is read.
const SETTINGS_VERSION: u64 = 2;

impl SectionSettings {
    /// The settings a file of 2D blocks is meshed with, from the bytes of
    /// the `settings.json` beside it. A file that asks for something else
    /// than blocks in 2D is refused, as `kofl mesh` refuses it.
    pub fn of_blocks(bytes: &[u8]) -> Result<Self, BlockError> {
        #[derive(Deserialize)]
        struct File {
            #[serde(default)]
            format: Option<String>,
            #[serde(default)]
            format_version: Option<u64>,
            #[serde(default)]
            size: Sizes,
            #[serde(default)]
            layers: Layers,
            #[serde(default)]
            dimension: Option<Dimension>,
            #[serde(default)]
            mesh2d: Mesh2dSettings,
            #[serde(flatten)]
            rest: BTreeMap<String, Value>,
        }
        let mut file: File = serde_json::from_slice(bytes)
            .map_err(|e| invalid(format!("the settings of the blocks cannot be read: {e}")))?;
        if file.format.as_deref().is_some_and(|f| f != SETTINGS_FORMAT) {
            return Err(invalid(format!(
                "the settings of the blocks are not a file {SETTINGS_FORMAT}"
            )));
        }
        if file.format_version.is_some_and(|v| v > SETTINGS_VERSION) {
            return Err(invalid(format!(
                "the settings of the blocks have a version newer than {SETTINGS_VERSION}, the last one read here"
            )));
        }
        // what a 2D mesh does not use: the unit is the section's
        let known = ["units", "mesher", "output"];
        if let Some(key) = file.rest.keys().find(|k| !known.contains(&k.as_str())) {
            return Err(invalid(format!(
                "{key} in the settings of the blocks is not a key of the 2D mesher"
            )));
        }
        if file.dimension == Some(Dimension::Three) || file.mesh2d.cells == Some(Cells::Triangles) {
            return Err(invalid(
                "2D blocks are meshed in 2D and with quads only, and their settings ask for something else",
            ));
        }
        if file.mesh2d.quads == Some(Quads::Free) {
            return Err(invalid(
                "mesh2d.quads is \"free\" in the settings of the blocks, which asks for no blocks; take the key out",
            ));
        }
        file.mesh2d.cells = Some(Cells::Quads);
        Ok(Self {
            size: file.size,
            layers: file.layers,
            mesh2d: file.mesh2d,
        })
    }
}

/// What the settings come to for a section. `level` is the level asked for
/// on the command line; the settings' own is taken without it.
pub fn plan(
    section: &Section,
    s: &SectionSettings,
    level: Option<Level>,
) -> Result<Plan, BlockError> {
    let m = &s.mesh2d;
    positive("size.min", s.size.min)?;
    positive("size.max", s.size.max)?;
    positive("layers.first_height", s.layers.first_height)?;
    positive("mesh2d.cells_per_circle", m.cells_per_circle)?;
    positive("mesh2d.cells_across_gap", m.cells_across_gap)?;
    positive("mesh2d.extrude.thickness", m.extrude.thickness)?;
    positive("mesh2d.extrude.first_height", m.extrude.first_height)?;
    let growth_ok = |name: &str, g: Option<f64>| match g {
        Some(g) if !(g > 1.0 && g <= 2.0) => {
            Err(invalid(format!("{name} must be above 1 and at most 2")))
        }
        _ => Ok(()),
    };
    growth_ok("layers.growth", s.layers.growth)?;
    growth_ok("mesh2d.growth", m.growth)?;
    let curves = section.curves()?;
    let level = level.or(s.size.level).unwrap_or_default();
    let finer = 2.0 / level.factor();
    let mut notes = Vec::new();
    let (length, from) = basis(section, &curves);
    let max = s.size.max.unwrap_or(length / 8.0 / finer);
    let min = s.size.min.unwrap_or(max / 50.0);
    if min > max {
        return Err(invalid(format!("size.min {min} is above size.max {max}")));
    }
    let name_of = |name: &str| section.boundaries.iter().position(|b| b.name == name);
    let known = || {
        section
            .boundaries
            .iter()
            .map(|b| b.name.as_str())
            .collect::<Vec<_>>()
            .join(", ")
    };
    // the zones
    let mut zones = Vec::new();
    for (k, z) in m.zones.iter().enumerate() {
        let (shape, size) = match z {
            ZoneSettings::Box { min, max, size } => (
                Shape::Box {
                    min: *min,
                    max: *max,
                },
                *size,
            ),
            ZoneSettings::Circle {
                centre,
                radius,
                size,
            } => {
                positive("the radius of a zone", Some(*radius))?;
                (
                    Shape::Circle {
                        centre: *centre,
                        radius: *radius,
                    },
                    *size,
                )
            }
            ZoneSettings::Line {
                from,
                to,
                width,
                size,
            } => {
                positive("the width of a zone", Some(*width))?;
                (
                    Shape::Line {
                        a: *from,
                        b: *to,
                        width: *width,
                    },
                    *size,
                )
            }
            ZoneSettings::Wake {
                behind,
                direction,
                length,
                width,
                size,
            } => {
                let Some(b) = name_of(behind) else {
                    return Err(invalid(format!(
                        "mesh2d.zones[{k}].behind: the section has no boundary {behind}; it has {}",
                        known()
                    )));
                };
                positive("the length of a wake zone", Some(*length))?;
                positive("the width of a wake zone", *width)?;
                let d = direction.unwrap_or([1.0, 0.0]);
                let l = d[0].hypot(d[1]);
                if !(l > 0.0 && l.is_finite()) {
                    return Err(invalid(format!(
                        "mesh2d.zones[{k}].direction has no length"
                    )));
                }
                let d = [d[0] / l, d[1] / l];
                // the body along and across the direction
                let (mut along, mut across) = (
                    [f64::INFINITY, f64::NEG_INFINITY],
                    [f64::INFINITY, f64::NEG_INFINITY],
                );
                for &[lp, e] in &section.boundaries[b].edges {
                    let c = &curves[lp][e];
                    for t in c.sample(1e-3 * c.length(), 0.0) {
                        let p = c.point(t);
                        let (a, x) = (p[0] * d[0] + p[1] * d[1], -p[0] * d[1] + p[1] * d[0]);
                        along = [along[0].min(a), along[1].max(a)];
                        across = [across[0].min(x), across[1].max(x)];
                    }
                }
                let middle = 0.5 * (across[0] + across[1]);
                let at = |a: f64| [a * d[0] - middle * d[1], a * d[1] + middle * d[0]];
                let width = width.unwrap_or(1.5 * (across[1] - across[0]));
                (
                    Shape::Line {
                        a: at(along[0]),
                        b: at(along[1] + length),
                        width,
                    },
                    *size,
                )
            }
        };
        positive("the size of a zone", Some(size))?;
        zones.push(Zone { shape, size });
    }
    let size = SizeOptions {
        max,
        min,
        per_circle: m.cells_per_circle.unwrap_or((24.0 * finer).round()),
        across_gap: m.cells_across_gap.unwrap_or((4.0 * finer).round()),
        growth: m.growth.unwrap_or(1.2),
        zones,
    };
    // the layers of each boundary
    for name in s.layers.none_on.iter().chain(m.walls.keys()) {
        if name_of(name).is_none() {
            return Err(invalid(format!(
                "the section has no boundary {name}; it has {}",
                known()
            )));
        }
    }
    let to_part = section.units.metres();
    let fluid = |y: &YPlus| -> Result<(f64, f64), BlockError> {
        positive("mesh2d.y_plus.speed", Some(y.speed))?;
        positive("mesh2d.y_plus.density", y.density)?;
        positive("mesh2d.y_plus.viscosity", y.viscosity)?;
        positive("mesh2d.y_plus.length", y.length)?;
        match (y.fluid.as_deref(), y.density, y.viscosity) {
            (None, Some(d), Some(v)) => Ok((d, v)),
            (Some("air"), None, None) => Ok((1.204, 1.825e-5)),
            (Some("water"), None, None) => Ok((998.2, 1.002e-3)),
            (Some(other), None, None) => Err(invalid(format!(
                "mesh2d.y_plus.fluid {other}: air and water are known; give density and viscosity for another fluid"
            ))),
            _ => Err(invalid(
                "mesh2d.y_plus needs either fluid (air, water) or density and viscosity",
            )),
        }
    };
    let default_count = match level {
        Level::Coarse => 5,
        Level::Medium => 7,
        Level::Fine => 10,
    };
    let mut layers = Vec::new();
    let mut estimates = Vec::new();
    for b in &section.boundaries {
        let own = m.walls.get(&b.name);
        let wall = b.role == PatchRole::Wall;
        if !wall && own.is_none() || s.layers.none_on.contains(&b.name) {
            if own.is_some() {
                return Err(invalid(format!(
                    "{} is in layers.none_on and in mesh2d.walls",
                    b.name
                )));
            }
            layers.push(None);
            continue;
        }
        let count = own
            .and_then(|w| w.count)
            .or(s.layers.count)
            .unwrap_or(default_count);
        if count == 0 {
            layers.push(None);
            continue;
        }
        let growth = own
            .and_then(|w| w.growth)
            .or(s.layers.growth)
            .unwrap_or(1.2);
        growth_ok("the growth of the layers", Some(growth))?;
        let target = own.and_then(|w| w.y_plus);
        positive("a y_plus", target)?;
        let mut from_y = |target: f64| -> Result<f64, BlockError> {
            let Some(y) = &m.y_plus else {
                return Err(invalid(format!(
                    "mesh2d.walls.{}.y_plus needs mesh2d.y_plus with the speed and the fluid",
                    b.name
                )));
            };
            let (density, viscosity) = fluid(y)?;
            let run = y.length.unwrap_or(length) * to_part;
            let (h, re) = wall_height(target, y.speed, density, viscosity, run);
            estimates.push(json!({
                "boundary": b.name,
                "y_plus": target,
                "first_height": h / to_part,
                "reynolds": re,
                "speed": y.speed,
                "density": density,
                "viscosity": viscosity,
                "length": run / to_part,
            }));
            Ok(h / to_part)
        };
        let first = match (own.and_then(|w| w.first_height), target) {
            (Some(_), Some(_)) => {
                return Err(invalid(format!(
                    "mesh2d.walls.{} has first_height and y_plus; one of them sets the first layer",
                    b.name
                )));
            }
            (Some(h), None) => {
                positive("a first_height", Some(h))?;
                h
            }
            (None, Some(t)) => from_y(t)?,
            (None, None) => match (
                s.layers.first_height,
                m.y_plus.as_ref().and_then(|y| y.target),
            ) {
                (Some(_), Some(_)) => {
                    return Err(invalid(
                        "layers.first_height and mesh2d.y_plus.target both set the first layer; keep one",
                    ));
                }
                (Some(h), None) => h,
                (None, Some(t)) => {
                    positive("mesh2d.y_plus.target", Some(t))?;
                    from_y(t)?
                }
                (None, None) => max / 25.0,
            },
        };
        layers.push(Some(LayerSpec {
            first,
            growth,
            count,
        }));
    }
    if !estimates.is_empty() {
        notes.push(
            "the first layer height is an estimate from the friction of a flat plate; check y+ in the solved flow"
                .to_owned(),
        );
    }
    // the extrude
    let e = &m.extrude;
    let thickness = match (e.thickness, section.thickness) {
        (Some(t), _) => t,
        (None, Some(t)) => t,
        (None, None) => {
            notes.push(format!(
                "the part is flat: the mesh is {max} thick, one largest cell (mesh2d.extrude.thickness sets it)"
            ));
            max
        }
    };
    let count = e.layers.unwrap_or(1);
    if count == 0 {
        return Err(invalid("mesh2d.extrude.layers must be at least 1"));
    }
    let sides = e.sides.unwrap_or_default();
    if e.first_height.is_some() && sides == Sides::Symmetry {
        return Err(invalid(
            "mesh2d.extrude.first_height grows the layers from walls at the two sides; set mesh2d.extrude.sides to walls",
        ));
    }
    let levels = levels(thickness, count, e.first_height)?;
    let fan_above = m.fan_above.unwrap_or(60.0);
    if !(fan_above > 0.0 && fan_above < 180.0) {
        return Err(invalid(
            "mesh2d.fan_above is an angle between 0 and 180 degrees",
        ));
    }
    let wall_layers = (
        s.layers.count.unwrap_or(default_count),
        match (
            s.layers.first_height,
            m.y_plus.as_ref().and_then(|y| y.target),
        ) {
            (Some(h), _) => Some(h),
            (None, Some(_)) => None,
            (None, None) => Some(max / 25.0),
        },
        s.layers.growth.unwrap_or(1.2),
    );
    let cells = m.cells.unwrap_or_default();
    let quads = m.quads.unwrap_or_default();
    if let Some(layout) = m.layout
        && layout != BlockLayout::default()
        && (cells, quads) != (Cells::Quads, Quads::Blocks)
    {
        notes.push(format!(
            "mesh2d.layout = \"{}\" was not used: it picks the layout of the blocks, and this mesh has no blocks (it takes mesh2d.cells = \"quads\" and mesh2d.quads = \"blocks\")",
            layout.name()
        ));
    }
    Ok(Plan {
        level,
        cells,
        quads,
        layout: m.layout,
        given: None,
        size,
        layers,
        fan_above: fan_above.to_radians(),
        fan_above_deg: fan_above,
        wall_layers,
        levels,
        sides,
        basis: json!({"length": length, "from": from, "level": level, "largest_cell": max, "smallest_cell": min}),
        y_plus: estimates,
        notes,
    })
}
