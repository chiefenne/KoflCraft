//! The generated test geometries of stage KE0: what `motion.build` takes
//! as `config`, and each case resolved into a stack of rings about the x
//! axis ([`mesh_algorithms::block::revolved`]) whose axial stations follow
//! one body.

use mesh_algorithms::block::revolved::{RingStack, StackFace};
use mesh_core::geometry::Vec3;
use mesh_io::handoff::PatchRole;
use serde::{Deserialize, Serialize};

use super::law::{Interpolation, Law, MotionInput, MotionLaw};
use super::{Limits, config_error};
use crate::EngineError;

/// Keep the cell layers of the layered zone near one thickness: an event
/// renews the mesh when a layer leaves `spacing / growth` to `spacing *
/// growth`.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Layers {
    /// The wanted thickness of a layer, m.
    pub spacing: f64,
    #[serde(default = "default_growth")]
    pub growth: f64,
    /// The fewest layers.
    #[serde(default = "default_min_layers")]
    pub min: usize,
}

/// How the hand-over of an event is computed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum TransferKind {
    /// Exact overlaps of cell layers along straight columns (stage KE0).
    #[default]
    Layers,
    /// Overlaps of general polyhedra (stage KE1, MOT-14).
    Polyhedral,
}

impl TransferKind {
    fn is_layers(&self) -> bool {
        *self == Self::Layers
    }
}

/// Another cross-section for every second mesh of the cycle (epochs 1, 3,
/// ...): the walls stay the same polygons, the cells inside differ, so an
/// event hands over between two meshes that share no interior face.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Alternate<R> {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radial_cells: Option<R>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub core_fraction: Option<f64>,
}

/// The part of the cycle in which a valve is closed: from the angle `from`
/// to the angle `to`, over the end of the period when `to` is the smaller
/// one.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ClosedRange {
    pub from: f64,
    pub to: f64,
}

impl ClosedRange {
    /// Whether the valve is closed at `theta` (at `from` it is, at `to` it
    /// is open again).
    pub fn holds(&self, theta: f64) -> bool {
        if self.from < self.to {
            theta >= self.from && theta < self.to
        } else {
            theta >= self.from || theta < self.to
        }
    }

    fn length(&self, period: f64) -> f64 {
        (self.to - self.from).rem_euclid(period)
    }
}

/// How far the law may move while the valve is closed, of its largest
/// value.
const AT_REST: f64 = 1e-12;

/// The seal of a case: which faces are cut while the valve is closed.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SealCase {
    pub name: &'static str,
    pub closed: ClosedRange,
    /// The cut runs through the layered zone between this band and the next
    /// one outward.
    pub band: usize,
    /// The walls on the inner and the outer side of the cut.
    pub patches: [&'static str; 2],
    /// The regions on the two sides, each with a patch that lies in it.
    pub regions: [(&'static str, &'static str); 2],
}

fn default_growth() -> f64 {
    1.5
}
fn default_min_layers() -> usize {
    2
}
fn default_period() -> f64 {
    360.0
}
fn default_overlap() -> f64 {
    2.0
}
fn default_certificate_step() -> f64 {
    5.0
}
fn default_event_step() -> f64 {
    1.0
}
fn default_core_fraction() -> f64 {
    0.6
}

macro_rules! defaults {
    ($($name:ident: $t:ty = $value:expr;)*) => {
        $(fn $name() -> $t { $value })*
    };
}

defaults! {
    bore: f64 = 0.086;
    stroke: f64 = 0.086;
    rod: f64 = 0.148;
    compression_ratio: f64 = 10.0;
    cylinder_core_cells: usize = 4;
    cylinder_radial_cells: usize = 4;
    stem_radius: f64 = 0.003;
    port_radius: f64 = 0.012;
    valve_radius: f64 = 0.016;
    pipe_radius: f64 = 0.025;
    port_length: f64 = 0.03;
    head_thickness: f64 = 0.004;
    pipe_length: f64 = 0.09;
    lift_min: f64 = 0.001;
    lift_max: f64 = 0.008;
    valve_core_cells: usize = 4;
    valve_radial_cells: [usize; 4] = [2, 4, 2, 4];
    port_cells: usize = 8;
    side_cells: usize = 2;
    below_cells: usize = 12;
}

/// The layers of the layered zone when neither `axial_cells` nor `layers`
/// is given.
const DEFAULT_CYLINDER_LAYERS: usize = 8;
const DEFAULT_GAP_LAYERS: usize = 4;

/// A closed cylinder from the head at x = 0 to a piston on a crank.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct CylinderPiston {
    #[serde(default = "bore")]
    pub bore: f64,
    #[serde(default = "stroke")]
    pub stroke: f64,
    #[serde(default = "rod")]
    pub rod: f64,
    #[serde(default)]
    pub pin_offset: f64,
    #[serde(default)]
    pub crank_offset: f64,
    /// (clearance + travel) / clearance: the head is flat, so the
    /// clearance height at top dead centre is travel / (ratio − 1). The
    /// travel is the stroke, a little more with an offset.
    #[serde(default = "compression_ratio")]
    pub compression_ratio: f64,
    /// Cells along a side of the core: a quarter of the cells around.
    #[serde(default = "cylinder_core_cells")]
    pub core_cells: usize,
    #[serde(default = "cylinder_radial_cells")]
    pub radial_cells: usize,
    #[serde(default = "default_core_fraction")]
    pub core_fraction: f64,
    /// Cell layers between head and piston; not with `layers`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axial_cells: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub layers: Option<Layers>,
    /// How an event hands over; `alternate` always takes `polyhedral`.
    #[serde(default, skip_serializing_if = "TransferKind::is_layers")]
    pub transfer: TransferKind,
    /// `radial_cells` and `core_fraction` of every second mesh.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alternate: Option<Alternate<usize>>,
    /// The law of the piston; the crank-slider of `stroke`, `rod`,
    /// `pin_offset` and `crank_offset` with top dead centre at 0 when
    /// absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub motion: Option<MotionInput>,
    #[serde(default = "default_period")]
    pub period: f64,
    /// How far before its start an epoch's mesh is certified, degrees.
    #[serde(default = "default_overlap")]
    pub overlap: f64,
    #[serde(default = "default_certificate_step")]
    pub certificate_step: f64,
    #[serde(default = "default_event_step")]
    pub event_step: f64,
    #[serde(default)]
    pub limits: Limits,
}

/// A pipe with a narrower port, a valve stem on the axis and a flat valve
/// head below the port exit.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ValveInPipe {
    #[serde(default = "stem_radius")]
    pub stem_radius: f64,
    #[serde(default = "port_radius")]
    pub port_radius: f64,
    #[serde(default = "valve_radius")]
    pub valve_radius: f64,
    #[serde(default = "pipe_radius")]
    pub pipe_radius: f64,
    /// From the inlet at x = 0 to the port exit (the seat plane).
    #[serde(default = "port_length")]
    pub port_length: f64,
    #[serde(default = "head_thickness")]
    pub head_thickness: f64,
    /// From the inlet to the outlet.
    #[serde(default = "pipe_length")]
    pub pipe_length: f64,
    /// Smallest and largest lift of the default law.
    #[serde(default = "lift_min")]
    pub lift_min: f64,
    #[serde(default = "lift_max")]
    pub lift_max: f64,
    #[serde(default = "valve_core_cells")]
    pub core_cells: usize,
    /// Radial cells of the four bands: inside the stem radius (below the
    /// valve only), stem to port, port to valve rim, valve rim to pipe.
    #[serde(default = "valve_radial_cells")]
    pub radial_cells: [usize; 4],
    #[serde(default = "default_core_fraction")]
    pub core_fraction: f64,
    #[serde(default = "port_cells")]
    pub port_cells: usize,
    /// Cell layers in the gap between seat and valve head; not with `layers`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap_cells: Option<usize>,
    #[serde(default = "side_cells")]
    pub side_cells: usize,
    #[serde(default = "below_cells")]
    pub below_cells: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub layers: Option<Layers>,
    /// How an event hands over; `alternate` always takes `polyhedral`.
    #[serde(default, skip_serializing_if = "TransferKind::is_layers")]
    pub transfer: TransferKind,
    /// `radial_cells` and `core_fraction` of every second mesh.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alternate: Option<Alternate<[usize; 4]>>,
    /// The part of the cycle in which the valve is closed: the gap at
    /// `lift_min` is cut along the edge of the port, and no gas passes
    /// (stage KE3). Without it the valve only comes near its seat.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub closed: Option<ClosedRange>,
    /// The lift law; a table with `cubic_periodic` through twelve points
    /// of a raised cosine from `lift_min` (at 0) to `lift_max` when absent.
    /// With `closed` a table with `monotone_cubic`: the raised cosine over
    /// the open part, `lift_min` over the closed one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub motion: Option<MotionInput>,
    #[serde(default = "default_period")]
    pub period: f64,
    #[serde(default = "default_overlap")]
    pub overlap: f64,
    #[serde(default = "default_certificate_step")]
    pub certificate_step: f64,
    #[serde(default = "default_event_step")]
    pub event_step: f64,
    #[serde(default)]
    pub limits: Limits,
}

/// The input of `motion.build`.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(tag = "case", rename_all = "snake_case")]
pub enum MotionConfig {
    CylinderPiston(CylinderPiston),
    ValveInPipe(ValveInPipe),
    /// Any geometry: mesh files and bodies (stage KE2).
    Mesh(super::general::MeshCase),
    /// Any geometry from one STL: the epoch planner picks the angles,
    /// moves the STL and meshes it (stage KE2b).
    Stl(super::plan::StlCase),
}

/// A case resolved: the stack, how its stations follow the body, and the
/// patch lists of the index.
pub(crate) struct Case {
    pub name: &'static str,
    pub body: &'static str,
    pub axis: Vec3,
    pub law: MotionLaw,
    pub period: f64,
    pub radii: Vec<f64>,
    pub radial_cells: Vec<usize>,
    pub core_cells: usize,
    pub core_fraction: f64,
    /// The stations where the law is 0.
    pub base_stations: Vec<f64>,
    /// Whether a station moves with the body (1) or stays (0).
    pub station_weights: Vec<f64>,
    pub active: Vec<Vec<bool>>,
    /// Axial cells of every zone; the layered zone's is the start value.
    pub axial_cells: Vec<usize>,
    pub layered_zone: usize,
    pub layers: Option<Layers>,
    pub transfer: TransferKind,
    /// `radial_cells` and `core_fraction` of the epochs 1, 3, ...
    pub alternate: Option<(Vec<usize>, f64)>,
    /// The valve closes (`closed`).
    pub seal: Option<SealCase>,
    pub patch_of: fn(StackFace) -> &'static str,
    /// Role of every patch, then the four lists.
    pub roles: Vec<(&'static str, PatchRole)>,
    pub body_patches: Vec<&'static str>,
    pub body_sliding: Vec<&'static str>,
    pub sliding: Vec<&'static str>,
    pub fixed: Vec<&'static str>,
    pub overlap: f64,
    pub certificate_step: f64,
    pub event_step: f64,
    pub limits: Limits,
}

fn cylinder_patch(face: StackFace) -> &'static str {
    match face {
        StackFace::Low { .. } => "head",
        StackFace::High { .. } => "piston",
        _ => "liner",
    }
}

fn valve_patch(face: StackFace) -> &'static str {
    match face {
        StackFace::Low { zone: 0, .. } => "inlet",
        StackFace::High { zone: 3, .. } => "outlet",
        StackFace::Outer { band: 3, .. } => "pipe_wall",
        StackFace::Outer { zone: 0, .. } => "port_wall",
        StackFace::Low { zone: 1, .. } => "seat",
        StackFace::Inner { band: 1, .. } => "valve_stem",
        _ => "valve_head",
    }
}

/// The closed part is a part of the cycle, and the valve rests in it: a
/// gap that changes its height while no gas can leave it is no closed
/// valve.
fn closed_part(closed: ClosedRange, period: f64) -> Result<(), EngineError> {
    let inside = |a: f64| a >= 0.0 && a < period;
    if inside(closed.from) && inside(closed.to) && closed.from != closed.to {
        Ok(())
    } else {
        Err(config_error(format!(
            "closed: from ({}) and to ({}) must be two different angles from 0 to below the period {period}",
            closed.from, closed.to
        )))
    }
}

fn at_rest(law: &Law, closed: ClosedRange, period: f64, step: f64) -> Result<(), EngineError> {
    let length = closed.length(period);
    let n = (length / step).ceil().max(1.0) as usize;
    let rest = law.s(closed.from);
    for i in 0..=n {
        let theta = closed.from + length * i as f64 / n as f64;
        let moved = (law.s(theta) - rest).abs();
        if moved.is_nan() || moved > AT_REST * law.largest() {
            return Err(config_error(format!(
                "closed: the valve moves by {moved:e} m from {} to {theta} degrees; its law must rest while it is closed (a table with a flat part and `monotone_cubic`)",
                closed.from
            )));
        }
    }
    Ok(())
}

fn positive(value: f64, what: &str) -> Result<(), EngineError> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(config_error(format!("{what} must be a positive number")))
    }
}

/// What both cases share.
struct Common<'a> {
    /// Whether `alternate` is given, and whether it changes anything.
    alternate: Option<bool>,
    layers: &'a Option<Layers>,
    fixed_cells: Option<usize>,
    cells_name: &'a str,
    period: f64,
    overlap: f64,
    certificate_step: f64,
    event_step: f64,
    limits: &'a Limits,
}

fn common(c: Common<'_>) -> Result<(), EngineError> {
    let Common {
        alternate,
        layers,
        fixed_cells,
        cells_name,
        period,
        overlap,
        certificate_step,
        event_step,
        limits,
    } = c;
    match alternate {
        Some(false) => {
            return Err(config_error(
                "alternate needs radial_cells or core_fraction: the cross-section of every second mesh",
            ));
        }
        Some(true) if layers.is_none() => {
            return Err(config_error(
                "alternate needs layers: without them the cycle has one mesh and no event",
            ));
        }
        _ => {}
    }
    positive(period, "period")?;
    positive(certificate_step, "certificate_step")?;
    positive(event_step, "event_step")?;
    if !(overlap.is_finite() && overlap >= 0.0 && overlap < period) {
        return Err(config_error(
            "overlap must be at least 0 and below the period",
        ));
    }
    if period / certificate_step > 100_000.0 || period / event_step > 1_000_000.0 {
        return Err(config_error(
            "certificate_step or event_step is too small for the period",
        ));
    }
    if let Some(l) = layers {
        if fixed_cells.is_some() {
            return Err(config_error(format!(
                "give {cells_name} (one mesh for the whole cycle) or layers (the mesh is renewed), not both"
            )));
        }
        positive(l.spacing, "layers.spacing")?;
        if !(l.growth.is_finite() && l.growth > 1.0) {
            return Err(config_error("layers.growth must be above 1"));
        }
        if l.min == 0 {
            return Err(config_error("layers.min must be at least 1"));
        }
    }
    if fixed_cells == Some(0) {
        return Err(config_error(format!("{cells_name} must be at least 1")));
    }
    check_limits(limits)
}

/// The limits of a configuration are numbers a mesh can meet.
pub(crate) fn check_limits(limits: &Limits) -> Result<(), EngineError> {
    let ok = limits.min_volume_ratio > 0.0
        && limits.min_volume_ratio <= 1.0
        && limits.max_non_orthogonality_deg > 0.0
        && limits.max_non_orthogonality_deg < 90.0
        && limits.max_aspect_ratio >= 1.0
        && limits.max_boundary_deviation >= 0.0
        && limits.closure > 0.0;
    if !ok {
        return Err(config_error(
            "limits: min_volume_ratio must lie in 0 to 1, max_non_orthogonality_deg in 0 to 90, max_aspect_ratio at least 1, max_boundary_deviation at least 0, closure above 0",
        ));
    }
    Ok(())
}

impl MotionConfig {
    /// The case with every default written out, for the index.
    pub fn resolved(&self) -> Self {
        let mut config = self.clone();
        match &mut config {
            Self::CylinderPiston(c) => {
                if c.alternate.is_some() {
                    c.transfer = TransferKind::Polyhedral;
                }
                if c.layers.is_none() && c.axial_cells.is_none() {
                    c.axial_cells = Some(DEFAULT_CYLINDER_LAYERS);
                }
                if c.motion.is_none() {
                    c.motion = Some(MotionInput::CrankSlider {
                        stroke: c.stroke,
                        rod: c.rod,
                        pin_offset: c.pin_offset,
                        crank_offset: c.crank_offset,
                        tdc: 0.0,
                    });
                }
            }
            Self::ValveInPipe(v) => {
                if v.alternate.is_some() {
                    v.transfer = TransferKind::Polyhedral;
                }
                if v.layers.is_none() && v.gap_cells.is_none() {
                    v.gap_cells = Some(DEFAULT_GAP_LAYERS);
                }
                if let (None, Some(closed)) = (&v.motion, v.closed) {
                    // thirteen points over the open part, both ends at rest
                    let n = 12;
                    let open = v.period - closed.length(v.period);
                    let mut knots: Vec<(f64, f64)> = (0..=n)
                        .map(|k| {
                            let part = k as f64 / n as f64;
                            let rise = if k == 0 || k == n {
                                0.0
                            } else {
                                0.5 * (1.0 - (std::f64::consts::TAU * part).cos())
                            };
                            let theta = if k == n {
                                closed.from
                            } else {
                                (closed.to + open * part).rem_euclid(v.period)
                            };
                            (theta, v.lift_min + (v.lift_max - v.lift_min) * rise)
                        })
                        .collect();
                    knots.sort_by(|a, b| a.0.total_cmp(&b.0));
                    let (theta, s) = knots.into_iter().unzip();
                    v.motion = Some(MotionInput::Table {
                        theta,
                        s,
                        interpolation: Interpolation::MonotoneCubic,
                    });
                }
                if v.motion.is_none() {
                    let n = 12;
                    let theta: Vec<f64> = (0..n).map(|k| v.period * k as f64 / n as f64).collect();
                    let s = (0..n)
                        .map(|k| {
                            let angle = std::f64::consts::TAU * k as f64 / n as f64;
                            v.lift_min + (v.lift_max - v.lift_min) * 0.5 * (1.0 - angle.cos())
                        })
                        .collect();
                    v.motion = Some(MotionInput::Table {
                        theta,
                        s,
                        interpolation: Interpolation::CubicPeriodic,
                    });
                }
            }
            Self::Mesh(_) | Self::Stl(_) => {}
        }
        config
    }

    /// Check the configuration and resolve it into its stack.
    pub(crate) fn case(&self) -> Result<Case, EngineError> {
        match self.resolved() {
            Self::Mesh(_) => Err(config_error(
                "the mesh case reads mesh files: it is built by motion::build_mesh",
            )),
            Self::Stl(_) => Err(config_error(
                "the stl case meshes an STL at every planned angle: it is built by motion::plan",
            )),
            Self::CylinderPiston(c) => {
                common(Common {
                    alternate: c
                        .alternate
                        .as_ref()
                        .map(|a| a.radial_cells.is_some() || a.core_fraction.is_some()),
                    layers: &c.layers,
                    fixed_cells: c.axial_cells,
                    cells_name: "axial_cells",
                    period: c.period,
                    overlap: c.overlap,
                    certificate_step: c.certificate_step,
                    event_step: c.event_step,
                    limits: &c.limits,
                })?;
                positive(c.bore, "bore")?;
                positive(c.stroke, "stroke")?;
                if !(c.compression_ratio.is_finite() && c.compression_ratio > 1.0) {
                    return Err(config_error("compression_ratio must be above 1"));
                }
                let Some(law) = c.motion else {
                    return Err(config_error("the cylinder has no motion law"));
                };
                let law = law
                    .to_file()
                    .map_err(|e| config_error(format!("motion: {e}")))?;
                // the piston is `clearance` from the head at top dead
                // centre, where the law is `top` (0 without an offset)
                let (top, bottom) = Law::new(&law, c.period)
                    .map_err(|e| config_error(format!("motion: {e}")))?
                    .dead_centres()
                    .unwrap_or((0.0, -c.stroke));
                let clearance = (top - bottom) / (c.compression_ratio - 1.0);
                Ok(Case {
                    name: "cylinder_piston",
                    body: "piston",
                    axis: Vec3::new(-1.0, 0.0, 0.0),
                    law,
                    period: c.period,
                    radii: vec![0.5 * c.bore],
                    radial_cells: vec![c.radial_cells],
                    core_cells: c.core_cells,
                    core_fraction: c.core_fraction,
                    base_stations: vec![0.0, clearance + top],
                    station_weights: vec![0.0, 1.0],
                    active: vec![vec![true]],
                    axial_cells: vec![c.axial_cells.unwrap_or(1)],
                    layered_zone: 0,
                    layers: c.layers,
                    transfer: c.transfer,
                    alternate: c.alternate.map(|a| {
                        (
                            vec![a.radial_cells.unwrap_or(c.radial_cells)],
                            a.core_fraction.unwrap_or(c.core_fraction),
                        )
                    }),
                    seal: None,
                    patch_of: cylinder_patch,
                    roles: vec![
                        ("head", PatchRole::Wall),
                        ("piston", PatchRole::Wall),
                        ("liner", PatchRole::Wall),
                    ],
                    body_patches: vec!["piston"],
                    body_sliding: vec![],
                    sliding: vec!["liner"],
                    fixed: vec!["head"],
                    overlap: c.overlap,
                    certificate_step: c.certificate_step,
                    event_step: c.event_step,
                    limits: c.limits,
                })
            }
            Self::ValveInPipe(v) => {
                common(Common {
                    alternate: v
                        .alternate
                        .as_ref()
                        .map(|a| a.radial_cells.is_some() || a.core_fraction.is_some()),
                    layers: &v.layers,
                    fixed_cells: v.gap_cells,
                    cells_name: "gap_cells",
                    period: v.period,
                    overlap: v.overlap,
                    certificate_step: v.certificate_step,
                    event_step: v.event_step,
                    limits: &v.limits,
                })?;
                if let Some(closed) = v.closed {
                    closed_part(closed, v.period)?;
                }
                positive(v.stem_radius, "stem_radius")?;
                positive(v.port_length, "port_length")?;
                positive(v.head_thickness, "head_thickness")?;
                if !(v.port_radius > v.stem_radius
                    && v.valve_radius > v.port_radius
                    && v.pipe_radius > v.valve_radius
                    && v.pipe_radius.is_finite())
                {
                    return Err(config_error(
                        "the radii must rise: stem_radius < port_radius < valve_radius < pipe_radius",
                    ));
                }
                if !(v.lift_min > 0.0 && v.lift_max >= v.lift_min && v.lift_max.is_finite()) {
                    return Err(config_error(
                        "lift_min must be positive and lift_max not below it; a valve that closes rests at lift_min (`closed`), its lift is never 0",
                    ));
                }
                if !(v.pipe_length.is_finite() && v.pipe_length > v.port_length + v.head_thickness)
                {
                    return Err(config_error(
                        "pipe_length must be longer than port_length + head_thickness",
                    ));
                }
                let Some(law) = v.motion else {
                    return Err(config_error("the valve has no motion law"));
                };
                let law = law
                    .to_file()
                    .map_err(|e| config_error(format!("motion: {e}")))?;
                if let Some(closed) = v.closed {
                    let law = Law::new(&law, v.period)
                        .map_err(|e| config_error(format!("motion: {e}")))?;
                    at_rest(&law, closed, v.period, v.event_step)?;
                }
                let seat = v.port_length;
                Ok(Case {
                    name: "valve_in_pipe",
                    body: "valve",
                    axis: Vec3::new(1.0, 0.0, 0.0),
                    law,
                    period: v.period,
                    radii: vec![v.stem_radius, v.port_radius, v.valve_radius, v.pipe_radius],
                    radial_cells: v.radial_cells.to_vec(),
                    core_cells: v.core_cells,
                    core_fraction: v.core_fraction,
                    base_stations: vec![0.0, seat, seat, seat + v.head_thickness, v.pipe_length],
                    station_weights: vec![0.0, 0.0, 1.0, 1.0, 0.0],
                    active: vec![
                        vec![false, true, false, false],
                        vec![false, true, true, true],
                        vec![false, false, false, true],
                        vec![true, true, true, true],
                    ],
                    axial_cells: vec![
                        v.port_cells,
                        v.gap_cells.unwrap_or(1),
                        v.side_cells,
                        v.below_cells,
                    ],
                    layered_zone: 1,
                    layers: v.layers,
                    transfer: v.transfer,
                    alternate: v.alternate.map(|a| {
                        (
                            a.radial_cells.unwrap_or(v.radial_cells).to_vec(),
                            a.core_fraction.unwrap_or(v.core_fraction),
                        )
                    }),
                    seal: v.closed.map(|closed| SealCase {
                        name: "seat",
                        closed,
                        // the edge of the port: the radius every mesh of the
                        // cycle has a line of faces on
                        band: 1,
                        patches: ["seat_port", "seat_pipe"],
                        regions: [("port", "inlet"), ("pipe", "outlet")],
                    }),
                    patch_of: valve_patch,
                    roles: vec![
                        ("inlet", PatchRole::Inlet),
                        ("outlet", PatchRole::Outlet),
                        ("port_wall", PatchRole::Wall),
                        ("seat", PatchRole::Wall),
                        ("pipe_wall", PatchRole::Wall),
                        ("valve_stem", PatchRole::Wall),
                        ("valve_head", PatchRole::Wall),
                    ],
                    body_patches: vec!["valve_head"],
                    body_sliding: vec!["valve_stem"],
                    sliding: vec!["pipe_wall"],
                    fixed: vec!["inlet", "port_wall", "seat", "outlet"],
                    overlap: v.overlap,
                    certificate_step: v.certificate_step,
                    event_step: v.event_step,
                    limits: v.limits,
                })
            }
        }
    }
}

impl Case {
    /// The stations when the law has the value `s`.
    pub fn stations(&self, s: f64) -> Vec<f64> {
        let step = s * self.axis.x;
        self.base_stations
            .iter()
            .zip(&self.station_weights)
            .map(|(x, w)| x + w * step)
            .collect()
    }

    /// The stack of epoch `epoch` at the law value `s` with `layers` cells
    /// in the layered zone. The epochs 1, 3, ... have the cross-section of
    /// `alternate` when that is given.
    pub fn stack(&self, s: f64, layers: usize, epoch: usize) -> RingStack {
        let mut axial_cells = self.axial_cells.clone();
        axial_cells[self.layered_zone] = layers;
        let (radial_cells, core_fraction) = match &self.alternate {
            Some((cells, fraction)) if epoch % 2 == 1 => (cells.clone(), *fraction),
            _ => (self.radial_cells.clone(), self.core_fraction),
        };
        RingStack {
            radii: self.radii.clone(),
            radial_cells,
            core_cells: self.core_cells,
            core_fraction,
            stations: self.stations(s),
            axial_cells,
            active: self.active.clone(),
        }
    }

    /// The height of the layered zone at the law value `s`.
    pub fn layered_height(&self, s: f64) -> f64 {
        let x = self.stations(s);
        x[self.layered_zone + 1] - x[self.layered_zone]
    }

    /// The role of a patch.
    pub fn role(&self, name: &str) -> PatchRole {
        self.roles
            .iter()
            .find(|(n, _)| *n == name)
            .map_or(PatchRole::Wall, |(_, r)| *r)
    }

    /// The checked law.
    pub fn law(&self) -> Result<Law, EngineError> {
        Law::new(&self.law, self.period).map_err(|e| config_error(format!("motion: {e}")))
    }
}
