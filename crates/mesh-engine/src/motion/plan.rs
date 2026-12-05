//! The epoch planner (stage KE2b): a motion bundle of any geometry from
//! one closed STL. The planner moves the STL to an angle of the cycle
//! ([`super::stl`]), has it meshed (by `kofl mesh`, through a callback the
//! tool layer gives), gives every node its weights, and moves the mesh
//! through the cycle without flow until a limit of the certificate breaks
//! (the limits raised to the stored mesh, MOT-20). There the epoch ends
//! and the next mesh starts. The meshes, the certificate and the overlaps
//! of every event are then written as for meshes given by the engineer
//! ([`super::general`]).
//!
//! Two ways to place a mesh in its epoch (`plan.placement`), benchmarked
//! in `research/motion-epoch-planner.md`:
//!
//! * `start`: every mesh is stored where its epoch starts and serves
//!   forward until a limit breaks (the sequential meshes of Lucchini,
//!   Fiocco, Torelli & D'Errico 2014).
//! * `both_ways`: a mesh is stored ahead of where its epoch starts, so it
//!   serves the angles before its rest as well as those after it: a mesh
//!   lives longer towards one side (a valve that opens) than towards the
//!   other (one that closes), and stored where the gap is smallest it uses
//!   both. Where the angle is guessed too far ahead, the mesh is built
//!   again nearer.

use std::time::Instant;

use mesh_io::MeshDirectory;
use mesh_io::handoff::HandoffMesh;
use mesh_io::motion::read_mesh;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use super::general::{Built, Common, MeshBody, travel, write_bundle};
use super::law::Law;
use super::stl::StlMotion;
use super::weights::{MovedMesh, WeightMethod};
use super::{Body, LawCheck, Limits, MotionConfig, config_error};
use crate::patches::PatchMap;
use crate::{EngineError, ErrorCode};

/// Meshes one plan may build at most (every mesh tried, also those not
/// used).
const MAX_MESHES: usize = 400;
/// How often a mesh stored ahead (`both_ways`) is built again nearer
/// before the planner stores the mesh at the start of its epoch.
const RETRIES: usize = 2;

fn default_period() -> f64 {
    360.0
}
fn default_overlap() -> f64 {
    2.0
}
fn default_certificate_step() -> f64 {
    5.0
}
fn default_step() -> f64 {
    1.0
}
fn default_max_meshes() -> usize {
    100
}

/// Where a mesh is stored in its epoch.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Placement {
    /// At the start of its epoch; it serves forward.
    Start,
    /// Ahead of the start, so that it serves both ways (the default:
    /// fewer epochs, so fewer hand-overs, at about the same build time).
    #[default]
    BothWays,
}

/// The rest angle and the start of one epoch of a plan.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PlannedEpoch {
    pub rest: f64,
    pub start: f64,
}

/// How the planner works (`plan` of the configuration).
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PlanOptions {
    /// The step of the march through the cycle, degrees: an epoch ends on
    /// a multiple of it after the stored angle of the STL.
    #[serde(default = "default_step")]
    pub step: f64,
    #[serde(default)]
    pub placement: Placement,
    /// The longest epoch, degrees (none: as long as the limits allow).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_epoch: Option<f64>,
    /// The most meshes the planner may build, also those it does not use.
    #[serde(default = "default_max_meshes")]
    pub max_meshes: usize,
    /// A plan made before: the rest and the start of every epoch. With it
    /// the planner does not search; it meshes the STL at these angles.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub epochs: Option<Vec<PlannedEpoch>>,
}

impl Default for PlanOptions {
    fn default() -> Self {
        Self {
            step: default_step(),
            placement: Placement::default(),
            max_epoch: None,
            max_meshes: default_max_meshes(),
            epochs: None,
        }
    }
}

/// `motion.build` with `"case": "stl"`.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct StlCase {
    /// The closed STL of the domain, with every body where its law puts
    /// it at `rest`.
    pub geometry: String,
    /// The patch map of the STL (`koflcraft.patch-map`); left out: the
    /// one beside the STL, as for `kofl mesh`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub patches: Option<String>,
    /// The settings of `kofl mesh` (`koflcraft.mesh-settings`) for every
    /// mesh of the cycle.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub settings: Option<String>,
    /// The angle of the cycle the STL shows, degrees; the cycle starts here.
    #[serde(default)]
    pub rest: f64,
    pub bodies: Vec<MeshBody>,
    #[serde(default)]
    pub sliding_patches: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fixed_patches: Option<Vec<String>>,
    #[serde(default)]
    pub weights: WeightMethod,
    #[serde(default = "default_period")]
    pub period: f64,
    #[serde(default = "default_overlap")]
    pub overlap: f64,
    #[serde(default = "default_certificate_step")]
    pub certificate_step: f64,
    #[serde(default)]
    pub limits: Limits,
    #[serde(default)]
    pub plan: PlanOptions,
}

/// A mesh the planner asks the mesher for: the STL moved to `theta` and
/// its patch map. `index` counts every mesh of the plan from 0.
pub struct EpochMesh<'a> {
    pub index: usize,
    pub theta: f64,
    pub stl: &'a [u8],
    pub map: &'a PatchMap,
}

/// The mesher of the planner: the bytes of the mesh file of an STL (as
/// `kofl mesh` writes `foehncraft.vtkhdf`), and what to report of it
/// (where it was written, for example); or why it failed.
pub type Mesher<'m> = dyn FnMut(EpochMesh<'_>) -> Result<(Vec<u8>, Value), String> + 'm;

fn finite_positive(value: f64, what: &str) -> Result<(), EngineError> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(config_error(format!("{what} must be a positive number")))
    }
}

impl StlCase {
    /// Check what can be checked without the files.
    pub fn check(&self) -> Result<(), EngineError> {
        if self.bodies.is_empty() {
            return Err(config_error("bodies must name at least one body"));
        }
        finite_positive(self.period, "period")?;
        finite_positive(self.certificate_step, "certificate_step")?;
        finite_positive(self.plan.step, "plan.step")?;
        if !self.rest.is_finite() {
            return Err(config_error("rest must be a number"));
        }
        if self.plan.step > self.period / 4.0 {
            return Err(config_error(
                "plan.step must be at most a quarter of the period",
            ));
        }
        if !(self.overlap.is_finite() && self.overlap >= 0.0 && self.overlap < self.period / 4.0) {
            return Err(config_error(
                "overlap must be at least 0 and below a quarter of the period",
            ));
        }
        if let Some(m) = self.plan.max_epoch
            && !(m.is_finite() && m > self.overlap + self.plan.step)
        {
            return Err(config_error(
                "plan.max_epoch must be longer than overlap plus plan.step",
            ));
        }
        if self.plan.max_meshes == 0 || self.plan.max_meshes > MAX_MESHES {
            return Err(config_error(format!(
                "plan.max_meshes must lie between 1 and {MAX_MESHES}"
            )));
        }
        if let Some(epochs) = &self.plan.epochs {
            if epochs.is_empty() || epochs.len() > self.plan.max_meshes {
                return Err(config_error(
                    "plan.epochs must hold between 1 and plan.max_meshes epochs",
                ));
            }
            let end = epochs[0].start + self.period;
            for (k, e) in epochs.iter().enumerate() {
                let next = epochs.get(k + 1).map_or(end, |n| n.start);
                if !(e.start.is_finite() && e.rest.is_finite())
                    || next <= e.start
                    || e.rest < e.start - self.overlap
                    || e.rest > next
                {
                    return Err(config_error(
                        "plan.epochs: the starts must rise within one period, and every rest must lie between its start less the overlap and the next start",
                    ));
                }
            }
        }
        let mut names: Vec<&str> = self.bodies.iter().map(|b| b.name.as_str()).collect();
        names.sort_unstable();
        if names.windows(2).any(|w| w[0] == w[1]) || names.iter().any(|n| n.is_empty()) {
            return Err(config_error("every body needs a name of its own"));
        }
        for b in &self.bodies {
            let a = b.axis;
            let length = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
            if !(length.is_finite() && (length - 1.0).abs() < 1e-9) {
                return Err(config_error(format!(
                    "the axis of {} must be a unit vector",
                    b.name
                )));
            }
            if b.patches.is_empty() {
                return Err(config_error(format!(
                    "the body {} needs at least one patch that moves with it",
                    b.name
                )));
            }
        }
        self.weights.method()?;
        super::cases::check_limits(&self.limits)
    }

    /// The bodies of the index with the check values of their laws.
    fn bodies(&self) -> Result<(Vec<Body>, Vec<Law>), EngineError> {
        let mut bodies = Vec::new();
        let mut laws = Vec::new();
        for b in &self.bodies {
            let motion = b
                .motion
                .to_file()
                .map_err(|e| config_error(format!("the motion of {}: {e}", b.name)))?;
            let law = Law::new(&motion, self.period)
                .map_err(|e| config_error(format!("the motion of {}: {e}", b.name)))?;
            let (theta, s) = law.check_values();
            bodies.push(Body {
                name: b.name.clone(),
                patches: b.patches.clone(),
                sliding_patches: b.sliding_patches.clone(),
                axis: b.axis,
                motion,
                check: LawCheck { theta, s },
            });
            laws.push(law);
        }
        Ok((bodies, laws))
    }

    /// The fixed patches: those given, or every patch of the map that no
    /// other list names.
    fn fixed(&self, map: &PatchMap) -> Vec<String> {
        if let Some(fixed) = &self.fixed_patches {
            return fixed.clone();
        }
        map.patches
            .iter()
            .map(|p| p.name.clone())
            .filter(|name| {
                !self.sliding_patches.contains(name)
                    && !self
                        .bodies
                        .iter()
                        .any(|b| b.patches.contains(name) || b.sliding_patches.contains(name))
            })
            .collect()
    }
}

/// One mesh of the plan: built at `theta`, with what it took.
struct Candidate {
    moved: MovedMesh,
    theta: f64,
    row: Value,
}

/// The planner's state over one cycle.
struct Planner<'p, 'm> {
    case: &'p StlCase,
    bodies: &'p [Body],
    laws: &'p [Law],
    motion: &'p StlMotion,
    fixed: &'p [String],
    mesher: &'p mut Mesher<'m>,
    /// One row per mesh built, used or not.
    rows: Vec<Value>,
    seconds: Seconds,
}

/// Where the time of a plan went.
#[derive(Default)]
struct Seconds {
    mesh: f64,
    weights: f64,
    march: f64,
}

/// How far a march went.
struct March {
    /// The farthest angle where every limit holds.
    reached: f64,
    /// The first angle that breaks a limit, and the limit.
    broken: Option<(f64, String)>,
}

impl Planner<'_, '_> {
    /// Mesh the STL moved to `theta` and give the mesh its weights; the
    /// inner error is a mesh that `kofl mesh` could not make there (the
    /// planner may try a neighbouring angle).
    fn mesh_at(&mut self, theta: f64) -> Result<Result<Candidate, String>, EngineError> {
        let index = self.rows.len();
        if index >= self.case.plan.max_meshes {
            return Err(config_error(format!(
                "the plan needs more than plan.max_meshes = {} meshes (reached at theta = {theta}). Raise plan.max_meshes, or allow more motion per mesh (limits)",
                self.case.plan.max_meshes
            )));
        }
        let d = travel(self.laws, self.case.rest, theta);
        let (stl, map) = self.motion.write(&d);
        let clock = Instant::now();
        let (bytes, about) = match (self.mesher)(EpochMesh {
            index,
            theta,
            stl: &stl,
            map: &map,
        }) {
            Ok(made) => made,
            Err(why) => {
                self.seconds.mesh += clock.elapsed().as_secs_f64();
                self.rows
                    .push(json!({"mesh": index, "theta": theta, "failed": why}));
                return Ok(Err(why));
            }
        };
        let mesh: HandoffMesh = read_mesh(&bytes)
            .map_err(|e| {
                EngineError::new(
                    ErrorCode::GenerationFailed,
                    format!("the mesh at theta = {theta}: {e}"),
                )
            })?
            .mesh;
        let mesh_seconds = clock.elapsed().as_secs_f64();
        let clock = Instant::now();
        let cells = mesh.cell_count();
        let moved = MovedMesh::new(
            mesh,
            self.bodies,
            &self.case.sliding_patches,
            self.fixed,
            &self.case.weights,
        )
        .map_err(|e| {
            EngineError::new(
                e.code,
                format!("the mesh at theta = {theta}: {}", e.message),
            )
        })?;
        let weights_seconds = clock.elapsed().as_secs_f64();
        self.seconds.mesh += mesh_seconds;
        self.seconds.weights += weights_seconds;
        let limits = moved.limits(&self.case.limits);
        let row = json!({
            "mesh": index,
            "theta": theta,
            "cells": cells,
            "mesher": about,
            "limits": {"max_non_orthogonality_deg": limits.max_non_orthogonality_deg,
                       "max_aspect_ratio": limits.max_aspect_ratio},
            "seconds": {"mesh": mesh_seconds, "weights": weights_seconds},
        });
        self.rows.push(row.clone());
        Ok(Ok(Candidate { moved, theta, row }))
    }

    /// Move the mesh stored at `rest` from `from` towards `to` in steps
    /// of `plan.step`, `to` itself last; stop at the first angle that
    /// breaks a limit.
    fn march(&mut self, c: &mut Candidate, from: f64, to: f64) -> March {
        let clock = Instant::now();
        let step = self.case.plan.step;
        let span = to - from;
        let n = (span.abs() / step - 1e-9).ceil().max(0.0) as usize;
        let mut reached = from;
        let mut broken = None;
        for i in 1..=n {
            let theta = if i == n {
                to
            } else {
                from + span.signum() * step * i as f64
            };
            let q = c
                .moved
                .quality(&travel(self.laws, c.theta, theta), &self.case.limits);
            if let Some(problem) = q.problem {
                broken = Some((theta, problem));
                break;
            }
            reached = theta;
        }
        c.moved
            .quality(&vec![0.0; self.laws.len()], &self.case.limits);
        self.seconds.march += clock.elapsed().as_secs_f64();
        March { reached, broken }
    }

    /// Note on the row of mesh `c` what became of it.
    fn note(&mut self, c: &Candidate, what: Value) {
        if let Some(index) = c.row["mesh"].as_u64()
            && let Some(row) = self.rows.get_mut(index as usize)
        {
            row["use"] = what;
        }
    }
}

/// An epoch the planner keeps.
struct Kept {
    candidate: Candidate,
    start: f64,
    end: f64,
}

/// Plan the epochs of the cycle by marching.
fn search(p: &mut Planner<'_, '_>) -> Result<Vec<Kept>, EngineError> {
    let case = p.case;
    let step = case.plan.step;
    let begin = case.rest;
    let finish = begin + case.period;
    let near = 1e-9 * step;
    let mut kept: Vec<Kept> = Vec::new();
    // the measured life of the last mesh stored ahead, towards earlier angles
    let mut back_life: Option<f64> = None;
    let mut start = begin;
    let mut retreats = 0;
    loop {
        // the mesh of this epoch and its rest
        let mut candidate = None;
        if case.plan.placement == Placement::BothWays && !kept.is_empty() {
            let mut guess = back_life.unwrap_or(0.0);
            for _ in 0..RETRIES {
                // ahead of the start by what the last mesh lived back,
                // less the overlap, on the grid of the march
                let ahead = ((guess - case.overlap) / step).floor() * step;
                if ahead < step {
                    break;
                }
                let rest = (start + ahead).min(finish);
                let Ok(mut c) = p.mesh_at(rest)? else {
                    // no mesh there: one a step nearer
                    guess -= step;
                    continue;
                };
                let back = p.march(&mut c, rest, start - case.overlap);
                if back.broken.is_none() {
                    // how far back it would live, for the next guess
                    let further = p.march(
                        &mut c,
                        start - case.overlap,
                        start - case.overlap - (rest - start).max(step),
                    );
                    back_life = Some(rest - further.reached);
                    candidate = Some(c);
                    break;
                }
                let lived = rest - back.reached;
                p.note(
                    &c,
                    json!({"kept": false, "why": format!("stored {ahead} degrees ahead of the start at {start}, it lives back only to {} degrees: {}", back.reached, back.broken.map(|b| b.1).unwrap_or_default())}),
                );
                guess = lived * 0.9;
            }
        }
        let mut c = match candidate {
            Some(c) => c,
            None => {
                // a mesh at the start; where kofl mesh cannot make one, or
                // the mesh breaks a limit within the overlap, the previous
                // epoch ends a step earlier, if it can
                let made = p.mesh_at(start)?;
                let trouble = match made {
                    Err(why) => Some((
                        start,
                        format!("kofl mesh could not mesh the STL there: {why}"),
                        None,
                    )),
                    Ok(mut c) => {
                        let back = p.march(&mut c, start, start - case.overlap);
                        match back.broken {
                            Some((theta, problem)) => Some((theta, problem, Some(c))),
                            None => {
                                candidate = Some(c);
                                None
                            }
                        }
                    }
                };
                if let Some((theta, problem, c)) = trouble {
                    let Some(last) = kept.last_mut() else {
                        return Err(config_error(format!(
                            "the STL as it is (theta = {start}): {problem} (at theta = {theta}, the overlap reaches {} degrees back). Check the STL and the mesh settings, or give a smaller overlap",
                            case.overlap
                        )));
                    };
                    // back through the whole previous epoch, if need be:
                    // kofl mesh fails at single angles, a few apart
                    let earlier = last.end - step;
                    if earlier <= last.start + case.overlap {
                        return Err(config_error(format!(
                            "no epoch can start at theta = {start} or the {retreats} steps before it, back to the start of the previous epoch at {}: {problem} (at theta = {theta})",
                            last.start
                        )));
                    }
                    retreats += 1;
                    if let Some(c) = &c {
                        p.note(c, json!({"kept": false, "why": format!("breaks a limit at theta = {theta}, inside the overlap: the event moves back to {earlier}")}));
                    }
                    last.end = earlier;
                    if let Some(index) = last.candidate.row["mesh"].as_u64()
                        && let Some(row) = p.rows.get_mut(index as usize)
                    {
                        row["use"]["end"] = json!(earlier);
                        row["use"]["ended_by"] = json!(format!(
                            "the next epoch could not start later: {problem} (at theta = {theta})"
                        ));
                    }
                    start = earlier;
                    continue;
                }
                let Some(mut c) = candidate.take() else {
                    return Err(config_error("the planner lost its mesh"));
                };
                if case.plan.placement == Placement::BothWays {
                    let further = p.march(
                        &mut c,
                        start - case.overlap,
                        start - case.overlap - 30.0 * step,
                    );
                    back_life = Some(start - further.reached);
                }
                c
            }
        };
        retreats = 0;
        let rest = c.theta;
        let limit = case
            .plan
            .max_epoch
            .map_or(finish, |m| (start + m).min(finish));
        let ahead = if rest >= limit - near {
            March {
                reached: limit,
                broken: None,
            }
        } else {
            p.march(&mut c, rest, limit)
        };
        let end = ahead.reached;
        if end - start < step - near || end <= start + case.overlap {
            return Err(config_error(format!(
                "the mesh stored at theta = {rest} keeps its limits only to theta = {end} ({}): an epoch must be longer than the overlap ({} degrees). Allow more motion per mesh (limits), a smaller plan.step or a smaller overlap",
                ahead
                    .broken
                    .as_ref()
                    .map_or("the end of the march".to_string(), |b| format!(
                        "at theta = {}: {}",
                        b.0, b.1
                    )),
                case.overlap
            )));
        }
        let why = match &ahead.broken {
            Some((theta, problem)) => format!("a limit breaks at theta = {theta}: {problem}"),
            None if end >= finish - near => "the end of the cycle".to_string(),
            None => format!(
                "plan.max_epoch = {} degrees",
                case.plan.max_epoch.unwrap_or(0.0)
            ),
        };
        p.note(
            &c,
            json!({"kept": true, "epoch": kept.len(), "start": start, "end": end, "ended_by": why}),
        );
        kept.push(Kept {
            candidate: c,
            start,
            end,
        });
        if end >= finish - near {
            if let Some(last) = kept.last_mut() {
                last.end = finish;
            }
            return Ok(kept);
        }
        start = end;
    }
}

/// The epochs of a plan made before (`plan.epochs`).
fn follow(p: &mut Planner<'_, '_>, plan: &[PlannedEpoch]) -> Result<Vec<Kept>, EngineError> {
    let mut kept = Vec::with_capacity(plan.len());
    let end_of_cycle = plan[0].start + p.case.period;
    for (k, e) in plan.iter().enumerate() {
        let c = p.mesh_at(e.rest)?.map_err(|why| {
            config_error(format!(
                "plan.epochs: kofl mesh could not mesh the STL at the rest of epoch {k} (theta = {}): {why}",
                e.rest
            ))
        })?;
        let end = plan.get(k + 1).map_or(end_of_cycle, |n| n.start);
        p.note(
            &c,
            json!({"kept": true, "epoch": k, "start": e.start, "end": end, "ended_by": "plan.epochs"}),
        );
        kept.push(Kept {
            candidate: c,
            start: e.start,
            end,
        });
    }
    Ok(kept)
}

/// Plan the epochs of an STL case, mesh them with `mesher` and write the
/// bundle into the new directory `name`. `stl` and `map` are the bytes of
/// the STL and its patch map. Returns the report of the build with the
/// plan. `plan_so_far` gets the plan as soon as it is known, and what it
/// found when the build stops, for the work directory.
#[allow(clippy::too_many_arguments)]
pub fn build_stl(
    case: &StlCase,
    stl: &[u8],
    map: &PatchMap,
    mesher: &mut Mesher<'_>,
    dir: &MeshDirectory,
    name: &std::ffi::OsStr,
    plan_so_far: &mut Value,
) -> Result<Value, EngineError> {
    case.check()?;
    let clock = Instant::now();
    let (bodies, laws) = case.bodies()?;
    let fixed = case.fixed(map);
    let motion = StlMotion::new(stl, map, &bodies, &case.sliding_patches, &fixed)?;
    let mut planner = Planner {
        case,
        bodies: &bodies,
        laws: &laws,
        motion: &motion,
        fixed: &fixed,
        mesher,
        rows: Vec::new(),
        seconds: Seconds::default(),
    };
    let kept = match &case.plan.epochs {
        Some(plan) => follow(&mut planner, plan),
        None => search(&mut planner),
    };
    let kept = match kept {
        Ok(kept) => kept,
        Err(e) => {
            // what the plan found before it stopped, for plan.json
            *plan_so_far = json!({
                "placement": case.plan.placement,
                "step": case.plan.step,
                "stopped": e.message,
                "meshes_built": planner.rows.len(),
                "meshes": planner.rows,
            });
            return Err(e);
        }
    };
    let rows = std::mem::take(&mut planner.rows);
    let seconds = std::mem::take(&mut planner.seconds);
    let plan_seconds = clock.elapsed().as_secs_f64();

    let mut resolved = case.clone();
    resolved.fixed_patches = Some(fixed.clone());
    resolved.plan.epochs = Some(
        kept.iter()
            .map(|k| PlannedEpoch {
                rest: k.candidate.theta,
                start: k.start,
            })
            .collect(),
    );
    let config = serde_json::to_value(MotionConfig::Stl(resolved))
        .map_err(|e| EngineError::new(ErrorCode::SerializationFailed, e))?;
    let epochs: Vec<Built> = kept
        .into_iter()
        .enumerate()
        .map(|(k, e)| Built {
            label: format!("mesh {} of the plan (epoch {k})", e.candidate.row["mesh"]),
            rest: e.candidate.theta,
            start: e.start,
            end: e.end,
            moved: e.candidate.moved,
        })
        .collect();
    let summary: Vec<Value> = epochs
        .iter()
        .enumerate()
        .map(|(k, e)| {
            json!({"epoch": k, "rest": e.rest, "start": e.start, "end": e.end,
                   "cells": e.moved.mesh().cell_count()})
        })
        .collect();
    let common = Common {
        period: case.period,
        overlap: case.overlap,
        certificate_step: case.certificate_step,
        limits: case.limits,
        sliding_patches: &case.sliding_patches,
        fixed,
        weights: case.weights,
    };
    *plan_so_far = json!({
        "placement": case.plan.placement,
        "step": case.plan.step,
        "epochs": summary,
        "meshes_built": rows.len(),
        "meshes": rows,
        "config": config,
    });
    let clock = Instant::now();
    let built = write_bundle(&common, bodies, &laws, epochs, config, "stl", dir, name);
    let bundle_seconds = clock.elapsed().as_secs_f64();
    let seconds = json!({"plan": plan_seconds, "mesh": seconds.mesh, "weights": seconds.weights,
                         "march": seconds.march, "bundle": bundle_seconds});
    let mut result = match built {
        Ok(result) => result,
        Err(e) => {
            plan_so_far["stopped"] = json!(e.message);
            plan_so_far["seconds"] = seconds;
            return Err(e);
        }
    };
    if let Some(plan) = plan_so_far.as_object_mut() {
        plan.remove("config");
    }
    plan_so_far["seconds"] = seconds;
    result["plan"] = plan_so_far.clone();
    Ok(result)
}
