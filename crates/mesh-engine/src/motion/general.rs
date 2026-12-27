//! `motion.build` for any geometry (stage KE2, MOT-18 onwards): the
//! meshes of a cycle are mesh files (built by `kofl mesh` or given by the
//! engineer), each stored at a known angle of the cycle. Every node gets
//! its weights by [`super::weights`], every epoch is certified against the
//! limits raised to its stored mesh (MOT-20), and consecutive meshes hand
//! over by the overlaps of general polyhedra (MOT-14).

use std::ffi::OsStr;

use mesh_algorithms::overlap::Options;
use mesh_io::MeshDirectory;
use mesh_io::handoff::HandoffMesh;
use mesh_io::motion::{Transfer, read_mesh, write_transfer};
use mesh_io::vtkhdf::{BLOCK_CELLS, PointField, write_blocked_vtkhdf_with};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use super::law::{Law, MotionInput};
use super::transfer::operator;
use super::weights::{MovedMesh, WeightMethod};
use super::{
    ATTRIBUTE_EPOCH, ATTRIBUTE_FORMAT, ATTRIBUTE_VERSION, BUNDLE_FORMAT, BUNDLE_FORMAT_VERSION,
    Body, BundleIndex, Certificate, CertificateEpoch, DEFINITIONS, EVENT_POLYHEDRAL, Epoch, Event,
    EventCells, Expected, ExpectedVolume, FileDigest, Generator, INDEX_FILE, LawCheck, Limits,
    Parameter, config_error, epoch_file, transfer_file, weight_array,
};
use crate::{EngineError, ErrorCode};

/// The angles of `expected.domain_volume` per epoch.
const EXPECTED_PER_EPOCH: usize = 5;
/// More meshes than this in one cycle is a configuration error.
const MAX_MESHES: usize = 400;

fn default_period() -> f64 {
    360.0
}
fn default_overlap() -> f64 {
    2.0
}
fn default_certificate_step() -> f64 {
    5.0
}

/// A body of a mesh case: its patches, its axis and its law.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MeshBody {
    pub name: String,
    /// The patches that move rigidly with the body (weight 1).
    pub patches: Vec<String>,
    /// The patches that slide with the body along its axis (a valve stem).
    #[serde(default)]
    pub sliding_patches: Vec<String>,
    /// The direction the body moves in when its law grows (normalised).
    pub axis: [f64; 3],
    pub motion: MotionInput,
}

/// A mesh of the cycle and the angle it is stored at.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MeshAt {
    /// A mesh file as `kofl mesh` writes it (`foehncraft.vtkhdf`).
    pub mesh: String,
    /// The angle of the cycle the mesh is stored at, degrees: every body
    /// stands where its law puts it at this angle.
    pub rest: f64,
}

/// `motion.build` with `"case": "mesh"`.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MeshCase {
    /// The meshes of the cycle in rising `rest`; one mesh serves the whole
    /// cycle.
    pub meshes: Vec<MeshAt>,
    pub bodies: Vec<MeshBody>,
    /// Walls the bodies slide along (a liner).
    #[serde(default)]
    pub sliding_patches: Vec<String>,
    /// Walls that stay. Left out: every patch of the mesh that no other
    /// list names.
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
}

fn failed(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::GenerationFailed, message)
}

/// The mesh of a file, with the file named in the message.
fn mesh_of(bytes: &[u8], path: &str) -> Result<HandoffMesh, EngineError> {
    read_mesh(bytes)
        .map(|m| m.mesh)
        .map_err(|e| EngineError::new(ErrorCode::InvalidMotionBundle, format!("{path}: {e}")))
}

impl MeshCase {
    /// Check what can be checked without the meshes.
    pub fn check(&self) -> Result<(), EngineError> {
        if self.meshes.is_empty() || self.meshes.len() > MAX_MESHES {
            return Err(config_error(format!(
                "meshes must hold 1 to {MAX_MESHES} meshes"
            )));
        }
        if self.bodies.is_empty() {
            return Err(config_error("bodies must name at least one body"));
        }
        if !(self.period.is_finite() && self.period > 0.0) {
            return Err(config_error("period must be positive"));
        }
        if !(self.certificate_step.is_finite() && self.certificate_step > 0.0) {
            return Err(config_error("certificate_step must be positive"));
        }
        let gaps: Vec<f64> = self
            .meshes
            .windows(2)
            .map(|w| w[1].rest - w[0].rest)
            .collect();
        let span = self.meshes.last().map_or(0.0, |m| m.rest) - self.meshes[0].rest;
        if self.meshes.iter().any(|m| !m.rest.is_finite())
            || gaps.iter().any(|g| *g <= 0.0)
            || span >= self.period
        {
            return Err(config_error(
                "the rest angles of the meshes must rise and lie within one period",
            ));
        }
        let shortest = gaps
            .iter()
            .copied()
            .chain([self.period - span])
            .fold(f64::INFINITY, f64::min);
        if !(self.overlap.is_finite() && self.overlap >= 0.0 && self.overlap < shortest) {
            return Err(config_error(
                "overlap must be at least 0 and shorter than the shortest epoch",
            ));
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

    /// The bodies of the index, with the check values of their laws.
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

    /// The fixed patches: those given, or every patch of `mesh` that no
    /// other list names.
    fn fixed(&self, mesh: &HandoffMesh) -> Vec<String> {
        if let Some(fixed) = &self.fixed_patches {
            return fixed.clone();
        }
        mesh.patches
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

    /// The configuration with every default written out, for the index.
    pub fn resolved(&self, first: Option<&HandoffMesh>) -> Self {
        let mut c = self.clone();
        if let Some(mesh) = first {
            c.fixed_patches = Some(self.fixed(mesh));
        }
        c
    }
}

/// The cells of every mesh of a mesh case, for the estimate (AG-15).
pub fn mesh_cell_count(case: &MeshCase, files: &[Vec<u8>]) -> Result<usize, EngineError> {
    case.check()?;
    let mut cells = 0;
    for (m, bytes) in case.meshes.iter().zip(files) {
        cells += mesh_of(bytes, &m.mesh)?.cell_count();
    }
    Ok(cells)
}

/// One epoch: the mesh with its weights, where it rests and its range,
/// and how messages name it (its file).
pub(crate) struct Built {
    pub moved: MovedMesh,
    pub rest: f64,
    pub start: f64,
    pub end: f64,
    pub label: String,
}

/// The displacement of every body at `theta` for a mesh stored at `rest`.
pub(crate) fn travel(laws: &[Law], rest: f64, theta: f64) -> Vec<f64> {
    laws.iter().map(|l| l.s(theta) - l.s(rest)).collect()
}

/// What every case of meshes of any geometry shares: the patch lists,
/// the angles and the limits asked for.
pub(crate) struct Common<'a> {
    pub period: f64,
    pub overlap: f64,
    pub certificate_step: f64,
    pub limits: Limits,
    pub sliding_patches: &'a [String],
    pub fixed: Vec<String>,
    pub weights: WeightMethod,
}

/// Build the bundle of a mesh case into the new directory `name`. `files`
/// holds the bytes of the files of `case.meshes`, in order. Returns the
/// report of the build.
pub fn build_mesh(
    case: &MeshCase,
    files: &[Vec<u8>],
    dir: &MeshDirectory,
    name: &OsStr,
) -> Result<Value, EngineError> {
    case.check()?;
    if files.len() != case.meshes.len() {
        return Err(failed("one file is needed per mesh"));
    }
    let serial = |e: serde_json::Error| EngineError::new(ErrorCode::SerializationFailed, e);
    let (bodies, laws) = case.bodies()?;
    let n = case.meshes.len();

    // every epoch: mesh, weights
    let mut epochs: Vec<Built> = Vec::with_capacity(n);
    let mut fixed = Vec::new();
    let mut solves = Vec::new();
    for (k, (m, bytes)) in case.meshes.iter().zip(files).enumerate() {
        let mesh = mesh_of(bytes, &m.mesh)?;
        if k == 0 {
            fixed = case.fixed(&mesh);
        }
        let moved = MovedMesh::new(mesh, &bodies, &case.sliding_patches, &fixed, &case.weights)
            .map_err(|e| EngineError::new(e.code, format!("{}: {}", m.mesh, e.message)))?;
        solves.push(json!({"mesh": m.mesh, "bodies": moved.reports()}));
        let end = case
            .meshes
            .get(k + 1)
            .map_or(case.meshes[0].rest + case.period, |next| next.rest);
        epochs.push(Built {
            moved,
            rest: m.rest,
            start: m.rest,
            end,
            label: m.mesh.clone(),
        });
    }
    let first = epochs.first().map(|e| e.moved.mesh());
    let config =
        serde_json::to_value(super::MotionConfig::Mesh(case.resolved(first))).map_err(serial)?;
    let common = Common {
        period: case.period,
        overlap: case.overlap,
        certificate_step: case.certificate_step,
        limits: case.limits,
        sliding_patches: &case.sliding_patches,
        fixed,
        weights: case.weights,
    };
    let mut result = write_bundle(&common, bodies, &laws, epochs, config, "mesh", dir, name)?;
    result["solves"] = json!(solves);
    Ok(result)
}

/// Certify the epochs, find the overlaps of every event and write the
/// bundle into the new directory `name`; returns the report of the build.
/// The limits are raised to every stored mesh (MOT-20).
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_bundle(
    case: &Common<'_>,
    bodies: Vec<Body>,
    laws: &[Law],
    mut epochs: Vec<Built>,
    config: Value,
    case_name: &str,
    dir: &MeshDirectory,
    name: &OsStr,
) -> Result<Value, EngineError> {
    let serial = |e: serde_json::Error| EngineError::new(ErrorCode::SerializationFailed, e);
    let n = epochs.len();
    let fixed = case.fixed.clone();
    let mut limits = case.limits;
    for e in &epochs {
        let raised = e.moved.limits(&case.limits);
        limits.max_non_orthogonality_deg = limits
            .max_non_orthogonality_deg
            .max(raised.max_non_orthogonality_deg);
        limits.max_aspect_ratio = limits.max_aspect_ratio.max(raised.max_aspect_ratio);
    }

    // the certificate of every epoch over its valid range
    let mut index_epochs = Vec::with_capacity(n);
    let mut certificate = Vec::with_capacity(n);
    let mut expected = ExpectedVolume::default();
    let mut worst_faces = Vec::with_capacity(n);
    for (k, e) in epochs.iter_mut().enumerate() {
        let (valid_from, valid_to) = (e.start - case.overlap, e.end);
        let mut rows = CertificateEpoch {
            index: k,
            ..CertificateEpoch::default()
        };
        let mut worst = (f64::NEG_INFINITY, 0.0, None);
        for theta in
            super::build::certificate_angles(valid_from, e.start, valid_to, case.certificate_step)
        {
            let q = e.moved.quality(&travel(laws, e.rest, theta), &limits);
            if let Some(problem) = &q.problem {
                return Err(config_error(format!(
                    "epoch {k} ({}, stored at {} degrees, valid {valid_from} to {valid_to}) breaks a limit at theta = {theta}: {problem}. Give a mesh stored nearer to that angle, a smaller motion, or relax `limits`",
                    e.label, e.rest
                )));
            }
            if q.max_non_orthogonality_deg > worst.0 {
                worst = (q.max_non_orthogonality_deg, theta, q.worst_face);
            }
            rows.theta.push(theta);
            rows.domain_volume.push(q.domain_volume);
            rows.min_volume_ratio.push(q.min_volume_ratio);
            rows.max_non_orthogonality_deg
                .push(q.max_non_orthogonality_deg);
            rows.max_aspect_ratio.push(q.max_aspect_ratio);
            rows.min_clearance.push(q.min_clearance);
            rows.max_boundary_deviation.push(q.max_boundary_deviation);
        }
        worst_faces.push(json!({
            "epoch": k,
            "max_non_orthogonality_deg": worst.0,
            "theta": worst.1,
            "face": worst.2.map(|w| json!({
                "position": w.position, "stored_deg": w.stored_angle_deg,
            })),
        }));
        for i in 0..EXPECTED_PER_EPOCH {
            let theta = e.start + (e.end - e.start) * i as f64 / (EXPECTED_PER_EPOCH - 1) as f64;
            e.moved.quality(&travel(laws, e.rest, theta), &limits);
            expected.theta.push(theta);
            expected.epoch.push(k);
            expected.value.push(e.moved.cell_volumes().iter().sum());
        }
        e.moved.quality(&vec![0.0; laws.len()], &limits);
        let mesh = e.moved.mesh();
        index_epochs.push(Epoch {
            index: k,
            mesh: epoch_file(k),
            rest: e.rest,
            start: e.start,
            end: e.end,
            valid_from,
            valid_to,
            cells: mesh.cell_count(),
            points: mesh.points.len(),
            weights: bodies
                .iter()
                .map(|b| (b.name.clone(), weight_array(&b.name)))
                .collect(),
            closed_seals: Vec::new(),
        });
        certificate.push(rows);
    }

    // every event: the polyhedral transfer between consecutive meshes
    let mut transfers: Vec<Transfer> = Vec::new();
    let mut events = Vec::new();
    let mut methods = Vec::new();
    if n > 1 {
        for from in 0..n {
            let to = (from + 1) % n;
            let theta = epochs[from].end;
            let arrive = if to == 0 { theta - case.period } else { theta };
            let d = travel(laws, epochs[from].rest, theta);
            epochs[from].moved.quality(&d, &limits);
            let d = travel(laws, epochs[to].rest, arrive);
            epochs[to].moved.quality(&d, &limits);
            let op = operator(
                epochs[from].moved.mesh(),
                epochs[to].moved.mesh(),
                theta,
                from,
                to,
                Options::default(),
            )?;
            let zero = vec![0.0; laws.len()];
            epochs[from].moved.quality(&zero, &limits);
            epochs[to].moved.quality(&zero, &limits);
            if let Some(open) = op.open(limits.closure) {
                return Err(failed(format!(
                    "the transfer of the event at theta = {theta} ({} to {}) does not close: {open}. The two meshes must bound the same domain at that angle",
                    epochs[from].label, epochs[to].label
                )));
            }
            methods.push(op.method());
            let closure = op.closure;
            let t = op.transfer;
            events.push(Event {
                index: from,
                theta,
                from,
                to,
                kind: EVENT_POLYHEDRAL.to_string(),
                transfer: transfer_file(from),
                cells: EventCells {
                    identity: t.identity.iter().flatten().count(),
                    rows: t.rows.len(),
                    pairs: t.columns.len(),
                },
                closure,
                seals_opened: Vec::new(),
                seals_closed: Vec::new(),
                regions_joined: Vec::new(),
                regions_split: Vec::new(),
            });
            transfers.push(t);
        }
    }

    // the files
    let fail = crate::handoff::stream_error;
    let mut bundle = dir
        .bundle(name)
        .map_err(|e| EngineError::new(ErrorCode::IoError, e))?;
    let arrays: Vec<String> = bodies.iter().map(|b| weight_array(&b.name)).collect();
    for (k, e) in epochs.iter().enumerate() {
        let metadata = [
            ("koflcraft_version", env!("CARGO_PKG_VERSION").to_string()),
            (
                "koflcraft_algorithm",
                format!("motion.build {case_name} case"),
            ),
            (ATTRIBUTE_FORMAT, BUNDLE_FORMAT.to_string()),
            (ATTRIBUTE_VERSION, BUNDLE_FORMAT_VERSION.to_string()),
            (ATTRIBUTE_EPOCH, k.to_string()),
        ];
        let fields: Vec<PointField<'_>> = e
            .moved
            .weights()
            .iter()
            .zip(&arrays)
            .map(|(values, array)| PointField {
                name: array,
                values,
            })
            .collect();
        bundle
            .stream(&epoch_file(k), |w| {
                write_blocked_vtkhdf_with(e.moved.mesh(), &metadata, &fields, BLOCK_CELLS, w)
            })
            .map_err(fail)?;
    }
    for (k, t) in transfers.iter().enumerate() {
        bundle
            .stream(&transfer_file(k), |w| write_transfer(t, w))
            .map_err(fail)?;
    }
    let index = BundleIndex {
        format: BUNDLE_FORMAT.to_string(),
        format_version: BUNDLE_FORMAT_VERSION.to_string(),
        generator: Generator {
            program: "koflcraft".to_string(),
            version: env!("CARGO_PKG_VERSION").to_string(),
            tool: "motion.build".to_string(),
            case: case_name.to_string(),
            config,
        },
        parameter: Parameter {
            name: "crank_angle".to_string(),
            unit: "deg".to_string(),
            period: case.period,
        },
        bodies: bodies.clone(),
        sliding_patches: case.sliding_patches.to_vec(),
        fixed_patches: fixed.clone(),
        seals: Vec::new(),
        regions: Vec::new(),
        epochs: index_epochs,
        events,
        certificate: Certificate {
            limits,
            definitions: DEFINITIONS.to_string(),
            epochs: certificate,
        },
        expected: Expected {
            domain_volume: expected,
        },
        files: bundle
            .files()
            .iter()
            .map(|(path, blake3)| FileDigest {
                path: path.clone(),
                blake3: blake3.clone(),
            })
            .collect(),
        limitations: vec![
            format!(
                "limits raised to the stored meshes (MOT-20): non-orthogonality {:.2} degrees, aspect ratio {:.1}, where the stored mesh is beyond the limits asked for ({} degrees, {})",
                limits.max_non_orthogonality_deg,
                limits.max_aspect_ratio,
                case.limits.max_non_orthogonality_deg,
                case.limits.max_aspect_ratio
            ),
            "boundary faces have no transfer (/faces is reserved): after an event the solver takes boundary values from its boundary conditions".to_string(),
            "events hand over by overlaps of general polyhedra (kind `polyhedral`): closed to the limit of the certificate, not exact to the last bit".to_string(),
            "no valve closure: seals and regions come from the generated case valve_in_pipe only".to_string(),
            "flow accuracy on these meshes is untested".to_string(),
        ],
    };
    let mut text = serde_json::to_vec_pretty(&index).map_err(serial)?;
    text.push(b'\n');
    bundle
        .stream(INDEX_FILE, |w| w.write_all(&text))
        .map_err(fail)?;
    let evidence =
        crate::handoff::evidence(epochs[0].moved.mesh(), "motion.build", bundle.files())?;
    let mut evidence: Value = serde_json::from_slice(&evidence).map_err(serial)?;
    evidence["motion"] = json!({
        "index": INDEX_FILE, "format": BUNDLE_FORMAT, "format_version": BUNDLE_FORMAT_VERSION,
    });
    let mut evidence = serde_json::to_vec_pretty(&evidence).map_err(serial)?;
    evidence.push(b'\n');
    bundle
        .stream(crate::handoff::MESH_EVIDENCE, |w| w.write_all(&evidence))
        .map_err(fail)?;
    let files = bundle.finish();

    Ok(json!({
        "bundle_format": BUNDLE_FORMAT,
        "bundle_format_version": BUNDLE_FORMAT_VERSION,
        "case": case_name,
        "period": case.period,
        "weights": case.weights,
        "cells": index.epochs.iter().map(|e| e.cells).sum::<usize>(),
        "epochs": index.epochs.iter().map(|e| json!({
            "index": e.index, "mesh": e.mesh, "start": e.start, "end": e.end,
            "cells": e.cells, "points": e.points,
        })).collect::<Vec<_>>(),
        "events": index.events.iter().zip(&methods).map(|(e, method)| json!({
            "index": e.index, "theta": e.theta, "from": e.from, "to": e.to, "kind": e.kind,
            "transfer": e.transfer, "cells": e.cells, "closure": e.closure, "method": method,
        })).collect::<Vec<_>>(),
        "certificate": {"limits": index.certificate.limits, "asked": case.limits, "worst_faces": worst_faces},
        "limitations": index.limitations,
        "files": files.iter().map(|(path, blake3)| json!({"path": path, "blake3": blake3})).collect::<Vec<_>>(),
    }))
}
