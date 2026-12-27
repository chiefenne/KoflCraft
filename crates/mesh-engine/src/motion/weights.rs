//! Node weights for any mesh (MOT-18): which nodes a body holds, which a
//! wall holds, and the weight of every other node from one of the
//! methods of [`mesh_algorithms::node_weights`]
//! (`research/motion-node-weights.md`).
//!
//! The four patch lists of the format say what a node on the boundary
//! does (section 2 of `docs/motion-bundle.md`):
//!
//! * on a patch of the body itself: weight 1; on a patch of another body
//!   or on a fixed patch: weight 0;
//! * on a sliding patch the node may move along the axis of a body only
//!   where that axis lies in the wall. Where it does, the node is free
//!   for that body (the weight comes out of the solve, with no flux
//!   through the wall); where it does not, the node is held as if the
//!   patch were rigid: 0 on a wall at rest, the body's own value on a
//!   sliding patch of a body;
//! * a sliding patch that the body does not reach (it touches neither a
//!   patch of the body nor a sliding patch that does) stays for that body:
//!   weight 0. A valve does not slide the liner, a piston not the stem.

use std::time::Instant;

use mesh_algorithms::node_weights::{Method, NodeWeights, Polyhedra};
use mesh_core::geometry::Vec3;
use mesh_io::handoff::HandoffMesh;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use super::measure::{PatchKind, Replay, Row, classify, row_problem, weight_problems};
use super::{Body, Limits, config_error};
use crate::{EngineError, ErrorCode};

/// The axis of a body lies in a wall when the cosine of the angle between
/// the axis and the normal of the wall is below this.
pub const AXIS_IN_WALL: f64 = 1e-6;

fn default_exponent() -> f64 {
    2.0
}
fn default_centres() -> usize {
    2000
}
fn default_support() -> f64 {
    1.0
}
fn default_near() -> f64 {
    0.25
}

/// The method of the weights as the configuration names it.
/// The default is RBF: the longest life of the meshes in the benchmark
/// (research/motion-node-weights.md), decided with the maintainer on
/// 2026-12-04.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(tag = "method", rename_all = "snake_case", deny_unknown_fields)]
pub enum WeightMethod {
    Harmonic,
    Graded {
        #[serde(default = "default_exponent")]
        exponent: f64,
    },
    Biharmonic,
    Rbf {
        #[serde(default = "default_centres")]
        centres: usize,
        #[serde(default = "default_support")]
        support: f64,
    },
    Idw {
        #[serde(default = "default_near")]
        near: f64,
    },
}

impl Default for WeightMethod {
    fn default() -> Self {
        Self::Rbf {
            centres: default_centres(),
            support: default_support(),
        }
    }
}

impl WeightMethod {
    /// The method with its numbers checked.
    pub fn method(&self) -> Result<Method, EngineError> {
        let in_range = |value: f64, low: f64, high: f64, what: &str| {
            if value >= low && value <= high {
                Ok(())
            } else {
                Err(config_error(format!(
                    "weights.{what} is {value}; it must lie between {low} and {high}"
                )))
            }
        };
        Ok(match *self {
            Self::Harmonic => Method::Harmonic,
            Self::Graded { exponent } => {
                in_range(exponent, 0.0, 4.0, "exponent")?;
                Method::Graded { exponent }
            }
            Self::Biharmonic => Method::Biharmonic,
            Self::Rbf { centres, support } => {
                in_range(centres as f64, 1.0, 5000.0, "centres")?;
                in_range(support, 0.01, 10.0, "support")?;
                Method::Rbf { centres, support }
            }
            Self::Idw { near } => {
                in_range(near, 0.0, 10.0, "near")?;
                Method::Idw { near }
            }
        })
    }
}

/// The hand-off mesh as the weight solvers see it.
struct View<'a>(&'a HandoffMesh);

impl Polyhedra for View<'_> {
    fn points(&self) -> &[Vec3] {
        &self.0.points
    }
    fn cell_count(&self) -> usize {
        self.0.cell_count()
    }
    fn face_count(&self) -> usize {
        self.0.face_count()
    }
    fn face(&self, f: usize) -> &[usize] {
        self.0.face(f)
    }
    fn owner(&self, f: usize) -> usize {
        self.0.owner[f]
    }
    fn neighbour(&self, f: usize) -> Option<usize> {
        self.0.neighbour.get(f).copied()
    }
}

/// What the nodes of the boundary do for one body.
struct Held {
    /// Per point: the weight it is held at, or `None`.
    fixed: Vec<Option<f64>>,
    /// Nodes of sliding patches that are free, and that are held because
    /// the axis of the body does not lie in the wall there.
    sliding_free: usize,
    sliding_held: usize,
    /// The largest cosine between the axis and a wall a node slides in.
    off_axis: f64,
}

fn unit_normal(mesh: &HandoffMesh, f: usize) -> Option<Vec3> {
    let ring = mesh.face(f);
    let origin = mesh.points[*ring.first()?];
    let mut area = Vec3::ZERO;
    for pair in ring[1..].windows(2) {
        area = area + (mesh.points[pair[0]] - origin).cross(mesh.points[pair[1]] - origin);
    }
    let length = area.length();
    (length > 0.0).then(|| area * (1.0 / length))
}

/// Per patch: whether body `b` reaches it, for the sliding patches: the
/// patch touches a patch of the body, or a sliding patch that does. A
/// body's own sliding patches always count as reached.
fn reaches_body(mesh: &HandoffMesh, kinds: &[PatchKind], b: usize) -> Vec<bool> {
    let mut touched = vec![false; mesh.points.len()];
    let mut reached: Vec<bool> = kinds
        .iter()
        .map(|k| matches!(k, PatchKind::Rigid(body) | PatchKind::BodySliding(body) if *body == b))
        .collect();
    for (p, _) in kinds.iter().enumerate().filter(|(p, _)| reached[*p]) {
        for f in mesh.patch_faces(p) {
            for &v in mesh.face(f) {
                touched[v] = true;
            }
        }
    }
    loop {
        let mut grew = false;
        for (p, kind) in kinds.iter().enumerate() {
            if reached[p] || !matches!(kind, PatchKind::Sliding | PatchKind::BodySliding(_)) {
                continue;
            }
            let touches = mesh
                .patch_faces(p)
                .any(|f| mesh.face(f).iter().any(|&v| touched[v]));
            if touches {
                reached[p] = true;
                grew = true;
                for f in mesh.patch_faces(p) {
                    for &v in mesh.face(f) {
                        touched[v] = true;
                    }
                }
            }
        }
        if !grew {
            return reached;
        }
    }
}

fn held(
    mesh: &HandoffMesh,
    bodies: &[Body],
    kinds: &[PatchKind],
    b: usize,
) -> Result<Held, EngineError> {
    let axis = bodies[b].axis;
    let axis = Vec3::new(axis[0], axis[1], axis[2]);
    let mut fixed: Vec<Option<f64>> = vec![None; mesh.points.len()];
    // 0: not on a sliding patch, 1: free on every sliding face, 2: held by one
    let mut sliding = vec![0u8; mesh.points.len()];
    let mut source: Vec<usize> = vec![usize::MAX; mesh.points.len()];
    let mut off_axis = 0.0f64;
    let reaches = reaches_body(mesh, kinds, b);
    for (p, kind) in kinds.iter().enumerate() {
        for f in mesh.patch_faces(p) {
            let cosine = unit_normal(mesh, f).map_or(1.0, |n| n.dot(axis).abs());
            let in_wall = cosine <= AXIS_IN_WALL;
            let value = match kind {
                PatchKind::Rigid(body) => Some(if *body == b { 1.0 } else { 0.0 }),
                PatchKind::Fixed => Some(0.0),
                PatchKind::Sliding if !in_wall => Some(0.0),
                PatchKind::BodySliding(body) if !in_wall => {
                    Some(if *body == b { 1.0 } else { 0.0 })
                }
                // a sliding wall the body does not reach stays for it: its
                // nodes would slide by what the volume gives them, and next
                // to a wall at rest they slide out over its edge (a liner
                // by the weights of a valve, a stem by those of a piston)
                PatchKind::Sliding | PatchKind::BodySliding(_) if !reaches[p] => Some(0.0),
                PatchKind::Sliding | PatchKind::BodySliding(_) | PatchKind::Seal => None,
            };
            let slides = matches!(kind, PatchKind::Sliding | PatchKind::BodySliding(_));
            if slides && in_wall {
                off_axis = off_axis.max(cosine);
            }
            for &v in mesh.face(f) {
                if slides {
                    sliding[v] = sliding[v].max(if in_wall { 1 } else { 2 });
                }
                let Some(value) = value else { continue };
                match fixed[v] {
                    Some(other) if other != value => {
                        let first = &mesh.patches[source[v]].name;
                        let second = &mesh.patches[p].name;
                        return Err(config_error(format!(
                            "point {v} lies on the patch {first} and on the patch {second}: for the body {} one moves with it and the other is held. A patch that moves with a body must not touch a fixed patch or a wall the body's axis does not lie in",
                            bodies[b].name
                        )));
                    }
                    Some(_) => {}
                    None => {
                        fixed[v] = Some(value);
                        source[v] = p;
                    }
                }
            }
        }
    }
    Ok(Held {
        sliding_free: (0..fixed.len())
            .filter(|&v| sliding[v] == 1 && fixed[v].is_none())
            .count(),
        sliding_held: sliding.iter().filter(|s| **s == 2).count(),
        fixed,
        off_axis,
    })
}

/// The weights of every point of `mesh` for every body, and what the
/// solver did per body.
pub(crate) fn node_weights(
    mesh: &HandoffMesh,
    bodies: &[Body],
    kinds: &[PatchKind],
    method: &Method,
) -> Result<(Vec<Vec<f64>>, Vec<Value>), EngineError> {
    let failed = |m: String| EngineError::new(ErrorCode::GenerationFailed, m);
    let view = View(mesh);
    let mut solver = NodeWeights::new(&view).map_err(failed)?;
    let mut weights = Vec::with_capacity(bodies.len());
    let mut reports = Vec::with_capacity(bodies.len());
    for (b, body) in bodies.iter().enumerate() {
        let conditions = held(mesh, bodies, kinds, b)?;
        if !conditions.fixed.contains(&Some(1.0)) {
            return Err(config_error(format!(
                "no point of the mesh moves with the body {}: its patches {:?} have no face",
                body.name, body.patches
            )));
        }
        let start = Instant::now();
        let outcome = solver.solve(&conditions.fixed, method).map_err(failed)?;
        if !outcome.converged {
            return Err(failed(format!(
                "the {} weights of the body {} did not converge: residual {:.1e} after {} iterations",
                method.name(),
                body.name,
                outcome.residual,
                outcome.iterations
            )));
        }
        reports.push(json!({
            "body": body.name,
            "method": method.name(),
            "held_points": conditions.fixed.iter().filter(|h| h.is_some()).count(),
            "free_points": conditions.fixed.iter().filter(|h| h.is_none()).count(),
            "sliding_points": conditions.sliding_free,
            "sliding_points_held": conditions.sliding_held,
            "largest_axis_cosine_of_a_sliding_wall": conditions.off_axis,
            "raw_range": [outcome.raw_min, outcome.raw_max],
            "unknowns": outcome.unknowns,
            "iterations": outcome.iterations,
            "residual": outcome.residual,
            "sources": outcome.sources,
            "seconds": start.elapsed().as_secs_f64(),
        }));
        weights.push(outcome.weights);
    }
    Ok((weights, reports))
}

/// Where the stored mesh is within this many degrees of the
/// non-orthogonality limit or above it, the mesh that moves may be this
/// many degrees worse than the stored one (never 90 degrees: there the
/// line between two cell centres no longer crosses their face).
pub const FACE_ALLOWANCE_DEG: f64 = 2.0;
/// The largest non-orthogonality a raised limit can reach, degrees.
pub const FACE_CAP_DEG: f64 = 89.9;
/// The largest aspect ratio may grow to this factor of the stored mesh's
/// where that is above the limit.
pub const ASPECT_ALLOWANCE: f64 = 1.25;

/// The quality of a moved mesh: one row of the certificate (section 7 of
/// the format page) and the limit it breaks, if one.
#[derive(Clone, Debug, PartialEq)]
pub struct Quality {
    pub domain_volume: f64,
    pub min_volume_ratio: f64,
    pub max_non_orthogonality_deg: f64,
    pub max_aspect_ratio: f64,
    pub min_clearance: Option<f64>,
    pub max_boundary_deviation: f64,
    /// Interior faces above the non-orthogonality limit.
    pub faces_above_limit: usize,
    /// The interior face with the largest non-orthogonality.
    pub worst_face: Option<WorstFace>,
    pub problem: Option<String>,
}

/// The interior face of a moved mesh with the largest non-orthogonality:
/// where it is (metres) and its angle now and in the stored mesh.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WorstFace {
    pub position: [f64; 3],
    pub angle_deg: f64,
    pub stored_angle_deg: f64,
}

/// A mesh with its weights that is moved by the rule of the format and
/// measured: what the planner and the benchmark of the weights look at.
pub struct MovedMesh {
    replay: Replay,
    axes: Vec<Vec3>,
    reports: Vec<Value>,
    /// The row of the stored mesh.
    stored: Row,
    /// The boundary faces of the sliding patches: face, patch, the unit
    /// normal at rest, and per triangle of its fan whether it faced that
    /// way at rest.
    sliding_faces: Vec<(usize, usize, Vec3, Vec<bool>)>,
}

/// The triangles of the fan of face `f` (from its node average), as their
/// doubled area vectors.
fn fan(mesh: &HandoffMesh, f: usize) -> Vec<Vec3> {
    let ring = mesh.face(f);
    let n = ring.len();
    if n < 3 {
        return Vec::new();
    }
    let centre = ring.iter().fold(Vec3::ZERO, |sum, &v| sum + mesh.points[v]) * (1.0 / n as f64);
    (0..n)
        .map(|i| {
            let (a, b) = (mesh.points[ring[i]], mesh.points[ring[(i + 1) % n]]);
            (a - centre).cross(b - centre)
        })
        .collect()
}

impl MovedMesh {
    /// Classify the patches of `mesh` by the lists, solve the weights of
    /// every body with `method` and hold them against the rules of the
    /// lists.
    pub fn new(
        mesh: HandoffMesh,
        bodies: &[Body],
        sliding: &[String],
        fixed: &[String],
        method: &WeightMethod,
    ) -> Result<Self, EngineError> {
        let kinds = classify(&mesh, bodies, sliding, fixed, &[], &[]).map_err(config_error)?;
        let (weights, reports) = node_weights(&mesh, bodies, &kinds, &method.method()?)?;
        if let Some(problem) = weight_problems(&mesh, bodies, &weights, &kinds, 1).first() {
            return Err(EngineError::new(ErrorCode::GenerationFailed, problem));
        }
        let axes = bodies
            .iter()
            .map(|b| Vec3::new(b.axis[0], b.axis[1], b.axis[2]))
            .collect();
        let mut sliding_faces = Vec::new();
        for (p, kind) in kinds.iter().enumerate() {
            if !matches!(kind, PatchKind::Sliding | PatchKind::BodySliding(_)) {
                continue;
            }
            for f in mesh.patch_faces(p) {
                let triangles = fan(&mesh, f);
                let area = triangles.iter().fold(Vec3::ZERO, |sum, t| sum + *t);
                let length = area.length();
                if length > 0.0 {
                    let normal = area * (1.0 / length);
                    let facing = triangles
                        .iter()
                        .map(|t| t.dot(normal) > 1e-9 * t.length())
                        .collect();
                    sliding_faces.push((f, p, normal, facing));
                }
            }
        }
        let mut replay = Replay::new(mesh, weights, &kinds);
        replay.remember_faces();
        let stored = replay.row(&replay.cells());
        Ok(Self {
            replay,
            axes,
            reports,
            stored,
            sliding_faces,
        })
    }

    /// The limits a mesh that moves is held against: those asked for,
    /// and where the stored mesh is already beyond one of them, the
    /// stored value with an allowance (MOT-20). A cell or a face of the
    /// stored mesh that breaks a limit is the mesher's to mend; the
    /// motion must not make it much worse.
    pub fn limits(&self, asked: &Limits) -> Limits {
        let mut limits = *asked;
        if self.stored.max_non_orthogonality_deg + FACE_ALLOWANCE_DEG
            > limits.max_non_orthogonality_deg
        {
            limits.max_non_orthogonality_deg =
                (self.stored.max_non_orthogonality_deg + FACE_ALLOWANCE_DEG).min(FACE_CAP_DEG);
        }
        if self.stored.max_aspect_ratio > limits.max_aspect_ratio {
            limits.max_aspect_ratio = self.stored.max_aspect_ratio * ASPECT_ALLOWANCE;
        }
        limits
    }

    /// What the weight solver did, one entry per body.
    pub fn reports(&self) -> &[Value] {
        &self.reports
    }

    /// The weights of every point, per body.
    pub fn weights(&self) -> &[Vec<f64>] {
        self.replay.weights()
    }

    /// The mesh as it was last moved.
    pub fn mesh(&self) -> &HandoffMesh {
        &self.replay.mesh
    }

    /// Move every body by its displacement along its axis (metres, one
    /// entry per body) and measure the mesh against `limits` (the limits
    /// asked for; [`MovedMesh::limits`] is applied here).
    pub fn quality(&mut self, displacement: &[f64], limits: &Limits) -> Quality {
        let steps: Vec<Vec3> = self
            .axes
            .iter()
            .zip(displacement)
            .map(|(a, d)| *a * *d)
            .collect();
        self.replay.move_to(&steps);
        let cells = self.replay.cells();
        let row = self.replay.row(&cells);
        let bar = self
            .replay
            .worst_face(&cells, limits.max_non_orthogonality_deg);
        let worst_face = bar.map(|b| {
            let at = self.replay.face_position(b.face);
            WorstFace {
                position: [at.x, at.y, at.z],
                angle_deg: b.angle,
                stored_angle_deg: b.stored,
            }
        });
        let mut problem = row_problem(&row, &self.limits(limits));
        if problem.is_none() {
            problem = self.folded();
        }
        if let (Some(text), Some(w)) = (&mut problem, &worst_face)
            && text.contains("non-orthogonality")
        {
            text.push_str(&format!(
                "; the face is at ({:.4}, {:.4}, {:.4}) m and has {:.2} degrees in the stored mesh",
                w.position[0], w.position[1], w.position[2], w.stored_angle_deg
            ));
        }
        Quality {
            domain_volume: row.domain_volume,
            min_volume_ratio: row.min_volume_ratio,
            max_non_orthogonality_deg: row.max_non_orthogonality_deg,
            max_aspect_ratio: row.max_aspect_ratio,
            min_clearance: row.min_clearance,
            max_boundary_deviation: row.max_boundary_deviation,
            faces_above_limit: bar.map_or(0, |b| b.above),
            worst_face,
            problem,
        }
    }

    /// A face of a sliding wall that turned over: a triangle of its fan
    /// that faced the way of the face at rest and no longer does. Nodes
    /// slide in the plane of the wall, so the volumes and the boundary
    /// deviation do not see it when a node slides past its neighbours or
    /// over the edge of the wall; the solver and the hand-over do.
    fn folded(&self) -> Option<String> {
        let mesh = &self.replay.mesh;
        for (f, p, normal, facing) in &self.sliding_faces {
            let turned = fan(mesh, *f)
                .iter()
                .zip(facing)
                .any(|(t, &was)| was && t.dot(*normal) <= 0.0);
            if turned {
                let ring = mesh.face(*f);
                let at = ring.iter().fold(Vec3::ZERO, |sum, &v| sum + mesh.points[v])
                    * (1.0 / ring.len() as f64);
                return Some(format!(
                    "a face of the sliding wall {} folds over near ({:.4}, {:.4}, {:.4}) m: a node slides past its neighbours or over the edge of the wall",
                    mesh.patches[*p].name, at.x, at.y, at.z
                ));
            }
        }
        None
    }

    /// The non-orthogonality of every interior face of the mesh as it
    /// was last moved, degrees.
    pub fn face_angles(&self) -> Vec<f64> {
        self.replay.face_angles(&self.replay.cells())
    }

    /// The volume of every cell of the mesh as it was last moved.
    pub fn cell_volumes(&self) -> Vec<f64> {
        self.replay.cells().into_iter().map(|(v, _)| v).collect()
    }
}

#[cfg(test)]
mod tests {
    use std::ffi::OsStr;

    use super::*;
    use crate::MeshDirectory;
    use crate::motion::law::{Law, MotionLaw};
    use crate::motion::{LawCheck, MotionConfig, build};

    /// Keep rule (SW-18). Invariant (MOT-20): a face of a sliding wall
    /// that folds over is a problem of the moved mesh. A liner node of a
    /// cylinder slid along the liner past the head keeps every cell volume
    /// positive and stays in the plane of the liner, so neither the volume
    /// ratio nor the boundary deviation sees it; the fan triangles of its
    /// liner faces turn over. Checking only the area of a whole face, or
    /// only the faces of fixed walls, breaks it; `quality` asks `folded`
    /// once the limits of the row hold.
    #[test]
    fn a_folded_sliding_face_is_a_problem() {
        let config: MotionConfig = serde_json::from_value(serde_json::json!(
            {"case": "cylinder_piston", "core_cells": 2, "radial_cells": 2, "axial_cells": 4}
        ))
        .unwrap();
        let root = std::env::temp_dir().join(format!("kofl-fold-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let dir = MeshDirectory::open(&root).unwrap();
        build(&config, &dir, OsStr::new("b")).unwrap();
        let bytes = std::fs::read(root.join("b/epoch_000.vtkhdf")).unwrap();
        let _ = std::fs::remove_dir_all(&root);
        let mesh = mesh_io::motion::read_mesh(&bytes).unwrap().mesh;
        let motion = MotionLaw::Harmonic {
            amplitude: 0.001,
            phase: 0.0,
        };
        let law = Law::new(&motion, 360.0).unwrap();
        let (theta, s) = law.check_values();
        let body = Body {
            name: "piston".into(),
            patches: vec!["piston".into()],
            sliding_patches: Vec::new(),
            axis: [-1.0, 0.0, 0.0],
            motion,
            check: LawCheck { theta, s },
        };
        let mut moved = MovedMesh::new(
            mesh,
            &[body],
            &["liner".to_string()],
            &["head".to_string()],
            &WeightMethod::default(),
        )
        .unwrap();
        assert_eq!(moved.folded(), None);
        let limits = Limits::default();
        assert!(moved.quality(&[0.0], &limits).problem.is_none());
        // the liner node nearest the head that is not on it, slid past it
        let mesh = moved.mesh();
        let liner = mesh.patches.iter().position(|p| p.name == "liner").unwrap();
        let node = mesh
            .patch_faces(liner)
            .flat_map(|f| mesh.face(f).to_vec())
            .filter(|&v| mesh.points[v].x > 1e-9)
            .min_by(|&a, &b| mesh.points[a].x.total_cmp(&mesh.points[b].x))
            .unwrap();
        let x = moved.mesh().points[node].x;
        moved.replay.mesh.points[node].x = -0.5 * x;
        let problem = moved.folded().unwrap();
        assert!(
            problem.contains("sliding wall liner folds over"),
            "{problem}"
        );
    }
}
