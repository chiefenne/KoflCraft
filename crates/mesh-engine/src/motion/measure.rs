//! What a moved epoch mesh is measured by: the motion rule, the weight
//! rules of the four patch lists, the certificate numbers (section 7 of
//! `docs/motion-bundle.md`) and the closure of a transfer (section 6).
//! `motion.build` and `motion.check` both use this module, so the numbers
//! one writes are the numbers the other computes.
//!
//! The geometry follows FoehnCraft: a cell is the sum of the tetrahedra
//! over the triangles (face node average, edge) of its faces
//! ([`HandoffMesh::cell_volumes`]), and the centroid of a face is the mean
//! of the centroids of those triangles, weighted by their area along the
//! face normal.

use std::collections::BTreeMap;

use mesh_core::geometry::Vec3;
use mesh_io::handoff::{HandoffMesh, PatchRole};
use mesh_io::motion::Transfer;

use super::{Body, Closure, Seal};

/// What the four patch lists say about a patch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PatchKind {
    /// `bodies[b].patches`: the nodes move with body b.
    Rigid(usize),
    /// `bodies[b].sliding_patches`: a surface of body b in which the nodes slide.
    BodySliding(usize),
    /// `sliding_patches`: a surface at rest in which the nodes slide.
    Sliding,
    /// `fixed_patches`.
    Fixed,
    /// A side of a closed seal: its nodes move with the gap they close, so
    /// their weights are free.
    Seal,
}

/// The kind of every patch of `mesh` from the lists of the index. Every
/// patch must be in exactly one list. The patches of `seals` are on the
/// mesh when the seal is in `closed`, and only then.
pub(crate) fn classify(
    mesh: &HandoffMesh,
    bodies: &[Body],
    sliding: &[String],
    fixed: &[String],
    seals: &[Seal],
    closed: &[String],
) -> Result<Vec<PatchKind>, String> {
    let mut listed: BTreeMap<&str, PatchKind> = BTreeMap::new();
    let mut entries: Vec<(&str, PatchKind)> = Vec::new();
    for (b, body) in bodies.iter().enumerate() {
        entries.extend(
            body.patches
                .iter()
                .map(|p| (p.as_str(), PatchKind::Rigid(b))),
        );
        entries.extend(
            body.sliding_patches
                .iter()
                .map(|p| (p.as_str(), PatchKind::BodySliding(b))),
        );
    }
    entries.extend(sliding.iter().map(|p| (p.as_str(), PatchKind::Sliding)));
    entries.extend(fixed.iter().map(|p| (p.as_str(), PatchKind::Fixed)));
    for seal in seals {
        let shut = closed.contains(&seal.name);
        for patch in &seal.patches {
            let there = mesh.patches.iter().any(|p| p.name == *patch);
            if there != shut {
                return Err(format!(
                    "the seal {} is {} here, but the mesh has {} patch {patch}",
                    seal.name,
                    if shut { "closed" } else { "open" },
                    if there { "a" } else { "no" },
                ));
            }
            entries.push((patch.as_str(), PatchKind::Seal));
        }
    }
    for (name, kind) in entries {
        if listed.insert(name, kind).is_some() {
            return Err(format!("the patch {name} is in more than one patch list"));
        }
    }
    mesh.patches
        .iter()
        .map(|p| {
            listed.get(p.name.as_str()).copied().ok_or_else(|| {
                format!(
                    "the patch {} of the mesh is in none of the patch lists (bodies[].patches, bodies[].sliding_patches, sliding_patches, fixed_patches, seals[].patches)",
                    p.name
                )
            })
        })
        .collect()
}

/// The nodes of a patch, rising, each once.
fn patch_nodes(mesh: &HandoffMesh, p: usize) -> Vec<usize> {
    let mut nodes: Vec<usize> = mesh
        .patch_faces(p)
        .flat_map(|f| mesh.face(f).iter().copied())
        .collect();
    nodes.sort_unstable();
    nodes.dedup();
    nodes
}

/// What breaks the weight rules of section 2: at most `limit` sentences.
/// `weights[b]` holds the weight of every point for body b.
pub(crate) fn weight_problems(
    mesh: &HandoffMesh,
    bodies: &[Body],
    weights: &[Vec<f64>],
    kinds: &[PatchKind],
    limit: usize,
) -> Vec<String> {
    let body = |b: usize| bodies.get(b).map_or("?", |body| body.name.as_str());
    let mut problems = Vec::new();
    let mut say = |text: String| {
        if problems.len() < limit {
            problems.push(text);
        }
    };
    for (b, w) in weights.iter().enumerate() {
        if let Some(i) = w.iter().position(|v| !(*v >= 0.0 && *v <= 1.0)) {
            say(format!(
                "the weight of point {i} for {} is {:e}, outside 0 to 1",
                body(b),
                w[i]
            ));
        }
    }
    for (p, kind) in kinds.iter().enumerate() {
        let name = &mesh.patches[p].name;
        for node in patch_nodes(mesh, p) {
            for (b, w) in weights.iter().enumerate() {
                let want = match kind {
                    PatchKind::Rigid(body) => Some(if *body == b { 1.0 } else { 0.0 }),
                    PatchKind::Fixed => Some(0.0),
                    PatchKind::BodySliding(_) | PatchKind::Sliding | PatchKind::Seal => None,
                };
                if let Some(want) = want
                    && w[node] != want
                {
                    say(format!(
                        "point {node} on the patch {name} has the weight {:e} for {}, but the patch lists ask for exactly {want}",
                        w[node],
                        body(b)
                    ));
                }
            }
        }
    }
    problems
}

/// The moved points of the rule of section 2: `steps[b]` is the vector
/// `d_b * a_b`, and for the bodies in order `x += w_b * step_b`.
pub(crate) fn move_points(rest: &[Vec3], weights: &[Vec<f64>], steps: &[Vec3], out: &mut [Vec3]) {
    for (i, (x0, x)) in rest.iter().zip(out.iter_mut()).enumerate() {
        let mut p = *x0;
        for (w, step) in weights.iter().zip(steps) {
            p.x += w[i] * step.x;
            p.y += w[i] * step.y;
            p.z += w[i] * step.z;
        }
        *x = p;
    }
}

/// The vector area of a ring, from the triangles about its first point.
fn ring_area(points: &[Vec3], ring: &[usize]) -> Vec3 {
    let Some(&first) = ring.first() else {
        return Vec3::ZERO;
    };
    let origin = points[first];
    let mut area = Vec3::ZERO;
    for pair in ring[1..].windows(2) {
        area = area + (points[pair[0]] - origin).cross(points[pair[1]] - origin);
    }
    area * 0.5
}

/// The vector area and the centroid of a face (see the module text).
fn face_centre(points: &[Vec3], ring: &[usize]) -> (Vec3, Vec3) {
    let mut mean = Vec3::ZERO;
    for &v in ring {
        mean = mean + points[v];
    }
    let mean = mean * (1.0 / ring.len() as f64);
    let mut triangles = Vec::with_capacity(ring.len());
    let mut area = Vec3::ZERO;
    for (k, &a) in ring.iter().enumerate() {
        let b = ring[(k + 1) % ring.len()];
        let t = (points[a] - mean).cross(points[b] - mean) * 0.5;
        area = area + t;
        triangles.push((t, (mean + points[a] + points[b]) * (1.0 / 3.0)));
    }
    let length = area.length();
    if length.is_nan() || length <= 0.0 {
        return (area, mean);
    }
    let normal = area * (1.0 / length);
    let (mut sum, mut moment) = (0.0, Vec3::ZERO);
    for (t, c) in triangles {
        let w = t.dot(normal);
        sum += w;
        moment = moment + c * w;
    }
    if sum > 0.0 {
        (area, moment * (1.0 / sum))
    } else {
        (area, mean)
    }
}

fn coordinate(p: Vec3, axis: usize) -> f64 {
    match axis {
        0 => p.x,
        1 => p.y,
        _ => p.z,
    }
}

/// Order `points` as a balanced k-d tree: the median of every slice by the
/// axis of its depth sits in the middle of the slice.
fn kd_build(points: &mut [Vec3], axis: usize) {
    if points.len() <= 1 {
        return;
    }
    let mid = points.len() / 2;
    points.select_nth_unstable_by(mid, |a, b| {
        coordinate(*a, axis).total_cmp(&coordinate(*b, axis))
    });
    let (low, high) = points.split_at_mut(mid);
    kd_build(low, (axis + 1) % 3);
    kd_build(&mut high[1..], (axis + 1) % 3);
}

/// The smallest squared distance from `q` to a point of the tree, if it is
/// below `best`.
fn kd_nearest(points: &[Vec3], axis: usize, q: Vec3, best: &mut f64) {
    if points.is_empty() {
        return;
    }
    let mid = points.len() / 2;
    let d = points[mid] - q;
    let d2 = d.dot(d);
    if d2 < *best {
        *best = d2;
    }
    let delta = coordinate(q, axis) - coordinate(points[mid], axis);
    let (near, far) = if delta < 0.0 {
        (&points[..mid], &points[mid + 1..])
    } else {
        (&points[mid + 1..], &points[..mid])
    };
    kd_nearest(near, (axis + 1) % 3, q, best);
    if delta * delta < *best {
        kd_nearest(far, (axis + 1) % 3, q, best);
    }
}

/// One row of the certificate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Row {
    pub domain_volume: f64,
    pub min_volume_ratio: f64,
    pub max_non_orthogonality_deg: f64,
    pub max_aspect_ratio: f64,
    pub min_clearance: Option<f64>,
    pub max_boundary_deviation: f64,
}

/// The interior face of a moved mesh with the largest non-orthogonality
/// ([`Replay::worst_face`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FaceBar {
    /// Interior faces above the limit.
    pub above: usize,
    pub face: usize,
    /// Its non-orthogonality now and in the stored mesh, degrees.
    pub angle: f64,
    pub stored: f64,
}

/// An epoch mesh that is moved and measured.
pub(crate) struct Replay {
    /// The mesh; its points are the moved ones after [`Replay::move_to`].
    pub mesh: HandoffMesh,
    rest: Vec<Vec3>,
    weights: Vec<Vec<f64>>,
    rest_volumes: Vec<f64>,
    /// Per body: the nodes on its rigid patches.
    rigid: Vec<Vec<usize>>,
    /// The nodes of the fixed walls as a k-d tree; they do not move.
    walls: Vec<Vec3>,
    /// Node, unit normal of its patch there (at rest), kind of the patch.
    surface: Vec<(usize, Vec3, PatchKind)>,
    steps: Vec<Vec3>,
    /// The cosine of the non-orthogonality of every interior face of the
    /// stored mesh, once [`Replay::remember_faces`] was called.
    rest_cosine: Vec<f64>,
}

impl Replay {
    /// `weights[b]` holds the weight of every point for body b; `kinds`
    /// the kind of every patch ([`classify`]).
    pub fn new(mesh: HandoffMesh, weights: Vec<Vec<f64>>, kinds: &[PatchKind]) -> Self {
        let rest = mesh.points.clone();
        let rest_volumes = mesh.cell_volumes().into_iter().map(|(v, _)| v).collect();
        let mut rigid = vec![Vec::new(); weights.len()];
        let mut walls = Vec::new();
        let mut surface = Vec::new();
        for (p, kind) in kinds.iter().enumerate() {
            let nodes = patch_nodes(&mesh, p);
            match kind {
                PatchKind::Rigid(b) => {
                    if let Some(list) = rigid.get_mut(*b) {
                        list.extend(&nodes);
                    }
                }
                PatchKind::Fixed if mesh.patches[p].role == PatchRole::Wall => {
                    walls.extend(nodes.iter().map(|&n| rest[n]));
                }
                _ => {}
            }
            let mut normals: BTreeMap<usize, Vec3> = BTreeMap::new();
            for f in mesh.patch_faces(p) {
                let ring = mesh.face(f);
                let area = ring_area(&rest, ring);
                for &v in ring {
                    let n = normals.entry(v).or_insert(Vec3::ZERO);
                    *n = *n + area;
                }
            }
            for (node, n) in normals {
                let length = n.length();
                if length > 0.0 && *kind != PatchKind::Seal {
                    surface.push((node, n * (1.0 / length), *kind));
                }
            }
        }
        for list in &mut rigid {
            list.sort_unstable();
            list.dedup();
        }
        kd_build(&mut walls, 0);
        let steps = vec![Vec3::ZERO; weights.len()];
        Self {
            mesh,
            rest,
            weights,
            rest_volumes,
            rigid,
            walls,
            surface,
            steps,
            rest_cosine: Vec::new(),
        }
    }

    /// Keep the non-orthogonality of every interior face of the mesh as
    /// it is now (the stored mesh) for [`Replay::worst_face`].
    pub fn remember_faces(&mut self) {
        let cells = self.cells();
        self.rest_cosine = (0..self.mesh.neighbour.len())
            .map(|f| self.face_cosine(f, &cells))
            .collect();
    }

    /// The cosine of the angle between the area vector of interior face
    /// `f` and the line between the centroids of its two cells.
    fn face_cosine(&self, f: usize, cells: &[(f64, Vec3)]) -> f64 {
        let mesh = &self.mesh;
        let (area, _) = face_centre(&mesh.points, mesh.face(f));
        let line = cells[mesh.neighbour[f]].1 - cells[mesh.owner[f]].1;
        let c = area.dot(line) / (area.length() * line.length());
        if c.is_nan() { -1.0 } else { c }
    }

    /// The interior face with the largest non-orthogonality of the mesh
    /// as it was last moved, and how many faces are above `limit`.
    /// `None` without [`Replay::remember_faces`] or without interior
    /// faces.
    pub fn worst_face(&self, cells: &[(f64, Vec3)], limit: f64) -> Option<FaceBar> {
        if self.rest_cosine.len() != self.mesh.neighbour.len() {
            return None;
        }
        let degrees = |c: f64| c.clamp(-1.0, 1.0).acos().to_degrees();
        let mut worst: Option<FaceBar> = None;
        let mut above = 0;
        for (f, rest) in self.rest_cosine.iter().enumerate() {
            let angle = degrees(self.face_cosine(f, cells));
            above += usize::from(angle > limit);
            if worst.as_ref().is_none_or(|w| angle > w.angle) {
                worst = Some(FaceBar {
                    above: 0,
                    face: f,
                    angle,
                    stored: degrees(*rest),
                });
            }
        }
        worst.map(|w| FaceBar { above, ..w })
    }

    /// The non-orthogonality of every interior face of the mesh as it
    /// was last moved, degrees.
    pub fn face_angles(&self, cells: &[(f64, Vec3)]) -> Vec<f64> {
        (0..self.mesh.neighbour.len())
            .map(|f| {
                self.face_cosine(f, cells)
                    .clamp(-1.0, 1.0)
                    .acos()
                    .to_degrees()
            })
            .collect()
    }

    /// The area centroid of face `f` of the mesh as it was last moved.
    pub fn face_position(&self, f: usize) -> Vec3 {
        face_centre(&self.mesh.points, self.mesh.face(f)).1
    }

    /// The weights of every point, per body.
    pub fn weights(&self) -> &[Vec<f64>] {
        &self.weights
    }

    /// Put the mesh back to its rest position.
    pub fn reset(&mut self) {
        self.steps.fill(Vec3::ZERO);
        self.mesh.points.clone_from(&self.rest);
    }

    /// Move the mesh by the rule of section 2; `steps[b]` is `d_b * a_b`.
    pub fn move_to(&mut self, steps: &[Vec3]) {
        self.steps = steps.to_vec();
        move_points(&self.rest, &self.weights, steps, &mut self.mesh.points);
    }

    /// Volume and centroid of every cell of the moved mesh.
    pub fn cells(&self) -> Vec<(f64, Vec3)> {
        self.mesh.cell_volumes()
    }

    /// The certificate row of the moved mesh, from its `cells`.
    pub fn row(&self, cells: &[(f64, Vec3)]) -> Row {
        let mesh = &self.mesh;
        let mut volume = 0.0;
        let mut ratio = f64::INFINITY;
        for ((v, _), rest) in cells.iter().zip(&self.rest_volumes) {
            volume += v;
            let r = v / rest;
            if r < ratio || r.is_nan() {
                ratio = if r.is_nan() { f64::NEG_INFINITY } else { r };
            }
        }
        let mut near = vec![f64::INFINITY; cells.len()];
        let mut far = vec![0.0f64; cells.len()];
        let mut cosine = 1.0f64;
        for f in 0..mesh.face_count() {
            let (area, centre) = face_centre(&mesh.points, mesh.face(f));
            let owner = mesh.owner[f];
            let mut reach = |c: usize| {
                let d = (centre - cells[c].1).length();
                near[c] = near[c].min(d);
                far[c] = far[c].max(d);
            };
            reach(owner);
            if let Some(&neighbour) = mesh.neighbour.get(f) {
                reach(neighbour);
                let line = cells[neighbour].1 - cells[owner].1;
                let c = area.dot(line) / (area.length() * line.length());
                cosine = if c.is_nan() { -1.0 } else { cosine.min(c) };
            }
        }
        let aspect = near
            .iter()
            .zip(&far)
            .map(|(n, f)| if *n > 0.0 { f / n } else { f64::INFINITY })
            .fold(1.0, f64::max);

        // rigid body nodes against the fixed walls and the other bodies
        let mut clearance = f64::INFINITY;
        for (b, nodes) in self.rigid.iter().enumerate() {
            if nodes.is_empty() {
                continue;
            }
            let mut others: Vec<Vec3> = self
                .rigid
                .iter()
                .enumerate()
                .filter(|(o, _)| *o != b)
                .flat_map(|(_, list)| list.iter().map(|&n| mesh.points[n]))
                .collect();
            kd_build(&mut others, 0);
            for &n in nodes {
                kd_nearest(&self.walls, 0, mesh.points[n], &mut clearance);
                kd_nearest(&others, 0, mesh.points[n], &mut clearance);
            }
        }

        let mut deviation = 0.0f64;
        for (node, normal, kind) in &self.surface {
            let moved = mesh.points[*node] - self.rest[*node];
            let step = |b: &usize| self.steps.get(*b).copied().unwrap_or(Vec3::ZERO);
            let d = match kind {
                PatchKind::Fixed | PatchKind::Sliding => moved.dot(*normal).abs(),
                PatchKind::BodySliding(b) => (moved - step(b)).dot(*normal).abs(),
                PatchKind::Rigid(b) => (moved - step(b)).length(),
                PatchKind::Seal => 0.0,
            };
            deviation = if d.is_nan() {
                f64::INFINITY
            } else {
                deviation.max(d)
            };
        }
        Row {
            domain_volume: volume,
            min_volume_ratio: ratio,
            max_non_orthogonality_deg: cosine.clamp(-1.0, 1.0).acos().to_degrees(),
            max_aspect_ratio: aspect,
            min_clearance: clearance.is_finite().then(|| clearance.sqrt()),
            max_boundary_deviation: deviation,
        }
    }
}

/// Which limit a row breaks, as a sentence, or `None`.
pub(crate) fn row_problem(row: &Row, limits: &super::Limits) -> Option<String> {
    if row.min_volume_ratio.is_nan() || row.min_volume_ratio <= 0.0 {
        return Some("a cell has a volume that is not positive".into());
    }
    if row.min_volume_ratio < limits.min_volume_ratio {
        return Some(format!(
            "the smallest cell volume ratio {:.4} is below min_volume_ratio {}",
            row.min_volume_ratio, limits.min_volume_ratio
        ));
    }
    if row.max_non_orthogonality_deg.is_nan()
        || row.max_non_orthogonality_deg > limits.max_non_orthogonality_deg
    {
        return Some(format!(
            "the largest non-orthogonality {:.2} degrees is above max_non_orthogonality_deg {}",
            row.max_non_orthogonality_deg, limits.max_non_orthogonality_deg
        ));
    }
    if row.max_aspect_ratio.is_nan() || row.max_aspect_ratio > limits.max_aspect_ratio {
        return Some(format!(
            "the largest aspect ratio {:.2} is above max_aspect_ratio {}",
            row.max_aspect_ratio, limits.max_aspect_ratio
        ));
    }
    if row.min_clearance.is_some_and(|c| c.is_nan() || c <= 0.0) {
        return Some("a body touches a wall or another body (clearance 0)".into());
    }
    if row.max_boundary_deviation.is_nan()
        || row.max_boundary_deviation > limits.max_boundary_deviation
    {
        return Some(format!(
            "a boundary node leaves its patch by {:e} m, above max_boundary_deviation {:e}",
            row.max_boundary_deviation, limits.max_boundary_deviation
        ));
    }
    None
}

/// The four closure measures of a transfer between the cells `old` and
/// `new` (volume and centroid of every cell of the two meshes at the
/// angle of the event).
pub(crate) fn closure(t: &Transfer, old: &[(f64, Vec3)], new: &[(f64, Vec3)]) -> Closure {
    let worst = |a: f64, b: f64| if b > a || b.is_nan() { b } else { a };
    let mut handed = vec![0.0f64; old.len()];
    let mut moment = vec![Vec3::ZERO; old.len()];
    let mut has_row = vec![false; old.len()];
    let mut c = Closure {
        rows: 0.0,
        columns: 0.0,
        moments: 0.0,
        identity: 0.0,
    };
    for (r, &j) in t.rows.iter().enumerate() {
        let mut sum = 0.0;
        for (i, v, centroid) in t.row(r) {
            sum += v;
            handed[i] += v;
            moment[i] = moment[i] + centroid * v;
            has_row[i] = true;
        }
        c.rows = worst(c.rows, (sum - new[j].0).abs() / new[j].0);
    }
    for (j, same) in t.identity.iter().enumerate() {
        if let Some(i) = *same {
            handed[i] += new[j].0;
            moment[i] = moment[i] + new[j].1 * new[j].0;
            c.identity = worst(c.identity, (new[j].0 - old[i].0).abs() / old[i].0);
        }
    }
    for (i, (v, x)) in old.iter().enumerate() {
        c.columns = worst(c.columns, (handed[i] - v).abs() / v);
        if has_row[i] {
            // about the cell's own centroid: Σ_j V_ij (c_ij − x_i), which
            // is Σ_j V_ij c_ij − V_i x_i where the column closes and does
            // not depend on where the origin lies where it does not (two
            // meshes of one domain whose curved walls are cut with other
            // chords, `motion.transfer` with a larger `closure`)
            let miss = (moment[i] - *x * handed[i]).length();
            c.moments = worst(c.moments, miss / (v * v.cbrt()));
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant (MOT-15): the moment measure of a transfer does not
    /// depend on where the origin lies, also when an old cell is covered
    /// only in part (the columns open). Measuring Σ V_ij c_ij − V_i x_i
    /// breaks it: a cube covered by half its volume 1000 m from the origin
    /// then reads as a moment of 500 cell sizes. No other test moves a
    /// partial cover away from the origin.
    #[test]
    fn the_moment_measure_does_not_depend_on_the_origin() {
        let measure = |o: f64| {
            let t = Transfer {
                from_epoch: 0,
                to_epoch: 1,
                theta: 0.0,
                from_cells: 1,
                identity: vec![None],
                rows: vec![0],
                offsets: vec![0, 1],
                columns: vec![0],
                volumes: vec![0.5],
                centroids: vec![Vec3::new(o + 0.25, o + 0.5, o + 0.5)],
            };
            closure(
                &t,
                &[(1.0, Vec3::new(o + 0.5, o + 0.5, o + 0.5))],
                &[(0.5, Vec3::new(o + 0.25, o + 0.5, o + 0.5))],
            )
        };
        let (near, far) = (measure(0.0), measure(1000.0));
        assert_eq!(near.columns, 0.5);
        assert!((near.moments - 0.125).abs() < 1e-15, "{}", near.moments);
        assert!(
            (far.moments - near.moments).abs() < 1e-10,
            "{}",
            far.moments
        );
    }

    /// Invariant (MOT-08): the nearest-point search of the clearance finds
    /// the same distance as trying every pair, also for points in one
    /// plane (a flat head). A wrong side test or pruning rule in the tree
    /// breaks it.
    #[test]
    fn the_tree_finds_the_nearest_point() {
        let mut seed = 7u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for flat in [false, true] {
            let points: Vec<Vec3> = (0..300)
                .map(|_| Vec3::new(if flat { 0.0 } else { next() }, next(), next()))
                .collect();
            let mut tree = points.clone();
            kd_build(&mut tree, 0);
            for _ in 0..200 {
                let q = Vec3::new(next() * 2.0 - 0.5, next() * 2.0 - 0.5, next() * 2.0 - 0.5);
                let brute = points
                    .iter()
                    .map(|p| (*p - q).dot(*p - q))
                    .fold(f64::INFINITY, f64::min);
                let mut best = f64::INFINITY;
                kd_nearest(&tree, 0, q, &mut best);
                assert_eq!(best, brute);
            }
        }
    }

    /// Invariant (MOT-08): the centroid of a planar face is its area
    /// centroid, not its node average: an L-shaped hexagon has the one of
    /// its two rectangles. Weighting the triangles by anything but their
    /// signed area breaks it.
    #[test]
    fn a_face_centre_is_the_area_centroid() {
        let points = [
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::new(2.0, 1.0, 0.0),
            Vec3::new(1.0, 1.0, 0.0),
            Vec3::new(1.0, 2.0, 0.0),
            Vec3::new(0.0, 2.0, 0.0),
        ];
        let ring = [0, 1, 2, 3, 4, 5];
        let (area, centre) = face_centre(&points, &ring);
        assert!((area - Vec3::new(0.0, 0.0, 3.0)).length() < 1e-15);
        assert!((ring_area(&points, &ring) - area).length() < 1e-15);
        // rectangles 2 x 1 (centre 1, 0.5) and 1 x 1 (centre 0.5, 1.5)
        let want = Vec3::new((2.0 * 1.0 + 0.5) / 3.0, (2.0 * 0.5 + 1.5) / 3.0, 0.0);
        assert!((centre - want).length() < 1e-15, "{centre:?}");
    }
}
