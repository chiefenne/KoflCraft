//! Node placement and hexahedra of a checked block topology.
//!
//! Every topological entity is gridded once: vertices, then each edge (its
//! curve and law), then each block face by 2D transfinite interpolation of
//! its four edges, then each block interior by 3D transfinite interpolation
//! of its six faces (Gordon and Hall, "Construction of curvilinear
//! co-ordinate systems and applications to mesh generation", Int. J. Numer.
//! Meth. Eng. 7, 1973; Thompson, Warsi and Mastin, *Numerical Grid
//! Generation*, 1985, chapter 8). A block that meets a face or edge built
//! by another block reads the stored nodes through the orientation map of
//! the two local frames, so shared faces match node for node without any
//! tolerance welding (BS-05), and boundary nodes are never moved (BS-08).
//!
//! The interior nodes of a face listed under a surface are projected onto
//! it (BS-07) before the block interiors are filled, so the interiors see
//! the exact wall.
//!
//! Interior parameters follow the edge distributions: where opposite edges
//! carry different laws, the parameter of a node blends the chord-length
//! fractions of its edges, so grid lines join matching nodes.
//!
//! A spacing that the edge laws (geometric, two-sided) set at a boundary
//! face, a wall above all, or at a face between two domains (a contact
//! between materials) holds on every grid line that leaves that face
//! between those edges, not on the edges alone: the interpolation blends
//! fractions, so where a block is thicker between its edges than at them
//! the first cell of a line would be taller by that ratio. After the
//! interpolation the nodes of each such line slide along it so that its
//! cell at the boundary is the edges' ([`line_fractions`]: a smooth map of
//! its fractions with the slope there that the edges set). Lines whose end
//! cells are already the edges' stay; an end without such a spacing keeps
//! the cell the interpolation gave it, so ends inside the domain (toward a
//! block face between two blocks of one domain, clustering along a wall)
//! are as before,
//! and faces and blocks whose edges are all uniform are not touched.

use std::collections::HashMap;

use mesh_core::block::{
    BLOCK_FACES, BlockTopology, Curve, Distribution, EdgeEnd, Surface, corner_slot, face_key,
};
use mesh_core::geometry::Vec3;

use super::attach::{SHARP_DEG, TriSurface, smooth_triangles};
use super::distribution::{Evaluator, fractions};
use super::feature::FeatureCurve;
use super::{
    Checked, DEFAULT_EDGE, Issue, check, corner_edges, edge_key, edge_slots, face_vertices,
};

/// The cells of one block: cell `first_cell + i + ni (j + nj k)` is the
/// cell (i, j, k).
#[derive(Clone, Debug, PartialEq)]
pub struct BlockRange {
    pub block: usize,
    pub domain: String,
    pub cells: [usize; 3],
    pub first_cell: usize,
}

/// Achieved spacing of one edge (BS-06).
#[derive(Clone, Debug, PartialEq)]
pub struct EdgeReport {
    pub vertices: [usize; 2],
    pub cells: usize,
    pub length: f64,
    pub first_spacing: f64,
    pub last_spacing: f64,
    /// Largest ratio of neighbouring cell lengths along the edge, ≥ 1.
    pub max_growth: f64,
    /// How a straight edge on an STL surface was put on it.
    pub follows: Option<EdgeFollows>,
    /// What the edge's law could not hold (the growth law gives way, BS-06).
    pub note: Option<String>,
}

/// How a straight block edge whose boundary faces all lie on one STL or
/// STEP surface is put on it (B2 part 3, BS-07): along the feature curve
/// both its vertices lie on (a crease; on STEP a chain of sharp CAD
/// edges), else projected onto the surface.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeFollows {
    FeatureCurve,
    Surface,
    CadEdge,
    CadSurface,
}

/// Samples per curve segment of the path an edge's nodes are spaced on.
const PATH_SAMPLES: usize = 32;

/// Per block quality (BS-13).
#[derive(Clone, Debug, PartialEq)]
pub struct BlockQuality {
    pub block: usize,
    /// Smallest corner Jacobian determinant of any hexahedron.
    pub min_jacobian: f64,
    /// Smallest corner determinant of unit edge vectors, in (−1, 1].
    pub min_scaled_jacobian: f64,
    /// Largest ratio of longest to shortest edge of a hexahedron.
    pub max_aspect_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct BlockGrid {
    pub points: Vec<Vec3>,
    /// Hexahedra in VTK order: (i,j,k), (i+1,j,k), (i+1,j+1,k), (i,j+1,k),
    /// then the same at k+1.
    pub hexes: Vec<[usize; 8]>,
    pub blocks: Vec<BlockRange>,
    /// Boundary quads wound outward, with patch index and owner cell.
    pub boundary: Vec<([usize; 4], usize, usize)>,
    pub edges: Vec<EdgeReport>,
    pub checked: Checked,
    /// The patch of each of a block's six faces (order of `BLOCK_FACES`),
    /// `None` for a face shared with another block.
    pub face_patches: Vec<[Option<usize>; 6]>,
    /// The projection surfaces of the topology, and for each boundary quad
    /// the one its block face is listed under.
    pub surfaces: Vec<mesh_core::block::Surface>,
    pub boundary_surfaces: Vec<Option<usize>>,
    /// The smooth triangle surfaces of the topology's `meshes` (STL
    /// patches), index as in [`mesh_core::block::Surface::Mesh`].
    pub meshes: Vec<TriSurface>,
    /// For each block, which of its six faces meets other blocks at a
    /// T-junction (a coarse face or a sub-face, BS-21).
    pub junction_faces: Vec<[bool; 6]>,
    /// The interior nodes of block edges that follow a kept feature curve
    /// (mesh index, curve index in [`TriSurface::feature_curves`], nodes):
    /// they slide only along it, also where the edge is tangent and the
    /// grid has no crease there (keep or relax, B2 step 3).
    pub curve_nodes: Vec<(usize, usize, Vec<usize>)>,
}

/// Outward faces of a hexahedron in local node slots.
pub const HEX_FACES: [[usize; 4]; 6] = [
    [0, 4, 7, 3], // i = 0
    [1, 2, 6, 5], // i = 1
    [0, 1, 5, 4], // j = 0
    [3, 7, 6, 2], // j = 1
    [0, 3, 2, 1], // k = 0
    [4, 5, 6, 7], // k = 1
];

struct StoredFace {
    corners: [usize; 4],
    dims: [usize; 2],
    ids: Vec<usize>,
}

struct Builder<'a> {
    t: &'a BlockTopology,
    checked: &'a Checked,
    points: Vec<Vec3>,
    edges: HashMap<(usize, usize), Vec<usize>>,
    faces: HashMap<[usize; 4], StoredFace>,
    reports: Vec<EdgeReport>,
    /// The law of each edge gridded from its own curve, seen from the
    /// lower vertex to the higher (the pieces of an edge through a
    /// T-junction have theirs, the whole has none).
    laws: Laws,
    /// The interpolated (and projected) position of every face node that
    /// the correction of its grid line moved: block interiors are
    /// interpolated from these, then corrected themselves, so a block split
    /// in two grids as the whole did.
    unmapped: HashMap<usize, Vec3>,
    /// The smooth surfaces of the topology's meshes, the distance a
    /// vertex may be off each, and the straight edges whose boundary
    /// faces all lie on one of them.
    meshes: &'a [TriSurface],
    mesh_tolerance: Vec<f64>,
    on_mesh: HashMap<(usize, usize), usize>,
    /// The feature curves of each mesh, found on first use.
    curves: HashMap<usize, Vec<FeatureCurve>>,
    curve_nodes: Vec<(usize, usize, Vec<usize>)>,
}

impl Builder<'_> {
    /// The feature curve of mesh `m` that joins vertices `from` and `to`
    /// and the path between them along it ([`feature_path`]).
    fn feature_path(&mut self, m: usize, from: usize, to: usize) -> Option<(usize, Vec<Vec3>)> {
        let meshes = self.meshes;
        let curves = self
            .curves
            .entry(m)
            .or_insert_with(|| meshes[m].feature_curves(SHARP_DEG));
        feature_path(
            curves,
            self.t.vertices[from],
            self.t.vertices[to],
            self.mesh_tolerance[m],
        )
    }

    /// The interior nodes of an edge of `n` cells along a path, spaced by
    /// its arc length with the law, and the path's length.
    fn on_path(
        &self,
        path: &[Vec3],
        law: &mesh_core::block::Distribution,
        n: usize,
    ) -> Result<(Vec<Vec3>, f64), String> {
        let mut acc = vec![0.0; path.len()];
        for k in 1..path.len() {
            acc[k] = acc[k - 1] + (path[k] - path[k - 1]).length();
        }
        let total = acc[path.len() - 1];
        let s = fractions(law, n, total)?;
        let mut k = 1;
        let mut out = Vec::with_capacity(n.saturating_sub(1));
        for &f in &s[1..n] {
            let target = f * total;
            while k + 1 < path.len() && acc[k] < target {
                k += 1;
            }
            let span = acc[k] - acc[k - 1];
            let w = if span > 0.0 {
                ((target - acc[k - 1]) / span).clamp(0.0, 1.0)
            } else {
                0.0
            };
            out.push(path[k - 1] + (path[k] - path[k - 1]) * w);
        }
        Ok((out, total))
    }

    /// Node ids from `a` to `b` along the edge, built on first use. An edge
    /// through T-junctions joins the nodes of its pieces; a cut inside a
    /// coarse face has its nodes from that face.
    fn edge(&mut self, a: usize, b: usize, n: usize) -> Result<Vec<usize>, String> {
        let key = edge_key(a, b);
        let checked: &Checked = self.checked;
        let jn = &checked.junctions;
        if !self.edges.contains_key(&key) && jn.cuts.contains_key(&key) {
            return Err(format!(
                "edge {}–{} lies inside a coarse face that is not gridded yet",
                key.0, key.1
            ));
        }
        if !self.edges.contains_key(&key) && jn.through.contains_key(&key) {
            let chain = jn.through[&key].clone();
            let mut ids = vec![chain[0]];
            for w in chain.windows(2) {
                let m = checked
                    .edge_counts
                    .get(&edge_key(w[0], w[1]))
                    .copied()
                    .ok_or_else(|| format!("the piece {}–{} has no cell count", w[0], w[1]))?;
                let part = self.edge(w[0], w[1], m)?;
                ids.extend(&part[1..]);
            }
            self.edges.insert(key, ids);
        }
        if !self.edges.contains_key(&key) {
            let spec = self
                .t
                .edges
                .iter()
                .find(|e| edge_key(e.vertices[0], e.vertices[1]) == key);
            let (from, to, curve, law) = match spec {
                Some(s) => (
                    s.vertices[0],
                    s.vertices[1],
                    s.curve.clone(),
                    s.distribution.clone(),
                ),
                None => (key.0, key.1, DEFAULT_EDGE.0, DEFAULT_EDGE.1),
            };
            let ev = Evaluator::new(self.t.vertices[from], self.t.vertices[to], &curve)?;
            let along = match curve {
                Curve::Line => self.on_mesh.get(&key).copied(),
                _ => None,
            };
            let feature = along.and_then(|m| self.feature_path(m, from, to));
            // a curved edge (arc, spline) that lies on a kept edge keeps its
            // own nodes, put on the kept edge, and they slide along it
            let curved = match (&curve, self.on_mesh.get(&key).copied()) {
                (Curve::Line, _) | (_, None) => None,
                (_, Some(m)) => self.feature_path(m, from, to).and_then(|(c, _)| {
                    let tol = self.mesh_tolerance[m];
                    let kept = &self.curves[&m][c];
                    (1..8)
                        .all(|k| {
                            let p = ev.at(k as f64 / 8.0);
                            kept.closest(p)
                                .is_some_and(|q| (q.point - p).length() <= tol)
                        })
                        .then_some((m, c))
                }),
            };
            let on_curve = feature
                .as_ref()
                .map(|f| (along.unwrap_or(0), f.0))
                .or(curved);
            let (interior, length, follows) = match (curved, feature) {
                (Some((m, c)), _) => {
                    let s = fractions(&law, n, ev.length())?;
                    let kept = &self.curves[&m][c];
                    let pts: Vec<Vec3> = s[1..n]
                        .iter()
                        .map(|&f| {
                            let p = ev.at(f);
                            kept.closest(p).map_or(p, |q| q.point)
                        })
                        .collect();
                    let how = if self.meshes[m].is_exact() {
                        EdgeFollows::CadEdge
                    } else {
                        EdgeFollows::FeatureCurve
                    };
                    (pts, ev.length(), Some(how))
                }
                (None, feature) => match feature {
                    Some((c, path)) => {
                        let (pts, length) = self.on_path(&path, &law, n)?;
                        let curve = &self.curves[&along.unwrap_or(0)][c];
                        let pts = pts
                            .into_iter()
                            .map(|p| curve.closest(p).map_or(p, |q| q.point))
                            .collect();
                        let exact = self.meshes[along.unwrap_or(0)].is_exact();
                        let how = if exact {
                            EdgeFollows::CadEdge
                        } else {
                            EdgeFollows::FeatureCurve
                        };
                        (pts, length, Some(how))
                    }
                    None => {
                        let s = fractions(&law, n, ev.length())?;
                        let mut pts: Vec<Vec3> = s[1..n].iter().map(|&f| ev.at(f)).collect();
                        let mut follows = None;
                        if let Some(m) = along {
                            for p in &mut pts {
                                if let Some((q, _)) = self.meshes[m].closest(*p) {
                                    *p = q;
                                }
                            }
                            follows = Some(if self.meshes[m].is_exact() {
                                EdgeFollows::CadSurface
                            } else {
                                EdgeFollows::Surface
                            });
                        }
                        (pts, ev.length(), follows)
                    }
                },
            };
            let mut ids = Vec::with_capacity(n + 1);
            ids.push(from);
            for p in interior {
                ids.push(self.points.len());
                self.points.push(p);
            }
            ids.push(to);
            if let Some((m, c)) = on_curve {
                self.curve_nodes.push((m, c, ids[1..n].to_vec()));
            }
            let lengths: Vec<f64> = ids
                .windows(2)
                .map(|w| (self.points[w[1]] - self.points[w[0]]).length())
                .collect();
            let max_growth = lengths
                .windows(2)
                .map(|w| (w[1] / w[0]).max(w[0] / w[1]))
                .fold(1.0, f64::max);
            self.reports.push(EdgeReport {
                vertices: [from, to],
                cells: n,
                length,
                first_spacing: lengths[0],
                last_spacing: lengths[n - 1],
                max_growth,
                follows,
                note: super::distribution::law_note(&law, n, length),
            });
            if from != key.0 {
                ids.reverse();
            }
            self.edges.insert(key, ids);
            self.laws
                .insert(key, if from == key.0 { law } else { law.reversed() });
        }
        let ids = &self.edges[&key];
        if ids.len() != n + 1 {
            return Err(format!("edge {}–{} has two cell counts", key.0, key.1));
        }
        let mut ids = ids.clone();
        if a != key.0 {
            ids.reverse();
        }
        Ok(ids)
    }
}

/// The length of a polyline and its point half way along.
fn half_way(p: &[Vec3]) -> (f64, Vec3) {
    let total: f64 = p.windows(2).map(|w| (w[1] - w[0]).length()).sum();
    let mut acc = 0.0;
    for w in p.windows(2) {
        let l = (w[1] - w[0]).length();
        if acc + l >= 0.5 * total && l > 0.0 {
            return (total, w[0] + (w[1] - w[0]) * ((0.5 * total - acc) / l));
        }
        acc += l;
    }
    (total, p[p.len() / 2])
}

/// Chord-length fractions of a polyline of points.
fn chord_fractions(p: &[Vec3]) -> Vec<f64> {
    let mut s = vec![0.0; p.len()];
    for k in 1..p.len() {
        s[k] = s[k - 1] + (p[k] - p[k - 1]).length();
    }
    let total = s[p.len() - 1];
    s.iter_mut().for_each(|v| *v /= total);
    s
}

/// The feature curve that joins points `a` and `b` (both within `tol` of
/// it), and the path between them along it: the way round whose midpoint
/// is nearest the chord's, within three quarters of the chord, and at
/// most three chords long.
pub fn feature_path(
    curves: &[FeatureCurve],
    a: Vec3,
    b: Vec3,
    tol: f64,
) -> Option<(usize, Vec<Vec3>)> {
    let chord = (b - a).length();
    let mid = (a + b) * 0.5;
    let mut best: Option<(usize, Vec<Vec3>, f64)> = None;
    for (c, curve) in curves.iter().enumerate() {
        let (Some((ua, da)), Some((ub, db))) = (curve.locate(a), curve.locate(b)) else {
            continue;
        };
        if da > tol || db > tol || (ua - ub).abs() < 1e-9 {
            continue;
        }
        let ways: &[bool] = if curve.closed {
            &[true, false]
        } else {
            &[ub > ua]
        };
        for &forward in ways {
            let path = curve.path(ua, ub, forward, PATH_SAMPLES);
            let (len, at_half) = half_way(&path);
            let off = (at_half - mid).length();
            if off > 0.75 * chord || len > 3.0 * chord {
                continue;
            }
            if best.as_ref().is_none_or(|b| off < b.2) {
                best = Some((c, path, off));
            }
        }
    }
    best.map(|(c, path, _)| (c, path))
}

/// Build the grid of a topology: check, then grid edges, faces, blocks.
pub fn build(t: &BlockTopology) -> Result<BlockGrid, Vec<Issue>> {
    let checked = check(t)?;
    let fail = |m: String| {
        vec![Issue {
            kind: "grid",
            message: m,
        }]
    };
    let meshes = mesh_surfaces(t);
    let on_mesh = edges_on_meshes(t);
    let mut g = Builder {
        t,
        checked: &checked,
        points: t.vertices.clone(),
        edges: HashMap::new(),
        faces: HashMap::new(),
        reports: Vec::new(),
        laws: Laws::new(),
        unmapped: HashMap::new(),
        meshes: &meshes,
        mesh_tolerance: t
            .meshes
            .iter()
            .map(|m| super::MESH_VERTEX_TOLERANCE * m.diagonal())
            .collect(),
        on_mesh,
        curves: HashMap::new(),
        curve_nodes: Vec::new(),
    };
    coarse_faces(&mut g).map_err(fail)?;
    let mut hexes = Vec::with_capacity(checked.cells);
    let mut blocks = Vec::with_capacity(t.blocks.len());
    let mut boundary = Vec::new();
    let mut boundary_surfaces = Vec::new();
    let mut face_patches = Vec::with_capacity(t.blocks.len());
    let mut patch_of: HashMap<[usize; 4], usize> = HashMap::new();
    for (p, patch) in t.patches.iter().enumerate() {
        for &f in &patch.faces {
            patch_of.insert(face_key(f), p);
        }
    }
    let mut surface_of: HashMap<[usize; 4], usize> = HashMap::new();
    for (sn, spec) in t.surfaces.iter().enumerate() {
        for &f in &spec.faces {
            surface_of.insert(face_key(f), sn);
        }
    }
    // block faces between two domains: a spacing holds there as at a
    // boundary face
    let mut domain_of: HashMap<[usize; 4], &str> = HashMap::new();
    let mut contact: std::collections::HashSet<[usize; 4]> = std::collections::HashSet::new();
    for block in &t.blocks {
        for f in 0..6 {
            let key = face_key(face_vertices(&block.vertices, f));
            if *domain_of.entry(key).or_insert(&block.domain) != block.domain {
                contact.insert(key);
            }
        }
    }
    for (b, block) in t.blocks.iter().enumerate() {
        let n = block.cells;
        // whether the block's face across `axis` at `side` is a boundary
        // face or a contact between two domains
        let on_boundary = |axis: usize, side: usize| {
            BLOCK_FACES
                .iter()
                .position(|&(fixed, s, _, _)| fixed == axis && s == side)
                .is_some_and(|f| {
                    let key = face_key(face_vertices(&block.vertices, f));
                    patch_of.contains_key(&key) || contact.contains(&key)
                })
        };
        let idx = |i: usize, j: usize, k: usize| i + (n[0] + 1) * (j + (n[1] + 1) * k);
        let mut local = vec![usize::MAX; (n[0] + 1) * (n[1] + 1) * (n[2] + 1)];
        let at = |c: [usize; 3]| idx(c[0], c[1], c[2]);
        // edges
        for (axis, s, e) in edge_slots() {
            let ids = g
                .edge(block.vertices[s], block.vertices[e], n[axis])
                .map_err(fail)?;
            let sc = super::slot_corner(s);
            let c: [usize; 3] = std::array::from_fn(|d| sc[d] * n[d]);
            for (m, id) in ids.into_iter().enumerate() {
                let mut q = c;
                q[axis] = m;
                local[at(q)] = id;
            }
        }
        // faces
        for (f, &(fixed, side, a, bx)) in BLOCK_FACES.iter().enumerate() {
            let corners = face_vertices(&block.vertices, f);
            let key = face_key(corners);
            let (m1, m2) = (n[a], n[bx]);
            let pos = |ca: usize, cb: usize| {
                let mut q = [0; 3];
                q[fixed] = side * n[fixed];
                q[a] = ca;
                q[bx] = cb;
                at(q)
            };
            if let Some(sf) = g.faces.get(&key) {
                let place = |v: usize| sf.corners.iter().position(|&c| c == v);
                let qc = |p: usize| -> [i64; 2] {
                    let [n1, n2] = sf.dims.map(|d| d as i64);
                    [[0, 0], [n1, 0], [n1, n2], [0, n2]][p]
                };
                let (Some(p00), Some(p10), Some(p01)) =
                    (place(corners[0]), place(corners[1]), place(corners[3]))
                else {
                    return Err(fail(format!(
                        "face {key:?} does not match its stored corners"
                    )));
                };
                let (o, ea, eb) = (qc(p00), qc(p10), qc(p01));
                let da = [ea[0] - o[0], ea[1] - o[1]];
                let db = [eb[0] - o[0], eb[1] - o[1]];
                let len = |d: [i64; 2]| d[0].abs() + d[1].abs();
                if len(da) != m1 as i64 || len(db) != m2 as i64 {
                    return Err(fail(format!("face {key:?} has two sizes")));
                }
                let (ua, ub) = (
                    [da[0] / m1 as i64, da[1] / m1 as i64],
                    [db[0] / m2 as i64, db[1] / m2 as i64],
                );
                let w = sf.dims[0] as i64 + 1;
                for cb in 0..=m2 {
                    for ca in 0..=m1 {
                        let p = o[0] + ua[0] * ca as i64 + ub[0] * cb as i64;
                        let q = o[1] + ua[1] * ca as i64 + ub[1] * cb as i64;
                        let id = sf.ids[(p + w * q) as usize];
                        let slot = pos(ca, cb);
                        if local[slot] != usize::MAX && local[slot] != id {
                            return Err(fail(format!(
                                "face {key:?} does not match the nodes of its edges"
                            )));
                        }
                        local[slot] = id;
                    }
                }
            } else {
                // 2D TFI of the face from its four edges
                let side = |local: &Vec<usize>, r: &mut dyn Iterator<Item = (usize, usize)>| {
                    r.map(|(ca, cb)| local[pos(ca, cb)]).collect::<Vec<usize>>()
                };
                let bottom = side(&local, &mut (0..=m1).map(|i| (i, 0)));
                let top = side(&local, &mut (0..=m1).map(|i| (i, m2)));
                let left = side(&local, &mut (0..=m2).map(|j| (0, j)));
                let right = side(&local, &mut (0..=m2).map(|j| (m1, j)));
                let surface = surface_of.get(&key).map(|&sn| t.surfaces[sn].surface);
                let onto = |p: Vec3| match surface {
                    Some(Surface::Mesh { index }) => meshes
                        .get(index)
                        .and_then(|m| m.closest(p))
                        .map_or(p, |(q, _)| q),
                    Some(s) => s.project(p),
                    None => p,
                };
                let project: Option<&dyn Fn(Vec3) -> Vec3> = surface.is_some().then_some(&onto);
                // rows end on the block faces across the first axis,
                // columns on those across the second
                let ends = LineEnds {
                    laws: &g.laws,
                    boundary: [
                        [on_boundary(a, 0), on_boundary(a, 1)],
                        [on_boundary(bx, 0), on_boundary(bx, 1)],
                    ],
                };
                let ids = tfi_face(
                    &mut g.points,
                    &bottom,
                    &top,
                    &left,
                    &right,
                    project,
                    Some((&ends, &mut g.unmapped)),
                );
                for j in 0..=m2 {
                    for i in 0..=m1 {
                        local[pos(i, j)] = ids[i + (m1 + 1) * j];
                    }
                }
                g.faces.insert(
                    key,
                    StoredFace {
                        corners,
                        dims: [m1, m2],
                        ids,
                    },
                );
            }
        }
        // 3D TFI of the interior
        let ends = LineEnds {
            laws: &g.laws,
            boundary: std::array::from_fn(|axis| [on_boundary(axis, 0), on_boundary(axis, 1)]),
        };
        fill_interior(&mut g.points, &mut local, n, &ends, &g.unmapped);
        if local.contains(&usize::MAX) {
            return Err(fail(format!("block {b} has nodes that were not placed")));
        }
        let first_cell = hexes.len();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    hexes.push([
                        local[idx(i, j, k)],
                        local[idx(i + 1, j, k)],
                        local[idx(i + 1, j + 1, k)],
                        local[idx(i, j + 1, k)],
                        local[idx(i, j, k + 1)],
                        local[idx(i + 1, j, k + 1)],
                        local[idx(i + 1, j + 1, k + 1)],
                        local[idx(i, j + 1, k + 1)],
                    ]);
                }
            }
        }
        let mut patches_here = [None; 6];
        for (f, &(fixed, side, _, _)) in BLOCK_FACES.iter().enumerate() {
            let Some(&patch) = patch_of.get(&face_key(face_vertices(&block.vertices, f))) else {
                continue;
            };
            patches_here[f] = Some(patch);
            let surface = surface_of
                .get(&face_key(face_vertices(&block.vertices, f)))
                .copied();
            for k in 0..n[2] {
                for j in 0..n[1] {
                    for i in 0..n[0] {
                        let c = [i, j, k];
                        if c[fixed] != side * (n[fixed] - 1) {
                            continue;
                        }
                        let cell = first_cell + i + n[0] * (j + n[1] * k);
                        let hex = hexes[cell];
                        boundary.push((HEX_FACES[f].map(|s| hex[s]), patch, cell));
                        boundary_surfaces.push(surface);
                    }
                }
            }
        }
        face_patches.push(patches_here);
        blocks.push(BlockRange {
            block: b,
            domain: block.domain.clone(),
            cells: n,
            first_cell,
        });
    }
    let junction_faces = checked.junctions.block_faces(t);
    if g.points.len() != checked.points {
        return Err(fail(format!(
            "{} nodes placed where the topology has {}",
            g.points.len(),
            checked.points
        )));
    }
    let curve_nodes = std::mem::take(&mut g.curve_nodes);
    Ok(BlockGrid {
        points: g.points,
        hexes,
        blocks,
        boundary,
        edges: g.reports,
        checked,
        face_patches,
        surfaces: t.surfaces.iter().map(|s| s.surface).collect(),
        boundary_surfaces,
        meshes,
        junction_faces,
        curve_nodes,
    })
}

/// The edges of boundary block faces whose boundary faces all lie on one
/// mesh surface (STL patches), with the mesh's index.
pub(crate) fn edges_on_meshes(t: &BlockTopology) -> HashMap<(usize, usize), usize> {
    let mut mesh_of: HashMap<[usize; 4], usize> = HashMap::new();
    for spec in &t.surfaces {
        if let Surface::Mesh { index } = spec.surface {
            for &f in &spec.faces {
                mesh_of.insert(face_key(f), index);
            }
        }
    }
    let mut boundary: std::collections::HashSet<[usize; 4]> = std::collections::HashSet::new();
    for patch in &t.patches {
        for &f in &patch.faces {
            boundary.insert(face_key(f));
        }
    }
    let mut seen: HashMap<(usize, usize), Option<usize>> = HashMap::new();
    for block in &t.blocks {
        for f in 0..6 {
            let corners = face_vertices(&block.vertices, f);
            let key = face_key(corners);
            if !boundary.contains(&key) {
                continue;
            }
            let m = mesh_of.get(&key).copied();
            for i in 0..4 {
                let e = edge_key(corners[i], corners[(i + 1) % 4]);
                match seen.get(&e) {
                    Some(&old) if old != m => {
                        seen.insert(e, None);
                    }
                    Some(_) => {}
                    None => {
                        seen.insert(e, m);
                    }
                }
            }
        }
    }
    seen.into_iter()
        .filter_map(|(e, m)| m.map(|m| (e, m)))
        .collect()
}

/// The smooth triangle surfaces of a topology's meshes (STL patches), or
/// their exact geometry (STEP faces).
/// Every edge of them has its keep-or-relax class (`block::edges`) against
/// the topology's block faces on it and the engineer's choices.
pub fn mesh_surfaces(t: &BlockTopology) -> Vec<TriSurface> {
    let cells = super::edges::mesh_cells(t);
    t.meshes
        .iter()
        .enumerate()
        .map(|(i, m)| {
            let mut s = match &m.exact {
                Some(e) => TriSurface::from_exact(e.clone()),
                None => smooth_triangles(m.vertices.clone(), m.triangles.clone(), SHARP_DEG),
            };
            s.classify_edges(&cells[i], &m.keep, &m.relax);
            s
        })
        .collect()
}

/// The law of each gridded edge, seen from its lower vertex to its higher.
type Laws = HashMap<(usize, usize), Distribution>;

/// The laws of the edges a face or block is interpolated from, and for the
/// grid lines along each of its axes whether their start and their end lie
/// on a boundary face (a face of a patch): only there does an end cell the
/// edges set hold on every line.
struct LineEnds<'a, const AXES: usize> {
    laws: &'a Laws,
    boundary: [[bool; 2]; AXES],
}

/// A law seen from the other end of its edge.
/// The law of the edge between the vertices `a` and `b`, seen from `a`.
fn law_between(laws: &Laws, a: usize, b: usize) -> Option<Distribution> {
    let key = edge_key(a, b);
    let law = laws.get(&key)?.clone();
    Some(if a == key.0 { law } else { law.reversed() })
}

fn polyline_length(p: &[Vec3]) -> f64 {
    p.windows(2).map(|w| (w[1] - w[0]).length()).sum()
}

/// One of the block edges a family of grid lines runs between.
struct Side {
    /// Lengths of the edge's first and last cells, seen along the lines.
    cells: [f64; 2],
    /// Whether the edge's law sets the spacing at its start and its end.
    sets: [bool; 2],
}

impl Side {
    fn new(p: &[Vec3], law: Option<Distribution>) -> Self {
        let n = p.len() - 1;
        let sets = match law {
            Some(Distribution::Geometric {
                at: EdgeEnd::Start, ..
            }) => [true, false],
            Some(Distribution::Geometric {
                at: EdgeEnd::End, ..
            }) => [false, true],
            Some(Distribution::Tanh { .. } | Distribution::Tabulated { .. }) => [true, true],
            Some(Distribution::Growth { first, last, .. }) => [first.is_some(), last.is_some()],
            Some(Distribution::Uniform) | None => [false, false],
        };
        Self {
            cells: [(p[1] - p[0]).length(), (p[n] - p[n - 1]).length()],
            sets,
        }
    }
}

/// Whether an edge sets the spacing at an end of the lines that lies on
/// the boundary.
fn any_law(sides: &[Side], on_boundary: [bool; 2]) -> bool {
    sides
        .iter()
        .any(|s| (s.sets[0] && on_boundary[0]) || (s.sets[1] && on_boundary[1]))
}

/// The fractions of a grid line between block edges whose laws set a
/// spacing at an end of it that lies on a boundary face (`on_boundary`, at
/// its start and its end): the line's own fractions as the interpolation
/// left them (`line`), mapped by a smooth function t(x) with t(0) = 0,
/// t(1) = 1 that puts the node beside such an end where the end cell is as
/// long as the edges' one (their end cells blended by the weights
/// `weight(edge, node)` of that node). t is a cubic (Hermite) whose two
/// end slopes are solved for: at an end with such a spacing the node beside
/// it goes where the edges' cell asks, at an end without one it stays where
/// it is, so the line meets the block beyond that end as the interpolation
/// made it. A line whose end cells are already the edges' is left as it is,
/// and a
/// line much longer or shorter than its edges keeps the shape of its
/// distribution: its cells grow from the wall cell as the interpolated
/// ones grow, only by a smooth factor. A map that would put the nodes out
/// of order is softened toward the line as it is; `None` when nothing
/// keeps the order.
fn line_fractions(
    sides: &[Side],
    weight: &dyn Fn(usize, usize) -> f64,
    line: &[Vec3],
    on_boundary: [bool; 2],
) -> Option<Vec<f64>> {
    let n = line.len().checked_sub(1)?;
    if n < 2 {
        return None;
    }
    let a = chord_fractions(line);
    let length = polyline_length(line);
    // the end cell of the edges, blended as the node beside the end
    let target = |end: usize| -> Option<f64> {
        if !on_boundary[end] || !sides.iter().any(|s| s.sets[end]) {
            return None;
        }
        let m = if end == 0 { 1 } else { n - 1 };
        let (mut c, mut w) = (0.0, 0.0);
        for (k, side) in sides.iter().enumerate() {
            let wk = weight(k, m);
            c += wk * side.cells[end];
            w += wk;
        }
        (w > 0.0).then_some(c / w)
    };
    // where the nodes beside the ends go: (fraction now, fraction asked);
    // an end without a law's cell keeps the cell it has, so the line still
    // meets the block beyond it as the interpolation made it
    let (start, end) = match (target(0), target(1)) {
        (None, None) => return None,
        (c0, c1) => (
            (a[1], c0.map_or(a[1], |c| c / length)),
            (a[n - 1], c1.map_or(a[n - 1], |c| 1.0 - c / length)),
        ),
    };
    // Hermite basis on [0, 1]: t = h01 + p h10 + q h11, p and q the slopes
    let h01 = |x: f64| x * x * (3.0 - 2.0 * x);
    let h10 = |x: f64| x * (1.0 - x) * (1.0 - x);
    let h11 = |x: f64| -x * x * (1.0 - x);
    // the slopes that put the nodes beside the ends where asked
    let ((x0, f0), (x1, f1)) = (start, end);
    let det = h10(x0) * h11(x1) - h11(x0) * h10(x1);
    if det.is_nan() || det.abs() <= 1e-300 {
        return None;
    }
    let (r0, r1) = (f0 - h01(x0), f1 - h01(x1));
    let p = (r0 * h11(x1) - h11(x0) * r1) / det;
    let q = (h10(x0) * r1 - r0 * h10(x1)) / det;
    for soften in [1.0, 0.5, 0.25] {
        let (p, q) = (1.0 + soften * (p - 1.0), 1.0 + soften * (q - 1.0));
        let mut t: Vec<f64> = a
            .iter()
            .map(|&x| h01(x) + p * h10(x) + q * h11(x))
            .collect();
        t[0] = 0.0;
        t[n] = 1.0;
        if t.windows(2).all(|w| w[1] > w[0] && w[1].is_finite()) {
            return Some(t);
        }
    }
    None
}

/// Samples per piece of a grid line for its length along the curve.
const SLIDE_SAMPLES: usize = 8;

/// Slide the inner points of a grid line along it to the fractions `target`
/// of its length. The line keeps its shape: the new points lie on the
/// cubic through the old ones (Hermite pieces in the chord length, with the
/// tangent of the parabola through each point and its neighbours, Bessel's
/// tangents: de Boor, *A Practical Guide to Splines*, 1978, chapter IV), at
/// the length along that cubic the fractions ask for, so a line that
/// follows a curved wall is not pulled onto its chords. Returns whether a
/// point moved by more than 1e-9 of the line's length.
fn slide(line: &mut [Vec3], target: &[f64]) -> bool {
    let n = line.len() - 1;
    if n < 2 || target.len() != n + 1 {
        return false;
    }
    let h: Vec<f64> = line.windows(2).map(|w| (w[1] - w[0]).length()).collect();
    if h.iter().any(|&l| l.is_nan() || l <= 0.0 || !l.is_finite()) {
        return false;
    }
    let old = line.to_vec();
    let chord = |k: usize| (old[k + 1] - old[k]) / h[k];
    let tangent = |k: usize| -> Vec3 {
        if k == 0 {
            chord(0) + (chord(0) - chord(1)) * (h[0] / (h[0] + h[1]))
        } else if k == n {
            chord(n - 1) + (chord(n - 1) - chord(n - 2)) * (h[n - 1] / (h[n - 1] + h[n - 2]))
        } else {
            (chord(k - 1) * h[k] + chord(k) * h[k - 1]) / (h[k - 1] + h[k])
        }
    };
    let tangents: Vec<Vec3> = (0..=n).map(tangent).collect();
    let point = |seg: usize, x: f64| {
        let (x2, x3) = (x * x, x * x * x);
        old[seg] * (2.0 * x3 - 3.0 * x2 + 1.0)
            + tangents[seg] * ((x3 - 2.0 * x2 + x) * h[seg])
            + old[seg + 1] * (3.0 * x2 - 2.0 * x3)
            + tangents[seg + 1] * ((x3 - x2) * h[seg])
    };
    // the length along the cubic: (piece, parameter, length so far)
    let mut table = Vec::with_capacity(n * SLIDE_SAMPLES + 1);
    table.push((0, 0.0, 0.0));
    let (mut length, mut prev) = (0.0, old[0]);
    for seg in 0..n {
        for q in 1..=SLIDE_SAMPLES {
            let x = q as f64 / SLIDE_SAMPLES as f64;
            let p = if q == SLIDE_SAMPLES {
                old[seg + 1]
            } else {
                point(seg, x)
            };
            length += (p - prev).length();
            prev = p;
            table.push((seg, x, length));
        }
    }
    if !length.is_finite() || length <= 0.0 {
        return false;
    }
    let at_node = |m: usize| table[m * SLIDE_SAMPLES].2;
    if (1..n).all(|m| (target[m] * length - at_node(m)).abs() <= 1e-9 * length) {
        return false;
    }
    for m in 1..n {
        let d = target[m] * length;
        let k = table
            .partition_point(|&(_, _, l)| l < d)
            .clamp(1, table.len() - 1);
        let (seg, x1, l1) = table[k];
        let (s0, x0, l0) = table[k - 1];
        let x0 = if s0 == seg { x0 } else { 0.0 };
        let x = if l1 > l0 {
            x0 + (x1 - x0) * ((d - l0) / (l1 - l0)).clamp(0.0, 1.0)
        } else {
            x1
        };
        line[m] = point(seg, x);
    }
    true
}

/// How far the lines of a face may lie off its bend, square to it and as a share of its width
/// there, before its nodes take the sides at their shares ([`tfi_face`]).
const CUT: f64 = 0.1;

/// The point of the polyline `p` at the share `t` of its length, `s` the
/// shares of its points.
fn at_share(p: &[Vec3], s: &[f64], t: f64) -> Vec3 {
    let k = s.partition_point(|&x| x < t).clamp(1, p.len() - 1);
    let h = s[k] - s[k - 1];
    let w = if h > 0.0 { (t - s[k - 1]) / h } else { 1.0 };
    p[k - 1] + (p[k] - p[k - 1]) * w
}

/// The width of a face between two opposite sides at the share `t` of both,
/// square to the first.
fn across(p: &[Vec3], sp: &[f64], q: &[Vec3], sq: &[f64], t: f64) -> f64 {
    let k = sp.partition_point(|&x| x < t).clamp(1, p.len() - 1);
    let along = p[k] - p[k - 1];
    let over = at_share(q, sq, t) - at_share(p, sp, t);
    over.cross(along).length() / along.length().max(f64::MIN_POSITIVE)
}

/// The folds of a face grid of `m` cells: corners that turn out of
/// their quad, and neighbouring quads that turn out of each other, by more
/// than [`super::attach::SHARP_DEG`], where the wall counts as sharp.
fn folded_quads(grid: &[Vec3], m: [usize; 2]) -> usize {
    let at = |i: usize, j: usize| grid[i + (m[0] + 1) * j];
    let quad = |i: usize, j: usize| [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
    let normal = |q: [Vec3; 4]| {
        let a = (q[2] - q[0]).cross(q[3] - q[1]);
        a / a.length().max(f64::MIN_POSITIVE)
    };
    let sharp = super::attach::SHARP_DEG.to_radians().cos();
    let mut n = 0;
    for j in 0..m[1] {
        for i in 0..m[0] {
            let q = quad(i, j);
            let a = normal(q);
            n += (0..4)
                .filter(|&k| {
                    let c = (q[(k + 1) % 4] - q[k]).cross(q[(k + 3) % 4] - q[k]);
                    c.dot(a) <= sharp * c.length()
                })
                .count();
            n += usize::from(i + 1 < m[0] && normal(quad(i + 1, j)).dot(a) < sharp);
            n += usize::from(j + 1 < m[1] && normal(quad(i, j + 1)).dot(a) < sharp);
        }
    }
    n
}

/// The nodes of a face by 2D transfinite interpolation of its four sides
/// (node ids, `bottom` and `top` along the first axis, `left` and `right`
/// along the second), index i + (m1 + 1) j; interior nodes are appended to
/// `points` and projected onto `project` when given. With the `laws` of
/// the edges, the nodes of the grid lines between sides that carry a law
/// with a spacing slide along them until their end cells are the sides'
/// ([`line_fractions`]).
fn tfi_face(
    points: &mut Vec<Vec3>,
    bottom: &[usize],
    top: &[usize],
    left: &[usize],
    right: &[usize],
    project: Option<&dyn Fn(Vec3) -> Vec3>,
    ends: Option<(&LineEnds<2>, &mut HashMap<usize, Vec3>)>,
) -> Vec<usize> {
    let (m1, m2) = (bottom.len() - 1, left.len() - 1);
    let get = |ids: &[usize]| ids.iter().map(|&v| points[v]).collect::<Vec<Vec3>>();
    let (bp, tp, lp, rp) = (get(bottom), get(top), get(left), get(right));
    let (sb, st, sl, sr) = (
        chord_fractions(&bp),
        chord_fractions(&tp),
        chord_fractions(&lp),
        chord_fractions(&rp),
    );
    let (p00, p10, p11, p01) = (bp[0], bp[m1], tp[m1], tp[0]);
    let at = |i: usize, j: usize| i + (m1 + 1) * j;
    let mut ids = vec![usize::MAX; (m1 + 1) * (m2 + 1)];
    let mut rim = vec![Vec3::ZERO; (m1 + 1) * (m2 + 1)];
    let mut uv = vec![(0.0, 0.0); (m1 + 1) * (m2 + 1)];
    for i in 0..=m1 {
        ids[at(i, 0)] = bottom[i];
        ids[at(i, m2)] = top[i];
        rim[at(i, 0)] = bp[i];
        rim[at(i, m2)] = tp[i];
    }
    for j in 0..=m2 {
        ids[at(0, j)] = left[j];
        ids[at(m1, j)] = right[j];
        rim[at(0, j)] = lp[j];
        rim[at(m1, j)] = rp[j];
    }
    for j in 1..m2 {
        for i in 1..m1 {
            // u = sb + v (st − sb), v = sl + u (sr − sl)
            let (db, dl) = (st[i] - sb[i], sr[j] - sl[j]);
            let u = (sb[i] + sl[j] * db) / (1.0 - dl * db);
            uv[at(i, j)] = (u, sl[j] + u * dl);
        }
    }
    // the interpolation takes the four sides at the node's own numbers i
    // and j, or (`by_share`) at its shares u and v of their lengths
    let interpolated = |by_share: bool| {
        let mut grid = rim.clone();
        for j in 1..m2 {
            for i in 1..m1 {
                let (u, v) = uv[at(i, j)];
                let (b, t, l, r) = if by_share {
                    (
                        at_share(&bp, &sb, u),
                        at_share(&tp, &st, u),
                        at_share(&lp, &sl, v),
                        at_share(&rp, &sr, v),
                    )
                } else {
                    (bp[i], tp[i], lp[j], rp[j])
                };
                grid[at(i, j)] = b * (1.0 - v) + t * v + l * (1.0 - u) + r * u
                    - (p00 * ((1.0 - u) * (1.0 - v))
                        + p10 * (u * (1.0 - v))
                        + p11 * (u * v)
                        + p01 * ((1.0 - u) * v));
            }
        }
        grid
    };
    let (ends, mut unmapped) = match ends {
        Some((ends, record)) => (Some(ends), Some(record)),
        None => (None, None),
    };
    // the lines slid along themselves to the end cells of the sides
    let corrected = |mut grid: Vec<Vec3>| {
        let Some(ends) = ends else {
            return grid;
        };
        let law = |side: &[usize]| law_between(ends.laws, side[0], side[side.len() - 1]);
        // a row (along the first axis) blends bottom and top, a column
        // (along the second) blends left and right
        let first = [Side::new(&bp, law(bottom)), Side::new(&tp, law(top))];
        let second = [Side::new(&lp, law(left)), Side::new(&rp, law(right))];
        let (rows, columns) = (
            any_law(&first, ends.boundary[0]),
            any_law(&second, ends.boundary[1]),
        );
        let sweeps = if rows && columns { 2 } else { 1 };
        for _ in 0..sweeps {
            if columns {
                for i in 1..m1 {
                    let mut line: Vec<Vec3> = (0..=m2).map(|j| grid[at(i, j)]).collect();
                    let weight = |k: usize, j: usize| {
                        let u = uv[at(i, j)].0;
                        if k == 0 { 1.0 - u } else { u }
                    };
                    let t = line_fractions(&second, &weight, &line, ends.boundary[1]);
                    if t.is_some_and(|t| slide(&mut line, &t)) {
                        for j in 1..m2 {
                            grid[at(i, j)] = line[j];
                        }
                    }
                }
            }
            if rows {
                for j in 1..m2 {
                    let mut line: Vec<Vec3> = (0..=m1).map(|i| grid[at(i, j)]).collect();
                    let weight = |k: usize, i: usize| {
                        let v = uv[at(i, j)].1;
                        if k == 0 { 1.0 - v } else { v }
                    };
                    let t = line_fractions(&first, &weight, &line, ends.boundary[0]);
                    if t.is_some_and(|t| slide(&mut line, &t)) {
                        for i in 1..m1 {
                            grid[at(i, j)] = line[i];
                        }
                    }
                }
            }
        }
        grid
    };
    let folds = |grid: &[Vec3]| folded_quads(grid, [m1, m2]);
    // Two curved sides whose nodes lie at very different shares of their
    // length are joined by slanted lines, which cut the corner of the bend
    // and leave a narrow face: its nodes then take the sides at their shares.
    let straight_across = interpolated(true);
    let mut base = interpolated(false);
    let off = (1..m2).any(|j| {
        (1..m1).any(|i| {
            let (u, v) = uv[at(i, j)];
            let across = across(&bp, &sb, &tp, &st, u).min(across(&lp, &sl, &rp, &sr, v));
            // what lies off within the face is no harm
            let x = &straight_across;
            let normal =
                (x[at(i + 1, j)] - x[at(i - 1, j)]).cross(x[at(i, j + 1)] - x[at(i, j - 1)]);
            let off = (x[at(i, j)] - base[at(i, j)]).dot(normal).abs();
            off > CUT * across * normal.length()
        })
    });
    if off {
        base = straight_across;
    }
    // lines slid into folds stay as they were (a coarse grid of a round face
    // has the same sharp turns in both)
    let mut grid = corrected(base.clone());
    if 2 * folds(&base) < folds(&grid) {
        grid = base.clone();
    }
    let onto = |p: Vec3| match project {
        Some(f) => f(p),
        None => p,
    };
    for j in 1..m2 {
        for i in 1..m1 {
            let p = grid[at(i, j)];
            ids[at(i, j)] = points.len();
            if let Some(record) = unmapped.as_mut()
                && p != base[at(i, j)]
            {
                record.insert(points.len(), onto(base[at(i, j)]));
            }
            points.push(onto(p));
        }
    }
    ids
}

/// Grid every coarse face of a T-junction before the blocks (BS-21): its
/// whole sides, then its interior by TFI; its sub-faces and cuts are
/// stored as parts of its grid, so the blocks on both sides read the same
/// nodes. A coarse face whose sides run along a cut of another coarse face
/// waits until that one is built.
fn coarse_faces(g: &mut Builder) -> Result<(), String> {
    let checked: &Checked = g.checked;
    let jn = &checked.junctions;
    let mut pending: Vec<usize> = (0..jn.covers.len()).collect();
    while !pending.is_empty() {
        let ready = pending.iter().position(|&c| {
            let k = jn.covers[c].corners;
            [(k[0], k[1]), (k[3], k[2]), (k[0], k[3]), (k[1], k[2])]
                .iter()
                .all(|&(p, q)| {
                    jn.expand(p, q).windows(2).all(|w| {
                        let key = edge_key(w[0], w[1]);
                        !jn.cuts.contains_key(&key) || g.edges.contains_key(&key)
                    })
                })
        });
        let Some(at) = ready else {
            return Err("the coarse faces of the T-junctions wait on each other's cuts".into());
        };
        let cover = jn.covers[pending.remove(at)].clone();
        let [m1, m2] = jn.coarse_dims(g.t, &cover);
        let c = cover.corners;
        let bottom = g.edge(c[0], c[1], m1)?;
        let top = g.edge(c[3], c[2], m1)?;
        let left = g.edge(c[0], c[3], m2)?;
        let right = g.edge(c[1], c[2], m2)?;
        let ids = tfi_face(&mut g.points, &bottom, &top, &left, &right, None, None);
        let count = |p: usize, q: usize| checked.edge_counts.get(&edge_key(p, q)).copied();
        let mut offset = 0;
        for (n, s) in cover.subs.iter().enumerate() {
            let (w, h, o) = if cover.along_first {
                let w = count(s[0], s[1]).ok_or("a sub-face has no count")?;
                (w, m2, [offset, 0])
            } else {
                let h = count(s[0], s[3]).ok_or("a sub-face has no count")?;
                (m1, h, [0, offset])
            };
            let mut sub = Vec::with_capacity((w + 1) * (h + 1));
            for j in 0..=h {
                for i in 0..=w {
                    sub.push(ids[(o[0] + i) + (m1 + 1) * (o[1] + j)]);
                }
            }
            let corners = *s;
            g.faces.insert(
                face_key(corners),
                StoredFace {
                    corners,
                    dims: [w, h],
                    ids: sub,
                },
            );
            offset += if cover.along_first { w } else { h };
            if let Some(&(p, q)) = cover.cuts.get(n) {
                let mut line: Vec<usize> = if cover.along_first {
                    (0..=m2).map(|j| ids[offset + (m1 + 1) * j]).collect()
                } else {
                    (0..=m1).map(|i| ids[i + (m1 + 1) * offset]).collect()
                };
                if line[0] != p || line[line.len() - 1] != q {
                    return Err(format!(
                        "the cut {p}–{q} does not meet the nodes of its coarse face"
                    ));
                }
                if p > q {
                    line.reverse();
                }
                g.edges.insert(edge_key(p, q), line);
            }
        }
        g.faces.insert(
            face_key(c),
            StoredFace {
                corners: c,
                dims: [m1, m2],
                ids,
            },
        );
    }
    Ok(())
}

/// The number of the eight corners of the cell at `c` whose three edges do
/// not span a positive volume.
fn folded_corners(at: &dyn Fn([usize; 3]) -> Vec3, c: [usize; 3]) -> usize {
    let p: [Vec3; 8] =
        std::array::from_fn(|s| at([c[0] + (s & 1), c[1] + (s >> 1 & 1), c[2] + (s >> 2)]));
    (0..8usize)
        .filter(|&s| {
            let e: [Vec3; 3] = std::array::from_fn(|d| (p[s | 1 << d]) - (p[s & !(1 << d)]));
            let det = e[0].cross(e[1]).dot(e[2]);
            det.is_nan() || det <= 0.0
        })
        .count()
}

/// The interior nodes of a block by 3D transfinite interpolation of its
/// six faces; then, where the block's edges along an axis carry a law with
/// a spacing, the nodes of each grid line along that axis slide along it
/// until its end cells are the edges' ([`line_fractions`]).
fn fill_interior(
    points: &mut Vec<Vec3>,
    local: &mut [usize],
    n: [usize; 3],
    ends: &LineEnds<3>,
    unmapped: &HashMap<usize, Vec3>,
) {
    let idx = |i: usize, j: usize, k: usize| i + (n[0] + 1) * (j + (n[1] + 1) * k);
    let x = |points: &Vec<Vec3>, local: &[usize], i, j, k| points[local[idx(i, j, k)]];
    // the four edges along each axis, by the edge's corner
    let edge_p = |axis: usize, c1: usize, c2: usize| -> Vec<Vec3> {
        (0..=n[axis])
            .map(|m| {
                let mut q = [0; 3];
                q[axis] = m;
                q[(axis + 1) % 3] = c1 * n[(axis + 1) % 3];
                q[(axis + 2) % 3] = c2 * n[(axis + 2) % 3];
                points[local[idx(q[0], q[1], q[2])]]
            })
            .collect()
    };
    let corners_of = |axis: usize, c1: usize, c2: usize| -> (usize, usize) {
        let mut q = [0; 3];
        q[(axis + 1) % 3] = c1 * n[(axis + 1) % 3];
        q[(axis + 2) % 3] = c2 * n[(axis + 2) % 3];
        let a = local[idx(q[0], q[1], q[2])];
        q[axis] = n[axis];
        (a, local[idx(q[0], q[1], q[2])])
    };
    const EDGES: [(usize, usize); 4] = [(0, 0), (1, 0), (0, 1), (1, 1)];
    let sides: [[Side; 4]; 3] = std::array::from_fn(|axis| {
        EDGES.map(|(c1, c2)| {
            let (a, b) = corners_of(axis, c1, c2);
            Side::new(&edge_p(axis, c1, c2), law_between(ends.laws, a, b))
        })
    });
    // fractions of the four edges along each axis
    let s: [[Vec<f64>; 4]; 3] =
        std::array::from_fn(|axis| EDGES.map(|(c1, c2)| chord_fractions(&edge_p(axis, c1, c2))));
    let blend = |e: &[Vec<f64>; 4], m: usize, a: f64, b: f64| {
        (1.0 - a) * (1.0 - b) * e[0][m]
            + a * (1.0 - b) * e[1][m]
            + (1.0 - a) * b * e[2][m]
            + a * b * e[3][m]
    };
    // the grid lines along each axis whose edges carry a law
    let with_law: Vec<usize> = (0..3)
        .filter(|&a| any_law(&sides[a], ends.boundary[a]))
        .collect();
    let [ni, nj, nk] = n;
    let cell = |i: usize, j: usize, k: usize| (i - 1) + (ni - 1) * ((j - 1) + (nj - 1) * (k - 1));
    let inner = (ni.saturating_sub(1)) * (nj.saturating_sub(1)) * (nk.saturating_sub(1));
    if inner == 0 {
        return;
    }
    let mut uvw = vec![[0.0; 3]; inner];
    for k in 1..nk {
        for j in 1..nj {
            for i in 1..ni {
                // parameters: u along i blends the i-edges over (v, w), etc.
                let (mut u, mut v, mut w) = (
                    i as f64 / ni as f64,
                    j as f64 / nj as f64,
                    k as f64 / nk as f64,
                );
                for _ in 0..8 {
                    u = blend(&s[0], i, v, w);
                    v = blend(&s[1], j, w, u);
                    w = blend(&s[2], k, u, v);
                }
                uvw[cell(i, j, k)] = [u, v, w];
            }
        }
    }
    // the interpolation from the six faces, as they are or (`before`) as
    // they were before their own lines were corrected
    let interpolated = |before: bool| -> Vec<Vec3> {
        let xp = |i: usize, j: usize, k: usize| {
            let id = local[idx(i, j, k)];
            match unmapped.get(&id) {
                Some(&p) if before => p,
                _ => points[id],
            }
        };
        let mut grid = vec![Vec3::ZERO; inner];
        for k in 1..nk {
            for j in 1..nj {
                for i in 1..ni {
                    let [u, v, w] = uvw[cell(i, j, k)];
                    let faces = xp(0, j, k) * (1.0 - u)
                        + xp(ni, j, k) * u
                        + xp(i, 0, k) * (1.0 - v)
                        + xp(i, nj, k) * v
                        + xp(i, j, 0) * (1.0 - w)
                        + xp(i, j, nk) * w;
                    let edges = xp(0, 0, k) * ((1.0 - u) * (1.0 - v))
                        + xp(0, nj, k) * ((1.0 - u) * v)
                        + xp(ni, 0, k) * (u * (1.0 - v))
                        + xp(ni, nj, k) * (u * v)
                        + xp(0, j, 0) * ((1.0 - u) * (1.0 - w))
                        + xp(0, j, nk) * ((1.0 - u) * w)
                        + xp(ni, j, 0) * (u * (1.0 - w))
                        + xp(ni, j, nk) * (u * w)
                        + xp(i, 0, 0) * ((1.0 - v) * (1.0 - w))
                        + xp(i, 0, nk) * ((1.0 - v) * w)
                        + xp(i, nj, 0) * (v * (1.0 - w))
                        + xp(i, nj, nk) * (v * w);
                    let mut corners = Vec3::ZERO;
                    for (ci, cj, ck) in [
                        (0, 0, 0),
                        (1, 0, 0),
                        (0, 1, 0),
                        (1, 1, 0),
                        (0, 0, 1),
                        (1, 0, 1),
                        (0, 1, 1),
                        (1, 1, 1),
                    ] {
                        let wgt = (if ci == 1 { u } else { 1.0 - u })
                            * (if cj == 1 { v } else { 1.0 - v })
                            * (if ck == 1 { w } else { 1.0 - w });
                        corners = corners + xp(ci * ni, cj * nj, ck * nk) * wgt;
                    }
                    grid[cell(i, j, k)] = faces - edges + corners;
                }
            }
        }
        grid
    };
    // the grid lines slid along themselves to the end cells of the edges
    let corrected = |mut grid: Vec<Vec3>| -> Vec<Vec3> {
        let sweeps = if with_law.len() > 1 { 2 } else { 1 };
        for _ in 0..sweeps {
            for &axis in &with_law {
                let (a1, a2) = ((axis + 1) % 3, (axis + 2) % 3);
                for c2 in 1..n[a2] {
                    for c1 in 1..n[a1] {
                        let at = |m: usize| {
                            let mut q = [0; 3];
                            q[axis] = m;
                            q[a1] = c1;
                            q[a2] = c2;
                            q
                        };
                        let node = |m: usize| -> Vec3 {
                            let q = at(m);
                            if m == 0 || m == n[axis] {
                                x(points, local, q[0], q[1], q[2])
                            } else {
                                grid[cell(q[0], q[1], q[2])]
                            }
                        };
                        let mut line: Vec<Vec3> = (0..=n[axis]).map(node).collect();
                        let weight = |e: usize, m: usize| {
                            let q = at(m);
                            let p = uvw[cell(q[0], q[1], q[2])];
                            let (a, b) = (p[a1], p[a2]);
                            let (c1, c2) = EDGES[e];
                            (if c1 == 1 { a } else { 1.0 - a })
                                * (if c2 == 1 { b } else { 1.0 - b })
                        };
                        let t = line_fractions(&sides[axis], &weight, &line, ends.boundary[axis]);
                        if t.is_some_and(|t| slide(&mut line, &t)) {
                            for (m, p) in line.iter().enumerate().take(n[axis]).skip(1) {
                                let q = at(m);
                                grid[cell(q[0], q[1], q[2])] = *p;
                            }
                        }
                    }
                }
            }
        }
        grid
    };
    let folded = |grid: &[Vec3]| -> usize {
        let at = |q: [usize; 3]| {
            if (0..3).all(|d| q[d] > 0 && q[d] < n[d]) {
                grid[cell(q[0], q[1], q[2])]
            } else {
                points[local[idx(q[0], q[1], q[2])]]
            }
        };
        let mut count = 0;
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    count += folded_corners(&at, [i, j, k]);
                }
            }
        }
        count
    };
    // A block whose lines are corrected is interpolated from its faces as
    // they were before their own lines were (as the whole block would be,
    // were it split). In a strongly bent or skewed block the two do not
    // fit: a line then starts at a node of a face that has slid away from
    // the line, and the cells between fold. Such a block takes the fill
    // with the fewest folded corners: this one, the lines corrected from
    // the faces as they are, or the plain interpolation from them (the
    // cells at the walls then lie between those of the faces around).
    let grid = if with_law.is_empty() {
        interpolated(false)
    } else {
        let mut best = corrected(interpolated(true));
        let mut fewest = folded(&best);
        for slid in [true, false] {
            if fewest == 0 {
                break;
            }
            let plain = interpolated(false);
            let other = if slid { corrected(plain) } else { plain };
            let count = folded(&other);
            if count < fewest {
                (best, fewest) = (other, count);
            }
        }
        best
    };
    for k in 1..nk {
        for j in 1..nj {
            for i in 1..ni {
                local[idx(i, j, k)] = points.len();
                points.push(grid[cell(i, j, k)]);
            }
        }
    }
}

impl BlockGrid {
    /// Corner Jacobians and aspect ratios per block (BS-13).
    pub fn quality(&self) -> Vec<BlockQuality> {
        self.blocks
            .iter()
            .map(|r| {
                let count = r.cells.iter().product::<usize>();
                let mut q = BlockQuality {
                    block: r.block,
                    min_jacobian: f64::INFINITY,
                    min_scaled_jacobian: f64::INFINITY,
                    max_aspect_ratio: 1.0,
                };
                for hex in &self.hexes[r.first_cell..r.first_cell + count] {
                    let p = hex.map(|v| self.points[v]);
                    let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
                    for slot in 0..8 {
                        let e = corner_edges(&p, slot);
                        let det = e[0].cross(e[1]).dot(e[2]);
                        let l = e.map(Vec3::length);
                        q.min_jacobian = q.min_jacobian.min(det);
                        q.min_scaled_jacobian =
                            q.min_scaled_jacobian.min(det / (l[0] * l[1] * l[2]));
                        for v in l {
                            lo = lo.min(v);
                            hi = hi.max(v);
                        }
                    }
                    q.max_aspect_ratio = q.max_aspect_ratio.max(hi / lo);
                }
                q
            })
            .collect()
    }

    /// The node ids of block `b` in its local grid, index
    /// i + (ni + 1) (j + (nj + 1) k).
    pub fn block_nodes(&self, b: usize) -> Vec<usize> {
        let [ni, nj, nk] = self.blocks[b].cells;
        let mut ids = Vec::with_capacity((ni + 1) * (nj + 1) * (nk + 1));
        for k in 0..=nk {
            for j in 0..=nj {
                for i in 0..=ni {
                    ids.push(self.block_corner(b, i, j, k));
                }
            }
        }
        ids
    }

    /// The node ids of the corner (i, j, k) of block `b` in its local grid.
    pub fn block_corner(&self, b: usize, i: usize, j: usize, k: usize) -> usize {
        let r = &self.blocks[b];
        let [ni, nj, _] = r.cells;
        let (ci, cj, ck) = (i.min(ni - 1), j.min(nj - 1), k.min(r.cells[2] - 1));
        let hex = self.hexes[r.first_cell + ci + ni * (cj + nj * ck)];
        hex[corner_slot(i - ci, j - cj, k - ck)]
    }
}

/// Six times the signed volume enclosed by a quad, by the fan of four
/// triangles from its vertex average, relative to `origin`.
fn quad_volume6(p: &[Vec3], q: [usize; 4], origin: Vec3) -> f64 {
    let c = (p[q[0]] + p[q[1]] + p[q[2]] + p[q[3]]) * 0.25 - origin;
    (0..4)
        .map(|k| {
            let (a, b) = (p[q[k]] - origin, p[q[(k + 1) % 4]] - origin);
            c.dot(a.cross(b))
        })
        .sum()
}

impl BlockGrid {
    /// The volume of every hexahedron, from its six faces split as the
    /// FoehnCraft hand-off splits them (fan from the face average).
    pub fn volumes(&self) -> Vec<f64> {
        self.hexes
            .iter()
            .map(|h| {
                let origin = self.points[h[0]];
                HEX_FACES
                    .iter()
                    .map(|f| quad_volume6(&self.points, f.map(|s| h[s]), origin))
                    .sum::<f64>()
                    / 6.0
            })
            .collect()
    }

    /// The volume enclosed by the boundary quads alone. Equal to the sum of
    /// the cell volumes up to rounding exactly when the interior faces
    /// cancel, which makes it an independent conservation check.
    pub fn boundary_volume(&self) -> f64 {
        let origin = self.points[0];
        self.boundary
            .iter()
            .map(|&(q, _, _)| quad_volume6(&self.points, q, origin))
            .sum::<f64>()
            / 6.0
    }
}

/// A boundary block face gridded more finely than the topology asks, from
/// the same edge curves and laws (B2: the wall the boundary nodes of a
/// smoother slide on). `points` are indexed i + (m1 + 1) j with i along
/// the face's first axis.
#[derive(Clone, Debug, PartialEq)]
pub struct FineFace {
    pub block: usize,
    /// The face in the order of `BLOCK_FACES`.
    pub face: usize,
    pub dims: [usize; 2],
    pub points: Vec<Vec3>,
}

/// The points of the edge from vertex `a` to `b` with `n` cells, from the
/// topology's curve and law of that edge.
fn edge_points(t: &BlockTopology, a: usize, b: usize, n: usize) -> Result<Vec<Vec3>, String> {
    let key = edge_key(a, b);
    let spec = t
        .edges
        .iter()
        .find(|e| edge_key(e.vertices[0], e.vertices[1]) == key);
    let (from, to, curve, law) = match spec {
        Some(s) => (
            s.vertices[0],
            s.vertices[1],
            s.curve.clone(),
            s.distribution.clone(),
        ),
        None => (key.0, key.1, DEFAULT_EDGE.0, DEFAULT_EDGE.1),
    };
    let ev = Evaluator::new(t.vertices[from], t.vertices[to], &curve)?;
    let s = fractions(&law, n, ev.length())?;
    let mut p: Vec<Vec3> = s.iter().map(|&f| ev.at(f)).collect();
    p[0] = t.vertices[from];
    p[n] = t.vertices[to];
    if from != a {
        p.reverse();
    }
    Ok(p)
}

/// The block faces `faces` (block, face) gridded `factor` times finer in
/// both directions than the topology's counts, by the same TFI as `build`
/// from the edge curves at the finer count. Topologies with T-junctions are
/// refused (their edges are pieces of others).
pub fn fine_faces(
    t: &BlockTopology,
    faces: &[(usize, usize)],
    factor: usize,
) -> Result<Vec<FineFace>, String> {
    if !t.junctions.is_empty() {
        return Err("fine faces of a topology with T-junctions are not built".into());
    }
    let factor = factor.max(1);
    let mut out = Vec::with_capacity(faces.len());
    for &(b, f) in faces {
        let block = t
            .blocks
            .get(b)
            .ok_or_else(|| format!("block {b} does not exist"))?;
        let &(fixed, side, a, bx) = BLOCK_FACES
            .get(f)
            .ok_or_else(|| format!("face {f} does not exist"))?;
        let corner = |ca: usize, cb: usize| {
            let mut q = [0; 3];
            q[fixed] = side;
            q[a] = ca;
            q[bx] = cb;
            block.vertices[corner_slot(q[0], q[1], q[2])]
        };
        let (m1, m2) = (block.cells[a] * factor, block.cells[bx] * factor);
        let mut points: Vec<Vec3> = Vec::new();
        let mut side_ids = |p: Vec<Vec3>| {
            let start = points.len();
            points.extend(p);
            (start..points.len()).collect::<Vec<usize>>()
        };
        let bottom = side_ids(edge_points(t, corner(0, 0), corner(1, 0), m1)?);
        let top = side_ids(edge_points(t, corner(0, 1), corner(1, 1), m1)?);
        let left = side_ids(edge_points(t, corner(0, 0), corner(0, 1), m2)?);
        let right = side_ids(edge_points(t, corner(1, 0), corner(1, 1), m2)?);
        let ids = tfi_face(&mut points, &bottom, &top, &left, &right, None, None);
        out.push(FineFace {
            block: b,
            face: f,
            dims: [m1, m2],
            points: ids.into_iter().map(|i| points[i]).collect(),
        });
    }
    Ok(out)
}

/// A grid face between blocks of two domains (a contact between two
/// materials, or between two zones of one).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ContactQuad {
    /// The face's nodes, wound outward from the cell in the first domain.
    pub quad: [usize; 4],
    /// The two domains (indices into [`Contacts::domains`]), the lower
    /// first, and the cell on each side.
    pub domains: [usize; 2],
    pub cells: [usize; 2],
    /// The block and block face (order of `BLOCK_FACES`) of the first cell.
    pub face: (usize, usize),
}

/// The faces between the domains of a grid.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Contacts {
    /// The domain names in the order of the blocks that first carry them.
    pub domains: Vec<String>,
    pub quads: Vec<ContactQuad>,
}

impl BlockGrid {
    /// The faces shared by blocks of different domains. Empty for a grid
    /// of one domain. A domain boundary across non-conformal patches is
    /// not listed: its faces are boundary faces of this grid.
    pub fn contacts(&self) -> Contacts {
        let mut domains: Vec<String> = Vec::new();
        let mut of_block = Vec::with_capacity(self.blocks.len());
        for r in &self.blocks {
            let d = match domains.iter().position(|n| *n == r.domain) {
                Some(d) => d,
                None => {
                    domains.push(r.domain.clone());
                    domains.len() - 1
                }
            };
            of_block.push(d);
        }
        let mut quads = Vec::new();
        if domains.len() < 2 {
            return Contacts { domains, quads };
        }
        // a face waits under its sorted nodes until its other side comes
        type Side = ([usize; 4], usize, usize, (usize, usize));
        let mut open: HashMap<[usize; 4], Side> = HashMap::new();
        for (b, r) in self.blocks.iter().enumerate() {
            let n = r.cells;
            for (f, &(fixed, side, a1, a2)) in BLOCK_FACES.iter().enumerate() {
                if self.face_patches[b][f].is_some() {
                    continue;
                }
                for c2 in 0..n[a2] {
                    for c1 in 0..n[a1] {
                        let mut c = [0; 3];
                        c[fixed] = side * (n[fixed] - 1);
                        c[a1] = c1;
                        c[a2] = c2;
                        let cell = r.first_cell + c[0] + n[0] * (c[1] + n[1] * c[2]);
                        let quad = HEX_FACES[f].map(|s| self.hexes[cell][s]);
                        let mut key = quad;
                        key.sort_unstable();
                        let here = (quad, of_block[b], cell, (b, f));
                        let Some(there) = open.remove(&key) else {
                            open.insert(key, here);
                            continue;
                        };
                        if there.1 == here.1 {
                            continue;
                        }
                        let (first, second) = if there.1 < here.1 {
                            (there, here)
                        } else {
                            (here, there)
                        };
                        quads.push(ContactQuad {
                            quad: first.0,
                            domains: [first.1, second.1],
                            cells: [first.2, second.2],
                            face: first.3,
                        });
                    }
                }
            }
        }
        Contacts { domains, quads }
    }
}

/// The block and block face (order of `BLOCK_FACES`) of each boundary quad.
pub fn boundary_faces(grid: &BlockGrid) -> Vec<Option<(usize, usize)>> {
    grid.boundary
        .iter()
        .map(|&(q, _, owner)| {
            let b = grid.blocks.iter().position(|r| {
                owner >= r.first_cell && owner < r.first_cell + r.cells.iter().product::<usize>()
            })?;
            let hex = grid.hexes[owner];
            let f = (0..6).find(|&f| HEX_FACES[f].map(|s| hex[s]) == q)?;
            Some((b, f))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    // Invariant: nodes slid along a curved grid line stay on the curve
    // through its nodes, not on the chords between them, and land at the
    // fractions asked for. Here a quarter circle of 12 equal cells is
    // given a first cell of 1 % of its length: every node stays within
    // 2 % of a chord's sagitta of the circle, the first cell is 1 % of the
    // length within 0.1 % (the length along the cubic, not its parameter:
    // the parameter runs 0.6 % fast at the ends of this circle). Sliding along the chords (linear interpolation) puts the
    // nodes up to a whole sagitta inside the circle; on a pipe wall that
    // is a dent the projection would have to undo. The block tests see
    // only the grid, where a node off the curve still gives a valid cell.
    #[test]
    fn a_slid_line_stays_on_its_curve() {
        let n = 12;
        let quarter = std::f64::consts::FRAC_PI_2;
        let mut line: Vec<Vec3> = (0..=n)
            .map(|k| {
                let a = quarter * k as f64 / n as f64;
                Vec3::new(a.cos(), a.sin(), 0.0)
            })
            .collect();
        let length = polyline_length(&line);
        let law = Distribution::Geometric {
            spacing: 0.01 * length,
            at: EdgeEnd::Start,
        };
        let target = fractions(&law, n, length).unwrap();
        assert!(slide(&mut line, &target));
        let sagitta = 1.0 - (quarter / n as f64 / 2.0).cos();
        let off = line
            .iter()
            .map(|p| (p.length() - 1.0).abs())
            .fold(0.0f64, f64::max);
        assert!(off < 0.02 * sagitta, "{off} against {sagitta}");
        let first = (line[1] - line[0]).length();
        assert!((first / (0.01 * length) - 1.0).abs() < 1e-3, "{first}");
        assert!(line.windows(2).all(|w| (w[1] - w[0]).length() > 0.0));
        // a straight line already at its fractions is left as it is
        let mut straight: Vec<Vec3> = target.iter().map(|&f| Vec3::new(f, 2.0 * f, 0.0)).collect();
        let before = straight.clone();
        assert!(!slide(&mut straight, &target));
        assert_eq!(straight, before);
    }

    // Invariant: a narrow face round a bend stays on the bend when its two
    // long sides have their nodes at very different shares of their length.
    // Here a strip 0.05 wide lies on a quarter of a unit cylinder, one side
    // with 24 even cells, the other with cells that grow from one end.
    // Joining node to node cuts the bend: the strip then dips 0.09 below the
    // cylinder, further than it is wide, and the block under it folds.
    #[test]
    fn a_narrow_face_stays_on_its_bend() {
        let (n, m) = (24usize, 4usize);
        let quarter = std::f64::consts::FRAC_PI_2;
        let on = |t: f64, z: f64| Vec3::new((quarter * t).cos(), (quarter * t).sin(), z);
        let grown = |k: usize| (1.2f64.powi(k as i32) - 1.0) / (1.2f64.powi(n as i32) - 1.0);
        let mut points = Vec::new();
        let mut side = |p: Vec<Vec3>| -> Vec<usize> {
            let first = points.len();
            points.extend(p);
            (first..points.len()).collect()
        };
        let width = 0.05;
        let bottom = side((0..=n).map(|k| on(k as f64 / n as f64, 0.0)).collect());
        let top = side((0..=n).map(|k| on(grown(k), width)).collect());
        let left = side(
            (0..=m)
                .map(|k| on(0.0, width * k as f64 / m as f64))
                .collect(),
        );
        let right = side(
            (0..=m)
                .map(|k| on(1.0, width * k as f64 / m as f64))
                .collect(),
        );
        let ids = tfi_face(&mut points, &bottom, &top, &left, &right, None, None);
        let dip = ids
            .iter()
            .map(|&v| 1.0 - points[v].x.hypot(points[v].y))
            .fold(0.0f64, f64::max);
        // the longest chord of the sides is 0.27 long, its rise 0.009
        assert!(dip < 0.2 * width, "{dip}");
    }

    // Invariant: a bent block whose edges ask for different spacings is
    // filled without a folded cell when one of the ways to fill it has none.
    // Here a block 0.1 thick bends by 1.2 rad about a unit cylinder; its
    // arcs are fine at one end, two of its other edges at an end of theirs.
    // Filled only from the faces before their lines were moved to those
    // spacings, 1,923 of its 9,216 corners fold.
    #[test]
    fn a_bent_block_takes_the_fill_without_folds() {
        use mesh_core::block::{BlockSpec, Curve, EdgeSpec, PatchSpec};
        let on = |r: f64, a: f64, z: f64| Vec3::new(r * a.cos(), r * a.sin(), z);
        let turn = 1.2;
        // along the arc, inward, up
        let vertices: Vec<Vec3> = [0.0, 0.5]
            .iter()
            .flat_map(|&z| {
                [
                    on(1.1, 0.0, z),
                    on(1.1, turn, z),
                    on(1.0, turn, z),
                    on(1.0, 0.0, z),
                ]
            })
            .collect();
        let edge = |a: usize, b: usize, first: Option<f64>, last: Option<f64>| {
            let (p, q) = (vertices[a], vertices[b]);
            let long = (q - p).length();
            let radius = p.x.hypot(p.y);
            EdgeSpec {
                vertices: [a, b],
                curve: if a / 4 == b / 4 {
                    let through = on(radius, turn / 2.0, p.z);
                    Curve::Arc { through }
                } else {
                    Curve::Line
                },
                distribution: Distribution::Growth {
                    first: first.map(|h| h * long),
                    first_ratio: 1.5,
                    last: last.map(|h| h * long),
                    last_ratio: 1.5,
                    largest: None,
                },
            }
        };
        let fine = Some(0.002);
        let mut edges: Vec<EdgeSpec> = [(0, 1), (3, 2), (4, 5), (7, 6)]
            .iter()
            .map(|&(a, b)| edge(a, b, fine, None))
            .collect();
        edges.push(edge(0, 4, None, fine));
        edges.push(edge(2, 6, Some(0.005), Some(0.005)));
        let mut across = edge(0, 3, None, fine);
        across.curve = Curve::Line;
        edges.push(across);
        let t = BlockTopology {
            edges,
            blocks: vec![BlockSpec {
                vertices: [0, 1, 2, 3, 4, 5, 6, 7],
                cells: [16, 6, 12],
                domain: "fluid".into(),
            }],
            patches: vec![PatchSpec {
                name: "walls".into(),
                faces: HEX_FACES.to_vec(),
            }],
            vertices: vertices.clone(),
            ..Default::default()
        };
        let grid = build(&t).unwrap();
        let worst = grid
            .hexes
            .iter()
            .flat_map(|h| {
                let p = h.map(|v| grid.points[v]);
                (0..8).map(move |slot| {
                    let e = super::super::corner_edges(&p, slot);
                    e[0].cross(e[1]).dot(e[2])
                })
            })
            .fold(f64::INFINITY, f64::min);
        assert!(worst > 0.0, "{worst:e}");
    }
}
