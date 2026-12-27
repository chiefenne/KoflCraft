//! Geometry attachment of block grid nodes (B2, BS-07).
//!
//! Every boundary node of a block grid lies on one or more geometric
//! entities: a plane, an analytic surface of the topology (cylinder,
//! torus), or a curved boundary piece without an analytic definition (an
//! airfoil, a Coons face between curved edges). A smoother that moves
//! boundary nodes keeps each of them on all its entities: on one entity it
//! slides on the surface, on two it slides along their intersection curve
//! (the rim of a pipe at its inlet, the intersection of a tee's two
//! cylinders), on three or more it stays.
//!
//! **Pieces.** The boundary quads of a patch without an analytic surface
//! are split into pieces at edges where neighbouring quads meet at more
//! than [`SHARP_DEG`] (the trailing edge of an airfoil, the corners of a
//! square duct), so a sharp edge becomes the intersection of two entities
//! and its nodes stay on it. A planar piece is a plane.
//!
//! **Contacts.** The faces between blocks of different domains (water and
//! metal, metal and air) are surfaces of the part like its boundary, so
//! their nodes are held the same way: the faces between each two domains
//! are split into pieces, flat ones are planes, and a piece whose nodes lie
//! on a circular cylinder is that cylinder, so the contact keeps its shape
//! to rounding whatever the smoother does. Where two pieces meet (the root
//! of a fin on a pipe) the nodes slide along their intersection.
//!
//! **Curved pieces.** A curved piece without an analytic surface is
//! represented by the TFI grid's own boundary quads, which lie on the
//! surface the topology defines (Coons patches of its edge curves), split
//! into triangles and made smooth by Phong tessellation (Boubekeur and
//! Alexa, *Phong Tessellation*, ACM TOG 27(5), SIGGRAPH Asia 2008): the
//! point of a flat triangle at barycentric coordinates b is moved to
//! (1 − α) p + α Σ bᵢ πᵢ(p), πᵢ the projection onto the tangent plane at
//! vertex i (normal from the quads around it), α = 1/2 (exact to second
//! order on circular arcs). That curves the
//! flat facets into a surface that follows the normals, so a node sliding
//! between the TFI nodes stays on the curved wall to third order, not on
//! the chords. The same structure takes STL facets (part 2).
//!
//! **Creases.** A sharp crease inside one piece or STL surface (a pent
//! roof's ridge, a closed trailing edge) is a feature curve
//! ([`super::feature`]): a node on it slides along the curve (constraint
//! [`Entity::Curve`]); corners and ends of creases hold.
//!
//! **Smooth seams.** Two entities that meet tangentially at a node (the
//! seam between an elbow's straight cylinder and its torus) cannot be
//! intersected: the node slides on the first of them and in the plane
//! through its start normal to the direction across the seam, so the seam
//! stays a seam.
//!
//! **Projection.** A point is put on its k ≤ 2 entities by Newton steps of
//! the least-norm correction: with φᵢ the signed distance to entity i and
//! nᵢ its normal at the point, x ← x − N (NᵀN)⁻¹ φ.
//!
//! Built from the cited papers and textbook geometry (clean room, LIC-03).

use std::collections::HashMap;

use mesh_core::block::{Exact, NearHint, Surface};
use mesh_core::geometry::Vec3;

use super::edges::{self, ClassifiedEdge, EdgeClass};
use super::feature::{FeatureCurve, feature_chains};
use super::grid::{BlockGrid, FineFace, boundary_faces};

/// Neighbouring boundary quads that meet at a larger angle start a new
/// piece; the same limit marks sharp wall corners in the smoothers.
pub const SHARP_DEG: f64 = 30.0;

/// Weight of the tangent-plane projections in Phong tessellation. On a
/// circular arc of half angle h with exact vertex normals the Phong offset
/// over the chord is 4α t(1 − t) h² R and the arc's 2 t(1 − t) h² R, so
/// α = 1/2 reproduces arcs to second order (Boubekeur and Alexa use 3/4,
/// tuned for silhouettes, which overshoots an arc by half its sag).
const PHONG_ALPHA: f64 = 0.5;

/// Newton steps of a projection at most.
const PROJECTION_STEPS: usize = 30;

pub fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// A geometric entity boundary nodes lie on.
#[derive(Clone, Debug)]
pub enum Entity {
    Plane {
        point: Vec3,
        normal: Vec3,
    },
    Analytic(Surface),
    /// A curved piece: index into [`Attachment::surfaces`].
    Mesh(usize),
    /// A feature curve (a crease inside a curved piece or an STL patch):
    /// index into [`Attachment::curves`]. Nodes on it slide along it.
    Curve(usize),
}

/// A smooth triangle surface: flat triangles curved by Phong
/// tessellation, with a bounding volume hierarchy for closest points.
#[derive(Clone, Debug)]
pub struct TriSurface {
    vertices: Vec<Vec3>,
    /// The unit normal at each corner of each triangle (corners on a
    /// sharp edge have one normal per side).
    normals: Vec<[Vec3; 3]>,
    triangles: Vec<[usize; 3]>,
    nodes: Vec<BvhNode>,
    order: Vec<usize>,
    /// Exact geometry (trimmed STEP faces) that stands in for the
    /// triangles: closest points and creases come from it.
    exact: Option<Exact>,
    /// The keep-or-relax class of every edge (STEP) or crease (STL), once
    /// classified ([`TriSurface::classify_edges`]), the kept ones as
    /// feature curves and the edge ids of each curve. Unclassified, every
    /// crease sharper than the angle asked for is a feature curve.
    classes: Option<Classes>,
    /// How far the Phong surface leaves the plane of a triangle at most,
    /// over all of them ([`TriSurface::distance`]).
    bulge: f64,
}

#[derive(Clone, Debug)]
struct Classes {
    edges: Vec<ClassifiedEdge>,
    curves: Vec<FeatureCurve>,
    curve_ids: Vec<Vec<usize>>,
    /// The vertex chain of each STL crease (empty for STEP).
    chains: Vec<(Vec<usize>, bool)>,
}

#[derive(Clone, Copy, Debug)]
struct BvhNode {
    min: Vec3,
    max: Vec3,
    start: usize,
    end: usize,
    children: Option<(usize, usize)>,
}

fn vmin(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x.min(b.x), a.y.min(b.y), a.z.min(b.z))
}

fn vmax(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x.max(b.x), a.y.max(b.y), a.z.max(b.z))
}

fn box_sq(q: Vec3, min: Vec3, max: Vec3) -> f64 {
    let d = |v: f64, lo: f64, hi: f64| (lo - v).max(v - hi).max(0.0);
    let (x, y, z) = (
        d(q.x, min.x, max.x),
        d(q.y, min.y, max.y),
        d(q.z, min.z, max.z),
    );
    x * x + y * y + z * z
}

/// Barycentric coordinates of the closest point of triangle abc to p
/// (Ericson, *Real-Time Collision Detection*, 5.1.5).
fn closest_barycentric(p: Vec3, a: Vec3, b: Vec3, c: Vec3) -> [f64; 3] {
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return [1.0, 0.0, 0.0];
    }
    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0.0 && d4 <= d3 {
        return [0.0, 1.0, 0.0];
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return [1.0 - v, v, 0.0];
    }
    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0.0 && d5 <= d6 {
        return [0.0, 0.0, 1.0];
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return [1.0 - w, 0.0, w];
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return [0.0, 1.0 - w, w];
    }
    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    [1.0 - v - w, v, w]
}

impl TriSurface {
    /// A surface from triangles and one unit normal per vertex.
    pub fn new(vertices: Vec<Vec3>, normals: Vec<Vec3>, triangles: Vec<[usize; 3]>) -> Self {
        let corners = triangles.iter().map(|t| t.map(|v| normals[v])).collect();
        Self::with_corner_normals(vertices, corners, triangles)
    }

    /// A surface from triangles and one unit normal per triangle corner.
    pub fn with_corner_normals(
        vertices: Vec<Vec3>,
        normals: Vec<[Vec3; 3]>,
        triangles: Vec<[usize; 3]>,
    ) -> Self {
        // the offset at a point is a mean of (flat - v_i).n_i over the
        // corners, and flat a mean of the corners: no more than the largest
        // (v_j - v_i).n_i
        let bulge = PHONG_ALPHA
            * triangles
                .iter()
                .zip(&normals)
                .flat_map(|(t, n)| {
                    let v = t.map(|i| vertices[i]);
                    (0..9).map(move |k| (v[k % 3] - v[k / 3]).dot(n[k / 3]).abs())
                })
                .fold(0.0, f64::max);
        let mut s = Self {
            vertices,
            normals,
            order: (0..triangles.len()).collect(),
            triangles,
            nodes: Vec::new(),
            exact: None,
            classes: None,
            bulge,
        };
        if !s.triangles.is_empty() {
            let n = s.triangles.len();
            s.build(0, n);
        }
        s
    }

    /// A surface on exact geometry (no triangles).
    pub fn from_exact(exact: Exact) -> Self {
        let mut s = Self::with_corner_normals(Vec::new(), Vec::new(), Vec::new());
        s.exact = Some(exact);
        s
    }

    /// Whether it stands for exact geometry.
    pub fn is_exact(&self) -> bool {
        self.exact.is_some()
    }

    fn centroid(&self, t: usize) -> Vec3 {
        let [a, b, c] = self.triangles[t];
        (self.vertices[a] + self.vertices[b] + self.vertices[c]) / 3.0
    }

    fn build(&mut self, start: usize, end: usize) -> usize {
        let first = self.vertices[self.triangles[self.order[start]][0]];
        let (mut min, mut max) = (first, first);
        for &t in &self.order[start..end] {
            for v in self.triangles[t] {
                min = vmin(min, self.vertices[v]);
                max = vmax(max, self.vertices[v]);
            }
        }
        let id = self.nodes.len();
        self.nodes.push(BvhNode {
            min,
            max,
            start,
            end,
            children: None,
        });
        if end - start > 4 {
            let e = max - min;
            let axis = if e.x >= e.y && e.x >= e.z {
                0
            } else if e.y >= e.z {
                1
            } else {
                2
            };
            let key = |s: &Self, t: usize| {
                let c = s.centroid(t);
                [c.x, c.y, c.z][axis]
            };
            let mid = start + (end - start) / 2;
            let mut part: Vec<usize> = self.order[start..end].to_vec();
            part.select_nth_unstable_by(mid - start, |&a, &b| {
                key(self, a).total_cmp(&key(self, b))
            });
            self.order[start..end].copy_from_slice(&part);
            let l = self.build(start, mid);
            let r = self.build(mid, end);
            self.nodes[id].children = Some((l, r));
        }
        id
    }

    /// The closest flat triangle and the barycentric coordinates of the
    /// closest point on it.
    fn closest_flat(&self, p: Vec3) -> Option<(usize, [f64; 3])> {
        let mut best = None;
        let mut best_sq = f64::INFINITY;
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let Some(&node) = self.nodes.get(i) else {
                break;
            };
            if box_sq(p, node.min, node.max) >= best_sq {
                continue;
            }
            match node.children {
                None => {
                    for &t in &self.order[node.start..node.end] {
                        let [a, b, c] = self.triangles[t].map(|v| self.vertices[v]);
                        let w = closest_barycentric(p, a, b, c);
                        let q = a * w[0] + b * w[1] + c * w[2];
                        let d = (p - q).dot(p - q);
                        if d < best_sq {
                            best_sq = d;
                            best = Some((t, w));
                        }
                    }
                }
                Some((l, r)) => {
                    let (dl, dr) = (
                        box_sq(p, self.nodes[l].min, self.nodes[l].max),
                        box_sq(p, self.nodes[r].min, self.nodes[r].max),
                    );
                    if dl <= dr {
                        stack.push(r);
                        stack.push(l);
                    } else {
                        stack.push(l);
                        stack.push(r);
                    }
                }
            }
        }
        best
    }

    /// The distance of `p` from the flat triangles.
    pub fn flat_distance(&self, p: Vec3) -> Option<f64> {
        if let Some(e) = &self.exact {
            return e.0.closest(p).map(|(q, _)| (q - p).length());
        }
        let (t, w) = self.closest_flat(p)?;
        let v = self.triangles[t].map(|i| self.vertices[i]);
        Some((p - (v[0] * w[0] + v[1] * w[1] + v[2] * w[2])).length())
    }

    /// Give every edge (STEP) or crease (STL) its keep-or-relax class
    /// ([`super::edges`]): proposed from its angle and size against the
    /// grid's `cells` on the surface (centre, spacing), overridden by the
    /// engineer's `keep` and `relax` lists. The kept ones become the
    /// surface's feature curves.
    pub fn classify_edges(&mut self, cells: &[(Vec3, f64)], keep: &[usize], relax: &[usize]) {
        let mut stl_chains = Vec::new();
        let (edges, curves, curve_ids) = if let Some(e) = &self.exact {
            let cad = e.0.edges();
            let runs = e.0.chains(&edges::sharp_ids(&cad));
            let facts = edges::cad_facts(&cad, &runs);
            let classified = edges::classify(&facts, cells, keep, relax);
            let kept: Vec<usize> = classified
                .iter()
                .filter(|c| c.class == EdgeClass::Keep)
                .map(|c| c.id)
                .collect();
            let mut curves = Vec::new();
            let mut ids = Vec::new();
            for chain in e.0.chains(&kept) {
                let curve_chain: Option<Vec<_>> = chain
                    .0
                    .iter()
                    .map(|&(id, fw)| e.0.curve(id).map(|c| (c, fw)))
                    .collect();
                if let Some(c) = curve_chain.and_then(|c| FeatureCurve::exact((c, chain.1))) {
                    curves.push(c);
                    ids.push(chain.0.iter().map(|x| x.0).collect());
                }
            }
            (classified, curves, ids)
        } else {
            let chains = feature_chains(&self.vertices, &self.triangles, SHARP_DEG);
            let facts = edges::stl_facts(&self.vertices, &self.triangles, &chains);
            let classified = edges::classify(&facts, cells, keep, relax);
            let mut curves = Vec::new();
            let mut ids = Vec::new();
            for (c, (chain, closed)) in classified.iter().zip(&chains) {
                if c.class != EdgeClass::Keep {
                    continue;
                }
                let pts: Vec<Vec3> = chain.iter().map(|&v| self.vertices[v]).collect();
                if let Some(curve) = FeatureCurve::new(&pts, *closed) {
                    curves.push(curve);
                    ids.push(vec![c.id]);
                }
            }
            stl_chains = chains;
            (classified, curves, ids)
        };
        self.classes = Some(Classes {
            edges,
            curves,
            curve_ids,
            chains: stl_chains,
        });
    }

    /// The curve of one edge (STEP edge number, or STL crease number), for
    /// reports on edges whatever their class.
    pub fn edge_curve(&self, id: usize) -> Option<FeatureCurve> {
        if let Some(e) = &self.exact {
            return FeatureCurve::exact((vec![(e.0.curve(id)?, true)], false));
        }
        let (chain, closed) = self.classes.as_ref()?.chains.get(id)?;
        let pts: Vec<Vec3> = chain.iter().map(|&v| self.vertices[v]).collect();
        FeatureCurve::new(&pts, *closed)
    }

    /// The edges with their classes, once classified.
    pub fn edge_classes(&self) -> Option<&[ClassifiedEdge]> {
        self.classes.as_ref().map(|c| c.edges.as_slice())
    }

    /// The edge ids of each feature curve, once classified (same order as
    /// [`TriSurface::feature_curves`]).
    pub fn curve_ids(&self) -> Option<&[Vec<usize>]> {
        self.classes.as_ref().map(|c| c.curve_ids.as_slice())
    }

    /// The feature curves: the kept edges once classified, else the
    /// creases sharper than `sharp_deg`, chained between corners
    /// ([`feature_chains`]).
    pub fn feature_curves(&self, sharp_deg: f64) -> Vec<FeatureCurve> {
        if let Some(c) = &self.classes {
            return c.curves.clone();
        }
        if let Some(e) = &self.exact {
            let ids: Vec<usize> =
                e.0.edges()
                    .iter()
                    .filter(|x| x.angle_deg > sharp_deg && x.faces[0] != x.faces[1])
                    .map(|x| x.id)
                    .collect();
            return e
                .0
                .curve_chains(&ids)
                .into_iter()
                .filter_map(FeatureCurve::exact)
                .collect();
        }
        feature_chains(&self.vertices, &self.triangles, sharp_deg)
            .into_iter()
            .filter_map(|(chain, closed)| {
                let pts: Vec<Vec3> = chain.iter().map(|&v| self.vertices[v]).collect();
                FeatureCurve::new(&pts, closed)
            })
            .collect()
    }

    /// A hint for closest points near `p` on the exact surface behind
    /// this one (none for triangles).
    pub fn hint(&self, p: Vec3, reach: f64) -> Option<NearHint> {
        self.exact.as_ref()?.0.hint(p, reach)
    }

    /// [`Self::closest`] of a point near the point of `hint`.
    pub fn closest_near(&self, p: Vec3, hint: Option<&NearHint>) -> Option<(Vec3, Vec3)> {
        match (&self.exact, hint) {
            (Some(e), Some(h)) => e.0.closest_near(p, h),
            _ => self.closest(p),
        }
    }

    /// The Phong point and the interpolated unit normal at the closest
    /// point of the flat triangles to `p`.
    pub fn closest(&self, p: Vec3) -> Option<(Vec3, Vec3)> {
        if let Some(e) = &self.exact {
            return e.0.closest(p);
        }
        let (t, w) = self.closest_flat(p)?;
        Some((self.phong_point(t, w), self.phong_normal(t, w)?))
    }

    /// The Phong point and the interpolated unit normal of triangle `t` at
    /// barycentric coordinates `w`.
    pub fn phong(&self, t: usize, w: [f64; 3]) -> Option<(Vec3, Vec3)> {
        self.triangles.get(t)?;
        Some((self.phong_point(t, w), self.phong_normal(t, w)?))
    }

    /// The interpolated unit normal of triangle `t` at the barycentric
    /// coordinates `w`.
    fn phong_normal(&self, t: usize, w: [f64; 3]) -> Option<Vec3> {
        let n = self.normals[t];
        unit(n[0] * w[0] + n[1] * w[1] + n[2] * w[2])
    }

    /// The Phong point of triangle `t` at the barycentric coordinates `w`.
    fn phong_point(&self, t: usize, w: [f64; 3]) -> Vec3 {
        let v = self.triangles[t].map(|i| self.vertices[i]);
        let n = self.normals[t];
        let flat = v[0] * w[0] + v[1] * w[1] + v[2] * w[2];
        let mut phong = Vec3::ZERO;
        for i in 0..3 {
            phong = phong + (flat - n[i] * (flat - v[i]).dot(n[i])) * w[i];
        }
        flat * (1.0 - PHONG_ALPHA) + phong * PHONG_ALPHA
    }

    /// The distance of `p` from the curved surface: from the nearest of
    /// the Phong points of the triangles near it, each at the triangle's
    /// closest flat point. Where a sharp edge parts two sides, each side
    /// curves on its own (a curved side bulges past the chord that a flat
    /// side ends on), and a point on either lies on the surface;
    /// [`Self::closest`] takes the side of the nearest flat triangle,
    /// which at the edge itself is a tie that rounding decides.
    pub fn distance(&self, p: Vec3) -> Option<f64> {
        if let Some(e) = &self.exact {
            return e.0.closest(p).map(|(q, _)| (q - p).length());
        }
        let (q, _) = self.closest(p)?;
        let mut best = (q - p).length();
        // a triangle whose flat point is further than that by more than
        // the bulge has no Phong point nearer
        let reach = best + self.bulge;
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let Some(&node) = self.nodes.get(i) else {
                break;
            };
            if box_sq(p, node.min, node.max) > reach * reach {
                continue;
            }
            match node.children {
                None => {
                    for &t in &self.order[node.start..node.end] {
                        let [a, b, c] = self.triangles[t].map(|v| self.vertices[v]);
                        let w = closest_barycentric(p, a, b, c);
                        let flat = a * w[0] + b * w[1] + c * w[2];
                        if (flat - p).length() - self.bulge < best {
                            best = best.min((self.phong_point(t, w) - p).length());
                        }
                    }
                }
                Some((l, r)) => {
                    stack.push(l);
                    stack.push(r);
                }
            }
        }
        Some(best)
    }
}

/// Queries of the blocking editor on a [`TriSurface`] that walk its tree:
/// the closest triangle, a ray, the triangles near a point, a plane cut.
#[path = "tri_queries.rs"]
mod tri_queries;
pub use tri_queries::RayHit;

/// Hints for the closest points of a node's curved entities
/// ([`Attachment::hints`]).
pub type NodeHints = [Option<NearHint>; 2];

/// The entities of a grid's boundary and the constraints of every node.
#[derive(Clone, Debug, Default)]
pub struct Attachment {
    pub entities: Vec<Entity>,
    pub surfaces: Vec<TriSurface>,
    /// The entities each node must stay on (empty: free or interior).
    /// At most two; a node with three or more is in `fixed`.
    pub constraints: Vec<Vec<usize>>,
    pub fixed: Vec<bool>,
    /// Boundary quads that are on a curved piece without an analytic
    /// surface, and the pieces found.
    pub mesh_pieces: usize,
    pub plane_pieces: usize,
    /// Nodes held on a smooth seam between two entities.
    pub seam_nodes: usize,
    /// Nodes on a sharp crease inside a curved piece or STL patch that
    /// slide along its feature curve.
    pub crease_nodes: usize,
    /// Nodes on a crease that stay: a corner of creases, the end of a
    /// crease, a crease that meets another entity, or a crease of the
    /// grid without a feature curve of the surface near it.
    pub crease_held: usize,
    /// The feature curves nodes slide along ([`Entity::Curve`]).
    pub curves: Vec<FeatureCurve>,
    /// Curved pieces that slide on fine faces (the others on the grid's
    /// own boundary quads).
    pub fine_pieces: usize,
    /// Pieces of the faces between two domains, among the pieces above or
    /// on a cylinder, and the nodes on them.
    pub contact_pieces: usize,
    pub contact_nodes: usize,
    /// The entity of every boundary quad (`None`: its nodes stay), then of
    /// every quad between two domains in the order of
    /// [`BlockGrid::contacts`].
    pub quad_entity: Vec<Option<usize>>,
    /// Nodes held on a meridian plane ([`Revolution`]), and those the hold
    /// fixes: on a curve across the plane (a circular edge of a valve), or
    /// on two entities already.
    pub meridian_nodes: usize,
    pub meridian_held: usize,
}

impl Attachment {
    /// Signed distance of `p` to entity `e` along its normal, and the unit
    /// normal there.
    pub fn distance(&self, e: usize, p: Vec3) -> Option<(f64, Vec3)> {
        self.distance_near(e, p, None)
    }

    /// [`Self::distance`], the closest point of a surface found near the
    /// point of `hint`.
    fn distance_near(&self, e: usize, p: Vec3, hint: Option<&NearHint>) -> Option<(f64, Vec3)> {
        match &self.entities[e] {
            Entity::Plane { point, normal } => Some(((p - *point).dot(*normal), *normal)),
            Entity::Analytic(s) => {
                let q = s.project(p);
                let n = match *s {
                    Surface::Cylinder { point, axis, .. } => {
                        let a = unit(axis)?;
                        let d = q - point;
                        unit(d - a * d.dot(a))?
                    }
                    Surface::Torus {
                        centre,
                        axis,
                        major,
                        ..
                    } => {
                        let a = unit(axis)?;
                        let d = q - centre;
                        let radial = unit(d - a * d.dot(a))?;
                        unit(q - (centre + radial * major))?
                    }
                    // mesh surfaces are entities of their own (Entity::Mesh)
                    Surface::Mesh { .. } => return None,
                };
                Some(((p - q).dot(n), n))
            }
            Entity::Mesh(s) => {
                let (q, n) = self.surfaces[*s].closest_near(p, hint)?;
                Some(((p - q).dot(n), n))
            }
            // a curve is not the zero set of one distance: nodes on it are
            // projected by its closest point ([`Self::project_with_normals`])
            Entity::Curve(_) => None,
        }
    }

    /// The distance of `p` from entity `e` (from the closest point, not
    /// along the normal only).
    pub fn gap(&self, e: usize, p: Vec3) -> Option<f64> {
        match &self.entities[e] {
            Entity::Plane { point, normal } => Some((p - *point).dot(*normal).abs()),
            Entity::Analytic(s) => Some((p - s.project(p)).length()),
            Entity::Mesh(s) => self.surfaces[*s].closest(p).map(|(q, _)| (p - q).length()),
            Entity::Curve(c) => self.curves[*c].closest(p).map(|q| (p - q.point).length()),
        }
    }

    /// The feature curve node `v` slides along, if it is on one.
    fn curve_of(&self, v: usize) -> Option<&FeatureCurve> {
        match self.constraints[v].as_slice() {
            [e] => match self.entities[*e] {
                Entity::Curve(c) => self.curves.get(c),
                _ => None,
            },
            _ => None,
        }
    }

    /// The normals of a node's entities at `p`.
    pub fn normals(&self, v: usize, p: Vec3) -> Vec<Vec3> {
        if let Some(c) = self.curve_of(v) {
            return c.closest(p).map_or(Vec::new(), |q| {
                let (a, b) = perpendiculars(q.tangent);
                vec![a, b]
            });
        }
        self.constraints[v]
            .iter()
            .filter_map(|&e| self.distance(e, p).map(|(_, n)| n))
            .collect()
    }

    /// `p` moved onto all entities of node `v`; `scale` is a length of the
    /// node's neighbourhood (for the stopping test). A node on a plane and
    /// a curved entity moves only in the plane (the plane is exact: a 2D
    /// topology stays 2D to the bit).
    pub fn project(&self, v: usize, p: Vec3, scale: f64) -> Vec3 {
        self.project_with_normals(v, p, scale).0
    }

    /// [`Self::project`], and the normals of the node's entities at the
    /// result (the first `count` of them).
    pub fn project_with_normals(&self, v: usize, p: Vec3, scale: f64) -> (Vec3, [Vec3; 2], usize) {
        self.project_with_normals_near(v, p, scale, &[None; 2])
    }

    /// Hints for projecting node `v` within about `reach` of `p` again
    /// ([`Self::project_with_normals_near`]): one per curved entity of the
    /// node, for those with an exact surface.
    pub fn hints(&self, v: usize, p: Vec3, reach: f64) -> NodeHints {
        let mut out = [None; 2];
        if self.curve_of(v).is_some() {
            return out;
        }
        for (k, &e) in self.curved_and_cut(v).0.iter().take(2).enumerate() {
            if let Entity::Mesh(s) = self.entities[e] {
                out[k] = self.surfaces[s].hint(p, reach);
            }
        }
        out
    }

    /// The curved entities of node `v` and the plane they are cut with.
    fn curved_and_cut(&self, v: usize) -> (Vec<usize>, Option<Vec3>) {
        let cons = &self.constraints[v];
        let plane = |e: usize| match self.entities[e] {
            Entity::Plane { normal, .. } => Some(normal),
            _ => None,
        };
        match cons.as_slice() {
            [a, b] => match (plane(*a), plane(*b)) {
                (Some(m), None) => (vec![*b], Some(m)),
                (None, Some(m)) => (vec![*a], Some(m)),
                _ => (cons.clone(), None),
            },
            _ => (cons.clone(), None),
        }
    }

    /// [`Self::project_with_normals`] with the node's [`Self::hints`]
    /// taken near `p` (the same point, found faster).
    pub fn project_with_normals_near(
        &self,
        v: usize,
        mut p: Vec3,
        scale: f64,
        hints: &NodeHints,
    ) -> (Vec3, [Vec3; 2], usize) {
        if let Some(c) = self.curve_of(v) {
            // the closest point of the curve; its two normals give the
            // tangent as their cross product
            return match c.closest(p) {
                Some(q) => {
                    let (a, b) = perpendiculars(q.tangent);
                    (q.point, [a, b], 2)
                }
                None => (p, [Vec3::ZERO; 2], 0),
            };
        }
        let tol = 1e-13 * scale.max(f64::MIN_POSITIVE);
        // (curved entity, the plane it is cut with)
        let (curved, cut) = self.curved_and_cut(v);
        for _ in 0..PROJECTION_STEPS {
            let mut fs = [(0.0, Vec3::ZERO); 2];
            let mut ok = true;
            for (k, &e) in curved.iter().take(2).enumerate() {
                let Some(f) = self.distance_near(e, p, hints[k].as_ref()) else {
                    return self.with_normals(v, p);
                };
                ok &= f.0.abs() <= tol;
                fs[k] = f;
            }
            if ok {
                let mut normals = [Vec3::ZERO; 2];
                let mut count = 0;
                for (k, f) in fs.iter().enumerate().take(curved.len().min(2)) {
                    normals[k] = f.1;
                    count += 1;
                }
                if let Some(m) = cut {
                    normals[count] = m;
                    count += 1;
                }
                return (p, normals, count);
            }
            match (curved.len(), cut) {
                (1, None) => p = p - fs[0].1 * fs[0].0,
                (1, Some(m)) => {
                    let n = fs[0].1;
                    let d = n - m * n.dot(m);
                    let dn = d.dot(n);
                    if dn.abs() < 1e-12 {
                        return self.with_normals(v, p);
                    }
                    p = p - d * (fs[0].0 / dn);
                }
                (2, _) => {
                    let (n1, n2) = (fs[0].1, fs[1].1);
                    let (g11, g12, g22) = (n1.dot(n1), n1.dot(n2), n2.dot(n2));
                    let det = g11 * g22 - g12 * g12;
                    if det.abs() < 1e-12 {
                        return self.with_normals(v, p);
                    }
                    let c1 = (g22 * fs[0].0 - g12 * fs[1].0) / det;
                    let c2 = (g11 * fs[1].0 - g12 * fs[0].0) / det;
                    p = p - n1 * c1 - n2 * c2;
                }
                _ => return self.with_normals(v, p),
            }
        }
        self.with_normals(v, p)
    }

    fn with_normals(&self, v: usize, p: Vec3) -> (Vec3, [Vec3; 2], usize) {
        let ns = self.normals(v, p);
        let mut normals = [Vec3::ZERO; 2];
        for (k, n) in ns.iter().take(2).enumerate() {
            normals[k] = *n;
        }
        (p, normals, ns.len().min(2))
    }

    /// The tangent part of `g` for the entity normals `normals`.
    pub fn tangent_of(normals: &[Vec3], g: Vec3) -> Vec3 {
        match normals {
            [n] => g - *n * g.dot(*n),
            [n1, n2] => match unit(n1.cross(*n2)) {
                Some(t) => t * g.dot(t),
                None => Vec3::ZERO,
            },
            _ => g,
        }
    }

    /// The tangent part of `g` at `p` (the projection onto the directions
    /// that keep node `v` on its entities).
    pub fn tangent(&self, v: usize, p: Vec3, g: Vec3) -> Vec3 {
        Self::tangent_of(&self.normals(v, p), g)
    }
}

/// Two unit vectors normal to `t` and to each other, with `a × b` along
/// `t`.
fn perpendiculars(t: Vec3) -> (Vec3, Vec3) {
    let s = if t.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let a = unit(s - t * s.dot(t)).unwrap_or(Vec3::new(0.0, 0.0, 1.0));
    (a, t.cross(a))
}

/// Which boundary nodes may move.
#[derive(Clone, Debug, Default)]
pub struct AttachOptions {
    /// Patches whose planar pieces slide (all patches when `all_planar`).
    pub sliding_patches: Vec<usize>,
    pub all_planar: bool,
    /// Let nodes slide on curved entities (analytic surfaces and curved
    /// pieces); off, a node on a curved entity stays where it is.
    pub curved: bool,
    /// Finer grids of boundary block faces (`grid::fine_faces`): a curved
    /// piece whose block faces all have one slides on them instead of on
    /// the grid's own boundary quads.
    pub fine: Vec<FineFace>,
    /// Nodes held on the meridian planes of an axis (a valve's grid).
    pub revolutions: Vec<Revolution>,
}

/// Grid nodes that keep their azimuth about an axis: each stays in the
/// plane through the axis and its own TFI position (a meridian plane), as
/// a constraint, not a weight; a node on the axis stays on it. This keeps
/// a grid made rotationally symmetric (a valve and its seat, the same
/// meridian lattice at every azimuth) symmetric while it is smoothed.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Revolution {
    pub point: Vec3,
    pub axis: Vec3,
    pub nodes: Vec<usize>,
}

/// The quads whose nodes are held: the boundary quads, in the grid's
/// order, then the quads between two domains.
struct Held<'a> {
    x: &'a [Vec3],
    quads: Vec<[usize; 4]>,
}

/// The quads of one patch without an analytic surface, split into pieces
/// at shared edges whose quads meet at more than `SHARP_DEG`.
fn pieces(held: &Held, quads: &[usize]) -> Vec<Vec<usize>> {
    let x = held.x;
    let normal = |b: usize| {
        let q = held.quads[b];
        unit((x[q[2]] - x[q[0]]).cross(x[q[3]] - x[q[1]]))
    };
    let mut parent: Vec<usize> = (0..quads.len()).collect();
    fn find(p: &mut [usize], mut a: usize) -> usize {
        while p[a] != a {
            p[a] = p[p[a]];
            a = p[a];
        }
        a
    }
    let sharp = SHARP_DEG.to_radians().cos();
    let mut by_edge: HashMap<(usize, usize), usize> = HashMap::new();
    for (k, &b) in quads.iter().enumerate() {
        let q = held.quads[b];
        for i in 0..4 {
            let (a, c) = (q[i], q[(i + 1) % 4]);
            let key = (a.min(c), a.max(c));
            if let Some(&o) = by_edge.get(&key) {
                let smooth = match (normal(b), normal(quads[o])) {
                    (Some(m), Some(n)) => m.dot(n) >= sharp,
                    _ => true,
                };
                if smooth {
                    let (ra, rb) = (find(&mut parent, k), find(&mut parent, o));
                    parent[ra] = rb;
                }
            } else {
                by_edge.insert(key, k);
            }
        }
    }
    let mut out: HashMap<usize, Vec<usize>> = HashMap::new();
    for (k, &b) in quads.iter().enumerate() {
        let r = find(&mut parent, k);
        out.entry(r).or_default().push(b);
    }
    let mut out: Vec<Vec<usize>> = out.into_values().collect();
    out.sort_unstable();
    out
}

/// The plane of a piece, if all its nodes lie on one.
fn piece_plane(held: &Held, piece: &[usize]) -> Option<(Vec3, Vec3)> {
    let x = held.x;
    let mut normal = Vec3::ZERO;
    let mut centre = Vec3::ZERO;
    let mut count = 0.0;
    let first = x[held.quads[piece[0]][0]];
    let (mut lo, mut hi) = (first, first);
    for &b in piece {
        let q = held.quads[b];
        normal = normal + (x[q[2]] - x[q[0]]).cross(x[q[3]] - x[q[1]]);
        for &v in &q {
            centre = centre + x[v];
            count += 1.0;
            lo = vmin(lo, x[v]);
            hi = vmax(hi, x[v]);
        }
    }
    let normal = unit(normal)?;
    let point = centre / count;
    let scale = (hi - lo).length().max(f64::MIN_POSITIVE);
    piece
        .iter()
        .flat_map(|&b| held.quads[b])
        .all(|v| (x[v] - point).dot(normal).abs() <= 1e-9 * scale)
        .then_some((point, normal))
}

/// The smooth surface of a curved piece: its quads as triangles. The
/// normal at a node sums, over the piece's quads at the node that meet
/// this quad at less than `SHARP_DEG`, the corner's e₁ × e₂ / (|e₁|² |e₂|²)
/// (Max, *Weights for computing vertex normals from facet normals*, J.
/// Graphics Tools 4(2), 1999: exact on a sphere, and on a cylinder to
/// second order however unequal the neighbouring cells, where area weights
/// are only first order); a sharp edge inside a piece (the trailing edge of
/// a closed airfoil section) keeps a normal on each side.
fn piece_surface(x: &[Vec3], piece: &[[usize; 4]]) -> TriSurface {
    let sharp = SHARP_DEG.to_radians().cos();
    let mut index: HashMap<usize, usize> = HashMap::new();
    let mut vertices = Vec::new();
    let mut at: Vec<Vec<(Vec3, Vec3)>> = Vec::new();
    let mut quads = Vec::new();
    for &q in piece {
        let n = (x[q[2]] - x[q[0]]).cross(x[q[3]] - x[q[1]]);
        let ids = q.map(|v| {
            *index.entry(v).or_insert_with(|| {
                vertices.push(x[v]);
                at.push(Vec::new());
                vertices.len() - 1
            })
        });
        for k in 0..4 {
            let o = x[q[k]];
            let (e1, e2) = (x[q[(k + 1) % 4]] - o, x[q[(k + 3) % 4]] - o);
            let w = e1.dot(e1) * e2.dot(e2);
            let mut c = e1.cross(e2);
            // (the quad's own normal tells which side a corner is on)
            if c.dot(n) < 0.0 {
                c = c * -1.0;
            }
            at[ids[k]].push((n, if w > 0.0 { c / w } else { Vec3::ZERO }));
        }
        quads.push((q, ids, n));
    }
    let mut triangles = Vec::new();
    let mut normals = Vec::new();
    for (q, ids, n) in quads {
        let corner = |i: usize| {
            let own = unit(n).unwrap_or(Vec3::new(0.0, 0.0, 1.0));
            let mut sum = Vec3::ZERO;
            for &(m, c) in &at[i] {
                if unit(m).is_some_and(|u| u.dot(own) >= sharp) {
                    sum = sum + c;
                }
            }
            unit(sum).unwrap_or(own)
        };
        let cn = ids.map(corner);
        // split along the shorter diagonal
        if (x[q[2]] - x[q[0]]).length() <= (x[q[3]] - x[q[1]]).length() {
            triangles.push([ids[0], ids[1], ids[2]]);
            normals.push([cn[0], cn[1], cn[2]]);
            triangles.push([ids[0], ids[2], ids[3]]);
            normals.push([cn[0], cn[2], cn[3]]);
        } else {
            triangles.push([ids[0], ids[1], ids[3]]);
            normals.push([cn[0], cn[1], cn[3]]);
            triangles.push([ids[1], ids[2], ids[3]]);
            normals.push([cn[1], cn[2], cn[3]]);
        }
    }
    TriSurface::with_corner_normals(vertices, normals, triangles)
}

/// A smooth surface of triangles (an STL patch set): the normal at a
/// triangle corner sums, over the triangles at the vertex that meet this
/// one at less than `sharp_deg`, the corner's e₁ × e₂ / (|e₁|² |e₂|²)
/// (Max 1999), so sharp feature edges keep one normal per side; the
/// triangles are curved by Phong tessellation. Triangles are oriented by
/// their winding; a vertex whose neighbours face the other way (a
/// non-manifold or flipped facet) takes only its own normal.
pub fn smooth_triangles(
    vertices: Vec<Vec3>,
    triangles: Vec<[usize; 3]>,
    sharp_deg: f64,
) -> TriSurface {
    let sharp = sharp_deg.to_radians().cos();
    let x = &vertices;
    let mut at: Vec<Vec<(Vec3, Vec3)>> = vec![Vec::new(); x.len()];
    let own: Vec<Vec3> = triangles
        .iter()
        .map(|t| (x[t[1]] - x[t[0]]).cross(x[t[2]] - x[t[0]]))
        .collect();
    for (t, n) in triangles.iter().zip(&own) {
        for k in 0..3 {
            let o = x[t[k]];
            let (e1, e2) = (x[t[(k + 1) % 3]] - o, x[t[(k + 2) % 3]] - o);
            let w = e1.dot(e1) * e2.dot(e2);
            let c = e1.cross(e2);
            at[t[k]].push((*n, if w > 0.0 { c / w } else { Vec3::ZERO }));
        }
    }
    let normals = triangles
        .iter()
        .zip(&own)
        .map(|(t, n)| {
            let mine = unit(*n).unwrap_or(Vec3::new(0.0, 0.0, 1.0));
            t.map(|v| {
                let mut sum = Vec3::ZERO;
                for &(m, c) in &at[v] {
                    if unit(m).is_some_and(|u| u.dot(mine) >= sharp) {
                        sum = sum + c;
                    }
                }
                unit(sum).unwrap_or(mine)
            })
        })
        .collect();
    TriSurface::with_corner_normals(vertices, normals, triangles)
}

/// The fine faces of a piece as outward-wound quads on welded points
/// (nodes on an edge two faces share are one point), or `None` when a
/// block face of the piece has no fine face or is shared with another
/// piece.
fn fine_piece(
    held: &Held,
    piece: &[usize],
    faces: &[Option<(usize, usize)>],
    fine: &HashMap<(usize, usize), &FineFace>,
) -> Option<(Vec<Vec3>, Vec<[usize; 4]>)> {
    if fine.is_empty() {
        return None;
    }
    let x = held.x;
    let mut own: HashMap<(usize, usize), Vec3> = HashMap::new();
    for &b in piece {
        let key = faces[b]?;
        fine.get(&key)?;
        let q = held.quads[b];
        let n = (x[q[2]] - x[q[0]]).cross(x[q[3]] - x[q[1]]);
        let sum = own.entry(key).or_insert(Vec3::ZERO);
        *sum = *sum + n;
    }
    // a block face with quads in another piece
    let inside: std::collections::HashSet<usize> = piece.iter().copied().collect();
    if (0..held.quads.len())
        .any(|b| !inside.contains(&b) && faces[b].is_some_and(|k| own.contains_key(&k)))
    {
        return None;
    }
    let mut keys: Vec<(usize, usize)> = own.keys().copied().collect();
    keys.sort_unstable();
    let mut points = Vec::new();
    let mut weld: HashMap<[u64; 3], usize> = HashMap::new();
    let mut quads = Vec::new();
    for key in keys {
        let ff = fine[&key];
        let [m1, m2] = ff.dims;
        let ids: Vec<usize> = ff
            .points
            .iter()
            .map(|p| {
                *weld
                    .entry([p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
                    .or_insert_with(|| {
                        points.push(*p);
                        points.len() - 1
                    })
            })
            .collect();
        let at = |i: usize, j: usize| ids[i + (m1 + 1) * j];
        let mut face_quads = Vec::with_capacity(m1 * m2);
        let mut n = Vec3::ZERO;
        for j in 0..m2 {
            for i in 0..m1 {
                let q = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
                n = n + (points[q[2]] - points[q[0]]).cross(points[q[3]] - points[q[1]]);
                face_quads.push(q);
            }
        }
        // wind the fine quads like the grid's outward quads of the face
        if n.dot(own[&key]) < 0.0 {
            for q in &mut face_quads {
                q.reverse();
            }
        }
        quads.extend(face_quads);
    }
    Some((points, quads))
}

/// Whether two of the quads at node `v` in the same piece meet at a sharp
/// angle: the node is on a crease inside the piece.
fn on_crease(held: &Held, quads: &[usize]) -> bool {
    let x = held.x;
    let sharp = SHARP_DEG.to_radians().cos();
    let ns: Vec<Vec3> = quads
        .iter()
        .filter_map(|&b| {
            let q = held.quads[b];
            unit((x[q[2]] - x[q[0]]).cross(x[q[3]] - x[q[1]]))
        })
        .collect();
    ns.iter().any(|a| ns.iter().any(|b| a.dot(*b) < sharp))
}

/// The feature curves of surface `s` of the attachment (indices into
/// `att.curves`), added on first use.
fn surface_curves(att: &mut Attachment, cache: &mut CurveCache, s: usize) -> Vec<usize> {
    cache
        .of_surface
        .entry(s)
        .or_insert_with(|| {
            let found = att.surfaces[s].feature_curves(SHARP_DEG);
            let first = att.curves.len();
            att.curves.extend(found);
            (first..att.curves.len()).collect()
        })
        .clone()
}

/// The feature curves of the curved surfaces, found when a node first
/// needs them, and the entity of each curve once a node is on it.
#[derive(Default)]
struct CurveCache {
    /// surface -> its curves (indices into `Attachment::curves`)
    of_surface: HashMap<usize, Vec<usize>>,
    /// curve -> its entity
    entity: HashMap<usize, usize>,
}

/// The entity of the feature curve that node `v` on a crease of surface
/// `s` lies on (its quads on the surface: `qs`), or `None` when the node
/// must stay: the grid's crease does not run straight through the node
/// (two crease edges, opposite within `SHARP_DEG`), or no feature curve of
/// the surface runs along it within twice the node's longest quad edge,
/// or the closest point is the end of a curve.
fn crease_curve(
    held: &Held,
    att: &mut Attachment,
    cache: &mut CurveCache,
    v: usize,
    s: usize,
    qs: &[usize],
) -> Option<usize> {
    let x = held.x;
    let sharp = SHARP_DEG.to_radians().cos();
    let normal = |b: usize| {
        let q = held.quads[b];
        unit((x[q[2]] - x[q[0]]).cross(x[q[3]] - x[q[1]]))
    };
    // the quads at each edge from v, and the longest edge
    let mut at_edge: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut reach = 0.0f64;
    for &b in qs {
        let q = held.quads[b];
        let k = q.iter().position(|&w| w == v)?;
        for w in [q[(k + 1) % 4], q[(k + 3) % 4]] {
            at_edge.entry(w).or_default().push(b);
            reach = reach.max((x[w] - x[v]).length());
        }
    }
    let mut dirs: Vec<Vec3> = Vec::new();
    let mut ws: Vec<&usize> = at_edge.keys().collect();
    ws.sort_unstable();
    for w in ws {
        if let [a, b] = at_edge[w].as_slice()
            && let (Some(m), Some(n)) = (normal(*a), normal(*b))
            && m.dot(n) < sharp
        {
            dirs.push(unit(x[*w] - x[v])?);
        }
    }
    let [d1, d2] = dirs.as_slice() else {
        return None;
    };
    if d1.dot(*d2) > -sharp {
        return None;
    }
    let mut best: Option<(usize, f64)> = None;
    for c in surface_curves(att, cache, s) {
        let Some(q) = att.curves[c].closest(x[v]) else {
            continue;
        };
        let d = (q.point - x[v]).length();
        if q.at_end || d > 2.0 * reach || q.tangent.dot(*d1).abs() < sharp {
            continue;
        }
        // the curve is this node's only when no wall neighbour across the
        // grid's crease is nearer to it: such a curve is the next row's
        // (a rounding beside a sharp rim, on a coarse grid a crease of
        // the grid too), and this node pulled onto it would close the
        // cells between the two rows
        let nearer = at_edge.keys().any(|&w| {
            let across = unit(x[w] - x[v]).is_some_and(|e| e.dot(*d1).abs() < sharp);
            across
                && att.curves[c]
                    .closest(x[w])
                    .is_some_and(|o| (o.point - x[w]).length() < d)
        });
        if nearer {
            continue;
        }
        if best.is_none_or(|(_, bd)| d < bd) {
            best = Some((c, d));
        }
    }
    let (c, _) = best?;
    Some(*cache.entity.entry(c).or_insert_with(|| {
        att.entities.push(Entity::Curve(c));
        att.entities.len() - 1
    }))
}

/// The circular cylinder all corners of `quads` lie on, if there is one
/// (within 1e-9 of its radius): the axis is normal to the two quad normals
/// that differ most, the radius that of the circle through three corners
/// seen along it.
fn piece_cylinder(x: &[Vec3], quads: &[[usize; 4]]) -> Option<Surface> {
    let normals: Vec<Vec3> = quads
        .iter()
        .filter_map(|q| unit((x[q[2]] - x[q[0]]).cross(x[q[3]] - x[q[1]])))
        .collect();
    let first = *normals.first()?;
    let across = normals
        .iter()
        .map(|n| first.cross(*n))
        .max_by(|a, b| a.length().total_cmp(&b.length()))?;
    if across.length() < 1e-3 {
        return None;
    }
    let axis = unit(across)?;
    let (e1, e2) = perpendiculars(axis);
    let origin = x[quads.first()?[0]];
    let flat = |v: usize| {
        let d = x[v] - origin;
        (d.dot(e1), d.dot(e2))
    };
    let nodes = || quads.iter().flatten().copied();
    // from the origin: the farthest corner, then the one farthest off the
    // line to it
    let (ax, ay) = nodes()
        .map(flat)
        .max_by(|p, q| p.0.hypot(p.1).total_cmp(&q.0.hypot(q.1)))?;
    let (bx, by) = nodes().map(flat).max_by(|p, q| {
        let off = |r: &(f64, f64)| (ax * r.1 - ay * r.0).abs();
        off(p).total_cmp(&off(q))
    })?;
    let d = 2.0 * (ax * by - ay * bx);
    if d.is_nan() || d.abs() <= f64::MIN_POSITIVE {
        return None;
    }
    let (a2, b2) = (ax * ax + ay * ay, bx * bx + by * by);
    let (cx, cy) = ((by * a2 - ay * b2) / d, (ax * b2 - bx * a2) / d);
    let radius = cx.hypot(cy);
    let round = nodes()
        .map(flat)
        .all(|(px, py)| ((px - cx).hypot(py - cy) - radius).abs() <= 1e-9 * radius);
    (radius.is_finite() && round).then_some(Surface::Cylinder {
        point: origin + e1 * cx + e2 * cy,
        axis,
        radius,
    })
}

/// The entities of the boundary and the constraints of every node.
pub fn attach(grid: &BlockGrid, options: &AttachOptions) -> Attachment {
    let x = &grid.points;
    let n = x.len();
    let mut att = Attachment {
        constraints: vec![Vec::new(); n],
        fixed: vec![false; n],
        ..Attachment::default()
    };
    let contacts = grid.contacts();
    let held = Held {
        x,
        quads: grid
            .boundary
            .iter()
            .map(|b| b.0)
            .chain(contacts.quads.iter().map(|c| c.quad))
            .collect(),
    };
    // entity of every held quad (None: the quad's nodes stay)
    let mut quad_entity: Vec<Option<usize>> = vec![None; held.quads.len()];
    let mut analytic: HashMap<usize, usize> = HashMap::new();
    // mesh index -> its surface in `att.surfaces`
    let mut mesh_surface: HashMap<usize, usize> = HashMap::new();
    let mut patch_quads: HashMap<usize, Vec<usize>> = HashMap::new();
    for (b, &(_, patch, _)) in grid.boundary.iter().enumerate() {
        match grid.boundary_surfaces.get(b).copied().flatten() {
            Some(s) => {
                if options.curved {
                    let e = *analytic.entry(s).or_insert_with(|| {
                        let entity = match grid.surfaces[s] {
                            Surface::Mesh { index } => match grid.meshes.get(index) {
                                Some(m) => {
                                    att.surfaces.push(m.clone());
                                    mesh_surface.insert(index, att.surfaces.len() - 1);
                                    Entity::Mesh(att.surfaces.len() - 1)
                                }
                                // a surface without triangles: its nodes
                                // stay (the build refuses it first)
                                None => return usize::MAX,
                            },
                            other => Entity::Analytic(other),
                        };
                        att.entities.push(entity);
                        att.entities.len() - 1
                    });
                    quad_entity[b] = (e != usize::MAX).then_some(e);
                }
            }
            None => patch_quads.entry(patch).or_default().push(b),
        }
    }
    // the quads between two domains, one set per pair, numbered after the
    // patches
    let first_contact = grid.boundary.iter().map(|b| b.1 + 1).max().unwrap_or(0);
    for (c, q) in contacts.quads.iter().enumerate() {
        let [a, b] = q.domains;
        patch_quads
            .entry(first_contact + a * contacts.domains.len() + b)
            .or_default()
            .push(grid.boundary.len() + c);
    }
    let mut patches: Vec<usize> = patch_quads.keys().copied().collect();
    patches.sort_unstable();
    let faces = if options.fine.is_empty() {
        Vec::new()
    } else {
        let mut faces = boundary_faces(grid);
        faces.extend(contacts.quads.iter().map(|c| Some(c.face)));
        faces
    };
    let fine: HashMap<(usize, usize), &FineFace> = options
        .fine
        .iter()
        .map(|f| ((f.block, f.face), f))
        .collect();
    for patch in patches {
        let slides_planar = options.all_planar || options.sliding_patches.contains(&patch);
        let contact = patch >= first_contact;
        for piece in pieces(&held, &patch_quads[&patch]) {
            att.contact_pieces += usize::from(contact);
            let entity = match piece_plane(&held, &piece) {
                Some((point, normal)) => {
                    if !slides_planar {
                        continue;
                    }
                    att.plane_pieces += 1;
                    Entity::Plane { point, normal }
                }
                None => {
                    if !options.curved {
                        continue;
                    }
                    let quads: Vec<[usize; 4]> = piece.iter().map(|&b| held.quads[b]).collect();
                    let cylinder = contact.then(|| piece_cylinder(x, &quads)).flatten();
                    if let Some(cylinder) = cylinder {
                        Entity::Analytic(cylinder)
                    } else {
                        let surface = match fine_piece(&held, &piece, &faces, &fine) {
                            Some((points, quads)) => {
                                att.fine_pieces += 1;
                                piece_surface(&points, &quads)
                            }
                            None => piece_surface(x, &quads),
                        };
                        att.surfaces.push(surface);
                        att.mesh_pieces += 1;
                        Entity::Mesh(att.surfaces.len() - 1)
                    }
                }
            };
            att.entities.push(entity);
            let e = att.entities.len() - 1;
            for b in piece {
                quad_entity[b] = Some(e);
            }
        }
    }
    // planes that are the same plane (front pieces of an extruded
    // topology under two patches) count once
    let same_plane = |a: &Entity, b: &Entity| match (a, b) {
        (
            Entity::Plane {
                point: p,
                normal: m,
            },
            Entity::Plane {
                point: q,
                normal: k,
            },
        ) => m.cross(*k).length() < 1e-9 && (*q - *p).dot(*m).abs() < 1e-9,
        _ => false,
    };
    let mut node_quads: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (b, &q) in held.quads.iter().enumerate() {
        for v in q {
            node_quads[v].push(b);
        }
    }
    let mut on_contact = vec![false; n];
    for q in &contacts.quads {
        for v in q.quad {
            on_contact[v] = true;
        }
    }
    att.contact_nodes = on_contact.iter().filter(|&&c| c).count();
    let sharp = SHARP_DEG.to_radians().cos();
    let mut curves = CurveCache::default();
    // nodes of block edges that follow a kept edge: (surface, curve)
    let mut on_kept: HashMap<usize, (usize, usize)> = HashMap::new();
    for (m, c, nodes) in &grid.curve_nodes {
        if let Some(&s) = mesh_surface.get(m) {
            for &v in nodes {
                on_kept.insert(v, (s, *c));
            }
        }
    }
    for v in 0..n {
        if node_quads[v].is_empty() {
            continue;
        }
        if node_quads[v].iter().any(|&b| quad_entity[b].is_none()) {
            att.fixed[v] = true;
            continue;
        }
        let mut ents: Vec<usize> = Vec::new();
        for &b in &node_quads[v] {
            let Some(e) = quad_entity[b] else { continue };
            if !ents
                .iter()
                .any(|&o| o == e || same_plane(&att.entities[o], &att.entities[e]))
            {
                ents.push(e);
            }
        }
        // a node of a block edge along a kept edge slides only along it,
        // whether or not the grid bends there (a kept tangent edge)
        if let (Some(&(s, c)), [e]) = (on_kept.get(&v), ents.as_slice())
            && matches!(att.entities[*e], Entity::Mesh(ms) if ms == s)
        {
            let first = surface_curves(&mut att, &mut curves, s);
            if let Some(&index) = first.get(c) {
                let entity = *curves.entity.entry(index).or_insert_with(|| {
                    att.entities.push(Entity::Curve(index));
                    att.entities.len() - 1
                });
                att.constraints[v] = vec![entity];
                att.crease_nodes += 1;
                continue;
            }
        }
        // a node on a crease inside a curved piece or STL patch slides
        // along the surface's feature curve there; it stays at a corner
        // of creases, where the crease meets another entity, or where the
        // surface has no feature curve near it
        let crease = ents.iter().copied().find_map(|e| {
            let Entity::Mesh(s) = att.entities[e] else {
                return None;
            };
            let qs: Vec<usize> = node_quads[v]
                .iter()
                .copied()
                .filter(|&b| quad_entity[b] == Some(e))
                .collect();
            on_crease(&held, &qs).then_some((s, qs))
        });
        if let Some((s, qs)) = crease {
            let curve = if ents.len() == 1 {
                crease_curve(&held, &mut att, &mut curves, v, s, &qs)
            } else {
                None
            };
            match curve {
                Some(e) => {
                    att.constraints[v] = vec![e];
                    att.crease_nodes += 1;
                }
                None => {
                    att.fixed[v] = true;
                    att.crease_held += 1;
                }
            }
            continue;
        }
        // merge entities that meet tangentially at the node: the node
        // stays on the first and in the plane across the seam. Exact faces
        // carry outward normals, so two of them meet tangentially only
        // where their normals agree; opposed normals are a narrow wedge (an
        // acute edge, 29° where a stem boss leaves a port wall), whose node
        // stays on both. Other normals may point either way.
        let outward =
            |e: usize| matches!(att.entities[e], Entity::Mesh(s) if att.surfaces[s].is_exact());
        let mut kept: Vec<usize> = Vec::new();
        let mut seams: Vec<Vec3> = Vec::new();
        for &e in &ents {
            let Some((_, ne)) = att.distance(e, x[v]) else {
                att.fixed[v] = true;
                break;
            };
            let tangential = kept.iter().find(|&&k| {
                att.distance(k, x[v]).is_some_and(|(_, nk)| {
                    let c = nk.dot(ne);
                    if outward(k) && outward(e) {
                        c >= sharp
                    } else {
                        c.abs() >= sharp
                    }
                })
            });
            match tangential {
                None => kept.push(e),
                Some(&k) => {
                    // the direction across the seam: from the node's quads
                    // on k to its quads on e, in the tangent plane
                    let centre = |ent: usize| {
                        let qs: Vec<usize> = node_quads[v]
                            .iter()
                            .copied()
                            .filter(|&b| quad_entity[b] == Some(ent))
                            .collect();
                        let mut c = Vec3::ZERO;
                        for &b in &qs {
                            for w in held.quads[b] {
                                c = c + x[w];
                            }
                        }
                        c / (4.0 * qs.len().max(1) as f64)
                    };
                    let d = centre(e) - centre(k);
                    match unit(d - ne * d.dot(ne)) {
                        Some(m) => seams.push(m),
                        None => att.fixed[v] = true,
                    }
                }
            }
        }
        if att.fixed[v] {
            continue;
        }
        for m in seams {
            att.entities.push(Entity::Plane {
                point: x[v],
                normal: m,
            });
            kept.push(att.entities.len() - 1);
            att.seam_nodes += 1;
        }
        if kept.len() >= 3 {
            att.fixed[v] = true;
            continue;
        }
        if kept.len() == 2 {
            let ns = kept
                .iter()
                .filter_map(|&e| att.distance(e, x[v]).map(|(_, n)| n))
                .collect::<Vec<_>>();
            if ns.len() < 2 || ns[0].cross(ns[1]).length() < 1e-6 {
                att.fixed[v] = true;
                continue;
            }
        }
        att.constraints[v] = kept;
    }
    att.quad_entity = quad_entity;
    for r in &options.revolutions {
        hold_on_meridians(&mut att, x, r);
    }
    att
}

/// The rings of revolution `r` at the node positions `x` (the TFI grid):
/// its nodes grouped by radius and axial position about the axis, equal
/// within 1e-5 of the revolution's reach (far below a cell, above the
/// rounding of exact surfaces), each ring with at least two nodes; nodes
/// on the axis are left out. In a grid with the same meridian lattice at
/// every azimuth a ring is one lattice position at all azimuths.
pub fn rings(x: &[Vec3], r: &Revolution) -> Vec<Vec<usize>> {
    let Some(a) = unit(r.axis) else {
        return Vec::new();
    };
    let reach = r
        .nodes
        .iter()
        .map(|&v| (x[v] - r.point).length())
        .fold(0.0f64, f64::max)
        .max(f64::MIN_POSITIVE);
    let tol = 1e-5 * reach;
    let mut keyed = Vec::new();
    let mut bins: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    for &v in &r.nodes {
        let d = x[v] - r.point;
        let s = d.dot(a);
        let rho = (d - a * s).length();
        if rho <= 1e-9 * reach {
            continue;
        }
        let key = ((rho / tol).floor() as i64, (s / tol).floor() as i64);
        bins.entry(key).or_default().push(keyed.len());
        keyed.push((v, rho, s, key));
    }
    // bins of size tol joined with their neighbours (union-find), so two
    // equal positions on both sides of a bin border are one ring
    let mut parent: Vec<usize> = (0..keyed.len()).collect();
    fn root(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    for k in 0..keyed.len() {
        let (_, rho, s, (bi, bj)) = keyed[k];
        for di in -1..=1 {
            for dj in -1..=1 {
                for &o in bins.get(&(bi + di, bj + dj)).into_iter().flatten() {
                    if (keyed[o].1 - rho).abs() <= tol && (keyed[o].2 - s).abs() <= tol {
                        let (p, q) = (root(&mut parent, k), root(&mut parent, o));
                        parent[p] = q;
                    }
                }
            }
        }
    }
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for (k, key) in keyed.iter().enumerate() {
        groups.entry(root(&mut parent, k)).or_default().push(key.0);
    }
    let mut out: Vec<Vec<usize>> = groups.into_values().filter(|g| g.len() > 1).collect();
    for g in &mut out {
        g.sort_unstable();
    }
    out.sort_unstable();
    out
}

/// Add the meridian plane of [`Revolution`] `r` to the constraints of its
/// nodes (two planes through the axis for a node on it). A node that then
/// has three entities, or a curve and a plane, or two parallel planes,
/// stays where it is.
fn hold_on_meridians(att: &mut Attachment, x: &[Vec3], r: &Revolution) {
    let Some(a) = unit(r.axis) else { return };
    let reach = r
        .nodes
        .iter()
        .map(|&v| (x[v] - r.point).length())
        .fold(0.0f64, f64::max);
    for &v in &r.nodes {
        if att.fixed[v] {
            continue;
        }
        if att.curve_of(v).is_some() {
            att.fixed[v] = true;
            att.meridian_held += 1;
            continue;
        }
        let d = x[v] - r.point;
        let radial = d - a * d.dot(a);
        let normals: Vec<Vec3> = match unit(radial) {
            Some(e) if radial.length() > 1e-9 * reach => unit(a.cross(e)).into_iter().collect(),
            _ => {
                let (p, q) = perpendiculars(a);
                vec![p, q]
            }
        };
        let mut cons = att.constraints[v].clone();
        for m in normals {
            // a plane through the axis the node is on already (a symmetry
            // plane) adds nothing
            let has = cons.iter().any(|&e| {
                matches!(att.entities[e], Entity::Plane { normal, .. } if normal.cross(m).length() < 1e-9)
            });
            if !has {
                att.entities.push(Entity::Plane {
                    point: r.point,
                    normal: m,
                });
                cons.push(att.entities.len() - 1);
            }
        }
        let independent = match cons.len() {
            0 | 1 => true,
            2 => {
                let ns: Vec<Vec3> = cons
                    .iter()
                    .filter_map(|&e| att.distance(e, x[v]).map(|(_, n)| n))
                    .collect();
                ns.len() == 2 && ns[0].cross(ns[1]).length() >= 1e-6
            }
            _ => false,
        };
        if independent {
            att.constraints[v] = cons;
            att.meridian_nodes += 1;
        } else {
            att.fixed[v] = true;
            att.meridian_held += 1;
        }
    }
}

/// Whether node `v`'s entities are all planes (it moves by a linear map
/// and needs no projection).
pub fn only_planes(att: &Attachment, v: usize) -> bool {
    att.constraints[v]
        .iter()
        .all(|&e| matches!(att.entities[e], Entity::Plane { .. }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: Phong tessellation of a coarse polygon of a circle
    /// (exact vertex normals) lies much closer to the circle than its
    /// chords. A wrong sign of the tangent-plane projection or of α moves
    /// the point outside the circle by more than the chord sag.
    #[test]
    fn phong_follows_a_cylinder_closer_than_its_chords() {
        let r = 1.0;
        let m = 16;
        let mut vertices = Vec::new();
        let mut normals = Vec::new();
        for z in [0.0, 1.0] {
            for i in 0..m {
                let a = std::f64::consts::TAU * i as f64 / m as f64;
                vertices.push(Vec3::new(r * a.cos(), r * a.sin(), z));
                normals.push(Vec3::new(a.cos(), a.sin(), 0.0));
            }
        }
        let mut triangles = Vec::new();
        for i in 0..m {
            let j = (i + 1) % m;
            triangles.push([i, j, m + j]);
            triangles.push([i, m + j, m + i]);
        }
        let s = TriSurface::new(vertices, normals, triangles);
        let half = std::f64::consts::PI / m as f64;
        let sag = r * (1.0 - half.cos());
        let mut worst = 0.0f64;
        for k in 0..200 {
            let a = std::f64::consts::TAU * k as f64 / 200.0;
            let p = Vec3::new(1.2 * a.cos(), 1.2 * a.sin(), 0.37);
            let (q, n) = s.closest(p).unwrap();
            let radius = (q.x * q.x + q.y * q.y).sqrt();
            worst = worst.max((radius - r).abs());
            assert!(n.dot(Vec3::new(a.cos(), a.sin(), 0.0)) > 0.99);
        }
        assert!(worst < 0.1 * sag, "worst {worst:e} sag {sag:e}");
    }

    /// Invariant: a point on the curved surface lies at distance zero from
    /// it on either side of a sharp edge, where each side curves on its
    /// own. Here a round post of 16 flat facets with a flat top: the top
    /// ends on the chords of its rim, the side bulges past them by up to
    /// 1e-2 (half way along a facet). A block corner put on either was
    /// measured by block.check from the Phong point of the nearest flat
    /// triangle, which at the rim is a tie: half a bowl with 47 facets
    /// round had corners on its rims 2.2e-3 and 1.7e-3 off where 9.2e-4
    /// is allowed, and no layout passed. Away from sharp edges the
    /// distance is the one of the closest point (the cylinder above).
    #[test]
    fn a_point_on_either_side_of_a_sharp_rim_is_on_the_surface() {
        let m = 16;
        let mut vertices = vec![Vec3::new(0.0, 0.0, 1.0)];
        for z in [0.0, 1.0] {
            for i in 0..m {
                let a = std::f64::consts::TAU * i as f64 / m as f64;
                vertices.push(Vec3::new(a.cos(), a.sin(), z));
            }
        }
        let mut triangles = Vec::new();
        for i in 0..m {
            let j = (i + 1) % m;
            triangles.push([1 + i, 1 + j, 1 + m + j]);
            triangles.push([1 + i, 1 + m + j, 1 + m + i]);
            triangles.push([0, 1 + m + i, 1 + m + j]);
        }
        let s = smooth_triangles(vertices, triangles, SHARP_DEG);
        let half = std::f64::consts::PI / m as f64;
        for k in 0..m {
            // half way along facet k, and a quarter of the way
            for f in [0.5, 0.25] {
                let a = (2.0 * k as f64 + 2.0 * f) * half;
                let out = Vec3::new(a.cos(), a.sin(), 0.0);
                // the side's own point on the rim: the closest point of a
                // point outside it below the rim (the side has the same
                // bulge all the way up)
                let (side, _) = s.closest(out * 1.5 + Vec3::new(0.0, 0.0, 0.999)).unwrap();
                let side = Vec3::new(side.x, side.y, 1.0);
                // the top's: on the chord, under the same direction
                let chord = half.cos() / (a - (2 * k + 1) as f64 * half).cos();
                let top = out * chord + Vec3::new(0.0, 0.0, 1.0);
                assert!((side - top).length() > 1e-3, "{k} {f}");
                for p in [side, top] {
                    let d = s.distance(p).unwrap();
                    assert!(d < 1e-8, "facet {k} at {f}: {p:?} is {d:e} off");
                }
            }
        }
        // away from the rim the nearest side is the closest point's
        for p in [Vec3::new(1.3, 0.2, 0.5), Vec3::new(0.2, -0.3, 1.4)] {
            let (q, _) = s.closest(p).unwrap();
            assert!((s.distance(p).unwrap() - (q - p).length()).abs() < 1e-12);
        }
    }

    /// A plane face of exact geometry bounded by one line: the half of the
    /// plane through `point` toward `inside`, with outward normal `normal`.
    #[derive(Debug)]
    struct HalfPlane {
        point: Vec3,
        normal: Vec3,
        inside: Vec3,
    }

    impl mesh_core::block::ExactSurface for HalfPlane {
        fn closest(&self, p: Vec3) -> Option<(Vec3, Vec3)> {
            let mut q = p - self.normal * (p - self.point).dot(self.normal);
            let past = (q - self.point).dot(self.inside);
            if past < 0.0 {
                q = q - self.inside * past;
            }
            Some((q, self.normal))
        }
        fn edges(&self) -> Vec<mesh_core::block::CadEdge> {
            Vec::new()
        }
        fn chains(&self, _: &[usize]) -> Vec<mesh_core::block::EdgeChain> {
            Vec::new()
        }
        fn curve(&self, _: usize) -> Option<std::sync::Arc<dyn mesh_core::block::ExactCurve>> {
            None
        }
    }

    /// Invariant: where two exact faces meet in a narrow wedge (29°, as
    /// where a stem boss leaves a port wall), a node on both stays on both:
    /// it gets the two faces as constraints, no seam plane, and projects
    /// onto their edge. Their outward normals are opposed (cos 151° =
    /// −0.87); compared without their sign they looked tangential (beyond
    /// cos 30°), and the node kept one face and a plane across a seam that
    /// is not there, 23 µm off the other face on the engine head.
    #[test]
    fn a_narrow_wedge_of_exact_faces_is_no_seam() {
        let t = crate::block::templates::channel([1.0, 1.0, 1.0], [4, 4, 4], None).unwrap();
        let mut g = crate::block::build(&t.topology).unwrap();
        let wedge = 29f64.to_radians();
        let original = g.points.clone();
        // the inlet face x = 0 leans over the floor z = 0 by 29°
        for p in &mut g.points {
            p.x += p.z / wedge.tan();
        }
        let floor = HalfPlane {
            point: Vec3::ZERO,
            normal: Vec3::new(0.0, 0.0, -1.0),
            inside: Vec3::new(1.0, 0.0, 0.0),
        };
        let side = HalfPlane {
            point: Vec3::ZERO,
            normal: Vec3::new(-wedge.sin(), 0.0, wedge.cos()),
            inside: Vec3::new(wedge.cos(), 0.0, wedge.sin()),
        };
        g.surfaces = vec![Surface::Mesh { index: 0 }, Surface::Mesh { index: 1 }];
        g.meshes = vec![
            TriSurface::from_exact(Exact(std::sync::Arc::new(floor))),
            TriSurface::from_exact(Exact(std::sync::Arc::new(side))),
        ];
        g.boundary_surfaces = g
            .boundary
            .iter()
            .map(|(q, _, _)| {
                if q.iter().all(|&v| original[v].z == 0.0) {
                    Some(0)
                } else if q.iter().all(|&v| original[v].x == 0.0) {
                    Some(1)
                } else {
                    None
                }
            })
            .collect();
        let att = attach(
            &g,
            &AttachOptions {
                curved: true,
                ..AttachOptions::default()
            },
        );
        assert_eq!(att.seam_nodes, 0);
        let mut checked = 0;
        for (v, &o) in original.iter().enumerate() {
            // the edge between the faces, away from the walls at its ends
            if o.x != 0.0 || o.z != 0.0 || o.y == 0.0 || o.y == 1.0 {
                continue;
            }
            assert!(!att.fixed[v]);
            let kinds: Vec<bool> = att.constraints[v]
                .iter()
                .map(|&e| matches!(att.entities[e], Entity::Mesh(_)))
                .collect();
            assert_eq!(kinds, [true, true], "node {v}");
            let off = Vec3::new(0.01, 0.02, 0.004);
            let q = att.project(v, g.points[v] + off, 0.25);
            let on_edge = Vec3::new(0.0, q.y, 0.0);
            assert!((q - on_edge).length() < 1e-12, "{q:?}");
            checked += 1;
        }
        assert_eq!(checked, 3);
    }

    /// Invariant: a row of grid nodes takes a feature curve of the wall
    /// only when it is the row nearest to it. The floor of a channel has
    /// a sharp crease (40°) and, 0.4 further on, a rounding of 40° (ten
    /// facets, no crease of the surface); the coarse grid has a node row
    /// on each, and turns by more than 30° at both, so both rows are
    /// creases of the grid. The row on the crease slides along it; the
    /// row on the rounding stays where it is. Taking the nearest feature
    /// curve within two quad edges (here 2.2) tied the rounding's row to
    /// the crease too: projected, both rows lay on the crease and the
    /// cells between them were closed (the re-entrant bowl sector at the
    /// default level: scaled Jacobian 0.63 before the smoother, 0.03
    /// after). The engine's bowl tests see the gate's verdict, not which
    /// row holds the curve.
    #[test]
    fn a_rounding_beside_a_crease_does_not_take_its_feature_curve() {
        let t = crate::block::templates::channel([4.0, 1.0, 1.0], [4, 4, 1], None).unwrap();
        let mut g = crate::block::build(&t.topology).unwrap();
        let original = g.points.clone();
        let turn = 40f64.to_radians();
        let dir = |a: f64| Vec3::new(a.cos(), 0.0, a.sin());
        // the floor's profile by arc length: flat to the crease at 2, a
        // straight piece of 0.3, an arc of 0.2 turning 40°, a straight end
        let radius = 0.2 / turn;
        let crease = Vec3::new(2.0, 0.0, 0.0);
        let arc_start = crease + dir(turn) * 0.3;
        let centre = arc_start + dir(turn + std::f64::consts::FRAC_PI_2) * radius;
        let on_arc = |a: f64| centre - dir(turn + a + std::f64::consts::FRAC_PI_2) * radius;
        let profile = |s: f64| {
            if s <= 2.0 {
                Vec3::new(s, 0.0, 0.0)
            } else if s <= 2.3 {
                crease + dir(turn) * (s - 2.0)
            } else if s <= 2.5 {
                on_arc((s - 2.3) / radius)
            } else {
                on_arc(turn) + dir(2.0 * turn) * (s - 2.5)
            }
        };
        // the grid's columns: two on the flat, the crease, the middle of
        // the rounding, the end
        let columns = [0.0, 1.0, 2.0, 2.4, 3.5];
        for (p, o) in g.points.iter_mut().zip(&original) {
            let q = profile(columns[o.x.round() as usize]);
            *p = Vec3::new(q.x, o.y, q.z + o.z);
        }
        // the floor as triangles: the arc in ten facets of 4°
        let mut stations = vec![0.0, 2.0, 2.3];
        stations.extend((1..=10).map(|k| 2.3 + 0.02 * k as f64));
        stations.push(3.5);
        let mut vertices = Vec::new();
        for &s in &stations {
            let q = profile(s);
            vertices.push(Vec3::new(q.x, 0.0, q.z));
            vertices.push(Vec3::new(q.x, 1.0, q.z));
        }
        let mut triangles = Vec::new();
        for k in 0..stations.len() - 1 {
            let (a, b, c, d) = (2 * k, 2 * k + 1, 2 * k + 2, 2 * k + 3);
            triangles.push([a, b, c]);
            triangles.push([b, d, c]);
        }
        g.surfaces = vec![Surface::Mesh { index: 0 }];
        g.meshes = vec![smooth_triangles(vertices, triangles, SHARP_DEG)];
        g.boundary_surfaces = g
            .boundary
            .iter()
            .map(|(q, _, _)| q.iter().all(|&v| original[v].z == 0.0).then_some(0))
            .collect();
        assert_eq!(g.meshes[0].feature_curves(SHARP_DEG).len(), 1);
        let att = attach(
            &g,
            &AttachOptions {
                curved: true,
                ..AttachOptions::default()
            },
        );
        let mut rows = [0, 0];
        for (v, &o) in original.iter().enumerate() {
            // the floor's nodes away from the side walls
            if o.z != 0.0 || o.y == 0.0 || o.y == 1.0 {
                continue;
            }
            if o.x == 2.0 {
                assert!(!att.fixed[v], "node {v} on the crease is held");
                let on_curve: Vec<bool> = att.constraints[v]
                    .iter()
                    .map(|&e| matches!(att.entities[e], Entity::Curve(_)))
                    .collect();
                assert_eq!(on_curve, [true], "node {v}");
                rows[0] += 1;
            } else if o.x == 3.0 {
                assert!(att.fixed[v], "node {v} on the rounding is not held");
                let q = att.project(v, g.points[v], 0.25);
                assert!((q - g.points[v]).length() < 1e-12, "{q:?}");
                rows[1] += 1;
            }
        }
        assert_eq!(rows, [3, 3]);
        assert_eq!((att.crease_nodes, att.crease_held), (3, 3));
    }
}
