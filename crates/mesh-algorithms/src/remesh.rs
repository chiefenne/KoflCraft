//! Adaptive isotropic remeshing of a triangulated wall onto its source
//! surface, with a bound on the chord deviation.
//!
//! The method is the remeshing loop of Botsch & Kobbelt, *A Remeshing
//! Approach to Multiresolution Modeling* (SGP 2004): split edges longer than
//! 4/3 of the target length, collapse edges shorter than 4/5 of it, flip
//! edges towards valence six, move every vertex tangentially to the area
//! centroid of its ring and project it back onto the source surface. The
//! target length follows the curvature as in Dunyach, Vanderhaeghe, Barthe &
//! Botsch, *Adaptive Remeshing for Real-Time Mesh Deformation* (Eurographics
//! 2013): a triangle of edge length L on a sphere of radius r = 1/κ deviates
//! from it by at most ε when L = sqrt(6ε/κ − 3ε²). The curvature is the
//! normal-cycle tensor of the source (`sizing::surface`), and the lengths
//! are gradient limited.
//!
//! Constraints: facets marked `keep` (the port caps) stay exactly as they
//! are, with their rim vertices and edges. Source edges sharper than the
//! feature angle are kept as feature lines: feature edges are split along
//! the line and never flipped, a feature vertex moves only along its line
//! and is projected onto the source feature edges, and feature corners
//! (one, or three or more, feature edges, or a sharp turn of the line) stay
//! fixed. A final pass splits every facet whose sampled distance to the
//! source still exceeds the tolerance, so the reported deviation is the
//! measured one, not only the estimate.

#![allow(clippy::needless_range_loop)] // parallel per-vertex and per-face arrays

use crate::delaunay::{HashMap, HashSet};
use crate::sizing::SizeField;
use crate::sizing::surface::{
    Primitive, SurfaceGeometry, Weighted, WeightedSet, normal_cycle_curvature,
};
use mesh_core::geometry::Vec3;
use mesh_geometry::patches::closest_point;

/// Turn (degrees) of a source feature line below which its vertex is still
/// kept as a corner: the chords of a tube's polygonal rim.
const RIM_TURN: f64 = 5.0;

/// The settings of a wall remesh.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RemeshOptions {
    /// Largest distance of a facet from the source surface (chord error).
    pub tolerance: f64,
    pub min_size: f64,
    pub max_size: f64,
    /// Gradient limit of the target length (length per unit distance).
    pub rate: f64,
    /// Edges whose facet normals turn more than this (radians) are features.
    pub feature_angle: f64,
    pub iterations: usize,
    /// Target length at the rims of the kept facets (`None`: no rim source).
    pub rim_size: Option<f64>,
    /// Size from the local thickness (gaps and thin walls); `None`: off.
    pub thickness: Option<ThicknessSizing>,
    /// The surface is a complex: sheets may meet three or more at an edge
    /// (the shared faces of the bodies of an assembly). Such an edge is a
    /// line of the mesh, split and shortened along its length with all its
    /// facets. Off, an edge without exactly two facets is left as it is.
    pub complex: bool,
}

/// Wall edges follow the local thickness t of the gap or solid wall at
/// the wall point (`sizing::thickness`): length = t / `across`, not below
/// `min_size` (which may lie below the remesh `min_size`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ThicknessSizing {
    pub across: f64,
    pub min_size: f64,
    /// Walls whose normals are within this angle (radians) of opposite
    /// count as a gap or a thin wall.
    pub wedge_angle: f64,
}

impl Default for RemeshOptions {
    fn default() -> Self {
        Self {
            tolerance: 0.05,
            min_size: 0.65,
            max_size: 6.0,
            rate: 0.4,
            feature_angle: 30f64.to_radians(),
            iterations: 10,
            rim_size: None,
            thickness: None,
            complex: false,
        }
    }
}

/// A remeshed closed surface.
#[derive(Clone, Debug, PartialEq)]
pub struct Remeshed {
    pub vertices: Vec<Vec3>,
    pub triangles: Vec<[usize; 3]>,
    /// The source facet each kept triangle came from; `None` for new wall.
    pub source: Vec<Option<usize>>,
    /// The group (see [`remesh_grouped`]) of every triangle.
    pub group: Vec<usize>,
    /// The edges of the marked lines given to [`remesh_lines`] after the
    /// remesh, each with its label.
    pub lines: Vec<((usize, usize), usize)>,
    pub stats: RemeshStats,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct RemeshStats {
    pub feature_edges: usize,
    pub corners: usize,
    /// Corners released on a stub of their feature line.
    pub released_corners: usize,
    pub splits: usize,
    pub collapses: usize,
    /// Flips that made an edge locally Delaunay on the surface.
    pub delaunay_flips: usize,
    pub flips: usize,
    /// Smallest gap and smallest solid wall found by the thickness source
    /// (`INFINITY`: none below `across`·`max_size`, or the source is off).
    pub min_gap: f64,
    pub min_wall: f64,
    /// Thickness pieces that asked for less than their `min_size`.
    pub thickness_clamped: usize,
    /// Remeshing rounds run, and the edges still below a quarter of their
    /// target length when they stopped.
    pub rounds: usize,
    pub short_edges: usize,
    /// Feature edges split because a facet apex lay in their diametral
    /// ball, and apexes merged into the split point.
    pub feature_ball_splits: usize,
    pub feature_ball_merges: usize,
    /// Facets split in the final deviation pass.
    pub deviation_splits: usize,
    /// Largest sampled distance of a new facet from the source surface.
    pub max_deviation: f64,
    /// Largest sampled distance of the source wall from the new wall.
    pub max_reverse_deviation: f64,
    pub min_edge: f64,
    pub max_edge: f64,
}

/// Closest points on the geometry a wall is projected onto: the source
/// triangles ([`ClosestSet`]) or the exact faces and edge curves of a CAD
/// model (`crate::exact_source`).
pub trait Closest: Sync {
    /// The closest point to `p` and its distance.
    fn closest(&self, p: Vec3) -> Option<(Vec3, f64)>;
}

impl Closest for ClosestSet {
    fn closest(&self, p: Vec3) -> Option<(Vec3, f64)> {
        ClosestSet::closest(self, p)
    }
}

/// The exact geometry of a CAD model for [`remesh_exact`]: wall vertices
/// are projected onto `surface` (the trimmed faces), vertices of feature
/// lines onto `lines` (the curves of the kept CAD edges and of the edges
/// between patches), and the deviation is measured against `surface`.
#[derive(Clone, Copy)]
pub struct ExactSource<'a> {
    pub surface: &'a dyn Closest,
    pub lines: &'a dyn Closest,
    /// Start-mesh edges along the relaxed sharp CAD edges: beside them
    /// the chord tolerance grows as beside a relaxed sharp source edge. A
    /// start mesh turns sharply also inside smooth faces (near singular
    /// points), so its angles do not tell these edges.
    pub relaxed: &'a [(usize, usize)],
    /// Groups whose edges are measured stretched ([`Stretch`]), by the
    /// number of the group; `None`: all lengths as they are.
    pub stretch: Option<&'a std::collections::HashMap<usize, Stretch>>,
    /// Groups with a chord tolerance of their own, by the number of the
    /// group; the others (and all with `None`) take
    /// [`RemeshOptions::tolerance`]. A group with a smaller one is meshed
    /// finer where it is curved, and so are its border lines: the source
    /// facets of its neighbours that touch it are sized for its tolerance
    /// too, from where the sizes grow at [`RemeshOptions::rate`].
    pub tolerance: Option<&'a std::collections::HashMap<usize, f64>>,
}

/// A measure of length for the facets of one group: what runs across
/// `axis` (a unit vector) counts `across` times its length, what runs
/// along it as it is. The edges of the group meet their target length in
/// that measure, so with `across` below 1 they come out longer across the
/// axis than along it, by 1 / `across`.
///
/// It is the constant metric tensor of anisotropic remeshing, for the one
/// case that is needed: the start end of a swept tube wall, whose image on
/// the other end is pressed together (or drawn apart) round the axis
/// ([`crate::assembly_sweep`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stretch {
    pub axis: Vec3,
    pub along: f64,
    pub across: f64,
}

impl Stretch {
    /// The length of `d` in this measure.
    pub fn length(&self, d: Vec3) -> f64 {
        let along = self.axis * d.dot(self.axis);
        (along * self.along + (d - along) * self.across).length()
    }
}

/// Closest-point queries on triangles or segments.
pub struct ClosestSet {
    items: Vec<Primitive>,
    nodes: Vec<Node>,
}

#[derive(Clone, Copy)]
struct Node {
    min: Vec3,
    max: Vec3,
    start: usize,
    end: usize,
    children: Option<(usize, usize)>,
}

fn corners(p: &Primitive) -> &[Vec3] {
    match p {
        Primitive::Triangle(v) => v,
        Primitive::Segment(v) => v,
    }
}

fn closest_on(p: Vec3, primitive: &Primitive) -> Vec3 {
    match *primitive {
        Primitive::Triangle(t) => closest_point(p, t),
        Primitive::Segment([a, b]) => {
            let ab = b - a;
            let t = ((p - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
            a + ab * t
        }
    }
}

impl ClosestSet {
    pub fn new(mut items: Vec<Primitive>) -> Self {
        let mut nodes = Vec::new();
        if !items.is_empty() {
            let n = items.len();
            build_closest(&mut items, &mut nodes, 0, n);
        }
        Self { items, nodes }
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    /// The closest point of the set to `p` and its distance.
    pub fn closest(&self, p: Vec3) -> Option<(Vec3, f64)> {
        let mut best: Option<(Vec3, f64)> = None;
        let mut best_sq = f64::INFINITY;
        if self.nodes.is_empty() {
            return None;
        }
        // the halves of a tree over n items lie at most log2(n) deep, and
        // one box waits per level: no heap in the innermost loop
        let mut stack = [0usize; usize::BITS as usize + 1];
        let mut waiting = 1;
        while waiting > 0 {
            waiting -= 1;
            let node = self.nodes[stack[waiting]];
            if box_sq(p, node.min, node.max) >= best_sq {
                continue;
            }
            match node.children {
                None => {
                    for item in &self.items[node.start..node.end] {
                        let q = closest_on(p, item);
                        let d = (p - q).dot(p - q);
                        if d < best_sq {
                            best_sq = d;
                            best = Some((q, d.sqrt()));
                        }
                    }
                }
                Some((l, r)) => {
                    let (dl, dr) = (
                        box_sq(p, self.nodes[l].min, self.nodes[l].max),
                        box_sq(p, self.nodes[r].min, self.nodes[r].max),
                    );
                    let (near, far) = if dl <= dr { (l, r) } else { (r, l) };
                    stack[waiting] = far;
                    stack[waiting + 1] = near;
                    waiting += 2;
                }
            }
        }
        best
    }
}

fn build_closest(
    items: &mut [Primitive],
    nodes: &mut Vec<Node>,
    start: usize,
    end: usize,
) -> usize {
    let mut min = corners(&items[start])[0];
    let mut max = min;
    for item in &items[start..end] {
        for &v in corners(item) {
            min = Vec3::new(min.x.min(v.x), min.y.min(v.y), min.z.min(v.z));
            max = Vec3::new(max.x.max(v.x), max.y.max(v.y), max.z.max(v.z));
        }
    }
    let id = nodes.len();
    nodes.push(Node {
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
        let key = |p: &Primitive| {
            let s = corners(p).iter().fold(Vec3::ZERO, |s, &v| s + v);
            [s.x, s.y, s.z][axis]
        };
        let mid = start + (end - start) / 2;
        items[start..end].select_nth_unstable_by(mid - start, |a, b| key(a).total_cmp(&key(b)));
        let l = build_closest(items, nodes, start, mid);
        let r = build_closest(items, nodes, mid, end);
        nodes[id].children = Some((l, r));
    }
    id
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

/// Edge length at which an equilateral triangle on a sphere of curvature
/// `k` deviates from it by `eps` (Dunyach et al. 2013).
pub fn chord_length(k: f64, eps: f64) -> f64 {
    if k <= 0.0 {
        return f64::INFINITY;
    }
    let s = 6.0 * eps / k - 3.0 * eps * eps;
    if s <= 0.0 { 0.0 } else { s.sqrt() }
}

/// Points at which a facet's distance from the source is sampled: the
/// corners are on the source, so the centroid, edge midpoints and the
/// midpoints between them and the centroid.
pub fn samples(t: [Vec3; 3]) -> [Vec3; 7] {
    let [a, b, c] = t;
    let g = (a + b + c) / 3.0;
    let (ab, bc, ca) = ((a + b) / 2.0, (b + c) / 2.0, (c + a) / 2.0);
    [g, ab, bc, ca, (g + a) / 2.0, (g + b) / 2.0, (g + c) / 2.0]
}

struct Work<'a> {
    p: Vec<Vec3>,
    t: Vec<[usize; 3]>,
    alive: Vec<bool>,
    keep: Vec<bool>,
    /// The group of every facet: no operation crosses a group border.
    group: Vec<usize>,
    vf: Vec<Vec<usize>>,
    locked: Vec<bool>,
    corner: Vec<bool>,
    /// Target edge length at each vertex.
    h: Vec<f64>,
    feature: HashSet<(usize, usize)>,
    /// Feature edges of marked lines (see [`remesh_lines`]) and their label.
    marked: HashMap<(usize, usize), usize>,
    surface: &'a dyn Closest,
    lines: &'a dyn Closest,
    size: &'a WeightedSet,
    /// A size field given by the user (datum objects, regions; GRD-02/03).
    field: Option<&'a SizeField>,
    thin: Option<&'a WeightedSet>,
    /// Sizes given at segments (the lines of resolved narrow rings).
    local: Option<&'a WeightedSet>,
    /// The source edges sharper than the feature angle that are not
    /// feature lines (see [`remesh_features`]): the wall goes over them.
    relaxed: Option<&'a ClosestSet>,
    /// The groups whose lengths are measured stretched.
    stretch: Option<&'a std::collections::HashMap<usize, Stretch>>,
    /// The groups with a chord tolerance of their own.
    finer: Option<&'a std::collections::HashMap<usize, f64>>,
    opts: RemeshOptions,
    stats: RemeshStats,
}

fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

fn sorted(mut t: [usize; 3]) -> [usize; 3] {
    t.sort_unstable();
    t
}

fn normal(t: [Vec3; 3]) -> Vec3 {
    (t[1] - t[0]).cross(t[2] - t[0])
}

/// Triangle shape 4√3 · area / Σ l²: 1 for an equilateral triangle, 0 for
/// a degenerate one.
fn shape(t: [Vec3; 3]) -> f64 {
    let l2 = (t[1] - t[0]).dot(t[1] - t[0])
        + (t[2] - t[1]).dot(t[2] - t[1])
        + (t[0] - t[2]).dot(t[0] - t[2]);
    if l2 <= 0.0 {
        return 0.0;
    }
    2.0 * 3f64.sqrt() * normal(t).length() / l2
}

/// Distance from `p` to the segment `a`-`b`.
fn segment_distance(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let d = b - a;
    let l2 = d.dot(d);
    let s = if l2 > 0.0 {
        ((p - a).dot(d) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - (a + d * s)).length()
}

/// Releases a corner that sits on a stub of its feature line: the next
/// corner along the line is closer than `SHORT` times the target, and
/// moving the corner onto it shifts the line by less than the tolerance.
/// A tessellation can leave such a stub where two pipes meet (2.4e-4 on
/// the T-junction fixture, against a 0.013 target), and two fixed corners
/// that close keep a sliver edge no round can collapse; the wall layers and
/// the cells on it then shrink to the stub. Only a corner on one line (two
/// feature edges) is released, never a meeting of lines or a locked vertex,
/// and never both ends of one stub.
fn release_stub_corners(w: &mut Work<'_>) {
    for a in 0..w.p.len() {
        if !w.corner[a] || w.locked[a] {
            continue;
        }
        let lines: Vec<usize> = w
            .neighbours(a)
            .into_iter()
            .filter(|&u| w.feature.contains(&key(a, u)))
            .collect();
        if lines.len() != 2 {
            continue;
        }
        for k in 0..2 {
            let (b, u) = (lines[k], lines[1 - k]);
            if !w.corner[b] || (w.p[a] - w.p[b]).length() >= SHORT * w.edge_target(a, b) {
                continue;
            }
            if segment_distance(w.p[a], w.p[u], w.p[b]) <= w.tolerance_near(a) {
                w.corner[a] = false;
                w.stats.released_corners += 1;
                break;
            }
        }
    }
}

/// Edges below this share of their target length count as not converged.
const SHORT: f64 = 0.25;

/// A split nearer to an end of a feature edge than this share of it
/// leaves a short piece. Tried at a third, a quarter and a fifth on the
/// test assemblies: a fifth mends the heat exchanger's rim edge (foot at
/// 0.13) and leaves the polyhedral meshes that have no such foot as they
/// were (research/thin-swept-prisms.md).
const SHORT_PIECE: f64 = 0.2;

/// Where the segment rule splits the feature edge from `pa` to `pb` for
/// the apex `pc` in its diametral ball, as a share of the edge from `pa`:
/// at the foot of the apex, which leaves the apex in the ball of neither
/// piece. A foot in an outer fifth would leave a piece much shorter than
/// its neighbours on the line, and whatever is built on the line carries
/// it (the strips of a swept plate, the columns of the tube beside it):
/// there the edge is split in its middle, where that frees both halves
/// too (the split of Ruppert 1995 and Chew 1993). The foot is kept a
/// twentieth off the ends.
fn ball_split(pa: Vec3, pb: Vec3, pc: Vec3) -> f64 {
    let ab = pb - pa;
    let frees = |m: Vec3| (pa - pc).dot(m - pc) >= 0.0 && (pb - pc).dot(m - pc) >= 0.0;
    let foot = (pc - pa).dot(ab) / ab.dot(ab);
    let near_end = !(SHORT_PIECE..=1.0 - SHORT_PIECE).contains(&foot);
    if near_end && frees(pa + ab * 0.5) {
        0.5
    } else {
        foot.clamp(0.05, 0.95)
    }
}

/// Share of the way from the foot of the apex to the last split point that
/// still frees it, which a split of the segment rule may go. Short of the
/// whole way, so that the apex stays out of both balls after the new
/// point is put on its curve and rounded.
const FREE_SHARE: f64 = 0.9;

/// Where the segment rule splits a feature edge of an assembly (a wall
/// of several sheets, `RemeshOptions::complex`) from `pa` to `pb` for the
/// apex `pc` in its diametral ball, as a share of the edge from `pa`: at
/// the point nearest to the middle of the edge that leaves the apex in
/// the ball of neither piece (the split of Ruppert 1995 and Chew 1993 is
/// the middle; the foot of the apex always frees it). With the apex at
/// the share `f` along the edge and `h` edge lengths off it, the pieces
/// are free for a split between `f - h²/(1 - f)` and `f + h²/f`.
///
/// In an assembly the lines are the rims of contacts, and what is built
/// on a line carries its pieces: the strips of a swept plate, the columns
/// of the tube beside it, the fluid in its bore. [`ball_split`] keeps
/// the foot wherever it is off the outer fifth, and a foot at 0.34 and at
/// 0.22 of two rim edges of a tube sheet left strips a third and a fifth
/// as wide as their neighbours, each with 30 to 120 water cells with a
/// face above 70 degrees in its sector of the bore. The wall of a single
/// part keeps [`ball_split`]: nothing is built on its lines, and a
/// changed split there moved meshes that were settled (a forked duct
/// whose scaffold turned over at one shift of its test, the proposal of
/// a furnace chamber; research/thin-swept-prisms.md). The split is kept
/// a twentieth off the ends.
fn even_split(pa: Vec3, pb: Vec3, pc: Vec3) -> f64 {
    let ab = pb - pa;
    let length = ab.dot(ab);
    let foot = ((pc - pa).dot(ab) / length).clamp(0.0, 1.0);
    let off = pc - (pa + ab * foot);
    let height = FREE_SHARE * off.dot(off) / length;
    let low = if foot < 1.0 {
        foot - height / (1.0 - foot)
    } else {
        foot
    };
    let high = if foot > 0.0 {
        foot + height / foot
    } else {
        foot
    };
    0.5_f64.clamp(low, high).clamp(0.05, 0.95)
}

/// New facets must not be worse than this, or than the worst they replace.
const MIN_SHAPE: f64 = 0.1;

fn unit(v: Vec3) -> Vec3 {
    let l = v.length();
    if l > 0.0 { v / l } else { v }
}

impl Work<'_> {
    fn target(&self, x: Vec3) -> f64 {
        let h = self
            .size
            .envelope(x, self.opts.rate, 0.0, self.opts.max_size)
            .max(self.opts.min_size);
        let h = match (self.thin, self.opts.thickness) {
            (Some(thin), Some(t)) => thin
                .envelope(x, self.opts.rate, 0.0, h)
                .max(t.min_size)
                .min(h),
            _ => h,
        };
        let h = match self.local {
            Some(local) => local.envelope(x, self.opts.rate, 0.0, h),
            None => h,
        };
        // the user's field may ask for less than the remesh minimum
        match self.field {
            Some(f) => h.min(f.size(x)),
            None => h,
        }
    }

    /// Target length of edge (a, b): the mean of the vertex targets.
    /// The distance from the source a facet may have: the chord
    /// tolerance, and beside a relaxed sharp edge (nearer than the
    /// facet's longest edge) `RELAXED_CHORD` of that edge, since a facet
    /// that goes over a sharp edge cuts its corner by a share of its own
    /// size however small it is.
    fn tolerance_at(&self, group: usize, t: [Vec3; 3]) -> f64 {
        /// 0.35 of its length is what an edge straddling a right angle
        /// cuts off; 0.5 leaves room for sharper ones.
        const RELAXED_CHORD: f64 = 0.5;
        let tolerance = self.tolerance_of(group);
        let Some(relaxed) = self.relaxed else {
            return tolerance;
        };
        let longest = (0..3)
            .map(|i| (t[i] - t[(i + 1) % 3]).length())
            .fold(0.0, f64::max);
        let centre = (t[0] + t[1] + t[2]) * (1.0 / 3.0);
        match relaxed.closest(centre) {
            Some((_, d)) if d < longest => tolerance.max(RELAXED_CHORD * longest),
            _ => tolerance,
        }
    }

    /// The chord tolerance of the facets of `group`.
    fn tolerance_of(&self, group: usize) -> f64 {
        (self.finer.and_then(|t| t.get(&group)).copied()).unwrap_or(self.opts.tolerance)
    }

    /// The smallest chord tolerance of the facets at vertex `v`.
    fn tolerance_near(&self, v: usize) -> f64 {
        let Some(table) = self.finer else {
            return self.opts.tolerance;
        };
        (self.vf[v].iter())
            .filter_map(|&f| table.get(&self.group[f]).copied())
            .fold(self.opts.tolerance, f64::min)
    }

    fn edge_target(&self, a: usize, b: usize) -> f64 {
        0.5 * (self.h[a] + self.h[b])
    }

    /// The length of the edge (a, b) that is held against its target:
    /// its length, or its length in the measure of the group of one of
    /// its facets ([`Stretch`]).
    fn length(&self, a: usize, b: usize) -> f64 {
        self.span(a, b, self.p[a] - self.p[b])
    }

    /// The length of `d` in the measure of the facets at the edge (a, b).
    fn span(&self, a: usize, b: usize, d: Vec3) -> f64 {
        let Some(table) = self.stretch else {
            return d.length();
        };
        (self.vf[a].iter())
            .filter(|&&f| self.t[f].contains(&b))
            .find_map(|&f| table.get(&self.group[f]))
            .map_or_else(|| d.length(), |s| s.length(d))
    }

    fn refresh(&mut self, v: usize) {
        let h = self.target(self.p[v]);
        if v < self.h.len() {
            self.h[v] = h;
        } else {
            self.h.push(h);
        }
    }

    fn corners_of(&self, f: usize) -> [Vec3; 3] {
        self.t[f].map(|v| self.p[v])
    }

    fn edge_faces(&self, a: usize, b: usize) -> Vec<usize> {
        self.vf[a]
            .iter()
            .copied()
            .filter(|&f| self.t[f].contains(&b))
            .collect()
    }

    fn neighbours(&self, a: usize) -> Vec<usize> {
        let mut n: Vec<usize> = self.vf[a]
            .iter()
            .flat_map(|&f| self.t[f])
            .filter(|&v| v != a)
            .collect();
        n.sort_unstable();
        n.dedup();
        n
    }

    fn feature_count(&self, a: usize) -> usize {
        self.neighbours(a)
            .into_iter()
            .filter(|&b| self.feature.contains(&key(a, b)))
            .count()
    }

    fn is_feature_vertex(&self, a: usize) -> bool {
        self.feature_count(a) > 0
    }

    fn fixed(&self, a: usize) -> bool {
        self.locked[a] || self.corner[a]
    }

    /// The edges of the wall facets, each once.
    fn edges(&self) -> Vec<(usize, usize)> {
        let mut set = HashSet::default();
        let mut out = Vec::new();
        for (f, t) in self.t.iter().enumerate() {
            if !self.alive[f] || self.keep[f] {
                continue;
            }
            for k in 0..3 {
                let e = key(t[k], t[(k + 1) % 3]);
                if set.insert(e) {
                    out.push(e);
                }
            }
        }
        out
    }

    /// Whether the edge borders a kept facet (a rim edge).
    fn touches_keep(&self, faces: &[usize]) -> bool {
        faces.iter().any(|&f| self.keep[f])
    }

    fn project(&self, a: usize, x: Vec3) -> Vec3 {
        let set = if self.is_feature_vertex(a) {
            self.lines
        } else {
            self.surface
        };
        set.closest(x).map_or(x, |(q, _)| q)
    }

    /// Whether the edge (a, b) with these facets can be split or
    /// shortened: two facets, or in a complex a line of three or more.
    fn workable(&self, a: usize, b: usize, faces: &[usize]) -> bool {
        faces.len() == 2
            || (self.opts.complex && faces.len() > 2 && self.feature.contains(&key(a, b)))
    }

    fn add_face(&mut self, t: [usize; 3], group: usize) -> usize {
        let f = self.t.len();
        self.t.push(t);
        self.alive.push(true);
        self.keep.push(false);
        self.group.push(group);
        for v in t {
            self.vf[v].push(f);
        }
        f
    }

    fn remove_face(&mut self, f: usize) {
        self.alive[f] = false;
        for v in self.t[f] {
            self.vf[v].retain(|&g| g != f);
        }
    }

    /// Split edge (a, b) at its midpoint projected onto the source.
    fn split(&mut self, a: usize, b: usize) -> bool {
        let mid = (self.p[a] + self.p[b]) / 2.0;
        self.split_at(a, b, mid).is_some()
    }

    /// Split edge (a, b) at `mid` projected onto the source; the new vertex.
    fn split_at(&mut self, a: usize, b: usize, mid: Vec3) -> Option<usize> {
        let faces = self.edge_faces(a, b);
        if !self.workable(a, b, &faces) || self.touches_keep(&faces) {
            return None;
        }
        let is_feature = self.feature.contains(&key(a, b));
        let m = self.p.len();
        self.p.push(mid);
        self.vf.push(Vec::new());
        self.locked.push(false);
        self.corner.push(false);
        if is_feature {
            self.feature.remove(&key(a, b));
            self.feature.insert(key(a, m));
            self.feature.insert(key(m, b));
            if let Some(label) = self.marked.remove(&key(a, b)) {
                self.marked.insert(key(a, m), label);
                self.marked.insert(key(m, b), label);
            }
        }
        for f in faces {
            let t = self.t[f];
            let i = (0..3).find(|&i| t[i] != a && t[i] != b).unwrap_or(0);
            let (u, v, w) = (t[(i + 1) % 3], t[(i + 2) % 3], t[i]);
            let g = self.group[f];
            self.remove_face(f);
            self.add_face([u, m, w], g);
            self.add_face([m, v, w], g);
        }
        let q = self.project(m, mid);
        self.p[m] = q;
        self.refresh(m);
        self.stats.splits += 1;
        Some(m)
    }

    /// Keep the diametral ball of every feature edge free of the apexes of
    /// its two facets (the segment rule of Ruppert 1995 and Chew 1993 on
    /// the surface): an apex that sees the edge under more than 90° lies
    /// in the ball, so the edge is split where neither piece has the apex
    /// in its ball: at the foot of the apex, or in the middle where the
    /// foot is near an end and the middle frees both halves (`ball_split`);
    /// in an assembly in the middle or as near to it as the apex allows
    /// (`even_split`). An apex nearer to the new point than `SNAP`
    /// of the shorter half is merged into it. A wall vertex just beside a long sharp edge would
    /// otherwise keep that edge out of every Delaunay tetrahedralization
    /// of the wall vertices. Returns the number of edges split.
    fn clear_feature_balls(&mut self) -> usize {
        /// An apex this close to its foot, relative to the shorter half of
        /// the split edge, is merged into the foot.
        const SNAP: f64 = 0.5;
        let mut edges: Vec<(usize, usize)> = self.feature.iter().copied().collect();
        edges.sort_unstable();
        let mut count = 0;
        for (a, b) in edges {
            if !self.feature.contains(&key(a, b)) {
                continue;
            }
            let faces = self.edge_faces(a, b);
            if !self.workable(a, b, &faces) || self.touches_keep(&faces) {
                continue;
            }
            let (pa, pb) = (self.p[a], self.p[b]);
            let ab = pb - pa;
            // the apex deepest in the ball
            let mut worst: Option<(f64, usize)> = None;
            for &f in &faces {
                let Some(c) = self.t[f].into_iter().find(|&v| v != a && v != b) else {
                    continue;
                };
                let pc = self.p[c];
                let cosine = unit(pa - pc).dot(unit(pb - pc));
                if cosine < -1e-9 && worst.is_none_or(|(w, _)| cosine < w) {
                    worst = Some((cosine, c));
                }
            }
            let Some((_, c)) = worst else { continue };
            let s = if self.opts.complex {
                even_split(pa, pb, self.p[c])
            } else {
                ball_split(pa, pb, self.p[c])
            };
            let Some(m) = self.split_at(a, b, pa + ab * s) else {
                continue;
            };
            self.stats.feature_ball_splits += 1;
            count += 1;
            let half = (self.p[m] - pa).length().min((self.p[m] - pb).length());
            if !self.is_feature_vertex(c)
                && !self.fixed(c)
                && (self.p[c] - self.p[m]).length() < SNAP * half
                && self.collapse(c, m, f64::INFINITY)
            {
                self.stats.feature_ball_merges += 1;
            }
        }
        count
    }

    /// Collapse vertex a into b, if topology, features and geometry allow.
    fn collapse(&mut self, a: usize, b: usize, hi: f64) -> bool {
        if self.fixed(a) {
            return false;
        }
        let faces = self.edge_faces(a, b);
        if !self.workable(a, b, &faces) || self.touches_keep(&faces) {
            return false;
        }
        let edge_feature = self.feature.contains(&key(a, b));
        if self.is_feature_vertex(a) && !edge_feature {
            return false;
        }
        if edge_feature && self.feature_count(a) != 2 {
            return false;
        }
        // link condition
        let na = self.neighbours(a);
        let nb = self.neighbours(b);
        let common = na.iter().filter(|v| nb.contains(v)).count();
        if common != faces.len() {
            return false;
        }
        // in a complex a moved facet must not fall onto a facet of another
        // sheet at b
        let taken: HashSet<[usize; 3]> = if self.opts.complex {
            self.vf[b]
                .iter()
                .filter(|f| !self.vf[a].contains(f))
                .map(|&f| sorted(self.t[f]))
                .collect()
        } else {
            HashSet::default()
        };
        let target = self.p[b];
        let mut new_faces = Vec::new();
        for &f in &self.vf[a] {
            if faces.contains(&f) {
                continue;
            }
            let old = self.corners_of(f);
            let t = self.t[f].map(|v| if v == a { b } else { v });
            if taken.contains(&sorted(t)) {
                return false;
            }
            let new = t.map(|v| self.p[v]);
            let (n0, n1) = (normal(old), normal(new));
            if n1.length() <= 1e-12 * old[0].length().max(1.0)
                || unit(n0).dot(unit(n1)) < 0.5
                || shape(new) < MIN_SHAPE.min(shape(old))
            {
                return false;
            }
            for v in t {
                if v != b && self.span(a, v, self.p[v] - target) > hi * self.edge_target(v, b) {
                    return false;
                }
            }
            new_faces.push((f, t));
        }
        // features: the other feature edge of a moves onto b
        let moved: Vec<usize> = na
            .iter()
            .copied()
            .filter(|&v| v != b && self.feature.contains(&key(a, v)))
            .collect();
        for v in &moved {
            self.feature.remove(&key(a, *v));
            self.feature.insert(key(b, *v));
            if let Some(label) = self.marked.remove(&key(a, *v)) {
                self.marked.insert(key(b, *v), label);
            }
        }
        self.feature.remove(&key(a, b));
        self.marked.remove(&key(a, b));
        for f in faces {
            self.remove_face(f);
        }
        for (f, t) in new_faces {
            let g = self.group[f];
            self.remove_face(f);
            self.add_face(t, g);
        }
        self.stats.collapses += 1;
        true
    }

    fn valence_target(&self, v: usize) -> i64 {
        if self.vf[v].iter().any(|&f| self.keep[f]) {
            4
        } else {
            6
        }
    }

    fn flip(&mut self, a: usize, b: usize) -> bool {
        if self.feature.contains(&key(a, b)) {
            return false;
        }
        let faces = self.edge_faces(a, b);
        if faces.len() != 2 || self.touches_keep(&faces) {
            return false;
        }
        // orient: f0 = [a, b, c], f1 = [b, a, d]
        let (mut f0, mut f1) = (faces[0], faces[1]);
        let has =
            |t: [usize; 3], x: usize, y: usize| (0..3).any(|i| t[i] == x && t[(i + 1) % 3] == y);
        if !has(self.t[f0], a, b) {
            std::mem::swap(&mut f0, &mut f1);
        }
        if !has(self.t[f0], a, b) || !has(self.t[f1], b, a) {
            return false;
        }
        let other = |t: [usize; 3]| t.into_iter().find(|&v| v != a && v != b);
        let (Some(c), Some(d)) = (other(self.t[f0]), other(self.t[f1])) else {
            return false;
        };
        if c == d || self.neighbours(c).contains(&d) {
            return false;
        }
        let val = |v: usize| self.neighbours(v).len() as i64;
        let dev = |v: usize, delta: i64| (val(v) + delta - self.valence_target(v)).abs();
        let before = dev(a, 0) + dev(b, 0) + dev(c, 0) + dev(d, 0);
        let after = dev(a, -1) + dev(b, -1) + dev(c, 1) + dev(d, 1);
        if after >= before {
            return false;
        }
        let n0 = unit(normal(self.corners_of(f0)));
        let n1 = unit(normal(self.corners_of(f1)));
        if n0.dot(n1) < (20f64).to_radians().cos() {
            return false;
        }
        let (t0, t1) = ([c, a, d], [d, b, c]);
        let worst_old = shape(self.corners_of(f0)).min(shape(self.corners_of(f1)));
        let worst_new = shape(t0.map(|v| self.p[v])).min(shape(t1.map(|v| self.p[v])));
        if worst_new < MIN_SHAPE.min(worst_old) {
            return false;
        }
        let m = unit(n0 + n1);
        for t in [t0, t1] {
            let n = normal(t.map(|v| self.p[v]));
            if n.length() <= 0.0 || unit(n).dot(m) < 0.8 {
                return false;
            }
        }
        let g = self.group[f0];
        self.remove_face(f0);
        self.remove_face(f1);
        self.add_face(t0, g);
        self.add_face(t1, g);
        self.stats.flips += 1;
        true
    }

    /// Flip edge (a, b) when it is not locally Delaunay on the surface: the
    /// angles opposite it sum to more than 180°. Only between nearly
    /// coplanar facets (20°) and when both new facets stay within the chord
    /// tolerance, so the wall shape is kept. A surface that is Delaunay in
    /// this sense has few edges that a 3D Delaunay tetrahedralization lacks,
    /// so the scaffold's boundary recovery needs few splits.
    fn delaunay_flip(&mut self, a: usize, b: usize) -> bool {
        if self.feature.contains(&key(a, b)) {
            return false;
        }
        let faces = self.edge_faces(a, b);
        if faces.len() != 2 || self.touches_keep(&faces) {
            return false;
        }
        let (mut f0, mut f1) = (faces[0], faces[1]);
        let has =
            |t: [usize; 3], x: usize, y: usize| (0..3).any(|i| t[i] == x && t[(i + 1) % 3] == y);
        if !has(self.t[f0], a, b) {
            std::mem::swap(&mut f0, &mut f1);
        }
        if !has(self.t[f0], a, b) || !has(self.t[f1], b, a) {
            return false;
        }
        let other = |t: [usize; 3]| t.into_iter().find(|&v| v != a && v != b);
        let (Some(c), Some(d)) = (other(self.t[f0]), other(self.t[f1])) else {
            return false;
        };
        if c == d || self.neighbours(c).contains(&d) {
            return false;
        }
        let angle = |o: usize| {
            let (u, v) = (self.p[a] - self.p[o], self.p[b] - self.p[o]);
            (u.dot(v) / (u.length() * v.length()))
                .clamp(-1.0, 1.0)
                .acos()
        };
        if angle(c) + angle(d) <= std::f64::consts::PI + 1e-9 {
            return false;
        }
        let n0 = unit(normal(self.corners_of(f0)));
        let n1 = unit(normal(self.corners_of(f1)));
        if n0.dot(n1) < (20f64).to_radians().cos() {
            return false;
        }
        let (t0, t1) = ([c, a, d], [d, b, c]);
        let m = unit(n0 + n1);
        for t in [t0, t1] {
            let p = t.map(|v| self.p[v]);
            let n = normal(p);
            if n.length() <= 0.0 || unit(n).dot(m) < 0.8 {
                return false;
            }
            let limit = self.tolerance_at(self.group[f0], p);
            if samples(p)
                .iter()
                .any(|&x| self.surface.closest(x).is_some_and(|(_, d)| d > limit))
            {
                return false;
            }
        }
        let g = self.group[f0];
        self.remove_face(f0);
        self.remove_face(f1);
        self.add_face(t0, g);
        self.add_face(t1, g);
        self.stats.delaunay_flips += 1;
        true
    }

    fn smooth(&mut self) {
        let n = self.p.len();
        let mut next = self.p.clone();
        for v in 0..n {
            if self.vf[v].is_empty() || self.fixed(v) || self.vf[v].iter().any(|&f| self.keep[f]) {
                continue;
            }
            let x = self.p[v];
            let lines: Vec<usize> = self
                .neighbours(v)
                .into_iter()
                .filter(|&u| self.feature.contains(&key(u, v)))
                .collect();
            let moved = if lines.len() == 2 {
                let c = (self.p[lines[0]] + self.p[lines[1]]) / 2.0;
                let dir = unit(self.p[lines[1]] - self.p[lines[0]]);
                x + dir * (c - x).dot(dir) * 0.5
            } else if lines.is_empty() {
                let (mut c, mut w, mut nn) = (Vec3::ZERO, 0.0, Vec3::ZERO);
                for &f in &self.vf[v] {
                    let t = self.corners_of(f);
                    let cross = normal(t);
                    let area = cross.length();
                    c = c + (t[0] + t[1] + t[2]) / 3.0 * area;
                    w += area;
                    nn = nn + cross;
                }
                if w <= 0.0 {
                    continue;
                }
                let nn = unit(nn);
                let d = c / w - x;
                x + (d - nn * d.dot(nn)) * 0.5
            } else {
                continue;
            };
            next[v] = self.project(v, moved);
        }
        for v in 0..n {
            if next[v] == self.p[v] {
                continue;
            }
            // keep every incident facet's orientation
            let ok = self.vf[v].iter().all(|&f| {
                let old = self.corners_of(f);
                let new = self.t[f].map(|u| if u == v { next[v] } else { self.p[u] });
                let (a, b) = (normal(old), normal(new));
                b.length() > 0.0
                    && unit(a).dot(unit(b)) > 0.7
                    && shape(new) >= MIN_SHAPE.min(shape(old))
            });
            if ok {
                self.p[v] = next[v];
                self.refresh(v);
            }
        }
    }

    /// The distance from the source that facet `f` has from the rim of the
    /// kept facets: the straight edges there cut across the round rim of an
    /// exact face, and as they stay, no split of the facet takes that away
    /// (it only made needles beside the rim, down to the last pass).
    fn rim_deviation(&self, f: usize) -> f64 {
        let t = self.t[f];
        (0..3)
            .map(|i| (t[i], t[(i + 1) % 3]))
            .filter(|&(a, b)| self.locked[a] && self.locked[b])
            .filter_map(|(a, b)| self.surface.closest((self.p[a] + self.p[b]) * 0.5))
            .map(|(_, d)| d)
            .fold(0.0, f64::max)
    }

    fn facet_deviation(&self, f: usize) -> f64 {
        samples(self.corners_of(f))
            .into_iter()
            .map(|x| self.surface.closest(x).map_or(0.0, |(_, d)| d))
            .fold(0.0, f64::max)
    }
}

/// Remesh the facets of a closed surface that are not marked `keep`.
pub fn remesh(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    keep: &[bool],
    opts: RemeshOptions,
) -> Result<Remeshed, String> {
    remesh_grouped(
        vertices,
        triangles,
        keep,
        &vec![0; triangles.len()],
        opts,
        None,
    )
}

/// [`remesh`] with a group per source facet (the named wall patches): the
/// edges where two remeshed groups meet are kept as feature lines whatever
/// their angle, so every new triangle lies in one group, and the result
/// gives the group of each triangle. The edge targets are also bounded by
/// a user size field when given (datum objects and regions, GRD-02/03).
pub fn remesh_grouped(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    keep: &[bool],
    group: &[usize],
    opts: RemeshOptions,
    field: Option<&SizeField>,
) -> Result<Remeshed, String> {
    remesh_lines(vertices, triangles, keep, group, opts, field, &[])
}

/// [`remesh_grouped`] with marked lines: source edges kept as feature lines
/// whatever their angle (the line where a zero-thickness shell meets the
/// wall, SHL-01), each with a label. The result lists their edges after the
/// remesh (`Remeshed::lines`); an end of a line is a corner and stays.
pub fn remesh_lines(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    keep: &[bool],
    group: &[usize],
    opts: RemeshOptions,
    field: Option<&SizeField>,
    lines: &[((usize, usize), usize)],
) -> Result<Remeshed, String> {
    remesh_features(
        vertices,
        triangles,
        keep,
        group,
        opts,
        field,
        lines,
        None,
        &[],
    )
}

/// The target length on the exact line behind the source edge from `a` to
/// `b` for pieces that turn by about
/// [`RIM_TURN`](crate::cap_mesh::RIM_TURN); `None` on a straight one. An arc
/// that turns by t stands t / 8 of its chord off the chord. Edges stay up
/// to 4/3 of their target long, which is why it asks for four fifths.
fn round_size(a: Vec3, b: Vec3, lines: &dyn Closest) -> Option<f64> {
    let length = (b - a).length();
    let (_, off) = lines.closest((a + b) * 0.5)?;
    let turn = 8.0 * off / length;
    let size = 0.8 * length * crate::cap_mesh::RIM_TURN / turn;
    (turn < 1.0 && size.is_finite()).then_some(size)
}

/// The wall spacing the chord tolerance asks for on every source facet
/// (from its normal-cycle curvature, within `min_size` and `max_size`):
/// the size the remesh aims at where nothing else is finer.
pub fn curvature_sizes(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    opts: &RemeshOptions,
) -> Vec<f64> {
    let geometry = SurfaceGeometry::from_triangles(vertices.to_vec(), triangles.to_vec());
    normal_cycle_curvature(&geometry, opts.feature_angle)
        .into_iter()
        .map(|k| {
            if k.is_finite() {
                chord_length(k, opts.tolerance).clamp(opts.min_size, opts.max_size)
            } else {
                opts.max_size
            }
        })
        .collect()
}

/// [`remesh_lines`] with the feature lines given (FE-03): with
/// `features`, only these source edges (pairs of vertices), the borders
/// between groups and the marked lines are feature lines; an edge that
/// is merely sharper than `feature_angle` is meshed over. Without it
/// every edge sharper than `feature_angle` is a feature line.
#[allow(clippy::too_many_arguments)]
pub fn remesh_features(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    keep: &[bool],
    group: &[usize],
    opts: RemeshOptions,
    field: Option<&SizeField>,
    lines: &[((usize, usize), usize)],
    features: Option<&[(usize, usize)]>,
    local: &[([Vec3; 2], f64)],
) -> Result<Remeshed, String> {
    remesh_exact(
        vertices, triangles, keep, group, opts, field, lines, features, local, None,
    )
}

/// [`remesh_features`] onto exact geometry (route 2 of the STEP hand-over,
/// STP-05): `vertices` and `triangles` are only a start mesh (a STEP
/// tessellation) for the connectivity and the curvature sizes; with
/// `exact` every wall vertex is projected onto the exact faces, every
/// vertex of a feature line onto the exact curves, and the deviation pass
/// and `max_deviation` measure the distance to the exact faces. Without
/// `exact` it is [`remesh_features`].
#[allow(clippy::too_many_arguments)]
pub fn remesh_exact(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    keep: &[bool],
    group: &[usize],
    opts: RemeshOptions,
    field: Option<&SizeField>,
    lines: &[((usize, usize), usize)],
    features: Option<&[(usize, usize)]>,
    local: &[([Vec3; 2], f64)],
    exact: Option<ExactSource<'_>>,
) -> Result<Remeshed, String> {
    if local.iter().any(|&(_, h)| !(h > 0.0 && h.is_finite())) {
        return Err("invalid local wall size".into());
    }
    let given: Option<HashSet<(usize, usize)>> =
        features.map(|f| f.iter().map(|&(a, b)| key(a, b)).collect());
    if keep.len() != triangles.len()
        || group.len() != triangles.len()
        || triangles.iter().flatten().any(|&v| v >= vertices.len())
        || lines
            .iter()
            .any(|&((a, b), _)| a == b || a.max(b) >= vertices.len())
    {
        return Err("invalid remesh input".into());
    }
    if !(opts.tolerance > 0.0
        && opts.min_size > 0.0
        && opts.max_size >= opts.min_size
        && opts.rate > 0.0
        && opts.tolerance.is_finite()
        && opts.max_size.is_finite()
        && opts.rate.is_finite()
        && opts.feature_angle > 0.0
        && opts.feature_angle < std::f64::consts::PI)
    {
        return Err("invalid remesh options".into());
    }
    let clock = std::time::Instant::now();
    let geometry = SurfaceGeometry::from_triangles(vertices.to_vec(), triangles.to_vec());
    // curvature sizes on wall facets
    let kappa = normal_cycle_curvature(&geometry, opts.feature_angle);
    // the chord tolerance at every source vertex: the smallest of the
    // groups that meet there, so the border of a finer group is as fine
    let own = exact.and_then(|e| e.tolerance).filter(|t| !t.is_empty());
    if own.is_some_and(|t| t.values().any(|&x| x <= 0.0 || !x.is_finite())) {
        return Err("invalid remesh options".into());
    }
    let near: Option<Vec<f64>> = own.map(|table| {
        let mut near = vec![opts.tolerance; vertices.len()];
        for (t, g) in triangles.iter().zip(group) {
            if let Some(&x) = table.get(g) {
                for &v in t {
                    near[v] = near[v].min(x);
                }
            }
        }
        near
    });
    let tolerance_on = |f: usize| match &near {
        Some(near) => (triangles[f].iter()).fold(opts.tolerance, |x, &v| x.min(near[v])),
        None => opts.tolerance,
    };
    let mut sizes: Vec<Weighted> = Vec::new();
    for (f, &k) in kappa.iter().enumerate() {
        if keep[f] || !k.is_finite() {
            continue;
        }
        let h = chord_length(k, tolerance_on(f)).clamp(opts.min_size, opts.max_size);
        if h < opts.max_size {
            sizes.push(Weighted {
                primitive: Primitive::Triangle(geometry.corners(f)),
                size: h,
                reach: 0.0,
            });
        }
    }
    // feature edges of the source and the rims of the kept facets
    let mut feature = HashSet::default();
    let mut line_items = Vec::new();
    let mut relaxed_items = Vec::new();
    for e in &geometry.edges {
        let [f, g] = e.facets;
        let [a, b] = e.vertices;
        if keep[f] != keep[g] {
            if let Some(h) = opts.rim_size {
                sizes.push(Weighted {
                    primitive: Primitive::Segment([vertices[a], vertices[b]]),
                    size: h.clamp(opts.min_size, opts.max_size),
                    reach: 0.0,
                });
            }
        } else if !keep[f]
            && (given
                .as_ref()
                .map_or(e.angle > opts.feature_angle, |s| s.contains(&key(a, b)))
                || group[f] != group[g])
        {
            feature.insert(key(a, b));
            line_items.push(Primitive::Segment([vertices[a], vertices[b]]));
            // a group border is a rim too: an opening flush with the wall
            // keeps its outline (and area) as a kept cap would
            // the area of a patch of exact faces is held to theirs: a round
            // border between two patches gets pieces short enough for it (the
            // bodies of an assembly are held to no area: their lines stay
            // as long as the cells)
            if let Some(h) = exact
                .filter(|_| group[f] != group[g] && !opts.complex)
                .and_then(|x| round_size(vertices[a], vertices[b], x.lines))
                && h < opts.max_size
            {
                sizes.push(Weighted {
                    primitive: Primitive::Segment([vertices[a], vertices[b]]),
                    size: h.max(opts.min_size),
                    reach: 0.0,
                });
            }
            let flush = group[f] != group[g] && e.angle <= opts.feature_angle;
            if let (true, Some(h)) = (flush, opts.rim_size) {
                sizes.push(Weighted {
                    primitive: Primitive::Segment([vertices[a], vertices[b]]),
                    size: h.clamp(opts.min_size, opts.max_size),
                    reach: 0.0,
                });
            }
        }
        if given.is_some()
            && exact.is_none()
            && !keep[f]
            && !keep[g]
            && e.angle > opts.feature_angle
            && !feature.contains(&key(a, b))
        {
            relaxed_items.push(Primitive::Segment([vertices[a], vertices[b]]));
        }
    }
    if opts.complex {
        // the lines where three or more sheets meet
        let mut count: HashMap<(usize, usize), usize> = HashMap::default();
        for t in triangles {
            for k in 0..3 {
                *count.entry(key(t[k], t[(k + 1) % 3])).or_default() += 1;
            }
        }
        let mut shared: Vec<(usize, usize)> = count
            .into_iter()
            .filter(|&(_, n)| n > 2)
            .map(|(e, _)| e)
            .collect();
        shared.sort_unstable();
        for (a, b) in shared {
            if feature.insert((a, b)) {
                line_items.push(Primitive::Segment([vertices[a], vertices[b]]));
            }
        }
    }
    let mut marked = HashMap::default();
    for &((a, b), label) in lines {
        if feature.insert(key(a, b)) {
            line_items.push(Primitive::Segment([vertices[a], vertices[b]]));
        }
        marked.insert(key(a, b), label);
    }
    let wall: Vec<Primitive> = triangles
        .iter()
        .zip(keep)
        .filter(|(_, k)| !**k)
        .map(|(t, _)| Primitive::Triangle(t.map(|v| vertices[v])))
        .collect();
    if wall.is_empty() {
        return Err("no wall facets to remesh".into());
    }
    let surface_tris = ClosestSet::new(wall);
    let line_segments = ClosestSet::new(line_items);
    let (surface, lines): (&dyn Closest, &dyn Closest) = match exact {
        Some(x) => (x.surface, x.lines),
        None => (&surface_tris, &line_segments),
    };
    if let Some(x) = exact {
        for &(a, b) in x.relaxed {
            if a != b && a.max(b) < vertices.len() {
                relaxed_items.push(Primitive::Segment([vertices[a], vertices[b]]));
            }
        }
    }
    let relaxed = (!relaxed_items.is_empty()).then(|| ClosestSet::new(relaxed_items));
    let size = WeightedSet::new(sizes);
    // FE-06: the wall beside these segments (the lines of a narrow ring)
    // has edges of this length, also below `min_size`
    let local = (!local.is_empty()).then(|| {
        WeightedSet::new(
            local
                .iter()
                .map(|&(segment, size)| Weighted {
                    primitive: Primitive::Segment(segment),
                    size,
                    reach: 0.0,
                })
                .collect(),
        )
    });
    let mut thickness_stats = crate::sizing::thickness::ThicknessStats {
        min_gap: f64::INFINITY,
        min_wall: f64::INFINITY,
        ..Default::default()
    };
    let thin = match opts.thickness {
        Some(t) => {
            if !(t.across > 0.0
                && t.across.is_finite()
                && t.min_size > 0.0
                && t.min_size <= opts.max_size
                && t.wedge_angle > 0.0
                && t.wedge_angle < std::f64::consts::FRAC_PI_2)
            {
                return Err("invalid thickness sizing".into());
            }
            let (items, st) = crate::sizing::thickness::thickness_primitives(
                &geometry,
                keep,
                crate::sizing::thickness::ThicknessOptions {
                    across: t.across,
                    wedge_angle: t.wedge_angle,
                    min_size: t.min_size,
                    max_size: opts.max_size,
                },
            );
            thickness_stats = st;
            (!items.is_empty()).then(|| WeightedSet::new(items))
        }
        None => None,
    };
    let mut vf = vec![Vec::new(); vertices.len()];
    for (f, t) in triangles.iter().enumerate() {
        for &v in t {
            vf[v].push(f);
        }
    }
    let mut locked = vec![false; vertices.len()];
    for (f, t) in triangles.iter().enumerate() {
        if keep[f] {
            for &v in t {
                locked[v] = true;
            }
        }
    }
    let mut w = Work {
        p: vertices.to_vec(),
        t: triangles.to_vec(),
        alive: vec![true; triangles.len()],
        keep: keep.to_vec(),
        group: group.to_vec(),
        vf,
        corner: vec![false; vertices.len()],
        h: Vec::new(),
        locked,
        feature,
        marked,
        surface,
        field,
        lines,
        size: &size,
        thin: thin.as_ref(),
        local: local.as_ref(),
        relaxed: relaxed.as_ref(),
        stretch: exact.and_then(|e| e.stretch),
        finer: exact.and_then(|e| e.tolerance),
        opts,
        stats: RemeshStats::default(),
    };
    // corners: feature valence other than two, or a sharp turn of the line
    for v in 0..vertices.len() {
        let lines: Vec<usize> = w
            .neighbours(v)
            .into_iter()
            .filter(|&u| w.feature.contains(&key(u, v)))
            .collect();
        let turn = lines.len() == 2 && {
            let (d0, d1) = (unit(w.p[lines[0]] - w.p[v]), unit(w.p[v] - w.p[lines[1]]));
            d0.dot(d1) < (45f64).to_radians().cos()
        };
        // Every vertex of a source feature line is kept: a tube's polygonal
        // rim turns by a few degrees per vertex, and collapsing those
        // vertices lets one rim chord cut across the hole (its midpoint
        // then lies off the source by far more than the chord tolerance).
        let polygon = lines.len() == 2 && {
            let (d0, d1) = (unit(w.p[lines[0]] - w.p[v]), unit(w.p[v] - w.p[lines[1]]));
            d0.dot(d1) < (RIM_TURN).to_radians().cos()
        };
        if (!lines.is_empty() && lines.len() != 2) || turn || polygon {
            w.corner[v] = true;
        }
    }
    for v in 0..vertices.len() {
        w.refresh(v);
    }
    release_stub_corners(&mut w);
    w.stats.feature_edges = w.feature.len();
    w.stats.min_gap = thickness_stats.min_gap;
    w.stats.min_wall = thickness_stats.min_wall;
    w.stats.thickness_clamped = thickness_stats.clamped;
    w.stats.corners = w.corner.iter().filter(|&&c| c).count();
    let (hi, lo) = (4.0 / 3.0, 4.0 / 5.0);
    // The rounds go on past `iterations` while edges far below their
    // target remain (a strongly graded target needs more rounds than a
    // uniform one), up to four times as many.
    if crate::trace_enabled() {
        eprintln!(
            "kofl trace: remesh: set up at {:.2} s",
            clock.elapsed().as_secs_f64()
        );
    }
    let mut round = 0;
    loop {
        let short = w
            .edges()
            .iter()
            .filter(|&&(a, b)| w.length(a, b) < SHORT * w.edge_target(a, b))
            .count();
        if crate::trace_enabled() {
            eprintln!(
                "kofl trace: remesh round {round}: {} edges, {short} far below their target",
                w.edges().len()
            );
        }
        if round >= opts.iterations && (short == 0 || round >= 4 * opts.iterations) {
            w.stats.rounds = round;
            w.stats.short_edges = short;
            break;
        }
        round += 1;

        for (a, b) in w.edges() {
            if w.vf[a].is_empty() || w.vf[b].is_empty() || !w.workable(a, b, &w.edge_faces(a, b)) {
                continue;
            }
            let l = w.length(a, b);
            if l > hi * w.edge_target(a, b) {
                w.split(a, b);
            }
        }
        for (a, b) in w.edges() {
            if w.vf[a].is_empty() || w.vf[b].is_empty() || !w.workable(a, b, &w.edge_faces(a, b)) {
                continue;
            }
            let l = w.length(a, b);
            if l < lo * w.edge_target(a, b) && !w.collapse(a, b, hi) {
                w.collapse(b, a, hi);
            }
        }
        for (a, b) in w.edges() {
            if w.edge_faces(a, b).len() == 2 {
                w.flip(a, b);
            }
        }
        w.smooth();
    }
    if crate::trace_enabled() {
        eprintln!(
            "kofl trace: remesh: rounds done at {:.2} s",
            clock.elapsed().as_secs_f64()
        );
    }
    // flips can leave long diagonals after the last split pass
    for (a, b) in w.edges() {
        if w.vf[a].is_empty() || w.vf[b].is_empty() || !w.workable(a, b, &w.edge_faces(a, b)) {
            continue;
        }
        let l = w.length(a, b);
        if l > hi * w.edge_target(a, b) {
            w.split(a, b);
        }
    }
    // sliver cleanup: collapse edges far below the target that survived
    // (needles left by the source triangulation) and flip towards valence
    for (a, b) in w.edges() {
        if w.vf[a].is_empty() || w.vf[b].is_empty() || !w.workable(a, b, &w.edge_faces(a, b)) {
            continue;
        }
        let l = w.length(a, b);
        if l < 0.25 * w.edge_target(a, b) && !w.collapse(a, b, hi) {
            w.collapse(b, a, hi);
        }
    }
    if crate::trace_enabled() {
        eprintln!(
            "kofl trace: remesh: cleanup done at {:.2} s",
            clock.elapsed().as_secs_f64()
        );
    }
    // deviation pass: split the longest edge of each facet still too far
    // a facet within its tolerance stays there: a split moves no vertex
    // and gives its new facets new numbers, so each facet is measured once
    let mut within = vec![false; w.t.len()];
    for _ in 0..8 {
        within.resize(w.t.len(), false);
        let mut far = Vec::new();
        for (f, done) in within.iter_mut().enumerate() {
            if !w.alive[f] || w.keep[f] || *done {
                continue;
            }
            if w.facet_deviation(f)
                > w.tolerance_at(w.group[f], w.corners_of(f)) + w.rim_deviation(f)
            {
                far.push(f);
            } else {
                *done = true;
            }
        }
        // The splits run in the order of this set. It grows from empty, as
        // it always has: reserving room for all of `far` would change its
        // order, and with it the numbers of the new vertices.
        let mut longest = HashSet::default();
        for f in far {
            let t = w.t[f];
            let k = (0..3)
                .max_by(|&i, &j| {
                    let li = (w.p[t[i]] - w.p[t[(i + 1) % 3]]).length();
                    let lj = (w.p[t[j]] - w.p[t[(j + 1) % 3]]).length();
                    li.total_cmp(&lj)
                })
                .unwrap_or(0);
            longest.insert(key(t[k], t[(k + 1) % 3]));
        }
        let bad: Vec<(usize, usize)> = longest.into_iter().collect();
        if bad.is_empty() {
            break;
        }
        for (a, b) in bad {
            if w.split(a, b) {
                w.stats.deviation_splits += 1;
            }
        }
    }
    if crate::trace_enabled() {
        eprintln!(
            "kofl trace: remesh: deviation pass done at {:.2} s",
            clock.elapsed().as_secs_f64()
        );
    }
    // Delaunay flips (see `delaunay_flip`), then sharp edges: no facet apex
    // in a feature edge's diametral ball; a split can ask for new flips
    for _ in 0..32 {
        for _ in 0..20 {
            let before = w.stats.delaunay_flips;
            for (a, b) in w.edges() {
                if !w.vf[a].is_empty() && !w.vf[b].is_empty() {
                    w.delaunay_flip(a, b);
                }
            }
            if w.stats.delaunay_flips == before {
                break;
            }
        }
        if w.clear_feature_balls() == 0 {
            break;
        }
    }
    if crate::trace_enabled() {
        eprintln!(
            "kofl trace: remesh: flips and sharp edges done at {:.2} s",
            clock.elapsed().as_secs_f64()
        );
    }
    // compact
    let mut map = vec![usize::MAX; w.p.len()];
    let mut out_v = Vec::new();
    let mut out_t = Vec::new();
    let mut source = Vec::new();
    // the group of a new triangle is that of the facet it came from: the
    // group borders are feature lines, so no operation crosses one
    let mut out_group = Vec::new();
    let mut origin: HashMap<[usize; 3], usize> = HashMap::default();
    for (f, t) in triangles.iter().enumerate() {
        if keep[f] {
            origin.insert(*t, f);
        }
    }
    for (f, t) in w.t.iter().enumerate() {
        if !w.alive[f] {
            continue;
        }
        let tt = t.map(|v| {
            if map[v] == usize::MAX {
                map[v] = out_v.len();
                out_v.push(w.p[v]);
            }
            map[v]
        });
        out_t.push(tt);
        out_group.push(w.group[f]);
        source.push(if w.keep[f] {
            origin.get(t).copied()
        } else {
            None
        });
    }
    let mut stats = w.stats;
    stats.max_deviation = (0..w.t.len())
        .filter(|&f| w.alive[f] && !w.keep[f])
        .map(|f| w.facet_deviation(f))
        .fold(0.0, f64::max);
    let new_wall = ClosestSet::new(
        out_t
            .iter()
            .zip(&source)
            .filter(|(_, s)| s.is_none())
            .map(|(t, _)| Primitive::Triangle(t.map(|v| out_v[v])))
            .collect(),
    );
    stats.max_reverse_deviation = triangles
        .iter()
        .zip(keep)
        .filter(|(_, k)| !**k)
        .flat_map(|(t, _)| samples(t.map(|v| vertices[v])))
        .map(|x| new_wall.closest(x).map_or(0.0, |(_, d)| d))
        .fold(0.0, f64::max);
    let (mut min_e, mut max_e) = (f64::INFINITY, 0.0f64);
    for t in out_t
        .iter()
        .zip(&source)
        .filter(|(_, s)| s.is_none())
        .map(|(t, _)| t)
    {
        for k in 0..3 {
            let l = (out_v[t[k]] - out_v[t[(k + 1) % 3]]).length();
            min_e = min_e.min(l);
            max_e = max_e.max(l);
        }
    }
    stats.min_edge = min_e;
    stats.max_edge = max_e;
    if crate::trace_enabled() {
        eprintln!(
            "kofl trace: remesh: measured at {:.2} s",
            clock.elapsed().as_secs_f64()
        );
    }
    Ok(Remeshed {
        vertices: out_v,
        triangles: out_t,
        source,
        group: out_group,
        lines: {
            let mut lines: Vec<((usize, usize), usize)> = w
                .marked
                .iter()
                .filter(|&(&(a, b), _)| map[a] != usize::MAX && map[b] != usize::MAX)
                .map(|(&(a, b), &label)| (key(map[a], map[b]), label))
                .collect();
            lines.sort_unstable();
            lines
        },
        stats,
    })
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::sizing::shapes;

    /// Each edge used once in each direction: a closed, consistently
    /// oriented manifold.
    pub(crate) fn assert_closed(t: &[[usize; 3]]) {
        let mut half = HashSet::default();
        for f in t {
            for k in 0..3 {
                assert!(
                    half.insert((f[k], f[(k + 1) % 3])),
                    "edge used twice in one direction"
                );
            }
        }
        for &(a, b) in &half {
            assert!(half.contains(&(b, a)), "open edge");
        }
    }

    pub(crate) fn volume(v: &[Vec3], t: &[[usize; 3]]) -> f64 {
        t.iter()
            .map(|f| v[f[0]].dot(v[f[1]].cross(v[f[2]])) / 6.0)
            .sum()
    }

    pub(crate) fn sphere(tolerance: f64) -> Remeshed {
        let (v, t) = shapes::icosphere(Vec3::ZERO, 10.0, 5);
        let keep = vec![false; t.len()];
        let opts = RemeshOptions {
            tolerance,
            min_size: 0.2,
            max_size: 4.0,
            iterations: 8,
            ..Default::default()
        };
        remesh(&v, &t, &keep, opts).unwrap()
    }

    // Keep rule (SW-18, MD-24). Invariant: the segment rule splits a
    // feature edge so that the apex in its ball lies in the ball of
    // neither piece, at the foot of the apex, and in the middle of the
    // edge where the foot is in an outer fifth and the middle frees both
    // halves: no piece is then shorter than a fifth of the edge unless
    // the apex is too near the edge for the middle. The rim edge of a
    // baffle of the heat exchanger (2.49 mm, apex 0.84 mm off it, foot
    // 0.33 mm from its end) is halved. Breaks when such an edge is split
    // at the foot again: the piece of 0.33 mm beside edges of 2.1 mm
    // gives the swept baffle strips of 0.33 mm by 2 mm, the tube beside
    // it stands on those needles, and six of its columns are cut into
    // sectors with 35 faces above 70 degrees. The surface tests of the
    // heat exchanger see the short rim edge, not the choice that made it.
    #[test]
    fn a_line_edge_is_split_in_its_middle_where_the_foot_is_near_an_end() {
        let (pa, pb) = (Vec3::new(0.0, 0.0, 0.0), Vec3::new(2.49, 0.0, 0.0));
        let frees = |pc: Vec3, s: f64| {
            let m = pa + (pb - pa) * s;
            (pa - pc).dot(m - pc) >= 0.0 && (pb - pc).dot(m - pc) >= 0.0
        };
        // the baffle's rim edge
        let apex = Vec3::new(2.49 - 0.33, 0.84, 0.0);
        assert_eq!(ball_split(pa, pb, apex), 0.5);
        // a foot off the ends: the foot, as before
        let s = ball_split(pa, pb, Vec3::new(1.0, 0.5, 0.0));
        assert!((s - 1.0 / 2.49).abs() < 1e-12, "{s}");
        // near an end and near the edge: the middle would not free it
        let low = Vec3::new(0.4, 0.1, 0.0);
        let s = ball_split(pa, pb, low);
        assert!((s - 0.4 / 2.49).abs() < 1e-12 && !frees(low, 0.5), "{s}");
        // never at an end
        assert_eq!(ball_split(pa, pb, Vec3::new(0.01, 0.05, 0.0)), 0.05);
        // every apex in the ball is freed, and a piece under a fifth of
        // the edge only where the middle does not free it
        let centre = (pa + pb) * 0.5;
        for i in 1..40 {
            for j in 1..20 {
                let pc = Vec3::new(2.49 * i as f64 / 40.0, 1.245 * j as f64 / 20.0, 0.0);
                if (pc - centre).length() >= 1.245 {
                    continue;
                }
                let s = ball_split(pa, pb, pc);
                // (a foot at an end is kept a twentieth off it, and the
                // apex is then merged into the new point)
                let off_end = (0.05..=0.95).contains(&(pc.x / 2.49));
                assert!(frees(pc, s) || !off_end, "{pc:?}: {s}");
                let long = (0.2..=0.8).contains(&s);
                assert!(long || !frees(pc, 0.5), "{pc:?}: {s}");
            }
        }
    }

    // Keep rule (SW-18, MD-24). Invariant: in an assembly the segment
    // rule splits a feature edge so that the apex in its ball lies in
    // the ball of neither piece, and as near to the middle of the edge
    // as that allows: in the middle where the middle frees both halves,
    // else at the freeing point nearest to it, which is nearer than the
    // foot of the apex. Two rim edges of the heat exchanger are halved:
    // a baffle's (2.49 mm, apex 0.84 mm off it, foot 0.33 mm from its
    // end) and a tube sheet's (0.96 mm, apex 0.33 mm off it, foot at a
    // third). Breaks when the second is split at its foot again, as the
    // rule of a single part does: the piece of 0.32 mm in the tube sheet
    // gave a strip of 0.23 mm on the bore with 30 to 120 water cells
    // with a face above 70 degrees in its sector, and a cut column in
    // the tube. The test of `ball_split` holds the other rule; the
    // surface tests of the heat exchanger see the short rim edge, not
    // the choice that made it.
    #[test]
    fn a_line_edge_is_split_as_near_to_its_middle_as_frees_the_apex() {
        let (pa, pb) = (Vec3::new(0.0, 0.0, 0.0), Vec3::new(2.49, 0.0, 0.0));
        let frees = |pc: Vec3, s: f64| {
            let m = pa + (pb - pa) * s;
            (pa - pc).dot(m - pc) >= 0.0 && (pb - pc).dot(m - pc) >= 0.0
        };
        // the baffle's rim edge
        let apex = Vec3::new(2.49 - 0.33, 0.84, 0.0);
        assert_eq!(even_split(pa, pb, apex), 0.5);
        // the tube sheet's rim edge: a foot at a third was kept before
        let sheet = Vec3::new(0.96, 0.0, 0.0);
        assert_eq!(even_split(pa, sheet, Vec3::new(0.326, 0.33, 0.0)), 0.5);
        // near an end and near the edge: the middle would not free it,
        // and the split goes from the foot towards the middle as far as
        // the apex allows
        let low = Vec3::new(0.4, 0.1, 0.0);
        let s = even_split(pa, pb, low);
        let foot = 0.4 / 2.49;
        assert!(!frees(low, 0.5) && frees(low, s), "{s}");
        assert!(
            s > foot + 0.005 && s < foot + 0.1 * 0.1 / (0.4 * 2.49),
            "{s}"
        );
        // never nearer to an end than a twentieth
        assert_eq!(even_split(pa, pb, Vec3::new(0.01, 0.001, 0.0)), 0.05);
        // every apex in the ball is freed; the split lies between the
        // foot and the middle, nearer to the middle than the foot, and
        // where the middle frees the apex it is the middle or within a
        // tenth of the way to it (the split stops short of the last
        // point that frees)
        let centre = (pa + pb) * 0.5;
        for i in 1..40 {
            for j in 1..20 {
                let pc = Vec3::new(2.49 * i as f64 / 40.0, 1.245 * j as f64 / 20.0, 0.0);
                if (pc - centre).length() >= 1.245 {
                    continue;
                }
                let s = even_split(pa, pb, pc);
                let foot = pc.x / 2.49;
                // (a foot at an end is kept a twentieth off it, and the
                // apex is then merged into the new point)
                if !(0.05..=0.95).contains(&foot) {
                    continue;
                }
                assert!(frees(pc, s), "{pc:?}: {s}");
                let (left, way) = ((s - 0.5).abs(), (foot - 0.5).abs());
                let between = (foot.min(0.5)..=foot.max(0.5)).contains(&s);
                assert!(between && (left < way || way == 0.0), "{pc:?}: {s}");
                assert!(!frees(pc, 0.5) || left <= 0.1 * way + 1e-12, "{pc:?}: {s}");
            }
        }
    }

    // Keep rule (SW-18): the remeshed sphere is closed and every sampled
    // point of every facet is within the tolerance of the source, both ways,
    // with edges near the chord length sqrt(6 eps r) of the target. A
    // remesher that drops the projection, the deviation pass or the
    // curvature size breaks the bound or the edge range; no other test
    // measures the wall against its source.
    #[test]
    fn sphere_meets_the_chord_tolerance() {
        let eps = 0.02;
        let r = sphere(eps);
        assert_closed(&r.triangles);
        assert!(r.stats.max_deviation <= eps, "{:?}", r.stats);
        assert!(r.stats.max_reverse_deviation <= 1.5 * eps, "{:?}", r.stats);
        let chord = chord_length(0.1, eps);
        let mut lengths: Vec<f64> = r
            .triangles
            .iter()
            .flat_map(|t| (0..3).map(|k| (r.vertices[t[k]] - r.vertices[t[(k + 1) % 3]]).length()))
            .collect();
        lengths.sort_by(f64::total_cmp);
        let median = lengths[lengths.len() / 2];
        assert!(
            (median / chord - 1.0).abs() < 0.3,
            "median {median}, chord {chord}"
        );
        // fewer facets than the 20 480 of the source
        assert!(r.triangles.len() < 10_000, "{}", r.triangles.len());
    }

    // Keep rule (SW-18): on a box with one kept side, the twelve edges
    // survive as feature lines (the volume stays exact and every vertex
    // stays on a side), the eight corners stay, and the kept side keeps its
    // two triangles. Moving a feature vertex off its line, flipping a
    // feature edge or touching a kept facet changes the volume or the kept
    // triangles.
    #[test]
    fn box_keeps_features_and_kept_facets() {
        let (v, t) = shapes::cuboid(Vec3::new(3.0, 2.0, 1.0));
        let mut keep = vec![false; t.len()];
        keep[0] = true;
        keep[1] = true;
        let opts = RemeshOptions {
            tolerance: 0.01,
            min_size: 0.2,
            max_size: 0.4,
            rim_size: Some(0.4),
            ..Default::default()
        };
        let r = remesh(&v, &t, &keep, opts).unwrap();
        assert_closed(&r.triangles);
        assert!((volume(&r.vertices, &r.triangles) - 6.0).abs() < 1e-9);
        let kept: Vec<usize> = r.source.iter().filter_map(|s| *s).collect();
        assert_eq!(kept.len(), 2);
        for corner in &v {
            assert!(r.vertices.iter().any(|p| (*p - *corner).length() < 1e-12));
        }
        for p in &r.vertices {
            let on = [p.x, p.x - 3.0, p.y, p.y - 2.0, p.z, p.z - 1.0]
                .iter()
                .any(|d| d.abs() < 1e-9);
            assert!(on, "{p:?} off the box");
        }
        assert_eq!(r.stats.corners, 8);
        assert!(r.triangles.len() > 100);
    }

    /// Points, triangles and rim edges (pairs of points) of a test bar.
    type Bar = (Vec<Vec3>, Vec<[usize; 3]>, Vec<(usize, usize)>);

    /// A round bar written as an 8-sided prism along z (radius 1, length
    /// 4) with fan caps, and its two rims as vertex pairs.
    fn faceted_bar() -> Bar {
        const SIDES: usize = 8;
        let mut v = Vec::new();
        for z in [0.0, 4.0] {
            for k in 0..SIDES {
                let a = std::f64::consts::TAU * k as f64 / SIDES as f64;
                v.push(Vec3::new(a.cos(), a.sin(), z));
            }
        }
        v.push(Vec3::new(0.0, 0.0, 0.0));
        v.push(Vec3::new(0.0, 0.0, 4.0));
        let mut t = Vec::new();
        let mut rims = Vec::new();
        for k in 0..SIDES {
            let n = (k + 1) % SIDES;
            t.push([k, n, SIDES + n]);
            t.push([k, SIDES + n, SIDES + k]);
            t.push([2 * SIDES, n, k]);
            t.push([2 * SIDES + 1, SIDES + k, SIDES + n]);
            rims.push((k, n));
            rims.push((SIDES + k, SIDES + n));
        }
        (v, t, rims)
    }

    /// Length of the remeshed edges that lie on one of the bar's eight
    /// side lines (both ends on the same line, away from the rims).
    fn length_on_side_lines(r: &Remeshed) -> f64 {
        let line = |p: Vec3| {
            (0..8).find(|&k| {
                let a = std::f64::consts::TAU * k as f64 / 8.0;
                (p.x - a.cos()).abs() < 1e-9 && (p.y - a.sin()).abs() < 1e-9
            })
        };
        let mut edges = HashSet::default();
        for t in &r.triangles {
            for k in 0..3 {
                edges.insert(key(t[k], t[(k + 1) % 3]));
            }
        }
        edges
            .into_iter()
            .filter_map(|(a, b)| {
                let (p, q) = (r.vertices[a], r.vertices[b]);
                (line(p).is_some() && line(p) == line(q) && (p.z - q.z).abs() > 1e-9)
                    .then(|| (p - q).length())
            })
            .sum()
    }

    // Keep rule (FE-03): with the feature lines given, only they are
    // followed. The 45 degree side lines of a faceted bar are covered
    // edge by edge under the angle rule (8 lines of length 4); with only
    // the two rims given the wall is meshed over them (most of that
    // length is gone), the rims stay exact (every rim point of the result
    // is on a source rim edge) and the bar stays closed with its volume
    // within the relaxed chord. A remesh that ignores the list, or one
    // that also drops the rims, breaks one of the three.
    #[test]
    fn given_feature_lines_replace_the_angle_rule() {
        let (v, t, rims) = faceted_bar();
        let keep = vec![false; t.len()];
        let group = vec![0; t.len()];
        let opts = RemeshOptions {
            tolerance: 0.02,
            min_size: 0.3,
            max_size: 1.0,
            ..Default::default()
        };
        let by_angle = remesh_features(&v, &t, &keep, &group, opts, None, &[], None, &[]).unwrap();
        assert_closed(&by_angle.triangles);
        assert!((length_on_side_lines(&by_angle) - 32.0).abs() < 1e-6);
        let given =
            remesh_features(&v, &t, &keep, &group, opts, None, &[], Some(&rims), &[]).unwrap();
        assert_closed(&given.triangles);
        let on_lines = length_on_side_lines(&given);
        assert!(on_lines < 16.0, "{on_lines} of 32 still on the side lines");
        let full = volume(&v, &t);
        let now = volume(&given.vertices, &given.triangles);
        assert!((now / full - 1.0).abs() < 0.1, "volume {now} of {full}");
        for z in [0.0, 4.0] {
            let rim: Vec<Vec3> = given
                .vertices
                .iter()
                .copied()
                .filter(|p| (p.z - z).abs() < 1e-9 && p.x.hypot(p.y) > 0.9)
                .collect();
            assert!(rim.len() >= 8);
            for p in rim {
                // on the octagon: the apothem along the nearest side normal
                let a = p.y.atan2(p.x).rem_euclid(std::f64::consts::TAU);
                let side = (a / (std::f64::consts::TAU / 8.0)).floor() + 0.5;
                let n = side * std::f64::consts::TAU / 8.0;
                let apothem = (std::f64::consts::PI / 8.0).cos();
                assert!(
                    (p.x * n.cos() + p.y * n.sin() - apothem).abs() < 1e-9,
                    "{p:?}"
                );
            }
        }
    }

    // Keep rule (FE-06): a size given at a segment (a line of a narrow
    // ring) is met beside it, also below `min_size`, and grows back with
    // the rate. On the bar's flat side (edges 0.3 to 1.0 without) a
    // segment with size 0.1 draws several times the points to its place
    // and leaves the far end as it was. Breaks when the local sizes are
    // clamped to `min_size` or not passed to the size function.
    #[test]
    fn a_local_size_at_a_segment_is_met_beside_it() {
        let (v, t, rims) = faceted_bar();
        let keep = vec![false; t.len()];
        let group = vec![0; t.len()];
        let opts = RemeshOptions {
            tolerance: 0.02,
            min_size: 0.3,
            max_size: 1.0,
            ..Default::default()
        };
        let x = (std::f64::consts::PI / 8.0).cos();
        let segment = [Vec3::new(x, -0.2, 2.0), Vec3::new(x, 0.2, 2.0)];
        let near = |r: &Remeshed, z: f64| {
            r.vertices
                .iter()
                .filter(|p| (**p - Vec3::new(x, 0.0, z)).length() < 0.5)
                .count()
        };
        let plain =
            remesh_features(&v, &t, &keep, &group, opts, None, &[], Some(&rims), &[]).unwrap();
        let sized = remesh_features(
            &v,
            &t,
            &keep,
            &group,
            opts,
            None,
            &[],
            Some(&rims),
            &[(segment, 0.1)],
        )
        .unwrap();
        assert_closed(&sized.triangles);
        assert!(
            near(&sized, 2.0) >= 3 * near(&plain, 2.0).max(1),
            "{} points beside the segment, {} without the size",
            near(&sized, 2.0),
            near(&plain, 2.0)
        );
        assert!(
            remesh_features(
                &v,
                &t,
                &keep,
                &group,
                opts,
                None,
                &[],
                Some(&rims),
                &[(segment, 0.0)]
            )
            .is_err()
        );
    }
    /// The exact round bar behind [`faceted_bar`]: its side and its caps.
    struct RoundBar;
    /// The two rim circles of [`RoundBar`].
    struct BarRims;

    impl Closest for RoundBar {
        fn closest(&self, p: Vec3) -> Option<(Vec3, f64)> {
            let r = p.x.hypot(p.y);
            let (ux, uy) = if r > 0.0 {
                (p.x / r, p.y / r)
            } else {
                (1.0, 0.0)
            };
            let side = Vec3::new(ux, uy, p.z.clamp(0.0, 4.0));
            let k = r.min(1.0);
            let cap = Vec3::new(ux * k, uy * k, if p.z < 2.0 { 0.0 } else { 4.0 });
            let (ds, dc) = ((side - p).length(), (cap - p).length());
            Some(if ds <= dc { (side, ds) } else { (cap, dc) })
        }
    }

    impl Closest for BarRims {
        fn closest(&self, p: Vec3) -> Option<(Vec3, f64)> {
            let r = p.x.hypot(p.y);
            let (ux, uy) = if r > 0.0 {
                (p.x / r, p.y / r)
            } else {
                (1.0, 0.0)
            };
            let q = Vec3::new(ux, uy, if p.z < 2.0 { 0.0 } else { 4.0 });
            Some((q, (q - p).length()))
        }
    }

    /// Invariant (MD-24): the edges of a group with a [`Stretch`] meet
    /// their target in its measure. The side of a round bar (radius 1,
    /// length 4) with lengths along the axis counted twice gets edges
    /// that are shorter along the axis than round it (by a fifth here;
    /// the pass that splits facets too far from the round side works on
    /// plain lengths and takes part of the stretch back), where the free
    /// mesh has them alike; the caps (another group) are meshed as
    /// before. Breaks when a split or a collapse measures the plain
    /// length again, or when the stretch of one group is used for all.
    /// The sweep test asks for a few per cent only, which a remesher
    /// that ignores the stretch could miss by little.
    #[test]
    fn the_edges_of_a_stretched_group_are_shorter_along_its_axis() {
        let (v, t, rims) = faceted_bar();
        let keep = vec![false; t.len()];
        // the side facets are the first two of every four
        let group: Vec<usize> = (0..t.len()).map(|f| usize::from(f % 4 >= 2)).collect();
        let opts = RemeshOptions {
            tolerance: 0.01,
            min_size: 0.1,
            max_size: 0.4,
            ..Default::default()
        };
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let table: std::collections::HashMap<usize, Stretch> = [(
            0,
            Stretch {
                axis,
                along: 2.0,
                across: 1.0,
            },
        )]
        .into();
        let run = |stretch| {
            let source = ExactSource {
                surface: &RoundBar,
                lines: &BarRims,
                relaxed: &[],
                stretch,
                tolerance: None,
            };
            remesh_exact(
                &v,
                &t,
                &keep,
                &group,
                opts,
                None,
                &[],
                Some(&rims),
                &[],
                Some(source),
            )
            .unwrap()
        };
        // mean length along the axis over mean length round it, and the
        // number of triangles, of one group
        let shape = |r: &Remeshed, g: usize| {
            let (mut along, mut round, mut n) = (0.0, 0.0, 0);
            for (tri, _) in r.triangles.iter().zip(&r.group).filter(|x| *x.1 == g) {
                n += 1;
                for k in 0..3 {
                    let d = r.vertices[tri[(k + 1) % 3]] - r.vertices[tri[k]];
                    along += d.z.abs();
                    round += d.x.hypot(d.y);
                }
            }
            (along / round, n)
        };
        let (free, stretched) = (run(None), run(Some(&table)));
        assert_closed(&stretched.triangles);
        let (was, _) = shape(&free, 0);
        let (now, _) = shape(&stretched, 0);
        assert!((0.8..1.25).contains(&was), "free side: {was}");
        assert!(now < 0.9 * was, "side: {was} free, {now} stretched");
        let ((_, n_was), (_, n_now)) = (shape(&free, 1), shape(&stretched, 1));
        assert!(
            (n_now as f64 / n_was as f64 - 1.0).abs() < 0.25,
            "caps: {n_was} triangles free, {n_now} stretched"
        );
    }

    /// The rims of [`RoundBar`] and the two lines along its side at y = 0,
    /// where the two halves of its side meet.
    struct HalvedBarLines;

    impl Closest for HalvedBarLines {
        fn closest(&self, p: Vec3) -> Option<(Vec3, f64)> {
            let (rim, d) = BarRims.closest(p)?;
            let x = if p.x < 0.0 { -1.0 } else { 1.0 };
            let line = Vec3::new(x, 0.0, p.z.clamp(0.0, 4.0));
            let dl = (line - p).length();
            Some(if d <= dl { (rim, d) } else { (line, dl) })
        }
    }

    /// Invariant (MD-14): a group with a chord tolerance of its own
    /// ([`ExactSource::tolerance`]) is meshed to it, and the other groups
    /// keep theirs. Of the two halves of a round bar's side (radius 1)
    /// the one with an eighth of the tolerance gets several times the
    /// triangles and lies within its tolerance of the round side; the
    /// other half has far fewer triangles (more than free only beside
    /// the finer half, from where the sizes grow) and is as far off the
    /// side as the tolerance of all allows. Breaks when the table is not
    /// read (both halves alike), when it is read for all groups (both
    /// fine), or when the pass that splits facets too far off measures
    /// against the tolerance of all. The assembly tests see a zone
    /// volume move by a tenth of a per cent, which does not tell where
    /// the triangles went.
    #[test]
    fn a_group_with_a_tolerance_of_its_own_is_meshed_finer_alone() {
        let (v, t, rims) = faceted_bar();
        let keep = vec![false; t.len()];
        // the side facets are the first two of every four; the strips
        // with y > 0 are group 0, those with y < 0 group 2, the caps 1
        let group: Vec<usize> = (0..t.len())
            .map(|f| match (f % 4 >= 2, f / 4 < 4) {
                (true, _) => 1,
                (false, true) => 0,
                (false, false) => 2,
            })
            .collect();
        let opts = RemeshOptions {
            tolerance: 0.02,
            min_size: 0.05,
            max_size: 0.6,
            ..Default::default()
        };
        let own = 0.0025;
        let table: std::collections::HashMap<usize, f64> = [(2, own)].into();
        let run = |tolerance| {
            let source = ExactSource {
                surface: &RoundBar,
                lines: &HalvedBarLines,
                relaxed: &[],
                stretch: None,
                tolerance,
            };
            remesh_exact(
                &v,
                &t,
                &keep,
                &group,
                opts,
                None,
                &[],
                Some(&rims),
                &[],
                Some(source),
            )
            .unwrap()
        };
        // the number of triangles of one group, and how far the middle
        // of the worst is off the round side
        let shape = |r: &Remeshed, g: usize| {
            let (mut n, mut off) = (0, 0.0f64);
            for (tri, _) in r.triangles.iter().zip(&r.group).filter(|x| *x.1 == g) {
                n += 1;
                let c = tri.iter().fold(Vec3::default(), |s, &i| s + r.vertices[i]) * (1.0 / 3.0);
                off = off.max(1.0 - c.x.hypot(c.y));
            }
            (n, off)
        };
        let (free, fine) = (run(None), run(Some(&table)));
        assert_closed(&fine.triangles);
        let ((n_free, off_free), (n_fine, off_fine)) = (shape(&free, 2), shape(&fine, 2));
        assert!(off_free > 2.0 * own, "free: {off_free} off the side");
        assert!(off_fine <= own, "fine: {off_fine} off the side");
        assert!(
            n_fine > 3 * n_free,
            "the half that asks: {n_free} free, {n_fine}"
        );
        let (n_other, off_other) = shape(&fine, 0);
        assert!(off_other > 2.0 * own, "the other half: {off_other} off");
        assert!(
            2 * n_other < n_fine,
            "the other half: {n_other} triangles beside {n_fine}"
        );
        let (n_other_free, _) = shape(&free, 0);
        assert!(
            5 * n_other < 6 * n_other_free,
            "the other half: {n_other_free} triangles free, {n_other}"
        );
    }

    /// Invariant: in a complex no collapse puts a facet onto a facet of
    /// another sheet. Here a low cap of three facets lies over one flat
    /// facet with the same three corners (a thin pocket between two
    /// bodies); every edge is far below its target, and merging the cap's
    /// top into a corner would leave the cap as a second facet on the same
    /// three points. Broken by dropping the test for a facet that is
    /// taken: the link test passes (the two neighbours shared by the top
    /// and a corner are the apexes of their edge), so nothing else stops
    /// it, and the assembly tests have no pocket this small.
    #[test]
    fn a_cap_is_not_folded_onto_the_sheet_below_it() {
        let v = [
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.5, 0.87, 0.0),
            Vec3::new(0.5, 0.29, 0.05),
        ];
        let t = [[3, 0, 1], [3, 1, 2], [3, 2, 0], [0, 2, 1]];
        let opts = RemeshOptions {
            tolerance: 0.5,
            min_size: 2.0,
            max_size: 4.0,
            complex: true,
            ..Default::default()
        };
        let r = remesh_exact(
            &v,
            &t,
            &[false; 4],
            &[0, 0, 0, 1],
            opts,
            None,
            &[],
            None,
            &[],
            None,
        )
        .unwrap();
        // folded, two facets are left on the same three points
        assert!(r.triangles.len() >= 4, "{}", r.triangles.len());
        let mut seen: Vec<[usize; 3]> = r.triangles.iter().map(|&t| sorted(t)).collect();
        seen.sort_unstable();
        seen.dedup();
        assert_eq!(seen.len(), r.triangles.len());
        assert!(r.group.contains(&0) && r.group.contains(&1));
    }
}
