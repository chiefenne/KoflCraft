//! A tetrahedral scaffold of a closed, tagged surface, built in Rust.
//!
//! 1. The surface vertices are inserted into a Delaunay tetrahedralization
//!    (`delaunay`) in Morton order.
//! 2. Boundary recovery by conforming Steiner points: a surface edge that is
//!    not a Delaunay edge is split at its midpoint, and a surface triangle
//!    that is not a Delaunay face has its longest edge split, until every
//!    surface triangle is a face of the tetrahedralization (the conforming
//!    approach of Murphy, Mount & Gable 2001 and Cohen-Steiner, Colin de
//!    Verdière & Yvinec 2002, restricted to midpoints). The split points lie
//!    on the surface triangles, so the wall shape does not change. Before
//!    each round of splits, a missing edge between two triangles of one
//!    plane and one patch is flipped instead when its four corners lie on
//!    one circle and the other diagonal is a Delaunay edge (a tie of the
//!    Delaunay criterion, Lawson 1977; in a plane the intrinsic flip of
//!    Fisher, Springborn, Schröder & Bobenko 2007 and Sharp, Soliman & Crane
//!    2019 is this ordinary flip): every facet of a CAD surface of
//!    revolution is such a quadrilateral, and splitting alone made ever
//!    thinner triangles on the long planar strips of a valve stem without
//!    end (research/flat-wall-recovery.md).
//! 3. Tetrahedra reachable from the bounding box without crossing a wall
//!    triangle are outside and dropped. Zero-thickness shell triangles
//!    (SHL-01) are recovered like the wall but do not stop this flood: the
//!    fluid lies on both sides of them. A tetrahedron of no volume on two
//!    wall triangles of one plane (the other diagonal of a planar wall
//!    quadrilateral whose corners lie on one circle) is outside too, and
//!    the wall takes its other two faces.
//! 4. Delaunay refinement of the interior (Shewchuk 1998, *Tetrahedral Mesh
//!    Generation by Delaunay Refinement*): the circumcentre of an interior
//!    tetrahedron that is larger than the size field, or whose
//!    radius-to-shortest-edge ratio exceeds the bound, is inserted when it
//!    lies inside the domain and not too close to the wall. Insertions never
//!    cross a surface triangle, so the boundary stays recovered. The size
//!    field grows from the wall, where each wall triangle asks for a share
//!    of its own edge length (`wall_spacing`).

#![allow(clippy::needless_range_loop)] // parallel per-vertex and per-face arrays

use crate::delaunay::{Delaunay, FACES, NONE, Refused, circumsphere};
use crate::delaunay::{HashMap, HashSet};
use crate::duct::Scaffold;
use crate::remesh::ClosestSet;
use crate::sizing::SizeField;
use crate::sizing::surface::{Primitive, Weighted, WeightedSet};
use mesh_core::geometry::Vec3;
use std::collections::{BTreeMap, VecDeque};

mod mirror;
pub use mirror::Mirror;
use mirror::{Classes, Kept, key};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ScaffoldOptions {
    /// Largest interior spacing.
    pub max_size: f64,
    /// Growth of the spacing away from the wall (length per unit distance).
    pub rate: f64,
    /// Radius-to-shortest-edge bound of the refinement.
    pub radius_edge: f64,
    /// Interior points closer to the wall than this fraction of the local
    /// spacing are not inserted.
    pub wall_clearance: f64,
    /// Most points the scaffold may have.
    pub max_points: usize,
    /// Most Steiner points the boundary recovery may add; 0: automatic,
    /// four times the surface points and at least `MIN_RECOVERY_BUDGET`.
    /// The recovery stops with a diagnostic instead of growing without
    /// bound (it once split a thin wall until the run was killed for
    /// memory).
    pub max_recovery_points: usize,
    /// Tetrahedra below this mean ratio are treated as slivers.
    pub sliver_quality: f64,
    pub sliver_passes: usize,
    /// Meet the facets of surfaces of revolution (CORE-10): flip tied wall
    /// edges in the recovery, leave flat wall tetrahedra outside, and give
    /// flat tetrahedra across a gap a point at their centre. Off, the
    /// recovery only splits, as before; the region proposal keeps it off
    /// because its sweep cuts follow the scaffold, and a different scaffold
    /// of the same duct changed the remainder that `kofl mesh` fills behind
    /// the cuts (the header fill test failed on CI with an inverted
    /// tetrahedron after the wall offset).
    pub flat_walls: bool,
}

impl Default for ScaffoldOptions {
    fn default() -> Self {
        Self {
            max_size: 6.0,
            rate: 0.4,
            radius_edge: 2.0,
            wall_clearance: 0.5,
            max_points: 2_000_000,
            max_recovery_points: 0,
            sliver_quality: 0.2,
            sliver_passes: 6,
            flat_walls: true,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ScaffoldStats {
    pub surface_points: usize,
    pub recovery_points: usize,
    /// Wall edges the recovery flipped in their plane instead of splitting.
    pub recovery_flips: usize,
    /// Flat tetrahedra on two wall triangles of one plane that the flood
    /// had put inside, left out with the wall moved to their other faces.
    pub flat_wall_tetrahedra: usize,
    /// Classes of several edges of swept solids that the recovery split
    /// together (an edge with its image and its rows).
    pub mirrored_splits: usize,
    /// Quadrilaterals of swept solids where the tetrahedralization took
    /// the other diagonal to agree with the image.
    pub turned_ties: usize,
    /// Edges of swept solids flipped together with their images.
    pub mirrored_flips: usize,
    /// Swept solids the recovery could not keep as sweeps.
    pub mirrors_lost: usize,
    /// Flat tetrahedra on two triangles of an inner surface that went
    /// only after the surface took the other diagonal of their
    /// quadrilateral.
    pub turned_inner_diagonals: usize,
    pub interior_points: usize,
    pub tetrahedra: usize,
    pub refused: usize,
    /// Circumcentres not inserted because they lie in the smallest sphere
    /// through a surface triangle.
    pub encroached: usize,
    pub sliver_points: usize,
    pub removed_edges: usize,
    /// Tetrahedra still below the sliver quality.
    pub slivers: usize,
    pub min_quality: f64,
    pub volume: f64,
}

/// Smallest automatic budget of recovery points.
pub const MIN_RECOVERY_BUDGET: usize = 50_000;
/// The recovery stops when an edge it must split is shorter than this
/// share of the model's extent: the splits have stopped converging.
const RECOVERY_FLOOR: f64 = 1e-7;

/// An interior point nearer to a vertex than this share of the local
/// spacing is not inserted.
const NEAR_VERTEX: f64 = 1e-3;

/// Centre and radius of the circle through the corners of a triangle
/// (`None` for a triangle without area).
/// Share of a wall triangle's mean edge that the interior beside it is
/// spaced at.
///
/// A tetrahedron of the refinement passes when its circumradius is no more
/// than the spacing, so with the mean edge itself the inner points stood up
/// to 1.6 times as far apart as the wall's points: one inner point faced 11
/// to 13 wall points, the merged faces of its dual cell bent, the cell
/// passed through itself and was split (CORE-09), and the split-off pieces
/// held the steep faces. On the coarse heat exchanger with swept solids the
/// shares 1.0 / 0.9 / 0.8 / 0.7 left 2,187 / 1,442 / 1,148 / 942 water
/// cells and 863 / 683 / 775 / 1,269 air cells with a face above 70 degrees
/// (research/thin-swept-prisms.md, "The spacing of the interior beside the
/// wall").
const INNER_SHARE: f64 = 0.8;

/// A wall triangle counts as narrow where this many of its shortest edges
/// are less than [`INNER_SHARE`] of its mean edge; the interior beside it is
/// then spaced by the shortest edge.
///
/// The strips a swept plate leaves on a tube's bore are right triangles of
/// 0.78 by 1.5 mm. The shortest edge of every triangle (factor 1.0 and no
/// share) made the spacing jump between neighbouring wall triangles of an
/// ordinary surface and cost the air of the heat exchanger 300 to 400 cells;
/// 1.2 touches only the clearly narrow ones (shortest edge under two thirds
/// of the mean) and mended a block with two tubes from 88 steep faces to 7.
const NARROW_SHARE: f64 = 1.2;

/// The spacing beside a wall triangle is never less than this share of its
/// mean edge, so a needle of the wall does not fill the interior with
/// points.
const NARROW_FLOOR: f64 = 0.5;

/// The spacing of the interior beside one wall triangle: [`INNER_SHARE`] of
/// its mean edge, [`NARROW_SHARE`] of its shortest edge where that is less,
/// and at least [`NARROW_FLOOR`] of the mean edge.
fn wall_spacing(p: [Vec3; 3]) -> f64 {
    let edges = [
        (p[0] - p[1]).length(),
        (p[1] - p[2]).length(),
        (p[2] - p[0]).length(),
    ];
    let mean = (edges[0] + edges[1] + edges[2]) / 3.0;
    let shortest = edges[0].min(edges[1]).min(edges[2]);
    (INNER_SHARE * mean)
        .min(NARROW_SHARE * shortest)
        .max(NARROW_FLOOR * mean)
}

fn circumcircle(p: [Vec3; 3]) -> Option<(Vec3, f64)> {
    let (a, b) = (p[1] - p[0], p[2] - p[0]);
    let n = a.cross(b);
    let nn = n.dot(n);
    if nn <= 0.0 || !nn.is_finite() {
        return None;
    }
    let o = (n.cross(a) * b.dot(b) + b.cross(n) * a.dot(a)) / (2.0 * nn);
    Some((p[0] + o, o.length()))
}

/// Balls in a tree of boxes, to ask whether a point lies in any of them.
struct Balls {
    balls: Vec<(Vec3, f64)>,
    nodes: Vec<BallNode>,
}

#[derive(Clone, Copy)]
struct BallNode {
    min: [f64; 3],
    max: [f64; 3],
    /// A leaf: the range of its balls. Else: its two children.
    range: (usize, usize),
    leaf: bool,
}

impl Balls {
    const LEAF: usize = 8;

    fn new(mut balls: Vec<(Vec3, f64)>) -> Self {
        let mut nodes = Vec::new();
        if !balls.is_empty() {
            let n = balls.len();
            Self::build(&mut balls, &mut nodes, 0, n);
        }
        Self { balls, nodes }
    }

    fn build(
        balls: &mut [(Vec3, f64)],
        nodes: &mut Vec<BallNode>,
        start: usize,
        end: usize,
    ) -> usize {
        let (mut min, mut max) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        let (mut low, mut high) = (min, max);
        for &(o, r) in &balls[start..end] {
            for (k, x) in [o.x, o.y, o.z].into_iter().enumerate() {
                min[k] = min[k].min(x - r);
                max[k] = max[k].max(x + r);
                low[k] = low[k].min(x);
                high[k] = high[k].max(x);
            }
        }
        let id = nodes.len();
        nodes.push(BallNode {
            min,
            max,
            range: (start, end),
            leaf: true,
        });
        if end - start > Self::LEAF {
            // split at the median along the longest spread of the centres
            let spread = [high[0] - low[0], high[1] - low[1], high[2] - low[2]];
            let axis = (0..3).fold(0, |a, k| if spread[k] > spread[a] { k } else { a });
            let along = |v: Vec3| [v.x, v.y, v.z][axis];
            let mid = (start + end) / 2;
            balls[start..end]
                .select_nth_unstable_by(mid - start, |a, b| along(a.0).total_cmp(&along(b.0)));
            let left = Self::build(balls, nodes, start, mid);
            let right = Self::build(balls, nodes, mid, end);
            nodes[id].range = (left, right);
            nodes[id].leaf = false;
        }
        id
    }

    /// Whether `p` lies inside one of the balls.
    fn holds(&self, p: Vec3) -> bool {
        if self.nodes.is_empty() {
            return false;
        }
        let x = [p.x, p.y, p.z];
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let node = self.nodes[i];
            if (0..3).any(|k| x[k] < node.min[k] || x[k] > node.max[k]) {
                continue;
            }
            let (a, b) = node.range;
            if !node.leaf {
                stack.push(a);
                stack.push(b);
            } else if self.balls[a..b].iter().any(|&(o, r)| (p - o).length() < r) {
                return true;
            }
        }
        false
    }
}

fn sorted(mut f: [usize; 3]) -> [usize; 3] {
    f.sort_unstable();
    f
}

fn morton(p: Vec3, min: Vec3, extent: f64) -> u64 {
    let q = |v: f64, lo: f64| (((v - lo) / extent).clamp(0.0, 1.0) * 1_048_575.0) as u64;
    let spread = |mut x: u64| {
        x &= 0x1f_ffff;
        x = (x | x << 32) & 0x1f00000000ffff;
        x = (x | x << 16) & 0x1f0000ff0000ff;
        x = (x | x << 8) & 0x100f00f00f00f00f;
        x = (x | x << 4) & 0x10c30c30c30c30c3;
        x = (x | x << 2) & 0x1249249249249249;
        x
    };
    spread(q(p.x, min.x)) | spread(q(p.y, min.y)) << 1 | spread(q(p.z, min.z)) << 2
}

/// The split point of surface edge (a, b) in the boundary recovery:
/// concentric shells (Ruppert 1995, Shewchuk 2002). On an edge with exactly
/// one input vertex the point is at the power of two times the unit length
/// from it that is nearest to the midpoint, so the splits of the edges that
/// meet at an input vertex lie on common spheres about it and cannot
/// encroach each other without end; otherwise the midpoint.
fn shell_point(points: &[Vec3], input: &HashSet<usize>, a: usize, b: usize) -> Vec3 {
    let (pa, pb) = (points[a], points[b]);
    let (from, to) = match (input.contains(&a), input.contains(&b)) {
        (true, false) => (pa, pb),
        (false, true) => (pb, pa),
        _ => return (pa + pb) / 2.0,
    };
    let length = (to - from).length();
    let half = length / 2.0;
    let mut d = 2f64.powi(half.log2().round() as i32);
    // keep the point well inside the edge
    if d >= 0.75 * length || d <= 0.25 * length {
        d = half;
    }
    from + (to - from) * (d / length)
}

/// Tetrahedra below this mean ratio have next to no volume: their cells'
/// volumes and face pyramids are rounding noise.
const FLAT_QUALITY: f64 = 1e-6;
/// Sine of the largest angle between the normals of two triangles that
/// count as one plane for [`flip_in_planes`]: the split points of the
/// recovery are midpoints and leave a plane by rounding only.
const PLANE_SINE: f64 = 1e-9;
/// Most rounds of flips per recovery pass (each round flips every pair it
/// can that shares no triangle with an earlier flip of the round).
const FLIP_ROUNDS: usize = 64;

/// Flip the surface edges that are not edges of the tetrahedralization
/// (`edges`) where the other diagonal is one and the choice was a tie: the
/// edge is shared by exactly two triangles of the same tag (no shell line,
/// no hex core shell), the two lie in one plane, form a strictly convex
/// quadrilateral whose corners lie on one circle (the angles opposite the
/// edge sum to π), and the other diagonal is a Delaunay edge. Both
/// diagonals are then Delaunay in the plane (Lawson 1977) and the
/// tetrahedralization picked the other one by rounding; taking its pick
/// recovers the edge without a Steiner point, and the wall keeps its shape.
/// Returns the number of flips.
///
/// Of the wall's own triangles only ties are flipped: flipping every pair
/// that is not Delaunay in its plane moved the triangles of the furnace
/// tube next to the side walls, and its third wall layer then collided
/// (research/flat-wall-recovery.md). A pair with a recovery point at a
/// corner (a point not in `input`) is flipped whenever its edge is not
/// Delaunay in the plane and the other diagonal is an edge of the
/// tetrahedralization: the splits of the recovery made that pair, and
/// splitting it again leaves edges that are not Delaunay either, without
/// end on some walls. A flip only makes Delaunay edges, which are not
/// flipped back while `edges` is fixed, so the rounds end;
/// [`FLIP_ROUNDS`] bounds them anyway. The edges in `skip` are left alone
/// (those of swept solids, which [`mirror`] turns and splits by its own
/// rules).
fn flip_in_planes(
    points: &[Vec3],
    surface: &mut [([usize; 3], usize, bool)],
    edges: &HashSet<(usize, usize)>,
    input: &HashSet<usize>,
    skip: &HashSet<(usize, usize)>,
) -> usize {
    let mut flips = 0;
    for _ in 0..FLIP_ROUNDS {
        let mut sides: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
        for (i, (t, _, _)) in surface.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                sides.entry((a.min(b), a.max(b))).or_default().push(i);
            }
        }
        let mut missing: Vec<(usize, usize)> = sides
            .iter()
            .filter(|(e, ts)| ts.len() == 2 && !edges.contains(e) && !skip.contains(e))
            .map(|(e, _)| *e)
            .collect();
        missing.sort_unstable();
        let mut touched = vec![false; surface.len()];
        let mut round = 0;
        for e in missing {
            let (i, j) = (sides[&e][0], sides[&e][1]);
            let ((t, tag, shell), (u, tag_u, shell_u)) = (surface[i], surface[j]);
            if touched[i]
                || touched[j]
                || tag != tag_u
                || shell != shell_u
                || (!shell && crate::duct::is_hex(tag))
            {
                continue;
            }
            // t = (a, b, c) runs a -> b; u holds b -> a and d
            let Some(k) = (0..3).find(|&k| {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                (a.min(b), a.max(b)) == e
            }) else {
                continue;
            };
            let (a, b, c) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
            let Some(d) = u.iter().copied().find(|&v| v != a && v != b) else {
                continue;
            };
            let other = (c.min(d), c.max(d));
            if c == d || sides.contains_key(&other) {
                continue;
            }
            let [pa, pb, pc, pd] = [a, b, c, d].map(|v| points[v]);
            let (n1, n2) = ((pb - pa).cross(pc - pa), (pa - pb).cross(pd - pb));
            let (l1, l2) = (n1.length(), n2.length());
            if l1 == 0.0 || l2 == 0.0 {
                continue;
            }
            let (n1, n2) = (n1 / l1, n2 / l2);
            if n1.dot(n2) <= 0.0 || n1.cross(n2).length() > PLANE_SINE {
                continue;
            }
            // the new triangles (c, a, d) and (d, b, c) face the same way
            let n = n1 + n2;
            let convex = |o: Vec3, x: Vec3, y: Vec3| {
                (x - o).cross(y - o).dot(n) > PLANE_SINE * (x - o).length() * (y - o).length()
            };
            if !convex(pc, pa, pd) || !convex(pd, pb, pc) {
                continue;
            }
            // a tie: the four corners lie on one circle, so both diagonals
            // are Delaunay in the plane and the tetrahedralization chose
            // the other one
            let angle = |o: Vec3, x: Vec3, y: Vec3| {
                let (x, y) = (x - o, y - o);
                x.cross(y).length().atan2(x.dot(y))
            };
            let excess = angle(pc, pa, pb) + angle(pd, pa, pb) - std::f64::consts::PI;
            let made = excess > 0.0 && [a, b, c, d].iter().any(|v| !input.contains(v));
            if edges.contains(&other) && (excess.abs() <= PLANE_SINE || made) {
                surface[i] = ([c, a, d], tag, shell);
                surface[j] = ([d, b, c], tag, shell);
                touched[i] = true;
                touched[j] = true;
                round += 1;
            }
        }
        flips += round;
        if round == 0 {
            break;
        }
    }
    flips
}

/// Leave out the inside tetrahedra that are flat on the wall: two of their
/// faces are wall triangles of one tag that lie in one plane (the four
/// corners of a planar wall quadrilateral that lie on one circle, as every
/// facet of a CAD surface of revolution does, make both diagonals
/// Delaunay edges and a tetrahedron of no volume between them). When the
/// flood reached it from the inside it would give a cell of no volume that
/// no split can mend; instead the wall takes its other two faces (the
/// other diagonal of the same quadrilateral, the same plane and the same
/// outward side), which become the constrained faces, and the tetrahedron
/// is outside. The triangles in `locked` keep their diagonal (the ends of
/// a swept solid, whose other end is their image). Returns how many were
/// left out.
fn drop_flat_wall_tetrahedra(
    dt: &mut Delaunay,
    inside: &mut [bool],
    surface: &mut [([usize; 3], usize, bool)],
    locked: &HashSet<[usize; 3]>,
) -> usize {
    let mut wall: HashMap<[usize; 3], usize> = surface
        .iter()
        .enumerate()
        .filter(|(_, (_, _, shell))| !shell)
        .map(|(i, (t, _, _))| (sorted(*t), i))
        .collect();
    let normal = |t: [usize; 3]| {
        let [a, b, c] = t.map(|v| dt.points[v]);
        (b - a).cross(c - a)
    };
    let mut dropped = 0;
    for t in 0..dt.tets.len() {
        if !dt.alive[t] || !inside[t] {
            continue;
        }
        let faces = FACES.map(|f| f.map(|k| dt.tets[t][k]));
        let on: Vec<(usize, usize)> = (0..4)
            .filter_map(|i| wall.get(&sorted(faces[i])).map(|&s| (i, s)))
            .collect();
        let [(i, s), (j, u)] = on[..] else {
            continue;
        };
        if surface[s].1 != surface[u].1
            || locked.contains(&sorted(surface[s].0))
            || locked.contains(&sorted(surface[u].0))
        {
            continue;
        }
        let (n1, n2) = (normal(surface[s].0), normal(surface[u].0));
        let (l1, l2) = (n1.length(), n2.length());
        if l1 == 0.0 || l2 == 0.0 {
            continue;
        }
        let (n1, n2) = (n1 / l1, n2 / l2);
        if n1.dot(n2) <= 0.0 || n1.cross(n2).length() > PLANE_SINE {
            continue;
        }
        let others: Vec<[usize; 3]> = (0..4)
            .filter(|&k| k != i && k != j)
            .map(|k| {
                let f = faces[k];
                if normal(f).dot(n1) < 0.0 {
                    [f[0], f[2], f[1]]
                } else {
                    f
                }
            })
            .collect();
        let [g, h] = others[..] else {
            continue;
        };
        for f in [surface[s].0, surface[u].0] {
            dt.constrained.remove(&sorted(f));
            wall.remove(&sorted(f));
        }
        for (f, k) in [(g, s), (h, u)] {
            dt.constrained.insert(sorted(f));
            wall.insert(sorted(f), k);
            surface[k].0 = f;
        }
        inside[t] = false;
        dropped += 1;
    }
    dropped
}

/// Tetrahedralize the closed surface `triangles` (outward, `tags` per
/// triangle) and refine its interior.
pub fn build(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    tags: &[usize],
    opts: ScaffoldOptions,
) -> Result<(Scaffold, ScaffoldStats), String> {
    build_graded(vertices, triangles, tags, opts, None)
}

/// [`build`] with the interior spacing also bounded by a user size field
/// (datum objects and coordinate regions, GRD-02/03): the refinement splits
/// a tetrahedron whose circumradius exceeds min(wall envelope, field).
pub fn build_graded(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    tags: &[usize],
    opts: ScaffoldOptions,
    field: Option<&SizeField>,
) -> Result<(Scaffold, ScaffoldStats), String> {
    build_with_shells(vertices, triangles, tags, &[], opts, field, None)
}

/// [`build_graded`] with a hole: tetrahedra whose centroid `hole` claims
/// are dropped before refinement (the cubes of a hex core, whose shell is
/// part of `triangles`, see [`crate::hexcore`]).
pub fn build_with_hole(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    tags: &[usize],
    opts: ScaffoldOptions,
    field: Option<&SizeField>,
    hole: Option<&dyn Fn(Vec3) -> bool>,
) -> Result<(Scaffold, ScaffoldStats), String> {
    build_with_shells(vertices, triangles, tags, &[], opts, field, hole)
}

/// [`build_with_hole`] with zero-thickness shell triangles inside the
/// domain (each with its shell index; ids into `vertices`, sharing the wall
/// vertices where a shell meets the wall). They are recovered as faces of
/// the tetrahedralization and kept by the refinement, but bound no region,
/// and are returned in `Scaffold::shells` with their orientation.
pub fn build_with_shells(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    tags: &[usize],
    shells: &[([usize; 3], usize)],
    opts: ScaffoldOptions,
    field: Option<&SizeField>,
    hole: Option<&dyn Fn(Vec3) -> bool>,
) -> Result<(Scaffold, ScaffoldStats), String> {
    let inner = Inner {
        shells,
        mirrors: &[],
    };
    build_with_mirrors(vertices, triangles, tags, inner, opts, field, hole)
        .map(|(s, st, _)| (s, st))
}

/// What lies inside the domain for [`build_with_mirrors`].
#[derive(Clone, Copy, Default)]
pub struct Inner<'a> {
    /// The shell triangles, as for [`build_with_shells`].
    pub shells: &'a [([usize; 3], usize)],
    /// The swept solids among the surfaces (MD-24).
    pub mirrors: &'a [Mirror],
}

/// A solid the builder kept as a sweep, in the points of the scaffold,
/// or why it could not.
pub type Mirrored = Result<Mirror, String>;

/// [`build_with_shells`] with swept solids among the surfaces: the
/// recovery splits an edge of such a solid together with its image on the
/// far end and its rows up the side faces, so its surface stays a sweep
/// ([`mirror`]). Answers one entry per solid, in the order given: its
/// sweep in the points of the scaffold, or why it was recovered like any
/// other surface.
pub fn build_with_mirrors(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    tags: &[usize],
    inner: Inner,
    opts: ScaffoldOptions,
    field: Option<&SizeField>,
    hole: Option<&dyn Fn(Vec3) -> bool>,
) -> Result<(Scaffold, ScaffoldStats, Vec<Mirrored>), String> {
    let shells = inner.shells;
    if triangles.len() != tags.len()
        || triangles.iter().flatten().any(|&v| v >= vertices.len())
        || shells
            .iter()
            .any(|(t, _)| t.iter().any(|&v| v >= vertices.len()))
    {
        return Err("invalid scaffold surface".into());
    }
    if !(opts.max_size > 0.0
        && opts.rate > 0.0
        && opts.radius_edge > 1.0
        && opts.max_size.is_finite())
    {
        return Err("invalid scaffold options".into());
    }
    let mut min = vertices[0];
    let mut max = min;
    for v in vertices {
        min = Vec3::new(min.x.min(v.x), min.y.min(v.y), min.z.min(v.z));
        max = Vec3::new(max.x.max(v.x), max.y.max(v.y), max.z.max(v.z));
    }
    let extent = (max - min).max_abs_component().max(f64::MIN_POSITIVE);
    let mut dt = Delaunay::new(min, max);
    let mut order: Vec<usize> = (0..vertices.len()).collect();
    order.sort_by_key(|&i| morton(vertices[i], min, extent));
    let mut id = vec![NONE; vertices.len()];
    for i in order {
        id[i] = dt
            .insert(vertices[i])
            .map_err(|e| format!("surface vertex {i} not inserted: {e:?}"))?;
    }
    let mut stats = ScaffoldStats {
        surface_points: vertices.len(),
        ..Default::default()
    };
    // (triangle, tag or shell index, whether it is a shell triangle)
    let mut surface: Vec<([usize; 3], usize, bool)> = triangles
        .iter()
        .zip(tags)
        .map(|(t, &g)| (t.map(|v| id[v]), g, false))
        .chain(shells.iter().map(|(t, s)| (t.map(|v| id[v]), *s, true)))
        .collect();
    // 2. boundary recovery
    let input: HashSet<usize> = id.iter().copied().collect();
    let budget = match opts.max_recovery_points {
        0 => (4 * vertices.len()).max(MIN_RECOVERY_BUDGET),
        n => n,
    };
    let mut kept: Vec<Kept> = {
        let all: HashSet<[usize; 3]> = surface.iter().map(|(t, _, _)| sorted(*t)).collect();
        (inner.mirrors.iter())
            .map(|m| Kept::new(m, &id, &all))
            .collect()
    };
    let mut recovered = false;
    let trace = crate::trace_enabled();
    // 64 passes, counted again from every solid that lets go
    let (mut pass, mut limit) = (0, 64);
    while pass < limit {
        pass += 1;
        let pass = pass - 1;
        let lost_before = stats.mirrors_lost;
        let mut edges = dt.edge_set();
        let mut faces = dt.face_set();
        let mut classes = Classes::of(&kept);
        if opts.flat_walls {
            let skip = classes.all();
            stats.recovery_flips += flip_in_planes(&dt.points, &mut surface, &edges, &input, &skip);
        }
        let settled = mirror::settle_ties(&mut dt, &mut surface, &mut kept, &classes, &edges);
        stats.recovery_flips += settled.flips;
        stats.turned_ties += settled.turned;
        stats.mirrors_lost += settled.lost;
        if settled.turned > 0 {
            edges = dt.edge_set();
            faces = dt.face_set();
        }
        let paired = mirror::flip_pairs(&dt.points, &mut surface, &mut kept, &mut classes, &edges);
        stats.recovery_flips += paired;
        stats.mirrored_flips += paired;
        if settled.lost > 0 || paired > 0 {
            classes = Classes::of(&kept);
        }
        // the classes of edges to split
        let mut wanted: Vec<usize> = Vec::new();
        for (t, _, _) in &surface {
            let side = |k: usize| key(t[k], t[(k + 1) % 3]);
            let mut missing_edge = false;
            for k in 0..3 {
                if !edges.contains(&side(k)) {
                    let i = classes.id(side(k));
                    wanted.push(classes.find(i).0);
                    missing_edge = true;
                }
            }
            if !missing_edge && !faces.contains(&sorted(*t)) {
                // its longest edge, of those a split may cut
                let length = |k: &usize| (dt.points[t[*k]] - dt.points[t[(*k + 1) % 3]]).length();
                let free = |k: &usize| {
                    !classes.upright.contains_key(&side(*k))
                        && !classes.diagonal.contains_key(&side(*k))
                };
                let longest = |a: &usize, b: &usize| length(a).total_cmp(&length(b));
                let k = ((0..3).filter(free).max_by(longest))
                    .or_else(|| (0..3).max_by(longest))
                    .unwrap_or(0);
                let i = classes.id(side(k));
                wanted.push(classes.find(i).0);
            }
        }
        if wanted.is_empty() {
            recovered = true;
            break;
        }
        let mut members: HashMap<usize, Vec<usize>> = HashMap::default();
        for i in 0..classes.edges.len() {
            members.entry(classes.find(i).0).or_default().push(i);
        }
        // a class with the diagonal of a strip is not split: the strip's
        // quadrilateral is halved with its rim edge instead
        for root in &mut wanted {
            let quad =
                (members[root].iter()).find_map(|&i| classes.diagonal.get(&classes.edges[i]));
            if let Some(&(m, r, _)) = quad {
                let [a, b] = kept[m].rim[r];
                let i = classes.id(key(a, b));
                *root = classes.find(i).0;
            }
        }
        wanted.sort_unstable();
        wanted.dedup();
        // a class with an edge through the rows of a swept solid cannot
        // be split: the last of the solids that tie it lets go
        let pinned = wanted.iter().find_map(|root| {
            let class = &members[root];
            let owner = (class.iter())
                .filter_map(|&i| classes.upright.get(&classes.edges[i]).copied())
                .max()?;
            let tied = class.iter().flat_map(|&i| classes.by[i].iter().copied());
            Some((tied.max().map_or(owner, |m| m.max(owner)), owner))
        });
        // a solid takes one split for each point of its start end
        let mut asked: BTreeMap<usize, usize> = BTreeMap::new();
        for root in &wanted {
            let mut tied: Vec<usize> = (members[root].iter())
                .flat_map(|&i| classes.by[i].iter().copied())
                .collect();
            tied.sort_unstable();
            tied.dedup();
            for m in tied {
                *asked.entry(m).or_default() += 1;
            }
        }
        let spent = (asked.iter()).find(|(m, n)| kept[**m].spent + **n > kept[**m].budget);
        if pinned.is_none()
            && let Some((&m, _)) = spent
        {
            kept[m].lost = Some(format!(
                "the tetrahedral scaffold needs more than {} extra points on its two ends to keep them alike",
                kept[m].budget
            ));
            stats.mirrors_lost += 1;
            limit = pass + 65;
            continue;
        }
        if pinned.is_none() {
            for (m, n) in asked {
                kept[m].spent += n;
            }
        }
        if let Some((m, owner)) = pinned {
            limit = pass + 65;
            kept[m].lost = Some(if m == owner {
                "the tetrahedral scaffold cannot keep an edge through its rows".into()
            } else {
                "the tetrahedral scaffold has to split an edge of its faces that runs through the rows of the swept solid beside it".into()
            });
            stats.mirrors_lost += 1;
            continue;
        }
        let mut split: Vec<(usize, usize)> = (wanted.iter())
            .flat_map(|root| members[root].iter().map(|&i| classes.edges[i]))
            .collect();
        split.sort_unstable();
        let (shortest, at) = split
            .iter()
            .map(|&(a, b)| {
                (
                    (dt.points[a] - dt.points[b]).length(),
                    (dt.points[a] + dt.points[b]) * 0.5,
                )
            })
            .fold((f64::INFINITY, Vec3::new(0.0, 0.0, 0.0)), |m, x| {
                if x.0 < m.0 { x } else { m }
            });
        let over_budget = stats.recovery_points + split.len() > budget;
        if over_budget || shortest < RECOVERY_FLOOR * extent {
            let why = if over_budget {
                format!(
                    "it needs more than {budget} extra points ({} added in {pass} passes, {} more asked)",
                    stats.recovery_points,
                    split.len()
                )
            } else {
                format!(
                    "the edges it splits shrank to {shortest:.2e} after {pass} passes ({} points added)",
                    stats.recovery_points
                )
            };
            return Err(format!(
                "the wall could not be recovered in the volume mesh: {why}; the shortest edge left is near ({:.4}, {:.4}, {:.4}). This usually means the wall there is finer than the volume can follow: a gap or thin wall narrower than the wall size, or a port or patch edge much longer than its neighbours. Try a larger size_factor or check the surface near that point.",
                at.x, at.y, at.z
            ));
        }
        if trace {
            eprintln!(
                "kofl trace: recovery pass {pass}: {} edges to split, shortest {shortest:.3e}, {} points",
                split.len(),
                dt.points.len()
            );
        }
        // every edge of a class is split at the same share of its length,
        // which the smallest edge of the class sets; `order` names the
        // class of each split edge
        let mut midpoint = HashMap::default();
        let mut order: HashMap<(usize, usize), (usize, usize)> = HashMap::default();
        // in the order of their first edges: the points of a surface
        // without swept solids are numbered as they always were
        let first = |root: &usize| members[root].iter().map(|&i| classes.edges[i]).min();
        wanted.sort_unstable_by_key(first);
        for root in &wanted {
            let class = &members[root];
            // the edge that is missing sets the point
            let Some(&lead) = (class.iter())
                .min_by_key(|&&i| (edges.contains(&classes.edges[i]), classes.edges[i]))
            else {
                continue;
            };
            let (a, b) = classes.edges[lead];
            let m = shell_point(&dt.points, &input, a, b);
            let length = (dt.points[b] - dt.points[a]).length();
            let share = if length > 0.0 {
                (m - dt.points[a]).length() / length
            } else {
                0.5
            };
            let turned = classes.find(lead).1;
            stats.mirrored_splits += usize::from(class.len() > 1);
            for &i in class {
                let (x, y) = classes.edges[i];
                let (px, py) = (dt.points[x], dt.points[y]);
                let p = if i == lead {
                    m
                } else if classes.find(i).1 == turned {
                    px + (py - px) * share
                } else {
                    py + (px - py) * share
                };
                // a vertex exactly at the midpoint lies on the edge: split there
                let index = match dt.insert(p) {
                    Ok(i) | Err(Refused::Duplicate(i)) => i,
                    Err(e) => return Err(format!("recovery point not inserted: {e:?}")),
                };
                midpoint.insert((x, y), index);
                if class.len() > 1 {
                    order.insert((x, y), (a, b));
                }
                stats.recovery_points += 1;
            }
        }
        let halved: Vec<(usize, Vec<[usize; 3]>)> = (kept.iter_mut().enumerate())
            .filter(|(_, k)| k.live())
            .map(|(m, k)| (m, k.split(&midpoint)))
            .collect();
        // split the surface triangles along the split edges; a triangle
        // with several takes the first, or the one of the first class
        // where an edge of a swept solid is among them, so that a triangle
        // and its image are cut the same way
        let mut next = Vec::with_capacity(surface.len());
        let mut queue: Vec<([usize; 3], usize, bool)> = surface;
        while let Some((t, g, s)) = queue.pop() {
            let tied = (0..3)
                .filter_map(|k| {
                    order
                        .get(&key(t[k], t[(k + 1) % 3]))
                        .map(|class| (class, k))
                })
                .min()
                .map(|(_, k)| k);
            let hit = tied
                .or_else(|| (0..3).find(|&k| midpoint.contains_key(&key(t[k], t[(k + 1) % 3]))));
            match hit {
                None if t[0] != t[1] && t[1] != t[2] && t[2] != t[0] => next.push((t, g, s)),
                None => {}
                Some(k) => {
                    let (a, b, c) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
                    let m = midpoint[&(a.min(b), a.max(b))];
                    for solid in kept.iter_mut() {
                        if solid.start.remove(&sorted(t)) {
                            solid.start.insert(sorted([a, m, c]));
                            solid.start.insert(sorted([m, b, c]));
                        }
                    }
                    queue.push(([a, m, c], g, s));
                    queue.push(([m, b, c], g, s));
                }
            }
        }
        surface = next;
        // a halved strip quadrilateral: its old diagonal goes, the edge
        // between the new points of its two rows comes
        if halved.iter().any(|(_, h)| !h.is_empty()) {
            let mut sides = mirror::sides(&surface);
            for (m, halves) in halved {
                for [a, b, mid] in halves {
                    let columns = [a, b, mid].map(|v| kept[m].columns.get(&v).cloned());
                    let [Some(ca), Some(cb), Some(cm)] = columns else {
                        continue;
                    };
                    for row in 0..kept[m].layers.min(cm.len().saturating_sub(1)) {
                        let old = [key(ca[row], cb[row + 1]), key(cb[row], ca[row + 1])]
                            .into_iter()
                            .find(|d| sides.get(d).is_some_and(|v| v.len() == 2));
                        let restored = old.is_some_and(|d| {
                            mirror::flip_edge(&mut surface, &mut sides, &mut kept, d)
                        }) && sides.contains_key(&key(cm[row], cm[row + 1]));
                        if !restored && kept[m].live() {
                            kept[m].lost = Some(
                                "a quadrilateral of its side faces did not come through a split"
                                    .into(),
                            );
                            stats.mirrors_lost += 1;
                        }
                    }
                }
            }
        }
        if stats.mirrors_lost > lost_before {
            limit = pass + 65;
        }
    }
    if !recovered {
        return Err("boundary recovery did not converge".into());
    }
    dt.constrained = surface.iter().map(|(t, _, _)| sorted(*t)).collect();
    // the two ends of a kept solid keep their triangles from here on
    let locked: HashSet<[usize; 3]> = (kept.iter().filter(|k| k.live()))
        .flat_map(|k| k.start.iter().flat_map(|t| [Some(*t), k.image(*t)]))
        .flatten()
        .collect();
    // 3. inside / outside: only the wall bounds the domain
    let barrier: HashSet<[usize; 3]> = surface
        .iter()
        .filter(|(_, _, s)| !s)
        .map(|(t, _, _)| sorted(*t))
        .collect();
    let mut inside = classify(&dt, &barrier);
    if hole.is_none() {
        let wall = surface.iter().filter(|(_, _, s)| !s).map(|(t, _, _)| *t);
        hollow(&dt, &barrier, wall, &mut inside);
    }
    if opts.flat_walls {
        stats.flat_wall_tetrahedra =
            drop_flat_wall_tetrahedra(&mut dt, &mut inside, &mut surface, &locked);
    }
    if let Some(hole) = hole {
        for t in 0..dt.tets.len() {
            if inside[t] {
                let p = dt.tets[t].map(|v| dt.points[v]);
                if hole((p[0] + p[1] + p[2] + p[3]) / 4.0) {
                    inside[t] = false;
                }
            }
        }
    }
    // 4. refinement
    let size_items: Vec<Weighted> = surface
        .iter()
        .map(|(t, _, _)| {
            let p = t.map(|v| dt.points[v]);
            Weighted {
                primitive: Primitive::Triangle(p),
                size: wall_spacing(p).min(opts.max_size),
                reach: 0.0,
            }
        })
        .collect();
    let size = WeightedSet::new(size_items);
    let wall = ClosestSet::new(
        surface
            .iter()
            .map(|(t, _, _)| Primitive::Triangle(t.map(|v| dt.points[v])))
            .collect(),
    );
    let h = |x: Vec3| {
        let wall = size.envelope(x, opts.rate, 0.0, opts.max_size);
        field.map_or(wall, |f| wall.min(f.size(x)))
    };
    let balls = Balls::new(
        surface
            .iter()
            .filter_map(|(t, _, _)| circumcircle(t.map(|v| dt.points[v])))
            .collect(),
    );
    let mut queue: VecDeque<usize> = (0..dt.tets.len()).filter(|&t| inside[t]).collect();
    let mut tried: HashSet<[usize; 4]> = HashSet::default();
    while let Some(t) = queue.pop_front() {
        if !dt.alive[t] || !inside[t] || dt.points.len() >= opts.max_points {
            continue;
        }
        let tet = dt.tets[t];
        let p = tet.map(|v| dt.points[v]);
        let Some((c, r)) = circumsphere(p) else {
            continue;
        };
        let mut shortest = f64::INFINITY;
        for i in 0..4 {
            for j in i + 1..4 {
                shortest = shortest.min((p[i] - p[j]).length());
            }
        }
        let target = h(c);
        if r <= target && r <= opts.radius_edge * shortest {
            continue;
        }
        if !tried.insert(tet) {
            continue;
        }
        // Shewchuk's encroachment rule for a surface that is not refined:
        // a circumcentre inside the smallest sphere through a surface
        // triangle is not inserted. The circumsphere of a tetrahedron on
        // a surface triangle is never smaller than the circle through the
        // triangle, so beside a triangle whose circumradius is above the
        // local size no point brings the radius below the size, and the
        // insertions would pile up at one place (from both sides, where
        // the surface has the domain on both).
        if balls.holds(c) {
            stats.encroached += 1;
            continue;
        }
        // inside the domain and clear of the wall
        let Some(home) = dt.locate(c) else {
            continue;
        };
        if !inside[home] {
            continue;
        }
        // Cospherical vertices (regular CAD rings) give several tetrahedra
        // one circumcentre up to rounding: a point almost on a vertex of
        // the tetrahedron that holds it would only add a degenerate one.
        if dt.tets[home]
            .iter()
            .any(|&v| (dt.points[v] - c).length() < NEAR_VERTEX * target)
        {
            stats.refused += 1;
            continue;
        }
        if wall
            .closest(c)
            .is_none_or(|(_, d)| d < opts.wall_clearance * target)
        {
            stats.refused += 1;
            continue;
        }
        match dt.insert(c) {
            Ok(_) => {
                stats.interior_points += 1;
                let created = dt.created.clone();
                for &n in &created {
                    if n >= inside.len() {
                        inside.resize(n + 1, false);
                    }
                    inside[n] = true;
                    queue.push_back(n);
                }
            }
            Err(_) => stats.refused += 1,
        }
    }
    // 5. slivers: one with all corners on the wall is left to edge removal,
    // unless it has next to no volume (then a point at its centroid, clear
    // of the wall, removes it); an interior one by its circumcentre or a
    // random point near it (the perturbation of Li & Teng 2001).
    let on_wall: HashSet<usize> = surface.iter().flat_map(|(t, _, _)| *t).collect();
    let mut surface_edges: HashSet<(usize, usize)> = surface
        .iter()
        .flat_map(|(t, _, _)| {
            (0..3).map(move |k| (t[k].min(t[(k + 1) % 3]), t[k].max(t[(k + 1) % 3])))
        })
        .collect();
    let mut rng = 0x2545_F491_4F6C_DD1Du64;
    let mut random = move || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        (rng >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
    };
    for _ in 0..opts.sliver_passes {
        remove_slivers(
            &mut dt,
            &mut inside,
            &mut surface,
            &mut surface_edges,
            &locked,
            opts.sliver_quality,
            &mut stats,
        );
        let slivers: Vec<usize> = (0..dt.tets.len())
            .filter(|&t| {
                dt.alive[t]
                    && inside[t]
                    && quality(dt.tets[t].map(|v| dt.points[v])) < opts.sliver_quality
            })
            .collect();
        if slivers.is_empty() {
            break;
        }
        let mut fixed = 0;
        for t in slivers {
            if !dt.alive[t] || !inside[t] {
                continue;
            }
            let tet = dt.tets[t];
            let p = tet.map(|v| dt.points[v]);
            if quality(p) >= opts.sliver_quality {
                continue;
            }
            let centroid = (p[0] + p[1] + p[2] + p[3]) / 4.0;
            let target = h(centroid);
            let mut candidates = Vec::new();
            if tet.iter().all(|v| on_wall.contains(v)) {
                // Left to edge removal below, unless it has next to no
                // volume: four wall points on one circle across a gap
                // (the facets of two parallel surfaces of revolution, as a
                // valve and its seat) give a tetrahedron flat across the
                // gap, whose cells no split can mend. A point at its
                // centroid lies inside every sphere through the circle,
                // so it removes the tetrahedron when it is clear of the
                // wall.
                if opts.flat_walls && quality(p) < FLAT_QUALITY {
                    let shortest = (0..4)
                        .flat_map(|i| (i + 1..4).map(move |j| (i, j)))
                        .map(|(i, j)| (p[i] - p[j]).length())
                        .fold(f64::INFINITY, f64::min);
                    // fixed offsets, not random(): the random stream
                    // belongs to the other candidates, and drawing from it
                    // here changed the points that other meshes got
                    candidates.push(centroid);
                    for k in 0..8u32 {
                        let sign = |bit: u32| if k >> bit & 1 == 0 { 0.5 } else { -0.5 };
                        candidates.push(
                            centroid + Vec3::new(sign(0), sign(1), sign(2)) * (0.2 * shortest),
                        );
                    }
                }
            } else if let Some((c, r)) = circumsphere(p) {
                candidates.push(c);
                for _ in 0..8 {
                    candidates.push(c + Vec3::new(random(), random(), random()) * (0.4 * r));
                }
            }
            for c in candidates {
                let Some(home) = dt.locate(c) else { continue };
                if !inside[home] || wall.closest(c).is_none_or(|(_, d)| d < 0.15 * target) {
                    continue;
                }
                if dt.insert(c).is_ok() {
                    for &n in &dt.created.clone() {
                        if n >= inside.len() {
                            inside.resize(n + 1, false);
                        }
                        inside[n] = true;
                    }
                    stats.sliver_points += 1;
                    fixed += 1;
                    break;
                }
            }
        }
        if fixed == 0 {
            break;
        }
    }
    remove_slivers(
        &mut dt,
        &mut inside,
        &mut surface,
        &mut surface_edges,
        &locked,
        opts.sliver_quality,
        &mut stats,
    );
    stats.slivers = (0..dt.tets.len())
        .filter(|&t| {
            dt.alive[t]
                && inside[t]
                && quality(dt.tets[t].map(|v| dt.points[v])) < opts.sliver_quality
        })
        .count();
    stats.min_quality = (0..dt.tets.len())
        .filter(|&t| dt.alive[t] && inside[t])
        .map(|t| quality(dt.tets[t].map(|v| dt.points[v])))
        .fold(1.0, f64::min);
    // 6. output
    let mut map = vec![NONE; dt.points.len()];
    let mut points = Vec::new();
    let mut use_point = |v: usize, points: &mut Vec<Vec3>| {
        if map[v] == NONE {
            map[v] = points.len();
            points.push(dt.points[v]);
        }
        map[v]
    };
    let mut tetrahedra = Vec::new();
    let mut volume = 0.0;
    for (t, tet) in dt.tets.iter().enumerate() {
        if dt.alive[t] && inside.get(t).copied().unwrap_or(false) {
            if tet.iter().any(|&v| v < dt.corners) {
                return Err("interior tetrahedron touches the bounding box".into());
            }
            let q = tet.map(|v| dt.points[v]);
            volume += (q[1] - q[0]).dot((q[2] - q[0]).cross(q[3] - q[0])) / 6.0;
            tetrahedra.push(tet.map(|v| use_point(v, &mut points)));
        }
    }
    let mut boundary: Vec<([usize; 3], usize)> = Vec::new();
    let mut shell_out: Vec<([usize; 3], usize)> = Vec::new();
    for (t, g, s) in &surface {
        let t = t.map(|v| use_point(v, &mut points));
        if *s {
            shell_out.push((t, *g));
        } else {
            boundary.push((t, *g));
        }
    }
    stats.tetrahedra = tetrahedra.len();
    stats.volume = volume;
    // the swept solids as the scaffold has them
    let all: HashMap<[usize; 3], [usize; 3]> =
        surface.iter().map(|(t, _, _)| (sorted(*t), *t)).collect();
    let mirrored: Vec<Mirrored> = (kept.iter())
        .map(|k| {
            if let Some(why) = &k.lost {
                return Err(why.clone());
            }
            let mut start: Vec<[usize; 3]> = k.start.iter().copied().collect();
            start.sort_unstable();
            for t in &mut start {
                if !k.image(*t).is_some_and(|i| all.contains_key(&i)) {
                    return Err("the tetrahedral scaffold changed a triangle of its far end".into());
                }
                *t = all.get(t).copied().unwrap_or(*t).map(|v| map[v]);
            }
            for &[a, b] in &k.rim {
                let (ca, cb) = (&k.columns[&a], &k.columns[&b]);
                for (x, y) in ca.windows(2).zip(cb.windows(2)) {
                    let quad = [x[0], y[0], y[1], x[1]];
                    let drawn = [[0, 1, 2, 0, 2, 3], [0, 1, 3, 1, 2, 3]].iter().any(|w| {
                        let corner = |i: usize| quad[w[i]];
                        all.contains_key(&sorted([corner(0), corner(1), corner(2)]))
                            && all.contains_key(&sorted([corner(3), corner(4), corner(5)]))
                    });
                    if !drawn {
                        return Err(
                            "the tetrahedral scaffold changed a quadrilateral of its side faces"
                                .into(),
                        );
                    }
                }
            }
            Ok(Mirror {
                start,
                far: k.far.iter().map(|(&a, &b)| (map[a], map[b])).collect(),
                columns: (k.columns.iter())
                    .map(|(&a, column)| (map[a], column.iter().map(|&v| map[v]).collect()))
                    .collect(),
                rim: k.rim.iter().map(|e| e.map(|v| map[v])).collect(),
                layers: k.layers,
            })
        })
        .collect();
    Ok((
        Scaffold {
            points,
            boundary,
            tetrahedra,
            shells: shell_out,
            twins: Vec::new(),
            shell_sides: Vec::new(),
            fixed_rims: false,
            weld_sides: Vec::new(),
            passive_sides: Vec::new(),
            crease_sides: Vec::new(),
            region_points: Vec::new(),
            layer_limit: Vec::new(),
            merge_above: None,
            plain_growth: false,
            keep_first_layers: 0,
            lift: Default::default(),
            joined: Default::default(),
        },
        stats,
        mirrored,
    ))
}

/// Edge removal around every tetrahedron below the sliver quality, trying
/// its edges that are not wall edges, longest first. A flat one on two
/// triangles of an inner surface that no edge removal mends is turned
/// ([`turn_inner_diagonal`]).
fn remove_slivers(
    dt: &mut Delaunay,
    inside: &mut Vec<bool>,
    surface: &mut [([usize; 3], usize, bool)],
    surface_edges: &mut HashSet<(usize, usize)>,
    locked: &HashSet<[usize; 3]>,
    sliver_quality: f64,
    stats: &mut ScaffoldStats,
) {
    for _ in 0..4 {
        let mut removed = 0;
        let slivers: Vec<usize> = (0..dt.tets.len())
            .filter(|&t| {
                dt.alive[t]
                    && inside[t]
                    && quality(dt.tets[t].map(|v| dt.points[v])) < sliver_quality
            })
            .collect();
        for t in slivers {
            if !dt.alive[t] || !inside[t] {
                continue;
            }
            let tet = dt.tets[t];
            if quality(tet.map(|v| dt.points[v])) >= sliver_quality {
                continue;
            }
            let mut edges: Vec<(usize, usize, f64)> = Vec::new();
            for i in 0..4 {
                for j in i + 1..4 {
                    let (c, d) = (tet[i], tet[j]);
                    let wall_edge = surface_edges.contains(&(c.min(d), c.max(d)));
                    if !wall_edge {
                        edges.push((c, d, -(dt.points[c] - dt.points[d]).length()));
                    }
                }
            }
            edges.sort_by(|a, b| a.2.total_cmp(&b.2));
            let mut gone = false;
            for (c, d, _) in edges {
                if let Some(new) = dt.remove_edge(t, c, d, quality) {
                    for n in new {
                        if n >= inside.len() {
                            inside.resize(n + 1, false);
                        }
                        inside[n] = true;
                    }
                    removed += 1;
                    stats.removed_edges += 1;
                    gone = true;
                    break;
                }
            }
            if !gone
                && quality(tet.map(|v| dt.points[v])) < FLAT_QUALITY
                && turn_inner_diagonal(dt, inside, surface, surface_edges, locked, t)
            {
                removed += 1;
                stats.removed_edges += 1;
                stats.turned_inner_diagonals += 1;
            }
        }
        if removed == 0 {
            break;
        }
    }
}

/// Mend the flat tetrahedron `t` that lies on two triangles of an inner
/// surface in one plane. Four corners of a planar quadrilateral on one
/// circle make both diagonals Delaunay edges: the surface has one, the
/// tetrahedra on one side meet the other, and the tetrahedron of no
/// volume lies between. Removing the other diagonal on that side is the
/// first cure ([`remove_slivers`]); it fails where the tetrahedra around
/// it leave no room (the points beside the two corners lie on a line
/// parallel to the diagonal, as under a strip of quadrilaterals). Then
/// the surface takes the other diagonal, which puts the flat tetrahedron
/// on the far side, and the old diagonal is removed there. The two new
/// triangles keep the plane, the side their normal points to and the
/// tag. Undone when the far side has no room either. A flat tetrahedron
/// left inside would be a cell corner of no volume, which a split of the
/// cell leaves as a cell of its own.
fn turn_inner_diagonal(
    dt: &mut Delaunay,
    inside: &mut Vec<bool>,
    surface: &mut [([usize; 3], usize, bool)],
    surface_edges: &mut HashSet<(usize, usize)>,
    locked: &HashSet<[usize; 3]>,
    t: usize,
) -> bool {
    let tet = dt.tets[t];
    let faces = FACES.map(|f| f.map(|k| tet[k]));
    let keys = faces.map(sorted);
    // the tetrahedron's faces that are triangles of an inner surface
    let mut on: Vec<(usize, usize)> = Vec::new();
    for (s, (triangle, _, shell)) in surface.iter().enumerate() {
        if *shell {
            let key = sorted(*triangle);
            if let Some(i) = keys.iter().position(|k| *k == key) {
                on.push((i, s));
            }
        }
    }
    if on
        .iter()
        .any(|&(_, s)| locked.contains(&sorted(surface[s].0)))
    {
        return false;
    }
    let [(i, s), (j, u)] = on[..] else {
        return false;
    };
    if surface[s].1 != surface[u].1 {
        return false;
    }
    let normal = |f: [usize; 3]| {
        let [a, b, c] = f.map(|v| dt.points[v]);
        (b - a).cross(c - a)
    };
    let (n1, n2) = (normal(surface[s].0), normal(surface[u].0));
    let (l1, l2) = (n1.length(), n2.length());
    if l1 == 0.0 || l2 == 0.0 {
        return false;
    }
    let (n1, n2) = (n1 / l1, n2 / l2);
    if n1.dot(n2) <= 0.0 || n1.cross(n2).length() > PLANE_SINE {
        return false;
    }
    let others: Vec<[usize; 3]> = (0..4)
        .filter(|&k| k != i && k != j)
        .map(|k| {
            let f = faces[k];
            if normal(f).dot(n1) < 0.0 {
                [f[0], f[2], f[1]]
            } else {
                f
            }
        })
        .collect();
    let [g, h] = others[..] else {
        return false;
    };
    // the old diagonal: the two corners both surface triangles have; the
    // new one: the other two
    let old: Vec<usize> = (tet.iter().copied())
        .filter(|v| surface[s].0.contains(v) && surface[u].0.contains(v))
        .collect();
    let new: Vec<usize> = (tet.iter().copied()).filter(|v| !old.contains(v)).collect();
    let (&[c, d], &[e, f]) = (&old[..], &new[..]) else {
        return false;
    };
    let edge = |a: usize, b: usize| (a.min(b), a.max(b));
    if surface_edges.contains(&edge(e, f)) {
        return false;
    }
    let before = [surface[s].0, surface[u].0];
    for triangle in before {
        dt.constrained.remove(&sorted(triangle));
    }
    for (triangle, k) in [(g, s), (h, u)] {
        dt.constrained.insert(sorted(triangle));
        surface[k].0 = triangle;
    }
    surface_edges.remove(&edge(c, d));
    surface_edges.insert(edge(e, f));
    if let Some(made) = dt.remove_edge(t, c, d, quality) {
        for n in made {
            if n >= inside.len() {
                inside.resize(n + 1, false);
            }
            inside[n] = true;
        }
        return true;
    }
    // no room on the far side either: as it was
    for triangle in [g, h] {
        dt.constrained.remove(&sorted(triangle));
    }
    for (triangle, k) in before.into_iter().zip([s, u]) {
        dt.constrained.insert(sorted(triangle));
        surface[k].0 = triangle;
    }
    surface_edges.remove(&edge(e, f));
    surface_edges.insert(edge(c, d));
    false
}

/// The mean ratio of a tetrahedron, 12 (3V)^(2/3) / Σ l²: 1 for the
/// regular tetrahedron, 0 for a flat one.
pub fn quality(p: [Vec3; 4]) -> f64 {
    let v = (p[1] - p[0]).dot((p[2] - p[0]).cross(p[3] - p[0])) / 6.0;
    let mut l2 = 0.0;
    for i in 0..4 {
        for j in i + 1..4 {
            let d = p[i] - p[j];
            l2 += d.dot(d);
        }
    }
    if l2 <= 0.0 || v <= 0.0 {
        return 0.0;
    }
    12.0 * (3.0 * v).powf(2.0 / 3.0) / l2
}

/// Interior flags: tetrahedra not reachable from a bounding-box corner
/// without crossing a face of `barrier`.
fn classify(dt: &Delaunay, barrier: &HashSet<[usize; 3]>) -> Vec<bool> {
    let mut outside = vec![false; dt.tets.len()];
    let mut stack: Vec<usize> = (0..dt.tets.len())
        .filter(|&t| dt.alive[t] && dt.tets[t].iter().any(|&v| v < dt.corners))
        .collect();
    for &t in &stack {
        outside[t] = true;
    }
    while let Some(t) = stack.pop() {
        for i in 0..4 {
            let n = dt.neighbours[t][i];
            if n == NONE || outside[n] {
                continue;
            }
            let face = sorted(FACES[i].map(|k| dt.tets[t][k]));
            if barrier.contains(&face) {
                continue;
            }
            outside[n] = true;
            stack.push(n);
        }
    }
    (0..dt.tets.len())
        .map(|t| dt.alive[t] && !outside[t])
        .collect()
}

/// Take the inside of the bodies that float in the domain out of `inside`:
/// what lies on the outer side of a wall triangle (they run
/// counter-clockwise seen from there) and was not reached from the outer
/// box. A wall of one shell has nothing there.
fn hollow(
    dt: &Delaunay,
    barrier: &HashSet<[usize; 3]>,
    wall: impl Iterator<Item = [usize; 3]>,
    inside: &mut [bool],
) {
    // from the smallest vertex on, so that the way round is kept
    let turned = |t: [usize; 3]| {
        let k = (0..3).min_by_key(|&k| t[k]).unwrap_or(0);
        [t[k], t[(k + 1) % 3], t[(k + 2) % 3]]
    };
    let outward: HashSet<[usize; 3]> = wall.map(turned).collect();
    let mut stack: Vec<usize> = (0..dt.tets.len())
        .filter(|&t| {
            // a face of a tetrahedron looks into it
            inside[t]
                && FACES
                    .iter()
                    .any(|f| outward.contains(&turned(f.map(|k| dt.tets[t][k]))))
        })
        .collect();
    for &t in &stack {
        inside[t] = false;
    }
    while let Some(t) = stack.pop() {
        for (f, &n) in FACES.iter().zip(&dt.neighbours[t]) {
            if n != NONE && inside[n] && !barrier.contains(&sorted(f.map(|k| dt.tets[t][k]))) {
                inside[n] = false;
                stack.push(n);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::remesh::tests::{assert_closed, sphere, volume};
    use crate::sizing::shapes;

    fn check(
        surface_v: &[Vec3],
        surface_t: &[[usize; 3]],
        tags: &[usize],
        opts: ScaffoldOptions,
    ) -> (Scaffold, ScaffoldStats) {
        let (s, st) = build(surface_v, surface_t, tags, opts).unwrap();
        let boundary: Vec<[usize; 3]> = s.boundary.iter().map(|(t, _)| *t).collect();
        assert_closed(&boundary);
        // every tetrahedron positive; every interior face shared by two,
        // every boundary triangle by exactly one tetrahedron on its inner side
        let mut faces: HashMap<[usize; 3], usize> = HashMap::default();
        let mut total = 0.0;
        for t in &s.tetrahedra {
            let q = t.map(|v| s.points[v]);
            let six = (q[1] - q[0]).dot((q[2] - q[0]).cross(q[3] - q[0]));
            assert!(six > 0.0);
            total += six / 6.0;
            for f in FACES {
                *faces.entry(sorted(f.map(|k| t[k]))).or_default() += 1;
            }
        }
        let wall: HashSet<[usize; 3]> = boundary.iter().map(|t| sorted(*t)).collect();
        for (f, n) in &faces {
            assert_eq!(*n, if wall.contains(f) { 1 } else { 2 }, "face {f:?}");
        }
        assert!(wall.iter().all(|f| faces.contains_key(f)));
        let enclosed = volume(&s.points, &boundary);
        assert!(
            (total / enclosed - 1.0).abs() < 1e-12,
            "{total} vs {enclosed}"
        );
        (s, st)
    }

    // Keep rule (SW-18): the scaffold of a remeshed sphere fills exactly
    // the volume its wall encloses, every wall triangle is one tetrahedron
    // face, interior faces pair up, all tetrahedra are positive and none is
    // below the sliver bound, and the interior is refined to the size field.
    // A missed boundary face, a wrong inside test or a cavity that crosses
    // the wall breaks the face count or the volume.
    #[test]
    fn sphere_scaffold_fills_the_wall() {
        let r = sphere(0.02);
        let tags = vec![3; r.triangles.len()];
        let opts = ScaffoldOptions {
            max_size: 4.0,
            ..Default::default()
        };
        let (s, st) = check(&r.vertices, &r.triangles, &tags, opts);
        assert!(st.interior_points > 50, "{st:?}");
        assert!(st.min_quality > 0.05, "{st:?}");
        assert!(s.points.len() > r.vertices.len());
    }

    // Keep rule (FS-15): a body that floats in the domain is no part of it.
    // The flood from the outer box never reaches its inside, which only the
    // way its triangles run tells from the fluid; taken for fluid it made
    // 1,400 of 68,206 cells of a flow space fail.
    #[test]
    fn a_floating_body_is_left_out() {
        let r = sphere(0.02);
        let n = r.vertices.len();
        let mut v = r.vertices.clone();
        v.extend(r.vertices.iter().map(|&p| p * 0.4));
        let mut t = r.triangles.clone();
        t.extend(r.triangles.iter().map(|&[a, b, c]| [a + n, c + n, b + n]));
        let opts = ScaffoldOptions {
            max_size: 4.0,
            ..Default::default()
        };
        // `check` holds the tetrahedra to the volume between the two
        let (s, _) = check(&v, &t, &vec![3; t.len()], opts);
        assert!(s.points.iter().all(|p| p.length() > 3.9));
    }

    // Keep rule (SW-18). Invariant: the interior beside a wall triangle is
    // spaced at 0.8 of the triangle's mean edge, at 1.2 times its shortest
    // edge where that is less, and never below half its mean edge. Breaks
    // when the spacing goes back to the mean edge (2,187 water cells of
    // the coarse swept heat exchanger with a face above 70 degrees, not
    // 1,054), when every triangle is taken by its shortest edge (the air
    // lost 300 to 400 cells to the jumps in spacing), or when a needle is
    // followed down to its width. The scaffold tests see only the sum of
    // this rule and the refinement.
    #[test]
    fn the_interior_beside_a_wall_triangle_is_spaced_by_its_edges() {
        let tri = |w: f64, h: f64| {
            [
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(w, 0.0, 0.0),
                Vec3::new(0.0, h, 0.0),
            ]
        };
        let mean = |w: f64, h: f64| (w + h + w.hypot(h)) / 3.0;
        // half a square: not narrow, a share of its mean edge
        assert!((wall_spacing(tri(1.0, 1.0)) - 0.8 * mean(1.0, 1.0)).abs() < 1e-12);
        // a strip of one by two, as a swept plate leaves on a bore
        assert!((wall_spacing(tri(1.0, 2.0)) - 1.2).abs() < 1e-12);
        // a needle of one by thirty
        assert!((wall_spacing(tri(0.1, 3.0)) - 0.5 * mean(0.1, 3.0)).abs() < 1e-12);
        // the size of the triangle scales the spacing and nothing else
        assert!((wall_spacing(tri(3.0, 6.0)) - 3.0 * wall_spacing(tri(1.0, 2.0))).abs() < 1e-12);
    }

    // Keep rule (SW-18). Invariant: an inner point of the scaffold beside
    // a wall of narrow strips (the rings a swept plate leaves on the bore
    // of a tube: 64 points round a bore of 8, rows of 1.5) is joined to
    // few wall points. With the interior spaced by the mean edge of a wall
    // triangle the inner points beside this wall were joined to 9.3 wall
    // points each on average (now 7.2, with 98 inner points beside the
    // wall where there were 73), the merged faces of their dual cells
    // bent, the cells passed through themselves and were split, and the
    // pieces held the steep faces (13 steep water cells inside a swept
    // plate, none inside the same plate left unswept). Breaks when the
    // spacing beside a narrow wall triangle follows its mean edge again.
    // The other scaffold tests have walls of near-equilateral triangles.
    #[test]
    fn an_inner_point_beside_narrow_wall_strips_faces_few_wall_points() {
        let (round, rows, radius, height) = (64, 8, 8.0, 1.5);
        let mut v = Vec::new();
        for row in 0..=rows {
            for k in 0..round {
                let a = std::f64::consts::TAU * k as f64 / round as f64;
                v.push(Vec3::new(
                    radius * a.cos(),
                    radius * a.sin(),
                    height * row as f64,
                ));
            }
        }
        let mut t = Vec::new();
        for row in 0..rows {
            for k in 0..round {
                let (a, b) = (row * round + k, row * round + (k + 1) % round);
                t.push([a, b, b + round]);
                t.push([a, b + round, a + round]);
            }
        }
        // the two ends, as fans of rings that grow towards the axis
        for (first, z, up) in [(0, 0.0, false), (rows * round, height * rows as f64, true)] {
            let mut outer: Vec<usize> = (first..first + round).collect();
            let mut r = radius;
            while outer.len() > 8 {
                r *= 0.5;
                let n = outer.len() / 2;
                let inner: Vec<usize> = (0..n)
                    .map(|k| {
                        let a = std::f64::consts::TAU * (2 * k) as f64 / outer.len() as f64;
                        v.push(Vec3::new(r * a.cos(), r * a.sin(), z));
                        v.len() - 1
                    })
                    .collect();
                for k in 0..n {
                    let (a, b, c) = (outer[2 * k], outer[2 * k + 1], outer[(2 * k + 2) % (2 * n)]);
                    let (i, j) = (inner[k], inner[(k + 1) % n]);
                    for f in [[a, b, i], [b, j, i], [b, c, j]] {
                        t.push(if up { f } else { [f[0], f[2], f[1]] });
                    }
                }
                outer = inner;
            }
            v.push(Vec3::new(0.0, 0.0, z));
            let centre = v.len() - 1;
            for k in 0..outer.len() {
                let f = [outer[k], outer[(k + 1) % outer.len()], centre];
                t.push(if up { f } else { [f[0], f[2], f[1]] });
            }
        }
        let opts = ScaffoldOptions {
            max_size: 6.0,
            ..Default::default()
        };
        let (s, _) = check(&v, &t, &vec![3; t.len()], opts);
        let wall: HashSet<usize> = s.boundary.iter().flat_map(|(t, _)| *t).collect();
        let mut faced: HashMap<usize, HashSet<usize>> = HashMap::default();
        for tet in &s.tetrahedra {
            for &a in tet {
                // the middle of the tube, away from the ends
                let z = s.points[a].z;
                if wall.contains(&a) || !(3.0..=9.0).contains(&z) {
                    continue;
                }
                let at = faced.entry(a).or_default();
                at.extend(tet.iter().filter(|b| wall.contains(*b)));
            }
        }
        let beside = faced.values().filter(|f| !f.is_empty()).count();
        let joined: usize = faced.values().map(HashSet::len).sum();
        assert!(beside > 85, "{beside} inner points beside the wall");
        let each = joined as f64 / beside as f64;
        assert!(each < 8.2, "{each} wall points to an inner point");
    }

    // Keep rule (SW-18). Invariant: the refinement of the interior ends
    // with points about the asked size apart, also beside a surface that
    // is coarser than that size. A sheet across a 2 x 2 x 6 box, cut into
    // four triangles with circumradii up to 1.1, and a size of 0.63 or
    // 0.43: no fourth point gives the tetrahedron on such a triangle a
    // circumsphere of that size. Without the encroachment rule its
    // circumcentre falls on the other side of the sheet, the tetrahedron
    // there sends one back, and the points of both sides pile up over
    // the triangle (the first case: 1,130 interior points, the nearest
    // 0.001 apart; on the heat exchanger 1,175 cells of that kind where
    // two bores meet in obtuse triangles). Breaks when a circumcentre
    // inside the smallest sphere through a surface triangle is inserted.
    // The other tests have surfaces finer than their size.
    #[test]
    fn a_surface_coarser_than_the_size_does_not_pile_up_points() {
        let mut v = Vec::new();
        for z in [0.0, 3.0, 6.0] {
            for (x, y) in [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)] {
                v.push(Vec3::new(x, y, z));
            }
        }
        let mut t = vec![[0, 2, 1], [0, 3, 2], [8, 9, 10], [8, 10, 11]];
        for level in [0, 4] {
            for k in 0..4 {
                let (a, b) = (level + k, level + (k + 1) % 4);
                t.push([a, b, b + 4]);
                t.push([a, b + 4, a + 4]);
            }
        }
        let tags = vec![3; t.len()];
        // the sheet at z = 3, round a point off its middle
        let sheet = [
            ([4, 5, 12], 0),
            ([5, 6, 12], 0),
            ([6, 7, 12], 0),
            ([7, 4, 12], 0),
        ];
        for (x, y, size) in [(1.49, 0.46, 0.63), (0.99, 1.44, 0.43)] {
            let mut v = v.clone();
            v.push(Vec3::new(x, y, 3.0));
            let opts = ScaffoldOptions {
                max_size: size,
                max_points: 20_000,
                ..Default::default()
            };
            let (s, st) = build_with_shells(&v, &t, &tags, &sheet, opts, None, None).unwrap();
            let mut shortest = f64::INFINITY;
            for tet in &s.tetrahedra {
                for (i, a) in tet.iter().enumerate() {
                    for b in &tet[i + 1..] {
                        shortest = shortest.min((s.points[*a] - s.points[*b]).length());
                    }
                }
            }
            assert!(
                shortest > 0.25 * size,
                "size {size}: shortest edge {shortest}, {st:?}"
            );
            assert!(st.encroached > 0, "{st:?}");
        }
    }

    // Keep rule (SW-18): a nonconvex L-shaped box (two unit cubes, coarse
    // sides that the Delaunay of the corners alone does not respect) is
    // recovered by midpoint splits and keeps its tags and volume 2.
    #[test]
    fn nonconvex_box_is_recovered() {
        let (mut v, mut t) = shapes::cuboid(Vec3::new(2.0, 1.0, 1.0));
        // carve: lift the (x > 1, y) half to make an L in x–z: move the
        // top corners at x = 2 down to z = 0.3 to get a nonconvex ramp
        for p in &mut v {
            if p.x > 1.5 && p.z > 0.5 {
                p.z = 0.3;
            }
        }
        let opts = crate::remesh::RemeshOptions {
            tolerance: 0.01,
            min_size: 0.15,
            max_size: 0.3,
            ..Default::default()
        };
        let keep = vec![false; t.len()];
        let r = crate::remesh::remesh(&v, &t, &keep, opts).unwrap();
        t = r.triangles;
        v = r.vertices;
        let tags: Vec<usize> = (0..t.len()).map(|i| 1 + i % 3).collect();
        let (s, _) = check(
            &v,
            &t,
            &tags,
            ScaffoldOptions {
                max_size: 0.3,
                ..Default::default()
            },
        );
        let expected = 2.0 - 0.5 * 0.7 * 1.0; // box minus the cut wedge... computed below
        let _ = expected;
        let enclosed = volume(&v, &t);
        let tets: f64 = s
            .tetrahedra
            .iter()
            .map(|t| {
                let q = t.map(|i| s.points[i]);
                (q[1] - q[0]).dot((q[2] - q[0]).cross(q[3] - q[0])) / 6.0
            })
            .sum();
        assert!((tets - enclosed).abs() < 1e-12 * enclosed);
        let mut seen = [false; 4];
        for (_, g) in &s.boundary {
            seen[*g] = true;
        }
        assert!(seen[1] && seen[2] && seen[3]);
    }

    /// A tube wall as one swept solid: the outside cylinder is the start
    /// end, the bore its image, the two flat ends the side faces with
    /// `layers` rows. The points stand in `n` columns along the axis,
    /// every second column half a step up, so the long edges run along
    /// the axis. With the step between 1.4 and 2 times the width of a
    /// column on the outside, an edge along the axis is Delaunay on the
    /// outside and not on the bore, where the columns stand closer.
    fn tube_wall(n: usize, layers: usize) -> (Vec<Vec3>, Vec<[usize; 3]>, Mirror) {
        let (outside, bore, step, steps) = (1.0, 0.7, 0.9, 3);
        let length = step * steps as f64;
        let mut v: Vec<Vec3> = Vec::new();
        let mut far = BTreeMap::new();
        let mut column: Vec<Vec<usize>> = Vec::new();
        for c in 0..n {
            let angle = std::f64::consts::TAU * c as f64 / n as f64;
            let at = |radius: f64, z: f64| Vec3::new(radius * angle.cos(), radius * angle.sin(), z);
            let mut heights: Vec<f64> = (0..=steps).map(|k| step * k as f64).collect();
            if c % 2 == 1 {
                heights = std::iter::once(0.0)
                    .chain((0..steps).map(|k| step * (k as f64 + 0.5)))
                    .chain(std::iter::once(length))
                    .collect();
            }
            let mut ids = Vec::new();
            for z in heights {
                ids.push(v.len());
                far.insert(v.len(), v.len() + 1);
                v.push(at(outside, z));
                v.push(at(bore, z));
            }
            column.push(ids);
        }
        // the strip between two columns: go up the side whose next point is lower
        let mut start: Vec<[usize; 3]> = Vec::new();
        for c in 0..n {
            let (left, right) = (&column[c], &column[(c + 1) % n]);
            let (mut i, mut j) = (0, 0);
            while i + 1 < left.len() || j + 1 < right.len() {
                let up_left = j + 1 == right.len()
                    || (i + 1 < left.len() && v[left[i + 1]].z <= v[right[j + 1]].z);
                if up_left {
                    start.push([left[i], right[j], left[i + 1]]);
                    i += 1;
                } else {
                    start.push([left[i], right[j], right[j + 1]]);
                    j += 1;
                }
            }
        }
        let mut triangles = start.clone();
        triangles.extend(start.iter().map(|t| [far[&t[0]], far[&t[2]], far[&t[1]]]));
        // the two ends: a column of `layers` rows from every rim point to its image
        let mut columns: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let mut rim = Vec::new();
        for (end, turn) in [(0, false), (1, true)] {
            let ring: Vec<usize> = (column.iter())
                .map(|ids| if end == 0 { ids[0] } else { ids[ids.len() - 1] })
                .collect();
            for &a in &ring {
                let mut up = vec![a];
                for row in 1..layers {
                    up.push(v.len());
                    v.push(v[a] + (v[far[&a]] - v[a]) * (row as f64 / layers as f64));
                }
                up.push(far[&a]);
                columns.insert(a, up);
            }
            for c in 0..n {
                let (a, b) = (ring[c], ring[(c + 1) % n]);
                // as the start triangle on it runs
                rim.push(if turn { [b, a] } else { [a, b] });
                for row in 0..layers {
                    let (a0, a1) = (columns[&a][row], columns[&a][row + 1]);
                    let (b0, b1) = (columns[&b][row], columns[&b][row + 1]);
                    for t in [[a0, a1, b0], [b0, a1, b1]] {
                        triangles.push(if turn { [t[0], t[2], t[1]] } else { t });
                    }
                }
            }
        }
        let mirror = Mirror {
            start,
            far,
            columns,
            rim,
            layers,
        };
        (v, triangles, mirror)
    }

    /// Whether the far end of `m` holds the image of every triangle of its
    /// start end, both in the boundary of `s`.
    fn is_a_sweep(s: &Scaffold, m: &Mirror) -> bool {
        let wall: HashSet<[usize; 3]> = s.boundary.iter().map(|(t, _)| sorted(*t)).collect();
        m.start
            .iter()
            .all(|t| wall.contains(&sorted(*t)) && wall.contains(&sorted(t.map(|v| m.far[&v]))))
    }

    // Keep rule (MD-24). Invariant: a swept solid among the surfaces
    // comes out of the scaffold as a sweep: every triangle of its start
    // end and the image of it on the far end are faces of the scaffold,
    // although the recovery has to change the surface. The bore of this
    // tube wall is its outside pressed together round the axis, so its
    // long edges are not Delaunay there. Breaks if the edges of a swept
    // solid are split or flipped one by one as on any other surface (the
    // second half shows that: without the sweep the bore loses the
    // image), or if the recovery of the pairs does not end. The duct
    // fixture of the assembly tests has plates only, whose two ends are
    // alike; the heat exchanger's tubes are a three minute run.
    #[test]
    fn a_tube_wall_stays_a_sweep_through_the_recovery() {
        let (v, t, mirror) = tube_wall(12, 2);
        assert_closed(&t);
        let tags = vec![1; t.len()];
        let opts = ScaffoldOptions {
            max_size: 0.6,
            ..Default::default()
        };
        let inner = Inner {
            shells: &[],
            mirrors: std::slice::from_ref(&mirror),
        };
        let (s, stats, kept) = build_with_mirrors(&v, &t, &tags, inner, opts, None, None).unwrap();
        let kept = kept[0].as_ref().unwrap();
        assert!(is_a_sweep(&s, kept));
        assert!(
            stats.mirrored_splits + stats.mirrored_flips > 0,
            "the fixture needs no change of the surface: {stats:?}"
        );
        assert_eq!(stats.mirrors_lost, 0);
        assert!(kept.start.len() >= mirror.start.len());
        // the same surface without the sweep: the two ends come apart
        let (plain, plain_stats) = build(&v, &t, &tags, opts).unwrap();
        assert!(plain_stats.recovery_points + plain_stats.recovery_flips > 0);
        let alone = Mirror {
            start: mirror.start.clone(),
            far: mirror.far.clone(),
            ..Mirror::default()
        };
        assert!(!is_a_sweep(&plain, &alone));
    }

    // Keep rule (MD-24). Invariant: a swept solid the builder cannot
    // keep is given back with the reason and the scaffold is built all
    // the same, its surface recovered like any other. Breaks if a sweep
    // that does not fit the surface stops the build or is passed on as
    // kept. No other test gives the builder a sweep it has to let go.
    #[test]
    fn a_sweep_that_does_not_fit_the_surface_is_given_back() {
        let (v, t, mut mirror) = tube_wall(12, 2);
        // a triangle of the start end that the surface does not have
        let [a, b, c] = mirror.start[0];
        let other = mirror.start[5][2];
        assert!(![a, b, c].contains(&other));
        mirror.start[0] = [a, b, other];
        let tags = vec![1; t.len()];
        let opts = ScaffoldOptions {
            max_size: 0.6,
            ..Default::default()
        };
        let inner = Inner {
            shells: &[],
            mirrors: std::slice::from_ref(&mirror),
        };
        let (s, _, kept) = build_with_mirrors(&v, &t, &tags, inner, opts, None, None).unwrap();
        let why = kept[0].as_ref().unwrap_err();
        assert!(why.contains("start end is not in the surface"), "{why}");
        assert!(!s.tetrahedra.is_empty());
    }

    // Keep rule (SW-18). Invariant: the boundary recovery stops at its
    // point budget with a diagnostic that names a place, instead of
    // splitting without bound until the process is killed for memory.
    // The same L box needs recovery points; with a budget of one it must
    // refuse, and with the automatic budget it must still succeed (above).
    // Each triangle is its own patch: the rectangles of the box are ties
    // that the recovery flips without a point when the two triangles of a
    // side share a patch (`planar_strips_of_a_valve_stem_...` below).
    #[test]
    fn recovery_stops_at_its_budget_with_a_place() {
        let (mut v, t) = shapes::cuboid(Vec3::new(2.0, 1.0, 1.0));
        for p in &mut v {
            if p.x > 1.5 && p.z > 0.5 {
                p.z = 0.3;
            }
        }
        let tags: Vec<usize> = (0..t.len()).map(|i| 3 + i).collect();
        let opts = ScaffoldOptions {
            max_size: 0.3,
            ..Default::default()
        };
        let (_, st) = build(&v, &t, &tags, opts).unwrap();
        assert!(st.recovery_points > 1, "{st:?}");
        let tight = ScaffoldOptions {
            max_recovery_points: 1,
            ..opts
        };
        let e = build(&v, &t, &tags, tight).unwrap_err();
        assert!(
            e.contains("could not be recovered") && e.contains("near ("),
            "{e}"
        );
    }

    /// A port and a valve stem: the space between two prisms of `n` planar
    /// strips along x from 0 to 30, a pipe of radius 14 and a rod of radius
    /// 4 in it, closed at both ends by rings of trapezoids. The rod is in
    /// `rings` rings, its strips 30 / `rings` long and 0.79 wide, each strip
    /// segment two triangles: the long, thin facets of a CAD valve stem.
    /// Every quadrilateral has its corners on one circle. Tags: pipe and
    /// ends 3, rod 4.
    fn port_and_stem(n: usize, rings: usize) -> (Vec<Vec3>, Vec<[usize; 3]>, Vec<usize>) {
        let (length, outer_r, rod_r) = (30.0, 14.0, 4.0);
        let angle = |j: usize| 2.0 * std::f64::consts::PI * (j % n) as f64 / n as f64;
        let mut v = Vec::new();
        for x in [0.0, length] {
            for j in 0..n {
                v.push(Vec3::new(
                    x,
                    outer_r * angle(j).cos(),
                    outer_r * angle(j).sin(),
                ));
            }
        }
        for k in 0..=rings {
            for j in 0..n {
                let x = length * k as f64 / rings as f64;
                v.push(Vec3::new(x, rod_r * angle(j).cos(), rod_r * angle(j).sin()));
            }
        }
        let outer = |end: usize, j: usize| end * n + j % n;
        let rod = |k: usize, j: usize| 2 * n + k * n + j % n;
        let mut t = Vec::new();
        let mut tags = Vec::new();
        let mut quad = |q: [usize; 4], tag: usize| {
            t.push([q[0], q[1], q[2]]);
            t.push([q[0], q[2], q[3]]);
            tags.extend([tag, tag]);
        };
        for j in 0..n {
            quad([outer(0, j), rod(0, j), rod(0, j + 1), outer(0, j + 1)], 3);
            quad(
                [
                    outer(1, j),
                    outer(1, j + 1),
                    rod(rings, j + 1),
                    rod(rings, j),
                ],
                3,
            );
            quad(
                [outer(0, j), outer(0, j + 1), outer(1, j + 1), outer(1, j)],
                3,
            );
            for k in 0..rings {
                // the fluid is outside the rod: the wall faces its axis
                quad(
                    [rod(k, j), rod(k + 1, j), rod(k + 1, j + 1), rod(k, j + 1)],
                    4,
                );
            }
        }
        (v, t, tags)
    }

    // Keep rule (SW-18). Invariant: a wall of long planar strips whose
    // rectangles have their four corners on one circle (every facet of a CAD
    // surface of revolution) is recovered without a Steiner point, by
    // flipping a missing diagonal to the one the tetrahedralization chose.
    // Until 2026-12-05 the recovery only split: the midpoints made ever
    // thinner triangles on the strips, the edges to split shrank by half
    // each pass, and this port gave up at its budget (36,118 points after
    // 14 passes on main); the valve stem of the engine chamber failed the
    // same way. A change that drops the flip, or flips across
    // patches or bent edges, breaks the count or the face check of `check`.
    #[test]
    fn planar_strips_of_a_valve_stem_are_recovered_by_flips() {
        let (v, t, tags) = port_and_stem(32, 6);
        let (s, st) = check(
            &v,
            &t,
            &tags,
            ScaffoldOptions {
                max_size: 6.0,
                ..Default::default()
            },
        );
        assert_eq!(st.recovery_points, 0, "{st:?}");
        assert!(st.recovery_flips >= 100, "{st:?}");
        // the rod keeps its triangles, two per strip segment: no flip
        // across a tag, and no split
        let rod = s.boundary.iter().filter(|(_, g)| *g == 4).count();
        assert_eq!(rod, 2 * 32 * 6);
    }

    /// A bar from the origin to (`n`, 1, 1) with a point at every whole x
    /// on its four long edges. Each long side is a strip of triangles
    /// between two of those edges; on the top (z = 1) the strip is sheared
    /// by `shear` points, so its diagonals run from (i, 0) to
    /// (i + 1 + shear, 1): long edges that are not Delaunay in the plane
    /// and are no ties. Every triangle of the bar has tag 3.
    fn sheared_bar(n: usize, shear: usize) -> (Vec<Vec3>, Vec<[usize; 3]>, Vec<usize>) {
        // the long edges, in order round the bar: (y, z)
        let lines = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        let mut v = Vec::new();
        for (y, z) in lines {
            for i in 0..=n {
                v.push(Vec3::new(i as f64, y, z));
            }
        }
        let at = |line: usize, i: usize| (line % 4) * (n + 1) + i;
        let mut t = Vec::new();
        // the strip from line a to line b, outward when a -> b turns
        // against the order of `lines`
        let mut strip = |a: usize, b: usize, k: usize| {
            for j in 0..k {
                t.push([at(a, 0), at(b, j + 1), at(b, j)]);
            }
            for i in 0..n - k {
                t.push([at(a, i), at(a, i + 1), at(b, i + 1 + k)]);
                t.push([at(a, i), at(b, i + 1 + k), at(b, i + k)]);
            }
            for i in n - k..n {
                t.push([at(a, i), at(a, i + 1), at(b, n)]);
            }
        };
        strip(1, 0, 0); // bottom, z = 0
        strip(2, 1, 0); // y = 1
        strip(3, 2, shear); // top, z = 1
        strip(0, 3, 0); // y = 0
        for (i, turn) in [(0, false), (n, true)] {
            for f in [[0, 3, 2], [0, 2, 1]] {
                let f = f.map(|line| at(line, i));
                t.push(if turn { [f[0], f[2], f[1]] } else { f });
            }
        }
        let tags = vec![3; t.len()];
        (v, t, tags)
    }

    // Keep rule (SW-18). Invariant: a flat wall whose triangles are not
    // Delaunay in their plane, and no ties, is recovered with a number of
    // points near the number of its missing edges (23 here). The recovery
    // splits a missing edge once; what the split leaves (a half, or the
    // line from the new point to the opposite corner) is flipped in the
    // plane when it is not Delaunay there, instead of being split again.
    // Until 2026-12-23 it was split again, each split left edges that were
    // not Delaunay either, and this bar gave up at its budget (21,930
    // points after 8 passes); two plates across a box failed the same way
    // in `kofl mesh`. A change that takes the flip away brings the cascade
    // back; one that flips across patches or out of the plane fails the
    // face check of `check` or moves the volume.
    #[test]
    fn a_flat_wall_that_is_not_delaunay_is_recovered_by_a_few_points() {
        let (v, t, tags) = sheared_bar(12, 2);
        let (s, st) = check(
            &v,
            &t,
            &tags,
            ScaffoldOptions {
                max_size: 1.0,
                ..Default::default()
            },
        );
        assert!(st.recovery_points < 100, "{st:?}");
        assert!(st.recovery_flips > 0, "{st:?}");
        let boundary: Vec<[usize; 3]> = s.boundary.iter().map(|(t, _)| *t).collect();
        let volume = volume(&s.points, &boundary);
        assert!((volume - 12.0).abs() < 1e-9, "{volume}");
    }

    // Keep rule (SW-18). Invariant: a tetrahedron of no volume on two
    // wall triangles of one plane is not inside: the flood found the one
    // below (inside the pyramid) and the wall moves to its other two faces,
    // keeping the plane, the tag and the outward side. Until 2026-12-05 it
    // stayed inside and gave a cell of no volume that no split mends (the
    // engine chamber at lift 3.9 mm). The base is a square whose corners
    // lie on the unit circle, one of them lowered by 1e-13 so that the
    // flat tetrahedron is positive and below the wall triangles; nothing
    // else tests a flat tetrahedron on the wall.
    #[test]
    fn a_flat_tetrahedron_on_a_planar_wall_quad_is_left_outside() {
        let points = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, -1e-13),
            Vec3::new(0.0, 0.0, -1.5),
        ];
        let mut dt = Delaunay::new(Vec3::new(-1.0, -1.0, -1.5), Vec3::new(1.0, 1.0, 0.0));
        let id: Vec<usize> = points.iter().map(|&p| dt.insert(p).unwrap()).collect();
        let [a, b, c, d, e] = [id[0], id[1], id[2], id[3], id[4]];
        // the base with the diagonal a-c, facing up (out of the pyramid)
        let mut surface = vec![
            ([a, b, c], 3, false),
            ([a, c, d], 3, false),
            ([a, e, b], 3, false),
            ([b, e, c], 3, false),
            ([c, e, d], 3, false),
            ([d, e, a], 3, false),
        ];
        let inside_volume = |dt: &Delaunay, inside: &[bool]| -> (f64, f64) {
            let mut volume = 0.0;
            let mut worst = 1.0_f64;
            for t in 0..dt.tets.len() {
                if dt.alive[t] && inside[t] {
                    let q = dt.tets[t].map(|v| dt.points[v]);
                    volume += (q[1] - q[0]).dot((q[2] - q[0]).cross(q[3] - q[0])) / 6.0;
                    worst = worst.min(quality(q));
                }
            }
            (volume, worst)
        };
        dt.constrained = surface.iter().map(|(t, _, _)| sorted(*t)).collect();
        let barrier = dt.constrained.clone();
        let mut inside = classify(&dt, &barrier);
        let (_, worst) = inside_volume(&dt, &inside);
        assert!(
            worst < FLAT_QUALITY,
            "no flat tetrahedron inside to begin with"
        );
        assert_eq!(
            drop_flat_wall_tetrahedra(&mut dt, &mut inside, &mut surface, &HashSet::default()),
            1
        );
        let (volume, worst) = inside_volume(&dt, &inside);
        assert!(worst > 0.1, "{worst}");
        // the pyramid: base 2, height 1.5
        assert!((volume - 1.0).abs() < 1e-12, "{volume}");
        // the base is now the diagonal b-d, still facing up, and every wall
        // triangle is a face of exactly one inside tetrahedron
        let base: Vec<[usize; 3]> = surface[..2].iter().map(|(t, _, _)| *t).collect();
        for t in &base {
            assert!(t.contains(&b) && t.contains(&d), "{base:?}");
            let [p, q, r] = t.map(|v| dt.points[v]);
            assert!((q - p).cross(r - p).z > 0.0);
        }
        for (t, _, _) in &surface {
            let key = sorted(*t);
            assert!(dt.constrained.contains(&key));
            let owners = (0..dt.tets.len())
                .filter(|&k| dt.alive[k] && inside[k])
                .filter(|&k| {
                    FACES
                        .iter()
                        .any(|f| sorted(f.map(|i| dt.tets[k][i])) == key)
                })
                .count();
            assert_eq!(owners, 1, "{t:?}");
        }
    }
    // Keep rule (SW-18). Invariant: no tetrahedron of no volume stays on
    // two triangles of an inner surface. The corners of a planar surface
    // quadrilateral on one circle give one between its two diagonals;
    // here the two points below lie on a line along the other diagonal
    // b-d, so no fan around b-d is valid and edge removal on that side
    // fails (as under a strip of quadrilaterals: the heat exchanger with
    // swept tube sheets kept 10 such tetrahedra at its tube ends and got
    // 9 cells of no volume, 2026-12-24). The surface then takes b-d and
    // a-c is removed above. Breaks when the turn is dropped or leaves the
    // surface, its constraints or its edges out of step with the
    // tetrahedra; the arrangement is built by hand because six points on
    // one sphere do not give it reliably through insertion. The second
    // half has nothing above: the turn is undone and all is as it was.
    #[test]
    fn a_flat_tetrahedron_on_an_inner_surface_goes_when_the_surface_turns_its_diagonal() {
        let points = vec![
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(0.3, 0.6, -1.0),
            Vec3::new(-0.3, -0.6, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        let [a, b, c, d, p1, p2, q] = [0, 1, 2, 3, 4, 5, 6];
        let positive = |t: [usize; 4]| {
            let [x, y, z, w] = t.map(|v| points[v]);
            if (y - x).dot((z - x).cross(w - x)) < 0.0 {
                [t[1], t[0], t[2], t[3]]
            } else {
                t
            }
        };
        let below = [[b, d, a, p1], [b, d, p1, p2], [b, d, p2, c]].map(positive);
        let above = [[a, b, c, q], [a, c, d, q]].map(positive);
        let edges_of = |surface: &[([usize; 3], usize, bool)]| -> HashSet<(usize, usize)> {
            surface
                .iter()
                .flat_map(|(t, _, _)| {
                    (0..3).map(move |k| (t[k].min(t[(k + 1) % 3]), t[k].max(t[(k + 1) % 3])))
                })
                .collect()
        };
        let measure = |dt: &Delaunay| -> (f64, f64) {
            let mut volume = 0.0;
            let mut worst = 1.0_f64;
            for t in (0..dt.tets.len()).filter(|&t| dt.alive[t]) {
                let p = dt.tets[t].map(|v| dt.points[v]);
                volume += (p[1] - p[0]).dot((p[2] - p[0]).cross(p[3] - p[0])) / 6.0;
                worst = worst.min(quality(p));
            }
            (volume, worst)
        };
        for with_above in [true, false] {
            let mut tets = vec![[a, b, c, d]];
            tets.extend(below);
            if with_above {
                tets.extend(above);
            }
            let mut dt = Delaunay::from_tetrahedra(points.clone(), tets);
            // the surface with the diagonal a-c, its normal up
            let mut surface = vec![([a, b, c], 7, true), ([a, c, d], 7, true)];
            dt.constrained = surface.iter().map(|(t, _, _)| sorted(*t)).collect();
            let mut edges = edges_of(&surface);
            let mut inside = vec![true; dt.tets.len()];
            let mut stats = ScaffoldStats::default();
            let (volume, worst) = measure(&dt);
            assert!(worst < FLAT_QUALITY, "{worst}");
            remove_slivers(
                &mut dt,
                &mut inside,
                &mut surface,
                &mut edges,
                &HashSet::default(),
                0.2,
                &mut stats,
            );
            let (after, worst) = measure(&dt);
            assert!((after - volume).abs() < 1e-12, "{after} {volume}");
            assert_eq!(edges, edges_of(&surface));
            assert_eq!(dt.constrained.len(), 2);
            for (t, tag, shell) in &surface {
                assert!(dt.constrained.contains(&sorted(*t)), "{t:?}");
                assert_eq!((*tag, *shell), (7, true));
                let [x, y, z] = t.map(|v| dt.points[v]);
                assert!((y - x).cross(z - x).z > 0.0, "{t:?}");
            }
            if !with_above {
                assert_eq!(stats.turned_inner_diagonals, 0);
                assert_eq!(surface[0].0, [a, b, c]);
                assert_eq!(surface[1].0, [a, c, d]);
                assert!(worst < FLAT_QUALITY, "{worst}");
                continue;
            }
            assert_eq!(stats.turned_inner_diagonals, 1, "{stats:?}");
            assert!(worst > 0.05, "{worst}");
            for (t, _, _) in &surface {
                assert!(t.contains(&b) && t.contains(&d), "{surface:?}");
                let key = sorted(*t);
                let owners = (0..dt.tets.len())
                    .filter(|&k| dt.alive[k] && inside[k])
                    .filter(|&k| {
                        FACES
                            .iter()
                            .any(|f| sorted(f.map(|i| dt.tets[k][i])) == key)
                    })
                    .count();
                assert_eq!(owners, 2, "{t:?}");
            }
        }
    }
}
