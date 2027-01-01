//! The columns of layer cells between the outer cut and the wall.
//!
//! 1. **Tops.** The wall faces of the cut at the outer surface are the tops
//!    of the columns, so the layers fit the background mesh by construction.
//! 2. **Feet.** Every corner of a top gets a foot on the wall, its closest
//!    point. Over a convex edge many corners share the edge as their foot:
//!    the columns fan out around it, as many as the outer surface needs. In
//!    an inner corner the closest points of two neighbours lie far apart on
//!    the two walls; there the feet slide along the walls into the corner
//!    (a spring network on the tops with the top edges as rest lengths, held
//!    back to the closest points over one stack thickness), so that the
//!    columns cover the whole wall. A corner on a boundary of the mesh keeps
//!    its foot in that boundary.
//! 3. **Sharp edges.** Where the wall between two feet bends, the point of
//!    the edge is put between them (the crossing of the two wall planes and
//!    of the boundary, checked to lie on the wall); a top whose feet lie on
//!    several sides of an edge or corner is split along it. The wall faces
//!    keep every sharp edge of the body.
//! 4. **Columns.** Small pieces join a neighbour on the same side of the
//!    edges. Each column gets `count` cells between its top and its wall
//!    face, their corners on the straight lines from the feet to the tops,
//!    at the same fractions everywhere: over a flat wall, in an inner
//!    corner and around an edge alike the layers keep their distances.
//!    Where all feet lie on one edge the column has no wall face, its
//!    innermost cell is a wedge that ends on the edge.

use super::cleave::{Cleft, Halves, bisector, cleave, halves};
use super::inner::{Inner, WallFace};
use super::solid::{Below, Mended, Side, Under, mend, sink};
use super::thickness::{Thickness, longest, widest};
use super::unfold::{Turned, unfold};
use super::{LayerOptions, WallBody};
use crate::builder::MeshBuilder;
use crate::cut::{Face, sym_eigen3};
use crate::geometry::{add, cross, dot, norm, polygon_area_centroid, scale, sub};
use crate::{Geometry, Mesh};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};

type P3 = [f64; 3];

/// Two wall normals that open more than this (25°) are the two sides of an
/// edge.
pub(super) const EDGE_COS: f64 = 0.906_307_787_036_65;
/// Side faces of a column stay apart where the line of their feet turns by
/// more than this (1°).
const FOOT_COS: f64 = 0.999_847_695_156_391;
/// Feet that lie off one plane by less than this part of the height of the
/// first cell are flat.
const FLAT: f64 = 0.05;
/// A face between two layers that lies off one plane by more than this part
/// of the height of the cell above it stays in pieces.
const BENT: f64 = 0.5;
/// A spike of a wall face narrower than this part of the first cell closes.
const SPIKE: f64 = 0.1;
/// The wall between two feet may leave their chord by this fraction of its
/// length (an arc of about 18°) before a point is put in between.
const BEND: f64 = 0.04;
/// Feet closer to an edge of the body than this part of the width of their
/// column and of the stack move onto it.
const HUG: f64 = 0.2;
/// Most passes over the cells that wrap round an edge.
const CLEAVE: usize = 4;
/// Feet closer than this part of the full stack are one.
const SNAP: f64 = 3e-3;

/// A corner of the tops: the point on the outer surface, its foot on the
/// wall.
#[derive(Debug, Clone)]
struct Corner {
    /// Point on the outer surface.
    x: P3,
    /// Foot on the wall.
    p: P3,
    /// Outward wall normal at the foot.
    n: P3,
    /// Point in the cut mesh (`u32::MAX`: a new one).
    id: u32,
    /// Without a stack the foot is the point itself.
    flat: bool,
    /// Unit normals of the mesh boundaries it lies on (orthogonal).
    planes: Vec<P3>,
}

/// An edge between two tops, or of a top on a mesh boundary.
#[derive(Debug, Clone)]
struct Edge {
    a: u32,
    b: u32,
    /// Faces of the cut mesh, other than tops, along the edge.
    faces: Vec<u32>,
    /// The mesh boundary it lies on.
    boundary: Option<u32>,
    /// Corners put in between, from `a` to `b`.
    mid: Vec<u32>,
}

/// A piece of a top: a ring of corners, turned as the wall face it was
/// (normal into the body).
#[derive(Debug, Clone)]
struct Piece {
    ring: Vec<u32>,
    /// The top it is a part of.
    top: u32,
    /// Cell above.
    owner: u32,
    /// Body.
    body: usize,
    /// Mean of its bottom and top area.
    area: f64,
    /// Unit normal of its foot, out of the wall; where the foot is a line
    /// the mean direction of its corners from their feet.
    normal: P3,
    /// Its foot is a line or point (no wall face).
    line: bool,
    /// All its corners sit on the wall.
    flat: bool,
    /// Area of a cell of the background across the wall there.
    size: f64,
}

/// Why the columns could not be made: the reason and the places (centre,
/// extent along x, y and z) where a thinner stack may help; none: it cannot.
#[derive(Debug)]
pub(super) struct Fault {
    pub what: String,
    pub places: Vec<(P3, P3)>,
    /// In the layers inside a solid body.
    pub inside: bool,
}

impl From<String> for Fault {
    fn from(what: String) -> Self {
        Self {
            what,
            places: Vec::new(),
            inside: false,
        }
    }
}

impl From<&str> for Fault {
    fn from(what: &str) -> Self {
        what.to_string().into()
    }
}

/// What the columns look like, for the log and the report.
#[derive(Debug, Clone, Default)]
pub(super) struct ColumnReport {
    pub tops: usize,
    pub split: usize,
    pub columns: usize,
    pub joined: usize,
    pub wedges: usize,
    pub inner_corners: usize,
    pub chamfered: usize,
    pub flat_tops: usize,
    pub cleft: usize,
    /// Solid cells merged with a neighbour, and those that found none.
    pub solid_merged: usize,
    pub solid_failed: usize,
}

#[derive(Clone)]
pub(super) struct Grown {
    pub mesh: Mesh,
    /// The cell of the outer cut every cell of the background part comes
    /// from, the largest part of a merged one.
    pub origin: Vec<u32>,
    /// The other parts of the merged solid cells; `None` without solid
    /// cells.
    pub merged: Option<Vec<(u32, Vec<u32>)>>,
    /// 0 for a cell of the background, else the layer counted from the
    /// wall.
    pub layer: Vec<u16>,
    /// Cell above the column for a layer cell, itself for the others.
    pub above: Vec<u32>,
    /// Column of every layer cell, `u32::MAX` else.
    pub column: Vec<u32>,
    /// Foot, direction and height of the stack of every column (means over
    /// its corners).
    pub feet: Vec<(P3, P3, f64)>,
    /// Half the width of every column.
    pub reach: Vec<P3>,
    /// The first cell of the layers inside solid bodies, and foot,
    /// direction, depth and half the width of each of their stacks.
    pub inner_start: usize,
    /// The first solid cell of the cut; those of the cut end with them.
    pub solid_start: usize,
    pub inner_feet: Vec<(P3, P3, f64, P3)>,
    pub geo: Geometry,
    pub report: ColumnReport,
}

pub(super) fn unit(v: P3) -> Option<P3> {
    let l = norm(v);
    (l > 0.0 && l.is_finite()).then(|| scale(v, 1.0 / l))
}

/// The point nearest to `x0` on the planes `(point, normal)` (least squares
/// where they do not meet, eigenvalues below 1e-3 of the largest dropped).
pub(super) fn meet(planes: &[(P3, P3)], x0: P3) -> P3 {
    let mut a = [[0.0f64; 3]; 3];
    let mut b = [0.0f64; 3];
    for (p, n) in planes {
        let r = dot(*n, sub(*p, x0));
        for i in 0..3 {
            b[i] += n[i] * r;
            for j in 0..3 {
                a[i][j] += n[i] * n[j];
            }
        }
    }
    let (lam, vec) = sym_eigen3(a);
    let lmax = lam.iter().fold(0.0f64, |a, &b| a.max(b));
    let mut x = x0;
    for j in 0..3 {
        if lam[j] > 1e-3 * lmax {
            let v = [vec[0][j], vec[1][j], vec[2][j]];
            x = add(x, scale(v, dot(v, b) / lam[j]));
        }
    }
    x
}

/// Takes the parts of `v` along the orthonormal `planes` out.
pub(super) fn within(v: P3, planes: &[P3]) -> P3 {
    planes.iter().fold(v, |v, n| sub(v, scale(*n, dot(v, *n))))
}

/// The wall as the columns see it.
struct Wall<'a> {
    body: &'a dyn WallBody,
    /// A length that is small against the stack.
    eps: f64,
}

impl Wall<'_> {
    fn distance(&self, x: P3) -> f64 {
        self.body
            .closest(x)
            .map_or(f64::INFINITY, |c| norm(sub(x, c.point)))
    }

    /// The wall point nearest to `x`, within the mesh boundaries `planes`
    /// through `x`, and the wall normal there.
    fn foot(&self, x: P3, planes: &[P3]) -> Option<(P3, P3)> {
        let c = self.body.closest(x)?;
        let off = planes
            .iter()
            .map(|n| dot(*n, sub(c.point, x)).abs())
            .fold(0.0, f64::max);
        if off <= self.eps {
            // (exactly in the boundary)
            let p = add(x, within(sub(c.point, x), planes));
            return Some((p, c.normal));
        }
        let mut y = x;
        let mut n = c.normal;
        for _ in 0..40 {
            let c = self.body.closest(y)?;
            let d = sub(y, c.point);
            let l = norm(d);
            n = c.normal;
            if l <= 1e-3 * self.eps {
                break;
            }
            // the signed distance and its gradient in the boundary
            let g = if dot(d, c.normal) >= 0.0 || self.body.value(y) > 0.0 {
                (l, scale(d, 1.0 / l))
            } else {
                (-l, scale(d, -1.0 / l))
            };
            let gt = within(g.1, planes);
            let g2 = dot(gt, gt);
            if g2 < 0.03 {
                return None;
            }
            y = sub(y, scale(gt, g.0 / g2));
        }
        (self.distance(y) <= self.eps).then_some((y, n))
    }

    /// The wall between the feet of `a` and `b`: the fractions along the
    /// top edge and the wall points to put in between.
    fn between(&self, a: &Corner, b: &Corner, planes: &[P3], depth: usize) -> Vec<(f64, P3, P3)> {
        let e = sub(b.p, a.p);
        let l = norm(e);
        if l <= self.eps {
            return Vec::new();
        }
        let at = |t: f64| add(a.p, scale(e, t));
        let bend = [0.25, 0.5, 0.75]
            .iter()
            .map(|&t| self.distance(at(t)))
            .fold(0.0, f64::max);
        if bend <= BEND * l {
            return Vec::new();
        }
        let xe = sub(b.x, a.x);
        let xat = |s: f64| add(a.x, scale(xe, s));
        // the two walls the chord leaves and reaches
        if let (Some((pa, na)), Some((pb, nb))) = (self.facing(at(0.08)), self.facing(at(0.92)))
            && dot(na, nb) < EDGE_COS
        {
            let mut pl = vec![(pa, na), (pb, nb)];
            for n in planes {
                pl.push((a.p, *n));
            }
            let mut c = meet(&pl, xat(0.5));
            let mut n = unit(add(na, nb)).unwrap_or(na);
            // the edge ends before it comes here (an inner corner that runs
            // out on a third wall): its end, a corner of the body
            if self.distance(c) > 1e-4 * l
                && let Some(q) = self.body.closest(c)
                && pl
                    .iter()
                    .all(|(p, n)| dot(*n, sub(q.point, *p)).abs() <= 1e-4 * l)
            {
                c = q.point;
                n = unit(sub(xat(0.5), c)).unwrap_or(n);
            }
            if self.distance(c) <= 1e-4 * l
                && norm(sub(c, a.p)) > 1e-3 * l
                && norm(sub(c, b.p)) > 1e-3 * l
            {
                let g = |x: P3| dot(sub(na, nb), sub(x, c));
                let (ga, gb) = (g(a.x), g(b.x));
                let s = if ga != gb { ga / (ga - gb) } else { 0.5 };
                let s = if s.is_finite() {
                    s.clamp(0.1, 0.9)
                } else {
                    0.5
                };
                return self.halves(a, b, planes, depth, (s, c, n));
            }
        }
        if depth == 0 {
            return Vec::new();
        }
        // no edge the two walls share: halve
        let Some((p, n)) = self.foot(at(0.5), planes) else {
            return Vec::new();
        };
        self.halves(a, b, planes, depth, (0.5, p, n))
    }

    /// The wall between `a` and `b` over the point `mid` in between.
    fn halves(
        &self,
        a: &Corner,
        b: &Corner,
        planes: &[P3],
        depth: usize,
        mid: (f64, P3, P3),
    ) -> Vec<(f64, P3, P3)> {
        let (s0, p, n) = mid;
        if depth == 0 {
            return vec![mid];
        }
        let c = Corner {
            x: add(a.x, scale(sub(b.x, a.x), s0)),
            p,
            n,
            id: u32::MAX,
            flat: false,
            planes: Vec::new(),
        };
        let mut out: Vec<(f64, P3, P3)> = self
            .between(a, &c, planes, depth - 1)
            .into_iter()
            .map(|(s, p, n)| (s0 * s, p, n))
            .collect();
        out.push(mid);
        out.extend(
            self.between(&c, b, planes, depth - 1)
                .into_iter()
                .map(|(s, p, n)| (s0 + (1.0 - s0) * s, p, n)),
        );
        out
    }

    /// The wall point nearest to `x` and the direction of the wall that
    /// faces `x` there: at an edge of the body, where the wall has two
    /// normals, the one towards `x`.
    fn facing(&self, x: P3) -> Option<(P3, P3)> {
        let c = self.body.closest(x)?;
        let d = sub(x, c.point);
        let n = unit(d).filter(|_| norm(d) > 1e2 * self.eps).map(|n| {
            if self.body.value(x) < 0.0 {
                scale(n, -1.0)
            } else {
                n
            }
        });
        Some((c.point, n.unwrap_or(c.normal)))
    }
}

/// The other face of cell `c` along the directed edge `(u, v)` of its
/// outward rings, not `from`.
fn other_face(mesh: &Mesh, c: usize, from: usize, u: u32, v: u32) -> Option<(usize, bool)> {
    mesh.cell_face_iter(c).find(|&(f, nb)| {
        f != from && {
            let r = mesh.face(f);
            let k = r.len();
            let (p, q) = if nb { (v, u) } else { (u, v) };
            (0..k).any(|i| r[i] == p && r[(i + 1) % k] == q)
        }
    })
}

/// Places (centre, extent along x, y and z) where the columns are left as
/// they come: a mesh with a fault there is made again without the changes
/// that only make the cells better, before its stacks are thinned. Where the
/// only fault is a tangled cell, the feet still move onto the edges of the
/// wall at first: that keeps the areas of the wall exact.
#[derive(Debug, Clone)]
pub(super) struct Calm {
    places: Vec<(P3, P3)>,
    /// The places where the feet stay off the edges too.
    bare: Vec<(P3, P3)>,
    /// Whether tangled cells are the only fault of the round.
    pub(super) tangled: bool,
    /// The round from which on stacks are thinned at once.
    last: usize,
}

impl Calm {
    pub(super) fn new(rounds: usize) -> Self {
        Self {
            places: Vec::new(),
            bare: Vec::new(),
            tangled: false,
            last: rounds.saturating_sub(5),
        }
    }

    fn within(places: &[(P3, P3)], x: P3) -> bool {
        places
            .iter()
            .any(|(c, r)| (0..3).all(|i| (x[i] - c[i]).abs() <= r[i]))
    }

    fn has(&self, x: P3) -> bool {
        Self::within(&self.places, x)
    }

    fn bare(&self, x: P3) -> bool {
        Self::within(&self.bare, x)
    }

    /// Whether the columns at a fault in `round` at `x` can still be left more
    /// as they come; it goes to `new` then, with the extent `r`.
    pub(super) fn new_at(&self, round: usize, x: P3, r: P3, new: &mut Vec<(P3, P3)>) -> bool {
        let first = round < self.last && !self.bare(x);
        if first {
            new.push((x, r));
        }
        first
    }

    pub(super) fn add(&mut self, new: Vec<(P3, P3)>) {
        let second = |p: &&(P3, P3)| !self.tangled || self.has(p.0);
        let bare: Vec<_> = new.iter().filter(second).copied().collect();
        self.bare.extend(bare);
        self.places.extend(new);
    }
}

struct Builder<'a> {
    mesh: &'a Mesh,
    thickness: &'a Thickness,
    wall: Wall<'a>,
    opt: &'a LayerOptions,
    calm: &'a Calm,
    full: f64,
    /// Centroids of the cells of the cut.
    centroid: Vec<P3>,
    corners: Vec<Corner>,
    edges: Vec<Edge>,
    /// Edge and direction of every ring position of every top.
    top_edges: Vec<Vec<(u32, bool)>>,
    /// (face, body) of every top.
    tops: Vec<(usize, usize)>,
    report: ColumnReport,
}

/// Grows the columns: `mesh` is the cut at the outer surface, `first_wall`
/// the index of its first wall boundary, `cell_size` the area across a
/// direction of the background cell of a cell of `mesh`.
/// With `below` the mesh holds the solid cells under the tops too.
pub(super) fn grow(
    mesh: Mesh,
    body: &dyn WallBody,
    first_wall: usize,
    below: Option<&Below>,
    thickness: &Thickness,
    (opt, calm): (&LayerOptions, &Calm),
    cell_size: &(dyn Fn(usize, P3) -> f64 + Sync),
) -> Result<Grown, Fault> {
    let mut mesh = mesh;
    // the cell of the first mesh every cell comes from
    let mut origin: Vec<u32> = (0..mesh.n_cells as u32).collect();
    let n0 = mesh.n_cells;
    let mut side = below.map(|s| Side::new(&mesh, s));
    for pass in 0.. {
        let mut b = Builder::new(&mesh, body, thickness, opt, calm);
        b.collect(first_wall)?;
        b.feet()?;
        b.slide();
        b.snap();
        b.hug();
        b.bends();
        b.snap();
        let pieces = b.split(below.is_none(), &|c, n| cell_size(origin[c] as usize, n))?;
        if pass < CLEAVE {
            let cut = b.wrapped(first_wall, &pieces);
            if !cut.is_empty() {
                let Cleft {
                    mesh: m,
                    from,
                    inserted,
                } = cleave(&mesh, cut)?;
                if let Some(s) = &mut side {
                    s.insert(&inserted);
                }
                origin.extend(from.iter().map(|&c| origin[c as usize]).collect::<Vec<_>>());
                mesh = m;
                continue;
            }
        }
        let group = b.join(&pieces);
        let under = side.as_ref().map(|s| s.under(&mesh, &b.tops, &origin));
        let mut g = b.build(first_wall, &pieces, &group, under.as_ref())?;
        g.report.cleft = mesh.n_cells - n0;
        for c in g
            .origin
            .iter_mut()
            .chain(g.merged.iter_mut().flatten().flat_map(|(_, v)| v))
        {
            *c = origin[*c as usize];
        }
        return Ok(g);
    }
    Err("the cut cells round the edges of the body".into())
}

impl<'a> Builder<'a> {
    fn new(
        mesh: &'a Mesh,
        body: &'a dyn WallBody,
        thickness: &'a Thickness,
        opt: &'a LayerOptions,
        calm: &'a Calm,
    ) -> Self {
        Self {
            mesh,
            thickness,
            wall: Wall {
                body,
                eps: 1e-7 * thickness.full,
            },
            opt,
            calm,
            full: thickness.full,
            centroid: Geometry::compute(mesh).cell_centroid,
            corners: Vec::new(),
            edges: Vec::new(),
            top_edges: Vec::new(),
            tops: Vec::new(),
            report: ColumnReport::default(),
        }
    }
}

impl Builder<'_> {
    /// The tops, their corners and edges.
    fn collect(&mut self, first_wall: usize) -> Result<(), Fault> {
        let m = self.mesh;
        let ni = m.n_interior_faces();
        let mut local: HashMap<u32, u32> = HashMap::new();
        let start = m.boundaries[first_wall].start;
        for (k, bd) in m.boundaries.iter().enumerate().skip(first_wall) {
            for f in bd.range() {
                self.tops.push((f, k - first_wall));
                for &n in m.face(f) {
                    local.entry(n).or_insert_with(|| {
                        self.corners.push(Corner {
                            x: m.points[n as usize],
                            p: m.points[n as usize],
                            n: [0.0; 3],
                            id: n,
                            flat: false,
                            planes: Vec::new(),
                        });
                        (self.corners.len() - 1) as u32
                    });
                }
            }
        }
        self.report.tops = self.tops.len();
        self.top_edges = self
            .tops
            .iter()
            .map(|&(f, _)| vec![(u32::MAX, false); m.face(f).len()])
            .collect();
        for t in 0..self.tops.len() {
            let f = self.tops[t].0;
            let ring = m.face(f);
            let k = ring.len();
            for i in 0..k {
                if self.top_edges[t][i].0 != u32::MAX {
                    continue;
                }
                let (u, v) = (ring[i], ring[(i + 1) % k]);
                let e = self.edges.len() as u32;
                let mut faces = Vec::new();
                let mut boundary = None;
                let (mut c, mut from) = (m.owner[f] as usize, f);
                // round the edge through the cells to the next top
                loop {
                    let Some((h, nb)) = other_face(m, c, from, v, u) else {
                        return Err(self.fault(
                            "a cell of the outer cut is not closed",
                            &[u, v],
                            f,
                        ));
                    };
                    if h >= start {
                        let q = h - start;
                        let r = m.face(h);
                        // (`other_face` found the edge in this ring)
                        for j in 0..r.len() {
                            if r[j] == v && r[(j + 1) % r.len()] == u {
                                self.top_edges[q][j] = (e, false);
                            }
                        }
                        break;
                    }
                    faces.push(h as u32);
                    if h >= ni {
                        boundary = m.boundary_of(h).map(|b| b as u32);
                        break;
                    }
                    c = if nb { m.owner[h] } else { m.neighbour[h] } as usize;
                    from = h;
                    if faces.len() > 64 {
                        return Err(self.fault(
                            "an edge of the outer cut does not close",
                            &[u, v],
                            f,
                        ));
                    }
                }
                self.top_edges[t][i] = (e, true);
                let (a, b) = (local[&u], local[&v]);
                if let Some(&h) = faces.last().filter(|_| boundary.is_some()) {
                    let (s, _) = polygon_area_centroid(&m.points, m.face(h as usize));
                    if let Some(n) = unit(s) {
                        for w in [a, b] {
                            let pl = &mut self.corners[w as usize].planes;
                            let r = within(n, pl);
                            if let Some(r) = unit(r).filter(|_| norm(r) > 0.05) {
                                pl.push(r);
                            }
                        }
                    }
                }
                self.edges.push(Edge {
                    a,
                    b,
                    faces,
                    boundary,
                    mid: Vec::new(),
                });
            }
        }
        Ok(())
    }

    /// A fault at the points of the cut mesh on its face `f`.
    fn fault(&self, what: &str, points: &[u32], f: usize) -> Fault {
        let r = self.mesh.face(f);
        let x = |i: u32| self.mesh.points[i as usize];
        let sides: Vec<P3> = (0..r.len())
            .map(|i| sub(x(r[i]), x(r[(i + 1) % r.len()])))
            .collect();
        let size = scale(longest(&sides), 1.5);
        Fault {
            what: format!("{what} at {:?}", points.first().map(|&i| x(i))),
            places: points.iter().map(|&i| (x(i), size)).collect(),
            inside: false,
        }
    }

    /// The closest wall point of every corner.
    fn feet(&mut self) -> Result<(), Fault> {
        let wall = &self.wall;
        let tiny = 1e-6 * self.full;
        let full = self.full;
        let lost: Vec<P3> = self
            .corners
            .par_iter_mut()
            .filter_map(|c| {
                let Some((p, n)) = wall.foot(c.x, &c.planes) else {
                    return Some(c.x);
                };
                c.flat = norm(sub(c.x, p)) <= tiny;
                c.p = if c.flat { c.x } else { p };
                c.n = n;
                None
            })
            .collect();
        let Some(x) = lost.first() else {
            return Ok(());
        };
        Err(Fault {
            what: format!(
                "no foot on the body for the layer corner at {x:?} within the boundary of the \
                 mesh"
            ),
            places: lost.iter().map(|&x| (x, [full; 3])).collect(),
            inside: false,
        })
    }

    /// Slides the feet into the inner corners.
    fn slide(&mut self) {
        let nc = self.corners.len();
        // inner corner between the ends of an edge: their feet lie much
        // farther apart than they do; an end close to the corner line gets
        // its foot on it
        let mut fixed = vec![false; nc];
        let mut active = false;
        for e in &self.edges {
            let (a, b) = (e.a as usize, e.b as usize);
            let (ca, cb) = (&self.corners[a], &self.corners[b]);
            if ca.flat || cb.flat {
                continue;
            }
            let l = norm(sub(ca.x, cb.x));
            let d = norm(sub(ca.p, cb.p));
            let t = norm(sub(ca.x, ca.p)).min(norm(sub(cb.x, cb.p)));
            if d <= 1.2 * l + 0.2 * t {
                continue;
            }
            active = true;
            self.report.inner_corners += 1;
            let (na, nb) = (ca.n, cb.n);
            if dot(na, nb) > EDGE_COS {
                continue;
            }
            // where along the edge both walls are equally far
            let g = |x: P3| dot(na, sub(x, ca.p)) - dot(nb, sub(x, cb.p));
            let (ga, gb) = (g(ca.x), g(cb.x));
            let s = ga / (ga - gb);
            let end = if s < 0.25 {
                a
            } else if s > 0.75 {
                b
            } else {
                continue;
            };
            if fixed[end] {
                continue;
            }
            let c = &self.corners[end];
            let mut pl = vec![(ca.p, na), (cb.p, nb)];
            for n in &c.planes {
                pl.push((c.x, *n));
            }
            let p = meet(&pl, c.x);
            if self.wall.distance(p) <= 1e-3 * t && norm(sub(p, c.x)) < 3.0 * t {
                fixed[end] = true;
                self.corners[end].p = p;
            }
        }
        if !active || self.opt.slide == 0 {
            return;
        }
        let mut nb: Vec<Vec<(u32, f64)>> = vec![Vec::new(); nc];
        for e in &self.edges {
            let (a, b) = (e.a as usize, e.b as usize);
            let l = norm(sub(self.corners[a].x, self.corners[b].x));
            nb[a].push((e.b, l));
            nb[b].push((e.a, l));
        }
        let home: Vec<P3> = self.corners.iter().map(|c| c.p).collect();
        let lref: Vec<f64> = nb
            .iter()
            .map(|v| v.iter().map(|x| x.1).sum::<f64>() / v.len().max(1) as f64)
            .collect();
        for _ in 0..self.opt.slide {
            let cs = &self.corners;
            let next: Vec<Option<(P3, P3)>> = (0..nc)
                .into_par_iter()
                .map(|i| {
                    let c = &cs[i];
                    if fixed[i] || c.flat {
                        return None;
                    }
                    let (mut f, mut w, mut pull) = ([0.0; 3], 0.0, false);
                    for &(j, l) in &nb[i] {
                        let o = &cs[j as usize];
                        let wt = 1.0 / l.max(0.1 * lref[i]);
                        w += wt;
                        let dp = sub(o.p, c.p);
                        let dx = sub(o.x, c.x);
                        if norm(dp) > 1.05 * l {
                            pull = true;
                            f = add(f, scale(sub(dp, dx), wt));
                        }
                    }
                    let u = sub(c.p, home[i]);
                    if !pull && u == [0.0; 3] {
                        return None;
                    }
                    let t = norm(sub(c.x, home[i]));
                    let k = (lref[i] / t).powi(2).min(4.0);
                    let step = scale(sub(scale(f, 1.0 / w), scale(u, k)), 0.7 / (1.0 + k));
                    // along the wall and within the boundaries
                    let step = within(sub(step, scale(c.n, dot(step, c.n))), &c.planes);
                    let mut q = add(c.p, step);
                    let du = sub(q, home[i]);
                    let lu = norm(du);
                    if lu > t {
                        q = add(home[i], scale(du, t / lu));
                    }
                    let (q, n) = foot_near(&self.wall, q, &c.planes)?;
                    Some((q, n))
                })
                .collect();
            let mut moved = 0.0f64;
            for (c, n) in self.corners.iter_mut().zip(next) {
                if let Some((p, n)) = n {
                    moved = moved.max(norm(sub(p, c.p)));
                    c.p = p;
                    c.n = n;
                }
            }
            if moved < 1e-3 * self.full {
                break;
            }
        }
    }

    /// Feet closer than a small part of the stack become one: the one most
    /// corners share, a corner or edge of the body.
    fn snap(&mut self) {
        let mut count: HashMap<[u64; 3], u32> = HashMap::new();
        let bits = |p: P3| p.map(|v| (v + 0.0).to_bits());
        for c in &self.corners {
            *count.entry(bits(c.p)).or_insert(0) += 1;
        }
        let mut order: Vec<usize> = (0..self.corners.len()).collect();
        order.sort_by_key(|&i| {
            let c = &self.corners[i];
            (!c.flat, std::cmp::Reverse(count[&bits(c.p)]), i)
        });
        let mut places = Places::new(SNAP * self.full);
        let feet: Vec<P3> = self.corners.iter().map(|c| c.p).collect();
        for i in order {
            if let Some(j) = places.find(feet[i], &feet) {
                if !self.corners[i].flat {
                    self.corners[i].p = feet[j as usize];
                }
            } else {
                places.put(feet[i], i as u32);
            }
        }
    }

    /// Moves feet that stand close to an edge or a corner of the body onto
    /// it: a top with such a foot leaves a sliver of the wall behind the edge,
    /// and joined with the wall on the other side it cuts the edge off.
    fn hug(&mut self) {
        // (onto an edge, then along it into a corner)
        for _ in 0..2 {
            let moves: Vec<Vec<(u32, f64, P3)>> = (0..self.tops.len())
                .into_par_iter()
                .map(|t| self.hugged(&self.ring(t)))
                .collect();
            let mut best: Vec<Option<(f64, P3)>> = vec![None; self.corners.len()];
            for (i, d, q) in moves.into_iter().flatten() {
                let b = &mut best[i as usize];
                if b.is_none_or(|(e, _)| d < e) {
                    *b = Some((d, q));
                }
            }
            let mut some = false;
            for (c, b) in self.corners.iter_mut().zip(best) {
                if let Some((_, q)) = b {
                    c.p = q;
                    some = true;
                }
            }
            if !some {
                break;
            }
        }
    }

    /// The feet of a ring close to an edge of the wall under it: corner,
    /// distance and the point on the edge.
    fn hugged(&self, ring: &[u32]) -> Vec<(u32, f64, P3)> {
        let k = ring.len();
        let c = |i: usize| &self.corners[ring[i % k] as usize];
        if (0..k).any(|i| c(i).flat) {
            return Vec::new();
        }
        // the walls under the ring, one of each direction
        let mut walls: Vec<(P3, P3)> = Vec::new();
        let mut size = 0.0;
        for i in 0..k {
            let (a, b) = (c(i).p, c(i + 1).p);
            size += norm(sub(a, b));
            for t in [0.02, 0.5, 0.98] {
                if let Some(w) = self.wall.body.closest(add(a, scale(sub(b, a), t)))
                    && walls.iter().all(|v| dot(v.1, w.normal) < EDGE_COS)
                {
                    walls.push((w.point, w.normal));
                }
            }
        }
        if walls.len() < 2 {
            return Vec::new();
        }
        // (the side of a square of the same girth)
        let size = 0.25 * size;
        let tol = (1e-4 * size).max(self.wall.eps);
        // whether the wall `w` really ends at `q` on the wall `v`: over a
        // round wall its plane also meets `v` beside the edge
        let ends = |q: P3, v: P3, w: P3| {
            let step = 1e-2 * size;
            unit(cross(cross(v, w), w)).is_none_or(|d| {
                [step, -step]
                    .iter()
                    .any(|&s| self.wall.distance(add(q, scale(d, s))) <= 0.1 * step)
            })
        };
        let mut out = Vec::new();
        for &i in ring {
            let c = &self.corners[i as usize];
            if self.calm.bare(c.x) {
                continue;
            }
            let far = HUG * size.min(norm(sub(c.x, c.p)));
            let (on, off): (Vec<_>, Vec<_>) = walls
                .iter()
                .copied()
                .partition(|(p, n)| dot(*n, sub(c.p, *p)).abs() <= tol);
            let mut best: Option<(f64, P3)> = None;
            for w in off {
                if dot(w.1, sub(c.p, w.0)).abs() > far {
                    continue;
                }
                let mut pl = on.clone();
                pl.push(w);
                pl.extend(c.planes.iter().map(|n| (c.p, *n)));
                let q = meet(&pl, c.p);
                let d = norm(sub(q, c.p));
                let there = pl.iter().all(|(p, n)| dot(*n, sub(q, *p)).abs() <= tol);
                if d <= far
                    && there
                    && best.is_none_or(|b| d < b.0)
                    && self.wall.distance(q) <= tol
                    && on.iter().all(|v| ends(q, v.1, w.1))
                {
                    best = Some((d, q));
                }
            }
            if let Some((d, q)) = best {
                out.push((i, d, q));
            }
        }
        out
    }

    /// Puts the points of the wall between two feet where it bends.
    fn bends(&mut self) {
        let found: Vec<Vec<(f64, P3, P3)>> = self
            .edges
            .par_iter()
            .map(|e| {
                let (a, b) = (&self.corners[e.a as usize], &self.corners[e.b as usize]);
                if a.flat && b.flat {
                    return Vec::new();
                }
                self.wall.between(a, b, self.edge_planes(e), 4)
            })
            .collect();
        for (i, f) in found.into_iter().enumerate() {
            let (a, b) = (self.edges[i].a, self.edges[i].b);
            let on = self.edges[i].boundary.is_some();
            let mid = self.insert(a, b, f, on);
            self.edges[i].mid = mid;
        }
    }

    /// The mesh boundary an edge lies on, for its wall points.
    fn edge_planes(&self, e: &Edge) -> &[P3] {
        if e.boundary.is_none() {
            return &[];
        }
        let (a, b) = (
            &self.corners[e.a as usize].planes,
            &self.corners[e.b as usize].planes,
        );
        // (an end in a corner of the mesh has two)
        if a.len() <= b.len() { a } else { b }
    }

    /// New corners on the edge from `a` to `b`; one whose foot does not lie
    /// clear below the top edge is left out (the edge of the body is cut
    /// off there).
    fn insert(&mut self, a: u32, b: u32, at: Vec<(f64, P3, P3)>, on: bool) -> Vec<u32> {
        let (xa, xb) = (self.corners[a as usize].x, self.corners[b as usize].x);
        let t = |c: &Corner| norm(sub(c.x, c.p));
        let tmin = t(&self.corners[a as usize]).min(t(&self.corners[b as usize]));
        let planes = if on {
            let e = Edge {
                a,
                b,
                faces: Vec::new(),
                boundary: Some(0),
                mid: Vec::new(),
            };
            self.edge_planes(&e).to_vec()
        } else {
            Vec::new()
        };
        let mut out = Vec::new();
        for (s, p, n) in at {
            let x = add(xa, scale(sub(xb, xa), s));
            if dot(sub(x, p), n) < 0.25 * tmin {
                self.report.chamfered += 1;
                continue;
            }
            self.corners.push(Corner {
                x,
                p,
                n,
                id: u32::MAX,
                flat: false,
                planes: planes.clone(),
            });
            out.push((self.corners.len() - 1) as u32);
        }
        out
    }

    /// The ring of top `t` with the corners put into its edges.
    fn ring(&self, t: usize) -> Vec<u32> {
        let mut r = Vec::new();
        for &(e, fwd) in &self.top_edges[t] {
            let e = &self.edges[e as usize];
            if fwd {
                r.push(e.a);
                r.extend(&e.mid);
            } else {
                r.push(e.b);
                r.extend(e.mid.iter().rev());
            }
        }
        r
    }

    /// Area vector and centroid of a ring, at the wall (0) or at the top
    /// (1).
    fn area(&self, ring: &[u32], s: f64) -> (P3, P3) {
        let pts: Vec<P3> = ring
            .iter()
            .map(|&i| {
                let c = &self.corners[i as usize];
                add(c.p, scale(sub(c.x, c.p), s))
            })
            .collect();
        let id: Vec<u32> = (0..pts.len() as u32).collect();
        polygon_area_centroid(&pts, &id)
    }

    /// Whether the feet of a ring lie on a line, straight or slightly bent:
    /// `foot` and `top` are the area vectors of the ring at the wall and at
    /// the top.
    fn on_line(&self, ring: &[u32], foot: P3, top: P3) -> bool {
        // (an edge on the wall itself needs the face)
        let flat = |i: usize| self.corners[ring[i % ring.len()] as usize].flat;
        if (0..ring.len()).any(|i| flat(i) && flat(i + 1)) {
            return false;
        }
        let p = |i: u32| self.corners[i as usize].p;
        let mut far = 0.0f64;
        for (i, &a) in ring.iter().enumerate() {
            for &b in &ring[i + 1..] {
                far = far.max(norm(sub(p(a), p(b))));
            }
        }
        // against the top as well: on a mesh one deep cell thick the strip
        // between two feet is narrow against its length, but no line, and
        // closing it would fold the cells above over its whole width
        let area = norm(foot);
        if dot(foot, top) <= 0.0 {
            // (turned against the top)
            return area <= (0.15 * far * far).min(0.3 * norm(top));
        }
        area <= (0.03 * far * far).min(0.06 * norm(top))
    }

    /// The wall normal under each edge of a ring (`None` where the edge has
    /// no length on the wall).
    fn sides(&self, ring: &[u32]) -> Vec<Option<(P3, P3)>> {
        let k = ring.len();
        let p = |i: usize| self.corners[ring[i % k] as usize].p;
        let mut c = [0.0; 3];
        for i in 0..k {
            c = add(c, p(i));
        }
        let c = scale(c, 1.0 / k as f64);
        (0..k)
            .map(|i| {
                let (a, b) = (p(i), p(i + 1));
                if norm(sub(a, b)) <= 1e3 * self.wall.eps {
                    return None;
                }
                let m = scale(add(a, b), 0.5);
                let q = add(scale(m, 0.85), scale(c, 0.15));
                self.wall.body.closest(q).map(|c| (c.point, c.normal))
            })
            .collect()
    }

    /// Cuts the tops along the edges of the body.
    fn split(
        &mut self,
        by_place: bool,
        cell_size: &(dyn Fn(usize, P3) -> f64 + Sync),
    ) -> Result<Vec<Piece>, Fault> {
        let mut out = Vec::new();
        // points put into the edges on a rounded wall: the wall under a top
        // turns there too when it bends by more than the first cell is high
        let first = self.opt.fractions()[1];
        let mids: std::collections::HashSet<u32> = self
            .edges
            .iter()
            .flat_map(|e| e.mid.iter().copied())
            .collect();
        for t in 0..self.tops.len() {
            let ring = self.ring(t);
            let k = ring.len();
            let sides = self.sides(&ring);
            let round = |i: usize| {
                let at = |i: usize| &self.corners[ring[i % k] as usize];
                let (a, c, b) = (at(i + k - 1), at(i), at(i + 1));
                let off = dot(sub(c.p, scale(add(a.p, b.p), 0.5)), c.n).abs();
                mids.contains(&ring[i]) && off > 0.25 * first * norm(sub(c.x, c.p))
            };
            // the ring positions where the wall under the ring turns
            let mut turn = Vec::new();
            for i in 0..k {
                let Some((_, n1)) = sides[i] else { continue };
                let mut j = (i + k - 1) % k;
                while sides[j].is_none() && j != i {
                    j = (j + k - 1) % k;
                }
                if j != i
                    && let Some((_, n0)) = sides[j]
                    && (dot(n0, n1) < EDGE_COS || round(i))
                {
                    turn.push(i);
                }
            }
            let mut parts = vec![ring.clone()];
            // (a face on the bare wall stays as the cut made it)
            if turn.len() >= 2
                && !ring.iter().all(|&i| self.corners[i as usize].flat)
                && let Some(p) = self.divide(&ring, &turn, &sides)
            {
                self.report.split += 1;
                parts = p;
            }
            let (f, body) = self.tops[t];
            let owner = self.mesh.owner[f];
            for r in parts {
                let (sb, foot) = self.area(&r, 0.0);
                let (st, _) = self.area(&r, 1.0);
                let (ab, at) = (norm(sb), norm(st));
                let flat = r.iter().all(|&i| self.corners[i as usize].flat);
                let line = !flat && self.on_line(&r, sb, st);
                let normal = if line {
                    let lean = r.iter().fold([0.0; 3], |a, &i| {
                        let c = &self.corners[i as usize];
                        add(a, unit(sub(c.x, c.p)).unwrap_or([0.0; 3]))
                    });
                    unit(lean).unwrap_or([0.0; 3])
                } else {
                    scale(sb, -1.0 / ab)
                };
                // a patch may end at an edge below the top: each part takes
                // the one it lies on
                let own = || {
                    let w = self.wall.body.closest(foot)?;
                    (dot(w.normal, normal) > EDGE_COS).then(|| self.wall.body.patch(w.point))
                };
                let body = (by_place && !line).then(own).flatten().unwrap_or(body);
                out.push(Piece {
                    size: cell_size(owner as usize, normal),
                    ring: r,
                    top: t as u32,
                    owner,
                    body,
                    area: 0.5 * (ab + at),
                    normal,
                    line,
                    flat,
                });
            }
        }
        if self.report.flat_tops == 0 {
            self.report.flat_tops = out.iter().filter(|p| p.flat).count();
        }
        Ok(out)
    }

    /// Height of the outer surface over the wall point `p` in the direction
    /// `n`.
    fn above(&self, p: P3, n: P3) -> f64 {
        let at = |s: f64| {
            let x = add(p, scale(n, s));
            self.wall.body.value(x) - self.thickness.at(x)
        };
        if self.thickness.at(p) <= 0.0 {
            return 0.0;
        }
        let (mut lo, mut hi) = (0.0, 2.0 * self.full);
        if at(hi) <= 0.0 {
            return self.thickness.at(p);
        }
        for _ in 0..40 {
            let m = 0.5 * (lo + hi);
            if at(m) <= 0.0 {
                lo = m;
            } else {
                hi = m;
            }
        }
        0.5 * (lo + hi)
    }

    /// The parts of a ring between its turns: two parts share the edge line
    /// between the two turns; more meet in the corner of the body below.
    fn divide(
        &mut self,
        ring: &[u32],
        turn: &[usize],
        sides: &[Option<(P3, P3)>],
    ) -> Option<Vec<Vec<u32>>> {
        let k = ring.len();
        let chain = |i: usize, j: usize| -> Vec<u32> {
            let mut v = vec![ring[i]];
            let mut at = i;
            while at != j {
                at = (at + 1) % k;
                v.push(ring[at]);
            }
            v
        };
        let base = self.corners.len();
        let mut parts = Vec::new();
        if let [i, j] = *turn {
            let (a, b) = (ring[i], ring[j]);
            let at = {
                let (ca, cb) = (&self.corners[a as usize], &self.corners[b as usize]);
                self.wall.between(ca, cb, &[], 3)
            };
            let mid = self.insert(a, b, at, false);
            let mut p = chain(i, j);
            p.extend(mid.iter().rev());
            let mut q = chain(j, i);
            q.extend(&mid);
            parts.push(p);
            parts.push(q);
        } else {
            // the corner of the body: where the walls under the ring meet
            let planes: Vec<(P3, P3)> = sides.iter().flatten().copied().collect();
            let (_, cb) = self.area(ring, 0.0);
            let (_, ct) = self.area(ring, 1.0);
            let mut p = meet(&planes, cb);
            let mut size = 0.0f64;
            for &i in ring {
                size = size.max(norm(sub(self.corners[i as usize].p, cb)));
            }
            if self.wall.distance(p) > 1e-3 * size || norm(sub(p, cb)) > 1.5 * size {
                p = self.wall.body.closest(cb)?.point;
            }
            let n = unit(planes.iter().fold([0.0; 3], |s, p| add(s, p.1)))?;
            // over a corner that comes close to the top or through it, on
            // the outer surface instead of on the top
            let t = self.above(p, n);
            let flat = t <= 1e-6 * self.full;
            let x = if flat {
                p
            } else if dot(sub(ct, p), n) < 0.4 * t {
                add(p, scale(n, t))
            } else {
                ct
            };
            self.corners.push(Corner {
                x,
                p,
                n,
                id: u32::MAX,
                flat,
                planes: Vec::new(),
            });
            let c = base as u32;
            for (m, &i) in turn.iter().enumerate() {
                let j = turn[(m + 1) % turn.len()];
                let mut p = chain(i, j);
                p.push(c);
                parts.push(p);
            }
        }
        // every part turned as the ring, at the top and at the wall
        let (s1, _) = self.area(ring, 1.0);
        let ok = parts.iter().all(|r| {
            let (st, _) = self.area(r, 1.0);
            r.len() >= 3 && dot(st, s1) > 0.0
        });
        if !ok {
            self.corners.truncate(base);
            return None;
        }
        Some(parts)
    }

    /// The cells above that wrap round a convex edge: their centroid lies
    /// beside one of their tops. Cut in two along the edge.
    fn wrapped(&self, first_wall: usize, pieces: &[Piece]) -> Vec<Halves> {
        let mut by: HashMap<u32, Vec<u32>> = HashMap::new();
        for (i, p) in pieces.iter().enumerate() {
            by.entry(p.owner).or_default().push(i as u32);
        }
        let mut cells: Vec<(u32, Vec<u32>)> = by.into_iter().filter(|c| c.1.len() > 1).collect();
        cells.sort_unstable();
        let start = self.mesh.boundaries[first_wall].start;
        let mut out: Vec<Halves> = cells
            .into_par_iter()
            .filter_map(|(o, ps)| {
                let ps: Vec<&Piece> = ps.iter().map(|&i| &pieces[i as usize]).collect();
                if ps.iter().all(|p| p.flat) {
                    return None;
                }
                let at = self.centroid[o as usize];
                let top: Vec<(P3, P3)> = ps.iter().map(|p| self.area(&p.ring, 1.0)).collect();
                let cos = |s: P3, c: P3| {
                    let d = sub(c, at);
                    dot(d, s) / (norm(d) * norm(s)).max(f64::MIN_POSITIVE)
                };
                let now = top.iter().map(|&(s, c)| cos(s, c)).fold(1.0, f64::min);
                if now >= BAD {
                    return None;
                }
                let x = |i: u32| self.corners[i as usize].x;
                let mut best: Option<Halves> = None;
                for i in 0..ps.len() {
                    for j in i + 1..ps.len() {
                        // the ends of the edge the two share
                        let (r, q) = (&ps[i].ring, &ps[j].ring);
                        let k = r.len();
                        let mut ends: Option<(P3, P3)> = None;
                        for n in 0..k {
                            let (u, v) = (r[n], r[(n + 1) % k]);
                            if (0..q.len()).any(|m| q[m] == v && q[(m + 1) % q.len()] == u) {
                                let (a, b) = ends.unwrap_or((x(u), x(u)));
                                let far = |p: P3| norm(sub(p, a)).max(norm(sub(p, b)));
                                let w = if far(x(v)) >= far(x(u)) { x(v) } else { x(u) };
                                ends = Some(if norm(sub(w, a)) >= norm(sub(w, b)) {
                                    (a, w)
                                } else {
                                    (b, w)
                                });
                            }
                        }
                        let Some((u, v)) = ends else { continue };
                        let Some(pl) = bisector(u, v, top[i].0, top[j].0) else {
                            continue;
                        };
                        let Some(h) = halves(self.mesh, o as usize, &pl, &|f| f >= start, false)
                        else {
                            continue;
                        };
                        if h.quality > now + 0.1
                            && best.as_ref().is_none_or(|b| h.quality > b.quality)
                        {
                            best = Some(h);
                        }
                    }
                }
                best
            })
            .collect();
        out.sort_by(|a, b| b.quality.total_cmp(&a.quality));
        out
    }

    /// Joins small pieces to a neighbour on the same side of the edges of
    /// the body and mends columns the discretisation would refuse: the
    /// column of every piece.
    fn join(&mut self, pieces: &[Piece]) -> Vec<u32> {
        let mut j = Joiner::new(self, pieces);
        let mut order: Vec<usize> = (0..pieces.len())
            .filter(|&i| !pieces[i].flat && j.small(i, pieces[i].area))
            .collect();
        order.sort_by(|&a, &b| {
            (pieces[a].area / pieces[a].size)
                .total_cmp(&(pieces[b].area / pieces[b].size))
                .then(a.cmp(&b))
        });
        for i in order {
            let g = j.group[i];
            let area: f64 = j.members[g as usize]
                .iter()
                .map(|&m| pieces[m as usize].area)
                .sum();
            if j.small(i, area) {
                j.join_best(g, false);
            }
        }
        for _ in 0..4 {
            if !j.mend() {
                break;
            }
        }
        let (group, joined) = (j.group, j.joined);
        self.report.joined = joined;
        group
    }

    /// Whether the pieces `un` make one column: one ring, on one side of
    /// the edges, no stack next to none.
    fn joinable(&self, pieces: &[Piece], un: &[u32]) -> Option<Vec<u32>> {
        let p = |i: u32| &pieces[i as usize];
        let n0 = p(un[0]);
        let mut mean = [0.0; 3];
        for &m in un {
            let q = p(m);
            if q.flat != n0.flat || q.body != n0.body {
                return None;
            }
            if !q.line {
                mean = add(mean, scale(q.normal, q.area));
            }
        }
        // (pieces that end on a line fit to every side of it)
        if let Some(mean) = unit(mean)
            && un
                .iter()
                .any(|&m| !p(m).line && dot(p(m).normal, mean) < EDGE_COS)
        {
            return None;
        }
        let rings: Vec<&[u32]> = un.iter().map(|&m| p(m).ring.as_slice()).collect();
        let r = outline(&rings)?;
        // feet on a line: once there and once back
        (un.iter().any(|&m| !p(m).line) || self.turns(&r) <= 2).then_some(r)
    }

    /// Whether the faces over `ring` fold over, at the wall or at the top:
    /// each is a fan about the mean of its points, which lies outside an L
    /// or U shape. In a flat wall that does no harm; where the points lie
    /// off one plane by a part of the height of the first cell, the fan cuts
    /// through the faces beside it.
    fn folded(&self, ring: &[u32]) -> bool {
        let at = |i: u32| &self.corners[i as usize];
        let first = self.opt.fractions()[1]
            * ring
                .iter()
                .map(|&i| norm(sub(at(i).x, at(i).p)))
                .fold(f64::INFINITY, f64::min);
        // the fan of a face: its middle, its parts and their sum
        let fan = |p: &[P3]| {
            let k = p.len();
            let mid = scale(p.iter().fold([0.0; 3], |m, &x| add(m, x)), 1.0 / k as f64);
            let parts: Vec<P3> = (0..k)
                .map(|i| cross(sub(p[i], mid), sub(p[(i + 1) % k], mid)))
                .collect();
            let whole = parts.iter().fold([0.0; 3], |s, &a| add(s, a));
            (mid, parts, whole)
        };
        let bent = |p: &[P3]| {
            let (mid, _, whole) = fan(p);
            unit(whole).is_some_and(|n| p.iter().any(|&x| dot(sub(x, mid), n).abs() > FLAT * first))
        };
        let folds = |p: &[P3]| {
            let (_, parts, whole) = fan(p);
            unit(whole).is_some_and(|n| parts.iter().any(|&a| dot(a, n) < -1e-6 * norm(whole)))
        };
        // (feet in one plane: nothing bends over them)
        let feet: Vec<P3> = ring.iter().map(|&i| at(i).p).collect();
        let tops: Vec<P3> = ring.iter().map(|&i| at(i).x).collect();
        bent(&feet) && (folds(&feet) || folds(&tops))
    }

    /// Whether the face over a ring at the height `lo` of the stack lies off
    /// one plane by more than a part ([`BENT`]) of the height of the cell
    /// above it, which ends at `hi`.
    fn bent_at(&self, ring: &[u32], lo: f64, hi: f64) -> bool {
        let at = |i: u32| {
            let c = &self.corners[i as usize];
            (add(c.p, scale(sub(c.x, c.p), lo)), norm(sub(c.x, c.p)))
        };
        let Some(n) = unit(self.area(ring, lo).0) else {
            return false;
        };
        let w = 1.0 / ring.len() as f64;
        let mid = (ring.iter()).fold([0.0; 3], |a, &i| add(a, scale(at(i).0, w)));
        let high = ring.iter().map(|&i| at(i).1).fold(f64::INFINITY, f64::min);
        (ring.iter()).any(|&i| dot(sub(at(i).0, mid), n).abs() > BENT * (hi - lo) * high)
    }

    /// How often the feet of a ring turn round along the line through the
    /// two farthest apart.
    fn turns(&self, r: &[u32]) -> usize {
        let p = |i: u32| self.corners[i as usize].p;
        let (mut far, mut e) = (0.0, [0.0; 3]);
        for (i, &a) in r.iter().enumerate() {
            for &b in &r[i + 1..] {
                let d = sub(p(a), p(b));
                if norm(d) > far {
                    (far, e) = (norm(d), d);
                }
            }
        }
        let up: Vec<bool> = (0..r.len())
            .map(|i| dot(sub(p(r[(i + 1) % r.len()]), p(r[i])), e))
            .filter(|v| v.abs() > 1e-6 * far * far)
            .map(|v| v > 0.0)
            .collect();
        (0..up.len())
            .filter(|&i| up[i] != up[(i + 1) % up.len()])
            .count()
    }

    /// A fault at the feet of `corners`.
    fn crossed(&self, what: &str, corners: impl IntoIterator<Item = u32>) -> Fault {
        let c: Vec<&Corner> = corners
            .into_iter()
            .map(|i| &self.corners[i as usize])
            .collect();
        let size = c
            .iter()
            .flat_map(|a| c.iter().map(|b| sub(a.x, b.x)))
            .fold([self.full; 3], widest);
        Fault {
            what: format!("{what} at {:?}", c.first().map(|c| c.x)),
            places: c.iter().map(|c| (c.p, scale(size, 1.4))).collect(),
            inside: false,
        }
    }

    /// The mesh with the layers.
    fn build(
        &mut self,
        first_wall: usize,
        pieces: &[Piece],
        group: &[u32],
        under: Option<&Under<'_>>,
    ) -> Result<Grown, Fault> {
        let m = self.mesh;
        let nl = self.opt.count;
        let s: Vec<f64> = self.opt.fractions();
        let stack = self.opt.stack();
        let keeps = stack.kept() > 0;
        let start = m.boundaries[first_wall].start;
        // the columns in the order of their first piece
        let mut number = vec![u32::MAX; pieces.len()];
        let mut col = vec![0u32; pieces.len()];
        let mut members: Vec<Vec<u32>> = Vec::new();
        for i in 0..pieces.len() {
            let n = &mut number[group[i] as usize];
            if *n == u32::MAX {
                *n = members.len() as u32;
                members.push(Vec::new());
            }
            col[i] = *n;
            members[*n as usize].push(i as u32);
        }
        let ncol = members.len();
        let mut rings: Vec<Vec<u32>> = Vec::with_capacity(ncol);
        for v in &members {
            let r: Vec<&[u32]> = v
                .iter()
                .map(|&i| pieces[i as usize].ring.as_slice())
                .collect();
            rings.push(outline(&r).ok_or_else(|| {
                self.crossed(
                    "the pieces of a column do not form a ring",
                    r.iter().flat_map(|r| r.iter().copied()),
                )
            })?);
        }
        // columns with a stack get cells, after those of the cut
        let mut first = vec![u32::MAX; ncol];
        let mut n_cells = m.n_cells;
        for (c, v) in members.iter().enumerate() {
            if !pieces[v[0] as usize].flat {
                first[c] = n_cells as u32;
                n_cells += nl;
            }
        }
        // points: those of the cut, the new corners, the layers
        let mut points = m.points.clone();
        let nk = self.corners.len();
        let mut pid = vec![u32::MAX; nk * (nl + 1)];
        let mut same = Places::new(1e-6 * self.full);
        for (i, c) in self.corners.iter().enumerate() {
            let mut id = c.id;
            if id == u32::MAX {
                id = points.len() as u32;
                points.push(c.x);
            }
            pid[i * (nl + 1) + nl] = id;
            if c.flat {
                for k in 0..nl {
                    pid[i * (nl + 1) + k] = id;
                }
                continue;
            }
            // feet at one place are one point (the fan of a corner)
            pid[i * (nl + 1)] = same.find(c.p, &points).unwrap_or_else(|| {
                points.push(c.p);
                same.put(c.p, (points.len() - 1) as u32);
                (points.len() - 1) as u32
            });
            // (the height of the stack here, along the wall normal)
            let t = dot(sub(c.x, c.p), c.n);
            let thinner = keeps.then(|| super::fractions(&stack, t / self.full));
            let s = thinner.as_ref().unwrap_or(&s);
            for k in 1..nl {
                pid[i * (nl + 1) + k] = points.len() as u32;
                points.push(add(c.p, scale(sub(c.x, c.p), s[k])));
            }
        }
        let at = |i: u32, k: usize| pid[i as usize * (nl + 1) + k];
        // columns whose feet lie on a line: the wall edges of their sides go
        // through every foot between their ends, so the sides close on the
        // line without a wall face
        let line: Vec<bool> = (0..ncol)
            .map(|c| {
                let r = &rings[c];
                let ((sb, _), (st, _)) = (self.area(r, 0.0), self.area(r, 1.0));
                first[c] != u32::MAX && self.on_line(r, sb, st)
            })
            .collect();
        self.report.wedges = line.iter().filter(|&&l| l).count();
        // whether the body is kept as a solid
        let kept = |body: usize| under.is_some_and(|u| u.kept[body]);
        // on a solid body the wall faces are the pieces, one per solid cell
        // below: there the pieces on a line close, and with them their
        // column
        let (mut on, mut close) = (Vec::new(), Vec::new());
        // (a spike closes only against tangled cells: the rest of the face
        // can come to lie behind the centre of its cell, or of one of its two
        // cells between two regions)
        let mut bare = Vec::new();
        for (c, v) in members.iter().enumerate() {
            if !kept(pieces[v[0] as usize].body) {
                on.push(rings[c].as_slice());
                close.push(line[c]);
                bare.push(self.opt.untangle);
                continue;
            }
            for p in v.iter().map(|&i| &pieces[i as usize]) {
                let ((sb, _), (st, _)) = (self.area(&p.ring, 0.0), self.area(&p.ring, 1.0));
                on.push(p.ring.as_slice());
                close.push(line[c] || (first[c] != u32::MAX && self.on_line(&p.ring, sb, st)));
                bare.push(false);
            }
        }
        let zip = self.zip(&on, (&close, &bare), &pid, &points);
        // a wall ring through `r` (corners), with the points of the zips
        let foot_ring = |r: &[u32], open: bool| {
            let mut q: Vec<u32> = Vec::new();
            for i in 0..r.len() {
                q.push(at(r[i], 0));
                if !(open && i + 1 == r.len()) {
                    zip.between(at(r[i], 0), at(r[(i + 1) % r.len()], 0), &mut q);
                }
            }
            q
        };
        // the wall faces of the solid bodies, and the layers below them
        let mut walls: Vec<WallFace> = Vec::new();
        let mut face_of = vec![u32::MAX; pieces.len()];
        if under.is_some() {
            for (c, v) in members.iter().enumerate() {
                if first[c] == u32::MAX || !kept(pieces[v[0] as usize].body) {
                    continue;
                }
                let r: Vec<(u32, Vec<u32>)> = v
                    .iter()
                    .filter_map(|&i| {
                        let mut r = foot_ring(&pieces[i as usize].ring, false);
                        dedupe(&mut r);
                        (r.len() >= 3).then_some((i, r))
                    })
                    .collect();
                let all: Vec<&[u32]> = r.iter().map(|(_, r)| r.as_slice()).collect();
                let column = c as u32;
                if let Some(ring) = outline(&all) {
                    for &(i, _) in &r {
                        face_of[i as usize] = walls.len() as u32;
                    }
                    walls.push(WallFace { ring, column });
                    continue;
                }
                for (i, ring) in r {
                    face_of[i as usize] = walls.len() as u32;
                    walls.push(WallFace { ring, column });
                }
            }
        }
        let inner = under.and_then(|u| u.inner.as_ref()).map(|stack| {
            let mut flat: HashSet<u32> = HashSet::new();
            let mut planes: HashMap<u32, Vec<P3>> = HashMap::new();
            for (i, c) in self.corners.iter().enumerate() {
                let p = at(i as u32, 0);
                if c.flat {
                    flat.insert(p);
                }
                let v = planes.entry(p).or_default();
                for &n in &c.planes {
                    let n = within(n, v);
                    if norm(n) > 1e-3
                        && let Some(n) = unit(n)
                    {
                        v.push(n);
                    }
                }
            }
            Inner::new(&walls, stack, &flat, &planes, &mut points)
        });
        let bottom = |p: u32| inner.as_ref().map_or(p, |i| i.bottom(p));
        // the stack inside below a piece of a top
        let stack_of = |i: usize| {
            let w = face_of[i];
            let n = inner.as_ref().filter(|_| w != u32::MAX)?;
            n.stack[w as usize]
        };
        // the solid cells follow the tops down to the wall, or to the
        // bottom of the layers inside
        if let Some(u) = under {
            let moved: Vec<(u32, P3)> = self
                .corners
                .iter()
                .enumerate()
                .filter(|(_, c)| c.id != u32::MAX)
                .map(|(i, c)| {
                    let to = points[bottom(at(i as u32, 0)) as usize];
                    (c.id, if c.flat { [0.0; 3] } else { sub(to, c.x) })
                })
                .collect();
            sink(m, u, &moved, &mut points);
        }
        let ni = m.n_interior_faces();
        let solid = match under {
            None => None,
            Some(u) => {
                // the faces of the solid cells, on the feet of their points
                let foot: HashMap<u32, u32> = (0..nk as u32)
                    .map(|i| (at(i, nl), bottom(at(i, 0))))
                    .collect();
                let mut chain: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
                for e in &self.edges {
                    let mut r = vec![e.a];
                    r.extend(&e.mid);
                    r.push(e.b);
                    let q = foot_ring(&r, true);
                    let mut z: Vec<u32> = q[1..q.len() - 1].iter().map(|&p| bottom(p)).collect();
                    chain.insert((at(e.a, nl), at(e.b, nl)), z.clone());
                    z.reverse();
                    chain.insert((at(e.b, nl), at(e.a, nl)), z);
                }
                let mut faces: Vec<Face> = Vec::new();
                for f in 0..start {
                    let a = m.owner[f];
                    let k = m.boundary_of(f);
                    if !u.solid[a as usize] || k == Some(u.boundary) {
                        continue;
                    }
                    let r = m.face(f);
                    let mut ring: Vec<u32> = Vec::with_capacity(r.len());
                    for i in 0..r.len() {
                        let (p, q) = (r[i], r[(i + 1) % r.len()]);
                        ring.push(foot.get(&p).copied().unwrap_or(p));
                        if let Some(c) = chain.get(&(p, q)) {
                            ring.extend(c);
                        }
                    }
                    dedupe(&mut ring);
                    if ring.len() >= 3 {
                        let b = k.map_or_else(|| i64::from(m.neighbour[f]), |k| -(k as i64) - 1);
                        faces.push(Face { ring, a, b });
                    }
                }
                // the wall: one face per piece, since a column may lie on
                // several solid cells
                let mut wall = Vec::with_capacity(pieces.len());
                for (i, p) in pieces.iter().enumerate() {
                    if !kept(p.body) {
                        wall.push((Vec::new(), u32::MAX));
                        continue;
                    }
                    let c = u.cell[p.top as usize].ok_or_else(|| {
                        self.crossed("a wall face without a solid cell", p.ring.iter().copied())
                    })?;
                    let mut r: Vec<u32> = if first[col[i] as usize] == u32::MAX {
                        p.ring.iter().map(|&v| at(v, nl)).collect()
                    } else {
                        let q = foot_ring(&p.ring, false);
                        q.into_iter().map(bottom).collect()
                    };
                    dedupe(&mut r);
                    wall.push((r, c));
                }
                // (points moved for a fold are no longer where the smooth
                // displacement puts them: only where that does not do)
                let mut plain = points.clone();
                let first = mend(m, u, &mut plain, faces.clone(), wall.clone());
                if first.as_ref().is_ok_and(|s| s.refused + s.failed == 0) {
                    points = plain;
                    Some(first?)
                } else {
                    self.unfold(u, first_wall, pieces, &at, &bottom, &mut points)?;
                    let second = mend(m, u, &mut points, faces, wall);
                    let wrong = |s: &Result<Mended, Fault>| {
                        let of = |s: &Mended| (s.refused, s.failed);
                        s.as_ref().map_or((usize::MAX, 0), of)
                    };
                    if wrong(&first) < wrong(&second) {
                        points = plain;
                        Some(first?)
                    } else {
                        Some(second?)
                    }
                }
            }
        };
        // the cells of the cut in the new mesh: the fluid ones, then the
        // solid ones as they were merged
        let mut cell: Vec<u32> = vec![u32::MAX; m.n_cells];
        let mut origin: Vec<u32> = Vec::with_capacity(m.n_cells);
        for c in 0..m.n_cells {
            if under.is_none_or(|u| !u.solid[c]) {
                cell[c] = origin.len() as u32;
                origin.push(c as u32);
            }
        }
        let n_outside = origin.len() as u32;
        let mut merged = Vec::new();
        for (k, v) in solid.iter().flat_map(|s| s.members.iter().enumerate()) {
            origin.push(v[0]);
            if v.len() > 1 {
                merged.push((n_outside + k as u32, v[1..].to_vec()));
            }
        }
        self.report.solid_merged = merged.iter().map(|(_, v)| v.len()).sum();
        self.report.solid_failed = solid.as_ref().map_or(0, |s| s.failed);
        for f in first.iter_mut().filter(|f| **f != u32::MAX) {
            *f = *f - m.n_cells as u32 + origin.len() as u32;
        }
        n_cells = n_cells - m.n_cells + origin.len();
        let inner_start = n_cells;
        n_cells += inner.as_ref().map_or(0, |i| i.cells());

        let mut b = MeshBuilder::new(points.clone(), n_cells);
        b.allow_shared_pairs();
        for (k, bd) in m.boundaries.iter().enumerate() {
            let solid = k >= first_wall && kept(k - first_wall);
            if !solid && under.is_none_or(|u| u.boundary != k) {
                b.declare_boundary(&bd.name);
            }
        }
        // the faces of the cut, with the corners put into their edges
        let mut extra: HashMap<u32, Vec<(u32, u32, Vec<u32>)>> = HashMap::new();
        for e in &self.edges {
            if e.mid.is_empty() {
                continue;
            }
            let (a, z) = (at(e.a, nl), at(e.b, nl));
            let mid: Vec<u32> = e.mid.iter().map(|&i| at(i, nl)).collect();
            for &f in &e.faces {
                extra.entry(f).or_default().push((a, z, mid.clone()));
            }
        }
        let mut ring: Vec<u32> = Vec::new();
        for f in 0..start {
            let o = cell[m.owner[f] as usize];
            if o == u32::MAX {
                continue;
            }
            ring.clear();
            let r = m.face(f);
            match extra.get(&(f as u32)) {
                None => ring.extend_from_slice(r),
                Some(x) => {
                    for i in 0..r.len() {
                        let (u, v) = (r[i], r[(i + 1) % r.len()]);
                        ring.push(u);
                        for (a, z, mid) in x {
                            if (*a, *z) == (u, v) {
                                ring.extend(mid);
                            } else if (*z, *a) == (u, v) {
                                ring.extend(mid.iter().rev());
                            }
                        }
                    }
                }
            }
            if f < ni {
                b.add_interior(&ring, o, cell[m.neighbour[f] as usize]);
            } else {
                let p = m.boundary_of(f).ok_or("a face without a boundary")?;
                b.add_boundary(&ring, o, &m.boundaries[p].name);
            }
        }
        if let Some(s) = &solid {
            for f in &s.faces {
                match f.boundary() {
                    Some(k) => b.add_boundary(&f.ring, n_outside + f.a, &m.boundaries[k].name),
                    None => b.add_interior(&f.ring, n_outside + f.a, n_outside + f.b as u32),
                }
            }
        }
        // the tops, and the wall over the solid cells
        for (i, p) in pieces.iter().enumerate() {
            let c = col[i] as usize;
            let r: Vec<u32> = p.ring.iter().map(|&v| at(v, nl)).collect();
            let o = cell[p.owner as usize];
            let bare = first[c] == u32::MAX;
            if !bare {
                b.add_interior(&r, o, first[c] + nl as u32 - 1);
            }
            let behind = match &solid {
                Some(Mended { behind, .. }) if kept(p.body) => behind[i],
                _ => {
                    if bare {
                        b.add_boundary(&r, o, &m.boundaries[first_wall + p.body].name);
                    }
                    continue;
                }
            };
            match behind {
                Some(s) if bare => b.add_interior(&r, o, n_outside + s),
                Some(s) => {
                    let q = foot_ring(&p.ring, false);
                    let mut r: Vec<u32> = q.into_iter().map(bottom).collect();
                    dedupe(&mut r);
                    let me = match (&inner, stack_of(i)) {
                        (Some(n), Some(k)) => inner_start as u32 + n.last(k),
                        _ => first[c],
                    };
                    b.add_interior(&r, me, n_outside + s);
                }
                None => {}
            }
        }
        // the layers of every column and its wall face
        for c in 0..ncol {
            if first[c] == u32::MAX {
                continue;
            }
            let body = pieces[members[c][0] as usize].body;
            let own: Vec<&[u32]> = (members[c].iter())
                .map(|&i| pieces[i as usize].ring.as_slice())
                .collect();
            let whole = [rings[c].as_slice()];
            for k in 0..nl {
                if k == 0 && (line[c] || kept(body)) {
                    continue;
                }
                // One face over pieces that meet at an angle is a fan that
                // cuts through the thin cells beside it: between two layers
                // the pieces stay apart. The wall keeps one face: a piece
                // at the edge of a wide first cell can lie behind its
                // centre.
                let split = k > 0 && own.len() > 1 && self.bent_at(&rings[c], s[k], s[k + 1]);
                for &q in if split { own.as_slice() } else { &whole } {
                    let mut r: Vec<u32> = if k == 0 {
                        foot_ring(q, false)
                    } else {
                        q.iter().map(|&i| at(i, k)).collect()
                    };
                    dedupe(&mut r);
                    if k > 0 {
                        b.add_interior(&r, first[c] + k as u32, first[c] + k as u32 - 1);
                    } else if r.len() >= 3 {
                        b.add_boundary(&r, first[c], &m.boundaries[first_wall + body].name);
                    }
                }
            }
        }
        // the sides: chains of edges between the same two columns that run
        // straight are one face
        let mut of: HashMap<(u32, u32), u32> = HashMap::new();
        for (c, r) in rings.iter().enumerate() {
            for i in 0..r.len() {
                let e = (r[i], r[(i + 1) % r.len()]);
                if of.insert(e, c as u32).is_some() {
                    return Err(self.crossed(
                        "two columns run along one edge in the same direction",
                        [e.0, e.1],
                    ));
                }
            }
        }
        let mut border: HashMap<(u32, u32), u32> = HashMap::new();
        for (e, p) in self.edges.iter().filter_map(|e| Some((e, e.boundary?))) {
            let mut v = vec![e.a];
            v.extend(&e.mid);
            v.push(e.b);
            for w in v.windows(2) {
                border.insert((w[0], w[1]), p);
                border.insert((w[1], w[0]), p);
            }
        }
        if let Some(n) = &inner {
            // the edges of the wall on the boundaries of the mesh
            let mut on: HashMap<(u32, u32), &str> = HashMap::new();
            for (e, p) in self.edges.iter().filter_map(|e| Some((e, e.boundary?))) {
                let mut v = vec![e.a];
                v.extend(&e.mid);
                v.push(e.b);
                for w in foot_ring(&v, true).windows(2) {
                    let name = m.boundaries[p as usize].name.as_str();
                    on.insert((w[0], w[1]), name);
                    on.insert((w[1], w[0]), name);
                }
            }
            n.faces(&walls, inner_start as u32, &first, &on, &points, &mut b)?;
        }
        const BORDER: u32 = 1 << 31;
        for c in 0..ncol {
            if first[c] == u32::MAX {
                continue;
            }
            let r = &rings[c];
            let k = r.len();
            let mut to = Vec::with_capacity(k);
            for i in 0..k {
                let (u, v) = (r[i], r[(i + 1) % k]);
                to.push(match (of.get(&(v, u)), border.get(&(u, v))) {
                    (Some(&o), _) => o,
                    (None, Some(&p)) => BORDER | p,
                    (None, None) => {
                        return Err(
                            self.crossed("a side of a layer column has no neighbour", [u, v])
                        );
                    }
                });
            }
            // side faces with one neighbour are one face only where the tops
            // and the feet run straight on: over a round wall the feet bend
            // where a top edge does not, and one face over both pieces would
            // cross the faces beside it
            let straight = |i: usize| {
                let turn = |x: &dyn Fn(usize) -> P3| {
                    unit(sub(x(i), x(i + k - 1)))
                        .zip(unit(sub(x(i + 1), x(i))))
                        .map_or(1.0, |(a, b)| dot(a, b))
                };
                let c = |j: usize| &self.corners[r[j % k] as usize];
                turn(&|j| c(j).x) > EDGE_COS && turn(&|j| c(j).p) > FOOT_COS
            };
            // the chain starts where the neighbour changes or the ring bends
            let breaks: Vec<bool> = (0..k)
                .map(|i| to[i] != to[(i + k - 1) % k] || !straight(i))
                .collect();
            let s0 = (0..k).find(|&i| breaks[i]).unwrap_or(0);
            let mut j = 0;
            while j < k {
                let i = (s0 + j) % k;
                let mut len = 1;
                while j + len < k && !breaks[(s0 + j + len) % k] {
                    len += 1;
                }
                let chain: Vec<u32> = (0..=len).map(|d| r[(i + d) % k]).collect();
                j += len;
                let o = to[i];
                // an inner side once, from the lower column
                if o & BORDER == 0 && (o as usize) < c {
                    continue;
                }
                for l in 0..nl {
                    let mut f: Vec<u32> = Vec::with_capacity(2 * chain.len());
                    for w in (0..chain.len()).rev() {
                        f.push(at(chain[w], l));
                        if l == 0 && w > 0 {
                            zip.between(at(chain[w], 0), at(chain[w - 1], 0), &mut f);
                        }
                    }
                    for &w in &chain {
                        f.push(at(w, l + 1));
                    }
                    dedupe(&mut f);
                    if f.len() < 3 {
                        continue;
                    }
                    let me = first[c] + l as u32;
                    if o & BORDER != 0 {
                        b.add_boundary(&f, me, &m.boundaries[(o & !BORDER) as usize].name);
                    } else if first[o as usize] == u32::MAX {
                        return Err(self.crossed(
                            "a layer column ends against a cut without layers",
                            chain.iter().copied(),
                        ));
                    } else {
                        b.add_interior(&f, me, first[o as usize] + l as u32);
                    }
                }
            }
        }
        let mut zone: Vec<u32> = origin.iter().map(|&c| m.cell_zone[c as usize]).collect();
        let mut layer = vec![0u16; origin.len()];
        let mut above: Vec<u32> = (0..origin.len() as u32).collect();
        let mut column = vec![u32::MAX; origin.len()];
        let mut feet = Vec::with_capacity(ncol);
        let mut reach = Vec::with_capacity(ncol);
        for (c, v) in members.iter().enumerate() {
            let r = &rings[c];
            let (mut p, mut up, mut l) = ([0.0; 3], [0.0; 3], 0.0);
            for &i in r {
                let q = &self.corners[i as usize];
                p = add(p, q.p);
                up = add(up, sub(q.x, q.p));
                l += norm(sub(q.x, q.p));
            }
            let w = 1.0 / r.len() as f64;
            feet.push((scale(p, w), unit(up).unwrap_or([0.0; 3]), l * w));
            // (√2: as far as the corners of a square one)
            reach.push(r.iter().fold([0.0; 3], |a, &i| {
                let d = sub(self.corners[i as usize].p, scale(p, w));
                widest(a, scale(d, std::f64::consts::SQRT_2))
            }));
            if first[c] == u32::MAX {
                continue;
            }
            let o = pieces[v[0] as usize].owner;
            for k in 0..nl {
                zone.push(m.cell_zone[o as usize]);
                layer.push(k as u16 + 1);
                above.push(cell[o as usize]);
                column.push(c as u32);
            }
        }
        // (the layers inside, of the zone of the solid cell below them)
        if let (Some(n), Some(u), Some(s)) = (&inner, under, &solid) {
            let mut base = vec![(0u32, 0u32); n.feet.len()];
            for (i, p) in pieces.iter().enumerate() {
                if let (Some(k), Some(c), Some(b)) =
                    (stack_of(i), u.cell[p.top as usize], s.behind[i])
                {
                    base[k as usize] = (m.cell_zone[c as usize], n_outside + b);
                }
            }
            let count = n.cells() / n.feet.len().max(1);
            for (z, c) in base {
                for l in 0..count {
                    zone.push(z);
                    layer.push(l as u16 + 1);
                    above.push(c);
                    column.push(u32::MAX);
                }
            }
        }
        b.set_zones(m.zones.clone(), zone);
        self.report.columns = first.iter().filter(|&&f| f != u32::MAX).count();
        let mesh = b.finish()?;
        Ok(Grown {
            origin,
            merged: solid.is_some().then_some(merged),
            geo: Geometry::compute(&mesh),
            mesh,
            layer,
            above,
            column,
            feet,
            reach,
            inner_start,
            solid_start: n_outside as usize,
            inner_feet: inner.map_or_else(Vec::new, |n| n.feet),
            report: self.report.clone(),
        })
    }

    /// The solid cells that the way to the feet folded are unfolded. `at` is
    /// the point of a corner at a height, `bottom` the point below a foot
    /// where the solid cells end.
    fn unfold(
        &self,
        u: &Under<'_>,
        first_wall: usize,
        pieces: &[Piece],
        at: &dyn Fn(u32, usize) -> u32,
        bottom: &dyn Fn(u32) -> u32,
        points: &mut [P3],
    ) -> Result<(), Fault> {
        let m = self.mesh;
        let nl = self.opt.count;
        // the points of the outer surface: where they were and are
        let end = |i: u32| {
            let c = &self.corners[i as usize];
            let now = if c.flat { at(i, nl) } else { bottom(at(i, 0)) };
            (c.x, now)
        };
        let mut foot: HashMap<u32, (P3, u32)> = HashMap::new();
        for (i, c) in self.corners.iter().enumerate() {
            if c.id != u32::MAX {
                foot.insert(c.id, end(i as u32));
            }
        }
        let mut chain: HashMap<(u32, u32), Vec<(P3, u32)>> = HashMap::new();
        for e in self.edges.iter().filter(|e| !e.mid.is_empty()) {
            let mut z: Vec<(P3, u32)> = e.mid.iter().map(|&i| end(i)).collect();
            let (a, b) = (at(e.a, nl), at(e.b, nl));
            chain.insert((a, b), z.clone());
            z.reverse();
            chain.insert((b, a), z);
        }
        let mut faces: Vec<Turned> = Vec::new();
        for f in 0..m.boundaries[first_wall].start {
            let a = m.owner[f];
            let k = m.boundary_of(f);
            if !u.solid[a as usize] || k == Some(u.boundary) {
                continue;
            }
            let r = m.face(f);
            let mut ring: Vec<(P3, u32)> = Vec::with_capacity(r.len());
            for i in 0..r.len() {
                let (p, q) = (r[i], r[(i + 1) % r.len()]);
                ring.push(
                    foot.get(&p)
                        .copied()
                        .unwrap_or_else(|| (m.points[p as usize], p)),
                );
                if let Some(c) = chain.get(&(p, q)) {
                    ring.extend(c);
                }
            }
            let (was, now) = ring.into_iter().unzip();
            let b = k.map_or_else(|| i64::from(m.neighbour[f]), |_| -1);
            faces.push(Turned { was, now, a, b });
        }
        for p in pieces.iter().filter(|p| u.kept[p.body]) {
            let a = u.cell[p.top as usize].ok_or_else(|| {
                self.crossed("a wall face without a solid cell", p.ring.iter().copied())
            })?;
            // (the ring is turned into the solid)
            let (was, now) = p.ring.iter().rev().map(|&i| end(i)).unzip();
            faces.push(Turned { was, now, a, b: -1 });
        }
        let still: HashSet<u32> = (0..self.corners.len() as u32).map(|i| end(i).1).collect();
        unfold(&faces, m.n_cells, &|i| still.contains(&i), points);
        Ok(())
    }

    /// Closes the columns whose feet lie on a line: where the ring of feet
    /// turns round at a foot, the longer of its two edges goes through the
    /// end of the shorter one, until nothing is left between the edges. The
    /// sides on both sides of an edge take its new points, so they close on
    /// the line without a wall face.
    fn zip(
        &self,
        rings: &[&[u32]],
        (line, bare): (&[bool], &[bool]),
        pid: &[u32],
        points: &[P3],
    ) -> Zip {
        let nl = self.opt.count;
        let at = |i: u32| pid[i as usize * (nl + 1)];
        let x = |i: u32| points[i as usize];
        let mut z = Zip::default();
        // the points round a slanted edge of the body can have feet that run
        // along it there and back: that spike of a `bare` wall closes too
        let thin = SPIKE * self.opt.fractions()[1] * self.full;
        for (j, r) in rings.iter().enumerate() {
            let feet: Vec<u32> = r.iter().map(|&i| at(i)).collect();
            loop {
                let mut q: Vec<u32> = Vec::new();
                for i in 0..feet.len() {
                    q.push(feet[i]);
                    z.between(feet[i], feet[(i + 1) % feet.len()], &mut q);
                }
                dedupe(&mut q);
                let k = q.len();
                if k < 3 {
                    break;
                }
                // the sharpest turn (the shortest edge first)
                let mut best: Option<(f64, usize)> = None;
                for i in 0..k {
                    let (p, n) = (q[(i + k - 1) % k], q[(i + 1) % k]);
                    let (a, b) = (sub(x(p), x(q[i])), sub(x(n), x(q[i])));
                    let (la, lb) = (norm(a), norm(b));
                    let off = norm(cross(a, b)) / la.max(lb).max(f64::MIN_POSITIVE);
                    if !line[j] && (!bare[j] || off > thin || dot(a, b) < 0.9 * la * lb) {
                        continue;
                    }
                    let c = dot(a, b) / (la * lb).max(f64::MIN_POSITIVE);
                    let v = (1.0 - c).min(2.0) + 1e-3 * la.min(lb) / self.full;
                    if best.is_none_or(|b| v < b.0) {
                        best = Some((v, i));
                    }
                }
                let Some((_, i)) = best else { break };
                let (p, t, n) = (q[(i + k - 1) % k], q[i], q[(i + 1) % k]);
                let near = norm(sub(x(p), x(t))) <= norm(sub(x(n), x(t)));
                let (a, b) = if near { (p, n) } else { (n, p) };
                if !(z.put(t, b, a) || z.put(t, a, b)) {
                    break;
                }
            }
        }
        z
    }
}

/// Points looked up by place, two within `tol` are the same.
struct Places {
    tol: f64,
    at: HashMap<[i64; 3], Vec<u32>>,
}

impl Places {
    fn new(tol: f64) -> Self {
        Self {
            tol,
            at: HashMap::new(),
        }
    }

    fn key(&self, p: P3) -> [i64; 3] {
        p.map(|v| (v / (4.0 * self.tol)).floor() as i64)
    }

    fn put(&mut self, p: P3, i: u32) {
        let k = self.key(p);
        self.at.entry(k).or_default().push(i);
    }

    fn find(&self, p: P3, points: &[P3]) -> Option<u32> {
        let lo = self.key(p.map(|v| v - self.tol));
        let hi = self.key(p.map(|v| v + self.tol));
        for i in lo[0]..=hi[0] {
            for j in lo[1]..=hi[1] {
                for k in lo[2]..=hi[2] {
                    let v = self.at.get(&[i, j, k]).map_or(&[][..], |v| v);
                    let near = |&&q: &&u32| norm(sub(points[q as usize], p)) <= self.tol;
                    if let Some(&q) = v.iter().find(near) {
                        return Some(q);
                    }
                }
            }
        }
        None
    }
}

/// A side of a column: its area vector and the middle of its parts.
#[derive(Clone, Copy, Default)]
struct Lateral {
    area: P3,
    sum: P3,
    weight: f64,
}

impl Lateral {
    fn add(&mut self, a: P3, c: P3) {
        let w = norm(a);
        self.area = add(self.area, a);
        self.sum = add(self.sum, scale(c, w));
        self.weight += w;
    }

    fn middle(&self) -> P3 {
        scale(self.sum, 1.0 / self.weight.max(f64::MIN_POSITIVE))
    }
}

/// How loud the value of a cell comes back to it in one step of a diffusion
/// equation. The flux through a face that leans has a part across the line
/// of the centroids, taken from the least-squares gradients of the last step.
/// That of the cell itself depends on its own value: in a small cell with
/// all its neighbours to one side (the first cell of a column with its feet
/// on a corner) this part can be larger than what the matrix holds, and then
/// the value grows from step to step. Above 1 it does so whatever the cells
/// about do. `faces`: the area vector out of the cell, the centroid of the
/// face, the point across (on a wall the centroid of the face).
fn echo(at: P3, faces: &[(P3, P3, P3)]) -> f64 {
    let mut m = [[0.0; 3]; 3];
    let (mut b, mut own, mut sum) = ([0.0; 3], [0.0; 3], 0.0);
    for &(s, c, x) in faces {
        let d = sub(x, at);
        let (dd, ds) = (dot(d, d), dot(d, s));
        if dd <= 0.0 || ds <= 0.0 {
            continue;
        }
        for i in 0..3 {
            m[i] = add(m[i], scale(d, d[i] / dd));
        }
        b = sub(b, scale(d, 1.0 / dd));
        let g = dot(s, s) / ds;
        sum += g;
        let w = if x == c {
            1.0
        } else {
            (dot(sub(x, c), s) / ds).clamp(0.0, 1.0)
        };
        own = add(own, scale(sub(s, scale(d, g)), w));
    }
    let k = [cross(m[1], m[2]), cross(m[2], m[0]), cross(m[0], m[1])];
    let det = dot(m[0], k[0]);
    if sum <= 0.0 || det <= 1e-12 * (m[0][0] + m[1][1] + m[2][2]).powi(3) {
        return 0.0;
    }
    // (the matrix is symmetric)
    let g = (0..3).fold([0.0; 3], |g, i| add(g, scale(k[i], b[i] / det)));
    (dot(g, own) / sum).abs()
}

/// The quality that belongs to an [`echo`] of 0: one of 0.6 is as poor as
/// [`POOR`], one of 0.86 as [`BAD`].
const STILL: f64 = 0.875;

/// The pieces and their columns while they are joined.
struct Joiner<'a> {
    b: &'a Builder<'a>,
    pieces: &'a [Piece],
    /// Piece on the right of a directed edge of the rings.
    of: HashMap<(u32, u32), u32>,
    /// Place of the foot of every corner (equal feet have one number).
    foot: Vec<u32>,
    group: Vec<u32>,
    members: Vec<Vec<u32>>,
    /// Centroids of the probed cells of every column.
    mid: Vec<Vec<P3>>,
    /// The probed layers.
    probe: Vec<usize>,
    s: Vec<f64>,
    /// Quality below which a column with this piece is mended.
    poor: Vec<f64>,
    joined: usize,
}

/// Quality (smallest cosine between a face and the line between its cells)
/// below which a column is mended.
const POOR: f64 = 0.35;
/// The same where the columns are left as they come ([`Calm`]), and for the
/// cells above that wrap round an edge.
const BAD: f64 = 0.12;

impl<'a> Joiner<'a> {
    fn new(b: &'a Builder<'a>, pieces: &'a [Piece]) -> Self {
        let mut of = HashMap::new();
        for (i, p) in pieces.iter().enumerate() {
            let k = p.ring.len();
            for j in 0..k {
                of.insert((p.ring[j], p.ring[(j + 1) % k]), i as u32);
            }
        }
        let mut place: HashMap<[u64; 3], u32> = HashMap::new();
        let foot = b
            .corners
            .iter()
            .map(|c| {
                let n = place.len() as u32;
                *place.entry(c.p.map(|v| (v + 0.0).to_bits())).or_insert(n)
            })
            .collect();
        let nl = b.opt.count;
        let mut probe = vec![0, nl / 2, nl - 1];
        probe.dedup();
        let s = b.opt.fractions();
        let mut j = Self {
            b,
            pieces,
            of,
            foot,
            group: (0..pieces.len() as u32).collect(),
            members: (0..pieces.len() as u32).map(|i| vec![i]).collect(),
            mid: Vec::new(),
            probe,
            s,
            poor: pieces
                .iter()
                .map(|p| {
                    if b.calm.has(b.area(&p.ring, 1.0).1) {
                        BAD
                    } else {
                        POOR
                    }
                })
                .collect(),
            joined: 0,
        };
        j.mid = pieces.par_iter().map(|p| j.middles(&p.ring)).collect();
        j
    }

    fn small(&self, i: usize, area: f64) -> bool {
        area < self.b.opt.min_column * self.pieces[i].size
    }

    /// Centroids of the probed cells over a ring.
    fn middles(&self, ring: &[u32]) -> Vec<P3> {
        self.probe.iter().map(|&k| self.middle(ring, k)).collect()
    }

    /// Centroid of the cell in layer `k` over a ring.
    fn middle(&self, ring: &[u32], k: usize) -> P3 {
        let (lo, hi) = (self.s[k], self.s[k + 1]);
        let (mut c, mut w) = ([0.0; 3], 0.0);
        for g in [0.211_324_865_405_187_1, 0.788_675_134_594_812_9] {
            let (a, x) = self.b.area(ring, lo + g * (hi - lo));
            let a = norm(a).max(f64::MIN_POSITIVE);
            c = add(c, scale(x, a));
            w += a;
        }
        scale(c, 1.0 / w)
    }

    /// The ring round the pieces `un` when they can make one column.
    fn outline(&self, un: &[u32]) -> Option<Vec<u32>> {
        let rings: Vec<&[u32]> = un
            .iter()
            .map(|&m| self.pieces[m as usize].ring.as_slice())
            .collect();
        outline(&rings)
    }

    /// The smallest cosine between the faces of the column over `ring` and
    /// the lines between its cells and theirs. `own` tells the pieces of the
    /// column (its sides lie against the others).
    fn quality(&self, un: &[u32], ring: &[u32], mid: &[P3]) -> f64 {
        let b = self.b;
        let cos = |d: P3, s: P3| {
            let w = norm(d) * norm(s);
            if w > 0.0 { dot(d, s) / w } else { 1.0 }
        };
        let mut q = 1.0f64;
        // the feet: no edge twice in one direction
        let k = ring.len();
        let mut e: Vec<(u32, u32)> = (0..k)
            .map(|i| {
                (
                    self.foot[ring[i] as usize],
                    self.foot[ring[(i + 1) % k] as usize],
                )
            })
            .filter(|e| e.0 != e.1)
            .collect();
        e.sort_unstable();
        let line = un.iter().all(|&m| self.pieces[m as usize].line);
        if e.windows(2).any(|w| w[0] == w[1]) || (line && b.turns(ring) > 2) {
            return -1.0;
        }
        // the cells above
        let last = mid[mid.len() - 1];
        let mut tops: Vec<(u32, Lateral)> = Vec::new();
        for &m in un {
            let p = &self.pieces[m as usize];
            let (a, c) = b.area(&p.ring, 1.0);
            let n = tops.iter().position(|t| t.0 == p.owner).unwrap_or_else(|| {
                tops.push((p.owner, Lateral::default()));
                tops.len() - 1
            });
            tops[n].1.add(a, c);
        }
        for (o, a) in &tops {
            q = q.min(cos(sub(last, b.centroid[*o as usize]), a.area));
        }
        // the faces of the probed cells, out of them, with the point across
        let mut round: Vec<Vec<(P3, P3, P3)>> = vec![Vec::new(); self.probe.len()];
        for (o, a) in &tops {
            let n = self.probe.len() - 1;
            round[n].push((scale(a.area, -1.0), a.middle(), b.centroid[*o as usize]));
        }
        // between the layers and the wall
        let (up, _) = b.area(ring, 1.0);
        for (i, &l) in self.probe.iter().enumerate() {
            for lev in [l, l + 1] {
                let (a, c) = b.area(ring, self.s[lev]);
                if lev == l && l > 0 {
                    round[i].push((a, c, self.middle(ring, l - 1)));
                } else if lev > l && lev < b.opt.count {
                    round[i].push((scale(a, -1.0), c, self.middle(ring, lev)));
                } else if lev == 0 && norm(a) >= 1e-6 * norm(up) {
                    round[i].push((a, c, c));
                }
                if norm(a) < 1e-3 * norm(up) {
                    continue;
                }
                // (rings are turned into the body)
                let d = if lev == l {
                    sub(c, mid[i])
                } else {
                    sub(mid[i], c)
                };
                q = q.min(cos(d, a));
            }
        }
        // the sides
        let mut sides: Vec<(u32, Vec<Lateral>)> = Vec::new();
        for i in 0..k {
            let (u, v) = (ring[i], ring[(i + 1) % k]);
            let Some(&o) = self.of.get(&(v, u)) else {
                continue;
            };
            let h = self.group[o as usize];
            if self.pieces[o as usize].flat {
                continue;
            }
            let at = |c: u32, s: f64| {
                let c = &b.corners[c as usize];
                add(c.p, scale(sub(c.x, c.p), s))
            };
            let n = sides.iter().position(|x| x.0 == h).unwrap_or_else(|| {
                sides.push((h, vec![Lateral::default(); self.probe.len()]));
                sides.len() - 1
            });
            for (w, &l) in self.probe.iter().enumerate() {
                let (s0, s1) = (self.s[l], self.s[l + 1]);
                // [v0, u0, u1, v1], out of the column
                let (v0, u0, u1, v1) = (at(v, s0), at(u, s0), at(u, s1), at(v, s1));
                let a = scale(cross(sub(u1, v0), sub(v1, u0)), 0.5);
                let c = scale(add(add(v0, u0), add(u1, v1)), 0.25);
                sides[n].1[w].add(a, c);
            }
        }
        for (h, a) in &sides {
            for (w, s) in a.iter().enumerate() {
                let o = self.mid[*h as usize][w];
                q = q.min(cos(sub(o, mid[w]), s.area));
                round[w].push((s.area, s.middle(), o));
            }
        }
        for (faces, &at) in round.iter().zip(mid) {
            q = q.min(STILL * (1.0 - echo(at, faces)));
        }
        q
    }

    /// How far the feet of a ring lie off their mean plane, and the height
    /// of the first cell over the ring.
    fn bend(&self, ring: &[u32]) -> (f64, f64) {
        let at = |c: u32| &self.b.corners[c as usize];
        let n = unit(self.b.area(ring, 0.0).0).unwrap_or([0.0; 3]);
        let mut mid = [0.0; 3];
        for &c in ring {
            mid = add(mid, scale(at(c).p, 1.0 / ring.len() as f64));
        }
        let off = ring
            .iter()
            .map(|&c| dot(sub(at(c).p, mid), n).abs())
            .fold(0.0, f64::max);
        let up = ring
            .iter()
            .map(|&c| norm(sub(at(c).x, at(c).p)))
            .fold(f64::INFINITY, f64::min);
        (off, up * self.s[1])
    }

    /// Whether joining two columns bends the first cells: the feet of the
    /// union `ring` lie off one plane by more than a small part of the
    /// height of the first cell, and by more than those of the columns `g`
    /// and `h` alone. The faces between two layers of such a column are
    /// pieces with different normals, whose common centroid lies beside
    /// those of the cells by many heights (a skewness far above 1).
    fn bent(&self, g: u32, h: u32, ring: &[u32]) -> bool {
        let (off, first) = self.bend(ring);
        off > FLAT * first
            && [g, h].into_iter().all(|c| {
                self.outline(&self.members[c as usize])
                    .is_none_or(|r| off > 1.5 * self.bend(&r).0)
            })
    }

    /// The columns next to `g` and the length of the edges they share.
    fn neighbours(&self, un: &[u32], g: u32) -> Vec<(u32, f64)> {
        let mut cand: Vec<(u32, f64)> = Vec::new();
        for &m in un {
            let r = &self.pieces[m as usize].ring;
            for j in 0..r.len() {
                let (u, v) = (r[j], r[(j + 1) % r.len()]);
                let Some(&q) = self.of.get(&(v, u)) else {
                    continue;
                };
                let h = self.group[q as usize];
                if h == g || self.pieces[q as usize].flat {
                    continue;
                }
                let (cu, cv) = (&self.b.corners[u as usize], &self.b.corners[v as usize]);
                let l = 0.5 * (norm(sub(cu.x, cv.x)) + norm(sub(cu.p, cv.p)));
                match cand.iter_mut().find(|c| c.0 == h) {
                    Some(c) => c.1 += l,
                    None => cand.push((h, l)),
                }
            }
        }
        cand
    }

    fn set(&mut self, g: u32, un: Vec<u32>, mid: Vec<P3>) {
        for &m in &un {
            self.group[m as usize] = g;
        }
        self.members[g as usize] = un;
        self.mid[g as usize] = mid;
    }

    /// Quality below which column `g` is mended.
    fn poor(&self, g: u32) -> f64 {
        self.poor[self.members[g as usize][0] as usize]
    }

    fn now(&self, g: u32) -> f64 {
        let un = &self.members[g as usize];
        match self.outline(un) {
            Some(r) => self.quality(un, &r, &self.mid[g as usize]),
            None => -1.0,
        }
    }

    /// Joins column `g` with the neighbour that gives the best column;
    /// `better` asks for more quality than now.
    fn join_best(&mut self, g: u32, better: bool) -> bool {
        let un = self.members[g as usize].clone();
        let now = self.now(g);
        let line = self.pieces[un[0] as usize].line;
        let cand = self.neighbours(&un, g);
        let sum: f64 = cand.iter().map(|c| c.1).sum();
        let mut best: Option<(f64, u32, Vec<u32>, Vec<P3>)> = None;
        for (h, l) in cand {
            let mut all = un.clone();
            all.extend(&self.members[h as usize]);
            all.sort_unstable();
            if better {
                let a: f64 = all.iter().map(|&m| self.pieces[m as usize].area).sum();
                if a > 2.0 * self.pieces[un[0] as usize].size {
                    continue;
                }
            }
            let Some(r) = self.b.joinable(self.pieces, &all) else {
                continue;
            };
            // a small column is better than a bent one; a poor one is not
            let bent = self.bent(g, h, &r) || self.b.folded(&r);
            if bent && !better {
                continue;
            }
            let mid = self.middles(&r);
            let q = self.quality(&all, &r, &mid);
            // (a small column is worse than a leaning one)
            if (better && q < now + 0.02) || (q < BAD && q < now) {
                continue;
            }
            let alike = self.pieces[self.members[h as usize][0] as usize].line == line;
            let v = q.min(0.4) + 0.2 * l / sum + if alike { 0.1 } else { 0.0 }
                - if bent { 0.4 } else { 0.0 };
            if best.as_ref().is_none_or(|b| v > b.0) {
                best = Some((v, h, all, mid));
            }
        }
        let Some((_, h, all, mid)) = best else {
            return false;
        };
        self.members[h as usize].clear();
        self.members[g as usize].clear();
        self.set(g.min(h), all, mid);
        self.joined += 1;
        true
    }

    /// Moves one piece of column `g` to a neighbour where that mends it.
    fn move_best(&mut self, g: u32) -> bool {
        let un = self.members[g as usize].clone();
        if un.len() < 2 {
            return false;
        }
        let now = self.now(g);
        type Part = (u32, Vec<u32>, Vec<P3>);
        let mut best: Option<(f64, Part, Part)> = None;
        for &m in &un {
            let rest: Vec<u32> = un.iter().copied().filter(|&x| x != m).collect();
            let Some(r0) = self.outline(&rest) else {
                continue;
            };
            let mid0 = self.middles(&r0);
            // its own column, or that of a neighbour
            let mut to: Vec<Vec<u32>> = Vec::new();
            if now < BAD || !self.small(m as usize, self.pieces[m as usize].area) {
                to.push(vec![m]);
            }
            for (h, _) in self.neighbours(&[m], g) {
                let mut all = self.members[h as usize].clone();
                all.push(m);
                all.sort_unstable();
                to.push(all);
            }
            for all in to {
                let Some(r1) = self.b.joinable(self.pieces, &all) else {
                    continue;
                };
                if all.len() > 1 && self.b.folded(&r1) {
                    continue;
                }
                let mid1 = self.middles(&r1);
                // both columns as they would be
                let h = if all.len() == 1 {
                    m
                } else {
                    self.group[*all.iter().find(|&&x| x != m).unwrap_or(&m) as usize]
                };
                if all.len() == 1 && !self.members[m as usize].is_empty() && m != g {
                    continue;
                }
                let (g1, h1) = if h == g { (rest[0], m) } else { (g, h) };
                let old = (
                    self.members[g as usize].clone(),
                    self.mid[g as usize].clone(),
                    self.members[h1 as usize].clone(),
                    self.mid[h1 as usize].clone(),
                );
                if g1 != g {
                    continue;
                }
                self.set(g1, rest.clone(), mid0.clone());
                self.set(h1, all.clone(), mid1.clone());
                let q = self
                    .quality(&rest, &r0, &mid0)
                    .min(self.quality(&all, &r1, &mid1));
                self.set(h1, old.2, old.3);
                self.set(g, old.0, old.1);
                if q > now + 0.02 && best.as_ref().is_none_or(|b| q > b.0) {
                    best = Some((q, (g1, rest.clone(), mid0.clone()), (h1, all, mid1)));
                }
            }
        }
        let Some((_, a, b)) = best else {
            return false;
        };
        self.set(a.0, a.1, a.2);
        self.set(b.0, b.1, b.2);
        true
    }

    /// One sweep over the poor columns; whether anything changed.
    fn mend(&mut self) -> bool {
        let mut bad: Vec<(f64, u32)> = (0..self.members.len() as u32)
            .into_par_iter()
            .filter(|&g| {
                !self.members[g as usize].is_empty()
                    && !self.pieces[self.members[g as usize][0] as usize].flat
            })
            .map(|g| (self.now(g), g))
            .filter(|q| q.0 < self.poor(q.1))
            .collect();
        bad.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut any = false;
        for (_, g) in bad {
            if self.members[g as usize].is_empty() || self.now(g) >= self.poor(g) {
                continue;
            }
            any |= self.move_best(g) || self.join_best(g, true);
        }
        any
    }
}

/// The points put into the wall edges: an edge goes through one point, its
/// two parts can go through others.
#[derive(Debug, Default)]
struct Zip {
    via: HashMap<(u32, u32), u32>,
}

impl Zip {
    /// Adds the points between `a` and `b` to `out`.
    fn between(&self, a: u32, b: u32, out: &mut Vec<u32>) {
        if let Some(&m) = self.via.get(&key(a, b)) {
            self.between(a, m, out);
            out.push(m);
            self.between(m, b, out);
        }
    }

    /// Leads the edge from `a` to `b` through `m`, unless one of the two
    /// parts goes through the edge itself.
    fn put(&mut self, a: u32, b: u32, m: u32) -> bool {
        let mut p = vec![a];
        self.between(a, m, &mut p);
        p.push(m);
        self.between(m, b, &mut p);
        p.push(b);
        if self.via.contains_key(&key(a, b)) || p.windows(2).any(|w| key(w[0], w[1]) == key(a, b)) {
            return false;
        }
        self.via.insert(key(a, b), m);
        true
    }
}

fn key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// The foot next to `q`, a point near the wall within the boundaries
/// `planes`.
fn foot_near(wall: &Wall<'_>, q: P3, planes: &[P3]) -> Option<(P3, P3)> {
    wall.foot(q, planes)
}

/// Removes repeated neighbours of a ring and its spikes (there and back
/// along one edge, where the feet turn round on a sharp edge of the body).
pub(super) fn dedupe(r: &mut Vec<u32>) {
    let mut i = 0;
    while r.len() > 1 && i < r.len() {
        let k = r.len();
        if r[i] == r[(i + 1) % k] || (k > 2 && r[i] == r[(i + 2) % k]) {
            // (a a) to (a), (a b a) to (a a)
            r.remove((i + 1) % k);
            i = i.saturating_sub(3);
        } else {
            i += 1;
        }
    }
}

/// The ring round `rings` (turned alike, joined along their common edges),
/// `None` unless it is a single ring that passes every corner once.
pub(super) fn outline(rings: &[&[u32]]) -> Option<Vec<u32>> {
    if let [r] = rings {
        return Some(r.to_vec());
    }
    let mut next: Vec<(u32, u32)> = Vec::new();
    for r in rings {
        for i in 0..r.len() {
            next.push((r[i], r[(i + 1) % r.len()]));
        }
    }
    let set: std::collections::HashSet<(u32, u32)> = next.iter().copied().collect();
    if set.len() != next.len() {
        return None;
    }
    let rest: Vec<(u32, u32)> = next
        .into_iter()
        .filter(|&(u, v)| !set.contains(&(v, u)))
        .collect();
    let mut map: HashMap<u32, u32> = HashMap::new();
    for &(u, v) in &rest {
        if map.insert(u, v).is_some() {
            return None;
        }
    }
    let start = rest.first()?.0;
    let mut out = vec![start];
    let mut at = *map.get(&start)?;
    while at != start {
        if out.len() > rest.len() {
            return None;
        }
        out.push(at);
        at = *map.get(&at)?;
    }
    (out.len() == rest.len() && out.len() >= 3).then_some(out)
}

/// Area of a background cell across the direction `n`: its shadow.
pub(super) fn shadow(mesh: &Mesh, geo: &Geometry, c: usize, n: P3) -> f64 {
    0.5 * mesh
        .cell_face_iter(c)
        .map(|(f, _)| dot(geo.face_area[f], n).abs())
        .sum::<f64>()
}

/// The cut without wall faces that lie back to back: where the outer
/// surface leaves a gap without width, they become a face between their
/// cells, or nothing within one cell. `None` when there are none.
pub(super) fn close_gaps(mesh: &Mesh, first_wall: usize) -> Result<Option<Mesh>, String> {
    let start = mesh.boundaries[first_wall].start;
    let lowest = |r: &[u32]| {
        let k = r.len();
        let i = (0..k).min_by_key(|&i| r[i]).unwrap_or(0);
        (0..k).map(|j| r[(i + j) % k]).collect::<Vec<u32>>()
    };
    let mut at: HashMap<Vec<u32>, usize> = HashMap::new();
    let mut other = vec![usize::MAX; mesh.n_faces() - start];
    let mut any = false;
    for f in start..mesh.n_faces() {
        let r = lowest(mesh.face(f));
        let mut q: Vec<u32> = r.clone();
        q[1..].reverse();
        if let Some(g) = at.remove(&q) {
            other[f - start] = g;
            other[g - start] = f;
            any = true;
        } else {
            at.insert(r, f);
        }
    }
    if !any {
        return Ok(None);
    }
    let mut b = MeshBuilder::new(mesh.points.clone(), mesh.n_cells);
    b.allow_shared_pairs();
    b.set_zones(mesh.zones.clone(), mesh.cell_zone.clone());
    for bd in &mesh.boundaries {
        b.declare_boundary(&bd.name);
    }
    let ni = mesh.n_interior_faces();
    for f in 0..mesh.n_faces() {
        let r = mesh.face(f);
        if f < ni {
            b.add_interior(r, mesh.owner[f], mesh.neighbour[f]);
            continue;
        }
        if f >= start && other[f - start] != usize::MAX {
            let g = other[f - start];
            if f < g && mesh.owner[f] != mesh.owner[g] {
                b.add_interior(r, mesh.owner[f], mesh.owner[g]);
            }
            continue;
        }
        let k = mesh.boundary_of(f).ok_or("a boundary face")?;
        b.add_boundary(r, mesh.owner[f], &mesh.boundaries[k].name);
    }
    b.finish().map(Some)
}
