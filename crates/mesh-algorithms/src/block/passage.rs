//! Blade passages blocked as a stack from hub to shroud (BS-24: stacks and
//! bodies in a passage; BS-26: one sector whose cut faces match): one
//! passage of a vaned wheel, between a hub and a shroud that turn about one
//! axis and two cut faces through that axis, with one vane that runs from
//! the hub to the shroud.
//!
//! **Method**, as turbomachinery meshers block a passage:
//!
//! 1. *Stations.* The meridional curves of hub and shroud (position `a`
//!    along the axis, radius `r`; inlet to outlet), each read by its share
//!    `u` of its length, give the station of span share `t` as the curve
//!    `(1 − t)·hub(u) + t·shroud(u)` turned about the axis: a blade-to-blade
//!    surface between hub and shroud (the S1 surface of Wu 1952, here a
//!    surface of revolution).
//! 2. *Plane.* On a station the meridional length `m′ = ∫ dm / r` and the
//!    angle `θ` about the axis are conformal coordinates: `ds² = dm² + r²
//!    dθ² = r² (dm′² + dθ²)`, so an angle in the plane is the angle on the
//!    surface. The cut faces are the lines `θ = 0` and `θ = pitch`, and the
//!    turn from one to the other is a shift by the pitch.
//! 3. *Vane section.* Every point of the vane gets its station `(u, t)` by
//!    Newton's method; the vane's section at `t` is the level line of `t`
//!    on its triangles, one closed loop.
//! 4. *Layout.* A ring one block thick round the section (six blocks: the
//!    leading edge, the two corners of the nose where the wall has turned
//!    by 45° from the nose's direction, and the same three at the trailing
//!    edge), and ten H blocks from the ring to the inlet, the outlet and
//!    the two cut lines: the standard blocking of a blade passage (C- and
//!    H-grids stacked from hub to tip, Chen and Schwab 1988), with the ring
//!    of the multi-element template of this crate (its thickness 5 % of the
//!    chord, at most 30 % of a gap). The nose's direction is the wall's
//!    mean normal over two ring thicknesses either side of the leading
//!    edge. A corner beside the nose is the section's point whose normal
//!    is nearest to 45° from that direction, and the ring's corner lies
//!    out from it along that direction turned by 45°, so it keeps its
//!    place from station to station whatever point a faceted nose offers.
//!    The lines from the ring leave it along the nose's direction (or
//!    square to it) and bend, as cubic curves, to run along the passage
//!    into the inlet and across it into the cut lines, so a staggered,
//!    cambered vane gets the layout of a vane in line with the passage
//!    turned with its nose and tail. The lines from the ring to the cut
//!    lines reach both cut lines at the same `m′`, so the two cut sides
//!    carry the same block corners, one the other shifted by the pitch.
//! 5. *Stack.* Every station has the same blocks; the blocks run from the
//!    hub station to the shroud station, and their edges along the span are
//!    splines through the stations between.
//! 6. *Cells.* Even cells of one size, the vane's perimeter at the middle
//!    station over a count; along the vane's sides, the ring's outer sides
//!    and the cut lines beside them the cells start at both ends from the
//!    cell across the ring grown once, so the cells round the ring do not
//!    jump in size where the short nose and tail meet the long sides.
//!
//! The hub and the shroud may curve (a radial wheel, whose flow turns
//! from along the axis to outward): the stations and `m′` follow their
//! meridional curves. The vane's rims, its open edges, need not lie on
//! those curves exactly: on a faceted hub that curves along the passage
//! they are off by the facets' chord error, and the sections at the hub
//! and the shroud are read just inside them.
//!
//! Limits: the cut faces are planes through the axis; the vane reaches
//! from the hub to the shroud and has one section at every station; the
//! nose and the tail are where the wall turns by 45° either side of the
//! point farthest up and down the passage. A vane staggered so far that
//! its nose comes near a cut line (a made-up vane of camber 50° and more)
//! leaves the lines to the inlet too little room to bend in.

use mesh_core::block::{BlockSpec, BlockTopology, Curve, Distribution, EdgeSpec, PatchSpec};
use mesh_core::geometry::Vec3;

/// A point of the plane of a station: (`m′`, `θ`), or (`a`, `r`) in the
/// meridional plane.
pub type P2 = [f64; 2];

/// The patch of the hub, the shroud and the vane.
pub const WALL: &str = "wall";
pub const INLET: &str = "inlet";
pub const OUTLET: &str = "outlet";
/// The cut face at the angle 0 and the one at the pitch.
pub const CUT_FIRST: &str = "cut_first";
pub const CUT_SECOND: &str = "cut_second";
/// The name of the layout in a proposal.
pub const LAYOUT: &str = "ring_h";

/// Thickness of the ring round the vane over its chord, and the largest
/// share of the gap to a cut line, the inlet or the outlet it takes (as the
/// multi-element template).
const RING: f64 = 0.05;
const RING_GAP_SHARE: f64 = 0.3;
/// The nose and tail corners: where the wall has turned this far from the
/// leading or the trailing edge (radians).
const CORNER_TURN: f64 = std::f64::consts::FRAC_PI_4;
/// Points of a vane's section closer than this share of its mean spacing
/// are one.
const SECTION_MERGE: f64 = 1e-3;
/// How far from the hub and the shroud the vane's rims may lie, as a
/// share of the span: the facets of a curved hub leave them off the
/// meridional curve by their chord error.
const RIM_REACH: f64 = 0.02;
/// Samples of a station's meridional curve for `m′`.
const MERIDIAN_SAMPLES: usize = 400;
/// Points of a straight line of the plane on its curve in space.
const LINE_POINTS: usize = 8;
/// Points of a line of the plane that bends from the ring to the inlet,
/// the outlet or a cut line.
const BENT_POINTS: usize = 16;

/// One passage as the stack reads it.
pub struct Passage<'a> {
    /// A point on the axis and the axis' unit direction.
    pub origin: Vec3,
    pub axis: Vec3,
    /// The unit vector square to the axis along the first cut face: the
    /// angle 0. Angles run counter-clockwise about `axis`.
    pub start: Vec3,
    /// The turn from the first cut face to the second through the passage
    /// (radians).
    pub pitch: f64,
    /// The meridional curves (`a`, `r`) of hub and shroud, inlet to outlet.
    pub hub: &'a [P2],
    pub shroud: &'a [P2],
    /// The vane's wall.
    pub vane_points: &'a [Vec3],
    pub vane_triangles: &'a [[usize; 3]],
}

#[derive(Clone, Copy, Debug)]
pub struct StackOptions {
    /// The cell size, away from the vane: its perimeter at the middle
    /// station over this.
    pub cells_around: usize,
    /// Largest growth from one cell to the next where the cells are not
    /// even.
    pub max_growth: f64,
    /// Stations from hub to shroud, both included.
    pub stations: usize,
}

impl Default for StackOptions {
    fn default() -> Self {
        Self {
            cells_around: 16,
            max_growth: 1.25,
            stations: 9,
        }
    }
}

/// The layout of one station in its plane.
#[derive(Clone, Debug)]
pub struct Plane {
    /// The span share of the station.
    pub t: f64,
    /// The vertices of the layout (see the constants `LE` to `T_B`).
    pub vertices: Vec<P2>,
    /// The edges: their two vertices and their points from the first to
    /// the second, both included.
    pub edges: Vec<([usize; 2], Vec<P2>)>,
    /// The blocks by their four vertices.
    pub quads: Vec<[usize; 4]>,
    /// The vane's section, counter-clockwise.
    pub section: Vec<P2>,
    /// The ring's thickness, the inlet's and the outlet's `m′`, the pitch.
    pub ring: f64,
    pub inlet: f64,
    pub outlet: f64,
    pub pitch: f64,
}

/// A passage blocked as a stack.
#[derive(Clone, Debug)]
pub struct Stacked {
    /// Patches [`WALL`], [`INLET`], [`OUTLET`], [`CUT_FIRST`] and
    /// [`CUT_SECOND`]; no surfaces.
    pub topology: BlockTopology,
    /// The faces of the [`WALL`] patch on the hub, on the shroud and on
    /// the vane: the caller lays them on its surfaces.
    pub hub_faces: Vec<[usize; 4]>,
    pub shroud_faces: Vec<[usize; 4]>,
    pub vane_faces: Vec<[usize; 4]>,
    /// The layouts of the hub station, the middle one and the shroud's.
    pub planes: [Plane; 3],
    pub cell_size: f64,
    /// Cells along the span, round the vane and across the ring.
    pub span_cells: usize,
    pub around_cells: usize,
    pub ring_cells: usize,
}

// the vertices of a station's layout: the vane's six, counter-clockwise
// from the leading edge, the same six on the ring, the inlet's and the
// outlet's corners and points, the feet of the lines on the cut lines
const LE: usize = 0;
const LOW: usize = 1;
const TEL: usize = 2;
const TE: usize = 3;
const TEU: usize = 4;
const UP: usize = 5;
const O: usize = 6;
const IB: usize = 12;
const IT: usize = 13;
const EB: usize = 14;
const ET: usize = 15;
const I_LO: usize = 16;
const I_MID: usize = 17;
const I_UP: usize = 18;
const E_LO: usize = 19;
const E_MID: usize = 20;
const E_UP: usize = 21;
const B_F: usize = 22;
const B_B: usize = 23;
const T_F: usize = 24;
const T_B: usize = 25;
const VERTICES: usize = 26;

/// The classes of edges that carry one cell count each.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Class {
    Nose,
    Side,
    Tail,
    In,
    Out,
    GapLow,
    GapUp,
    Ring,
}

/// The place of [`Class::Ring`] in [`CLASSES`].
const RING_CLASS: usize = 7;

const CLASSES: [Class; 8] = [
    Class::Nose,
    Class::Side,
    Class::Tail,
    Class::In,
    Class::Out,
    Class::GapLow,
    Class::GapUp,
    Class::Ring,
];

/// How an edge's points are made.
#[derive(Clone, Copy, Debug)]
enum Shape {
    /// The vane's section from one of its vertices to the next.
    Vane(usize),
    /// The ring's outer side from one of its vertices to the next.
    Outer(usize),
    Straight,
}

/// The edges of the layout: vertices, class, shape.
fn edge_list() -> Vec<([usize; 2], Class, Shape)> {
    let side = [
        Class::Nose,
        Class::Side,
        Class::Tail,
        Class::Tail,
        Class::Side,
        Class::Nose,
    ];
    let mut e = Vec::new();
    for (k, &class) in side.iter().enumerate() {
        let next = (k + 1) % 6;
        e.push(([k, next], class, Shape::Vane(k)));
        e.push(([O + k, O + next], class, Shape::Outer(k)));
        e.push(([k, O + k], Class::Ring, Shape::Straight));
    }
    for (a, b, c) in [
        (IB, B_F, Class::In),
        (B_F, B_B, Class::Side),
        (B_B, EB, Class::Out),
        (IT, T_F, Class::In),
        (T_F, T_B, Class::Side),
        (T_B, ET, Class::Out),
        (IB, I_LO, Class::GapLow),
        (I_LO, I_MID, Class::Nose),
        (I_MID, I_UP, Class::Nose),
        (I_UP, IT, Class::GapUp),
        (EB, E_LO, Class::GapLow),
        (E_LO, E_MID, Class::Tail),
        (E_MID, E_UP, Class::Tail),
        (E_UP, ET, Class::GapUp),
        (I_LO, O + LOW, Class::In),
        (I_MID, O + LE, Class::In),
        (I_UP, O + UP, Class::In),
        (B_F, O + LOW, Class::GapLow),
        (T_F, O + UP, Class::GapUp),
        (B_B, O + TEL, Class::GapLow),
        (T_B, O + TEU, Class::GapUp),
        (O + TEL, E_LO, Class::Out),
        (O + TE, E_MID, Class::Out),
        (O + TEU, E_UP, Class::Out),
    ] {
        e.push(([a, b], c, Shape::Straight));
    }
    e
}

/// The blocks of the layout, counter-clockwise in the plane but for the
/// ring's.
fn quad_list() -> Vec<[usize; 4]> {
    let mut q: Vec<[usize; 4]> = (0..6)
        .map(|k| {
            let next = (k + 1) % 6;
            [k, next, O + next, O + k]
        })
        .collect();
    q.extend([
        [IB, B_F, O + LOW, I_LO],
        [I_LO, O + LOW, O + LE, I_MID],
        [I_MID, O + LE, O + UP, I_UP],
        [I_UP, O + UP, T_F, IT],
        [B_F, B_B, O + TEL, O + LOW],
        [O + UP, O + TEU, T_B, T_F],
        [B_B, EB, E_LO, O + TEL],
        [O + TEL, E_LO, E_MID, O + TE],
        [O + TE, E_MID, E_UP, O + TEU],
        [O + TEU, E_UP, ET, T_B],
    ]);
    q
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn dist(a: P2, b: P2) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn lerp(a: P2, b: P2, s: f64) -> P2 {
    [a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])]
}

/// A polyline read by its share of length.
struct Polyline {
    points: Vec<P2>,
    /// The share of length at each point, 0 to 1.
    share: Vec<f64>,
}

impl Polyline {
    fn new(points: &[P2]) -> Result<Self, String> {
        let mut p: Vec<P2> = Vec::with_capacity(points.len());
        for &q in points {
            if !(q[0].is_finite() && q[1].is_finite()) {
                return Err("a meridional curve has a point that is not finite".into());
            }
            if p.last().is_none_or(|&l| dist(l, q) > 0.0) {
                p.push(q);
            }
        }
        if p.len() < 2 {
            return Err("a meridional curve needs two distinct points".into());
        }
        let mut s = vec![0.0];
        for w in p.windows(2) {
            let l = s[s.len() - 1] + dist(w[0], w[1]);
            s.push(l);
        }
        let total = s[s.len() - 1];
        for x in &mut s {
            *x /= total;
        }
        Ok(Self {
            points: p,
            share: s,
        })
    }

    /// The segment that holds `u` (the first or the last one beyond the
    /// ends) and the place in it.
    fn segment(&self, u: f64) -> (usize, f64) {
        let n = self.points.len();
        let k = match self.share.partition_point(|&s| s <= u) {
            0 => 0,
            i => (i - 1).min(n - 2),
        };
        let (s0, s1) = (self.share[k], self.share[k + 1]);
        (k, (u - s0) / (s1 - s0))
    }

    fn at(&self, u: f64) -> P2 {
        let (k, s) = self.segment(u);
        lerp(self.points[k], self.points[k + 1], s)
    }

    /// The derivative by `u` (on the segment that holds `u`).
    fn slope(&self, u: f64) -> P2 {
        let (k, _) = self.segment(u);
        let d = sub(self.points[k + 1], self.points[k]);
        let ds = self.share[k + 1] - self.share[k];
        [d[0] / ds, d[1] / ds]
    }
}

/// The channel between hub and shroud in the meridional plane.
struct Channel {
    hub: Polyline,
    shroud: Polyline,
}

impl Channel {
    fn at(&self, u: f64, t: f64) -> P2 {
        lerp(self.hub.at(u), self.shroud.at(u), t)
    }

    /// The station (`u`, `t`) of the meridional point `q`; `None` when
    /// Newton's method does not land on it.
    fn locate(&self, q: P2, scale: f64) -> Option<(f64, f64)> {
        // the start: the nearest of the middle curve's samples
        let mut u = (0..=64)
            .map(|i| i as f64 / 64.0)
            .min_by(|&a, &b| dist(self.at(a, 0.5), q).total_cmp(&dist(self.at(b, 0.5), q)))?;
        let mut t = 0.5;
        for _ in 0..60 {
            let f = sub(self.at(u, t), q);
            if f[0].hypot(f[1]) <= 1e-13 * scale {
                return Some((u, t));
            }
            let (h, s) = (self.hub.slope(u), self.shroud.slope(u));
            let du = [(1.0 - t) * h[0] + t * s[0], (1.0 - t) * h[1] + t * s[1]];
            let dt = sub(self.shroud.at(u), self.hub.at(u));
            let det = du[0] * dt[1] - du[1] * dt[0];
            if det.abs() <= f64::EPSILON * scale * scale {
                return None;
            }
            let step_u = (f[0] * dt[1] - f[1] * dt[0]) / det;
            let step_t = (du[0] * f[1] - du[1] * f[0]) / det;
            u = (u - step_u).clamp(-0.5, 1.5);
            t = (t - step_t).clamp(-0.5, 1.5);
        }
        let f = sub(self.at(u, t), q);
        (f[0].hypot(f[1]) <= 1e-9 * scale).then_some((u, t))
    }
}

/// One station: its meridional curve and `m′` along it.
struct Station {
    t: f64,
    u: Vec<f64>,
    m: Vec<f64>,
}

impl Station {
    fn new(ch: &Channel, t: f64) -> Result<Self, String> {
        let u: Vec<f64> = (0..=MERIDIAN_SAMPLES)
            .map(|i| i as f64 / MERIDIAN_SAMPLES as f64)
            .collect();
        let mut m = vec![0.0];
        for w in u.windows(2) {
            let (a, b) = (ch.at(w[0], t), ch.at(w[1], t));
            let r = 0.5 * (a[1] + b[1]);
            if r.is_nan() || r <= 0.0 {
                return Err("the passage reaches the axis between hub and shroud".into());
            }
            let l = m[m.len() - 1] + dist(a, b) / r;
            m.push(l);
        }
        Ok(Self { t, u, m })
    }

    fn length(&self) -> f64 {
        self.m[self.m.len() - 1]
    }

    fn m_of(&self, u: f64) -> f64 {
        let n = self.u.len();
        let k = match self.u.partition_point(|&x| x <= u) {
            0 => 0,
            i => (i - 1).min(n - 2),
        };
        let s = (u - self.u[k]) / (self.u[k + 1] - self.u[k]);
        self.m[k] + s * (self.m[k + 1] - self.m[k])
    }

    fn u_of(&self, m: f64) -> f64 {
        let n = self.m.len();
        let k = match self.m.partition_point(|&x| x <= m) {
            0 => 0,
            i => (i - 1).min(n - 2),
        };
        let s = (m - self.m[k]) / (self.m[k + 1] - self.m[k]);
        self.u[k] + s * (self.u[k + 1] - self.u[k])
    }
}

/// The axis frame of the passage.
struct Frame {
    origin: Vec3,
    axis: Vec3,
    e1: Vec3,
    e2: Vec3,
}

impl Frame {
    fn point(&self, q: P2, theta: f64) -> Vec3 {
        self.origin + self.axis * q[0] + (self.e1 * theta.cos() + self.e2 * theta.sin()) * q[1]
    }

    /// (`a`, `r`) and `θ` of a point.
    fn coords(&self, p: Vec3) -> (P2, f64) {
        let d = p - self.origin;
        let a = d.dot(self.axis);
        let (x, y) = (d.dot(self.e1), d.dot(self.e2));
        ([a, x.hypot(y)], y.atan2(x))
    }
}

/// The vane's section at span share `t`: the level line of the vertices'
/// shares `ts` on the triangles, as points (`u`, `θ`); one closed loop.
fn section(
    triangles: &[[usize; 3]],
    ts: &[f64],
    us: &[f64],
    thetas: &[f64],
    t: f64,
) -> Result<Vec<P2>, String> {
    use std::collections::HashMap;
    let above = |v: usize| ts[v] > t;
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut point: HashMap<(usize, usize), P2> = HashMap::new();
    let mut links: HashMap<(usize, usize), Vec<(usize, usize)>> = HashMap::new();
    for tri in triangles {
        let crossing: Vec<(usize, usize)> = (0..3)
            .map(|i| (tri[i], tri[(i + 1) % 3]))
            .filter(|&(a, b)| above(a) != above(b))
            .map(|(a, b)| key(a, b))
            .collect();
        if crossing.len() != 2 {
            continue;
        }
        for &(a, b) in &crossing {
            point.entry((a, b)).or_insert_with(|| {
                let s = (t - ts[a]) / (ts[b] - ts[a]);
                [
                    us[a] + s * (us[b] - us[a]),
                    thetas[a] + s * (thetas[b] - thetas[a]),
                ]
            });
        }
        links.entry(crossing[0]).or_default().push(crossing[1]);
        links.entry(crossing[1]).or_default().push(crossing[0]);
    }
    if links.values().any(|l| l.len() != 2) {
        return Err(format!(
            "the vane's section at span share {t:.3} is no closed loop: the vane has an open edge there"
        ));
    }
    let Some(&first) = links.keys().min() else {
        return Err(format!("the vane has no section at span share {t:.3}"));
    };
    let mut loop_ = vec![first];
    let mut prev = first;
    let mut here = links[&first][0];
    while here != first {
        loop_.push(here);
        let next = if links[&here][0] == prev {
            links[&here][1]
        } else {
            links[&here][0]
        };
        prev = here;
        here = next;
        if loop_.len() > links.len() {
            break;
        }
    }
    if loop_.len() != links.len() {
        return Err(format!(
            "the vane's section at span share {t:.3} is {} pieces: the stack needs one vane from hub to shroud",
            if loop_.len() < links.len() {
                "more than one loop"
            } else {
                "a broken loop"
            }
        ));
    }
    // a level through a vertex crosses all its edges at that vertex, and a
    // level just beside a row of vertices crosses the edges from each
    // vertex next to it: one point for them, those closer than a small
    // share of the loop's mean spacing
    let raw: Vec<P2> = loop_.iter().map(|k| point[k]).collect();
    let length: f64 = (0..raw.len())
        .map(|i| dist(raw[i], raw[(i + 1) % raw.len()]))
        .sum();
    let near = SECTION_MERGE * length / raw.len().max(1) as f64;
    let mut out: Vec<P2> = Vec::with_capacity(raw.len());
    for &q in &raw {
        if out.last().is_none_or(|&l| dist(l, q) > near) {
            out.push(q);
        }
    }
    while out.len() > 1 && dist(out[0], out[out.len() - 1]) <= near {
        out.pop();
    }
    Ok(out)
}

/// The outward normal of a counter-clockwise loop at point `i`.
fn normal(p: &[P2], i: usize) -> P2 {
    let n = p.len();
    let d = sub(p[(i + 1) % n], p[(i + n - 1) % n]);
    let l = d[0].hypot(d[1]);
    [d[1] / l, -d[0] / l]
}

fn signed_area(p: &[P2]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % n]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum::<f64>()
}

/// The layout of one station in its plane: `section` is the vane's
/// section in (`m′`, `θ`), the inlet at `m′ = inlet`, the outlet at
/// `outlet`, the cut lines at `θ = 0` and `θ = pitch`.
fn plane(t: f64, section: Vec<P2>, inlet: f64, outlet: f64, pitch: f64) -> Result<Plane, String> {
    let mut s = section;
    if s.len() < 8 {
        return Err(format!(
            "the vane's section at span share {t:.3} has fewer than 8 points"
        ));
    }
    if signed_area(&s) < 0.0 {
        s.reverse();
    }
    let n = s.len();
    // the trailing edge: farthest down the passage; the leading edge:
    // farthest from it
    let te0 = (0..n)
        .max_by(|&a, &b| s[a][0].total_cmp(&s[b][0]))
        .unwrap_or(0);
    let le0 = (0..n)
        .max_by(|&a, &b| dist(s[a], s[te0]).total_cmp(&dist(s[b], s[te0])))
        .unwrap_or(0);
    s.rotate_left(le0);
    let te = (te0 + n - le0) % n;
    // the ring: 5 % of the chord, at most 30 % of the gaps round the vane
    let chord = dist(s[0], s[te]);
    let (lo, hi) = s
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
            (lo.min(p[1]), hi.max(p[1]))
        });
    let gap = lo
        .min(pitch - hi)
        .min(s[0][0] - inlet)
        .min(outlet - s[te][0]);
    if gap.is_nan() || gap <= 0.0 {
        return Err(format!(
            "the vane's section at span share {t:.3} reaches a cut face, the inlet or the outlet"
        ));
    }
    let mut ring = (RING * chord).min(RING_GAP_SHARE * gap);
    // the nose's direction: the wall's mean normal over twice the ring's
    // thickness either side of the leading edge, square to the chord
    // between the two ends of that stretch; steadier than the normal at
    // one point of a faceted section, read between rows of the vane's
    // points, and the same as that normal where the nose is round and
    // even. The tail's the same.
    let mut along = vec![0.0; n + 1];
    for i in 0..n {
        along[i + 1] = along[i] + dist(s[i], s[(i + 1) % n]);
    }
    let perimeter = along[n];
    let at_arc = |x: f64| -> P2 {
        let x = x.rem_euclid(perimeter);
        let i = along.partition_point(|&a| a <= x).clamp(1, n) - 1;
        let piece = along[i + 1] - along[i];
        let f = if piece > 0.0 {
            (x - along[i]) / piece
        } else {
            0.0
        };
        lerp(s[i], s[(i + 1) % n], f)
    };
    let mean_normal = |i: usize, reach: f64| -> P2 {
        let d = sub(at_arc(along[i] + reach), at_arc(along[i] - reach));
        let l = d[0].hypot(d[1]);
        [d[1] / l, -d[0] / l]
    };
    let (n_le, n_te) = (mean_normal(0, 2.0 * ring), mean_normal(te, 2.0 * ring));
    // the ring leaves the leading (trailing) edge along the nose's (tail's)
    // direction, and the corners beside it lie where the wall has turned
    // by 45° from that direction: a nose leaning to one side of its edge,
    // as where a cambered vane's thickness is laid on across the passage,
    // gets its corners as far round on either side
    let mut normals: Vec<P2> = (0..n).map(|i| normal(&s, i)).collect();
    normals[0] = n_le;
    normals[te] = n_te;
    let turn_of = |i: usize, from: usize| {
        let (a, b) = (normals[i], normals[from]);
        (a[0] * b[0] + a[1] * b[1]).clamp(-1.0, 1.0).acos()
    };
    let turned = |i: usize, from: usize| turn_of(i, from) >= CORNER_TURN - 1e-9;
    // of the first point that has turned by 45° and the one before it,
    // the one whose normal is nearer to 45°
    let nearer =
        |found: Option<usize>, before: usize, from: usize, keep: &dyn Fn(usize) -> bool| {
            found.map(|i| {
                let near = |k: usize| (turn_of(k, from) - CORNER_TURN).abs();
                if keep(before) && near(before) < near(i) {
                    before
                } else {
                    i
                }
            })
        };
    let low = (1..te).find(|&i| turned(i, 0));
    let low = nearer(low, low.unwrap_or(1).wrapping_sub(1), 0, &|k| {
        k >= 1 && k < te
    });
    let tel = (1..te).rev().find(|&i| turned(i, te));
    let tel = nearer(tel, tel.unwrap_or(0) + 1, te, &|k| k >= 1 && k < te);
    let teu = (te + 1..n).find(|&i| turned(i, te));
    let teu = nearer(teu, teu.unwrap_or(1).wrapping_sub(1), te, &|k| {
        k > te && k < n
    });
    let up = (te + 1..n).rev().find(|&i| turned(i, 0));
    let up = nearer(up, up.unwrap_or(0) + 1, 0, &|k| k > te && k < n);
    let idx = match (low, tel, teu, up) {
        (Some(a), Some(b), Some(c), Some(d)) if a < b && c < d => [0, a, b, te, c, d],
        _ => {
            return Err(format!(
                "the vane's section at span share {t:.3} has no nose and tail where its wall turns by 45° on either side"
            ));
        }
    };
    // the ring's corners beside the nose and the tail lie where the wall
    // has turned by 45°: out along the nose's (tail's) direction turned
    // that far, and not along the normal of the point picked, which on a
    // sharp, faceted nose swings by a facet's turn from one station to
    // the next and takes the edges along the span with it
    let rotate = |d: P2, by: f64| -> P2 {
        let (sin, cos) = by.sin_cos();
        [cos * d[0] - sin * d[1], sin * d[0] + cos * d[1]]
    };
    normals[idx[LOW]] = rotate(n_le, CORNER_TURN);
    normals[idx[UP]] = rotate(n_le, -CORNER_TURN);
    normals[idx[TEL]] = rotate(n_te, -CORNER_TURN);
    normals[idx[TEU]] = rotate(n_te, CORNER_TURN);
    // the ring's outer side may not fold where the wall is concave
    let offset = |d: f64| -> Vec<P2> {
        (0..n)
            .map(|i| [s[i][0] + d * normals[i][0], s[i][1] + d * normals[i][1]])
            .collect()
    };
    let folds = |o: &[P2]| {
        (0..n).any(|i| {
            let (a, b) = (sub(s[(i + 1) % n], s[i]), sub(o[(i + 1) % n], o[i]));
            a[0] * b[0] + a[1] * b[1] <= 0.0
        })
    };
    let mut outer = offset(ring);
    let mut halved = 0;
    while folds(&outer) {
        halved += 1;
        if halved > 6 {
            return Err(format!(
                "the ring round the vane's section at span share {t:.3} folds where its wall is concave"
            ));
        }
        ring *= 0.5;
        outer = offset(ring);
    }
    let mut v = vec![[0.0; 2]; VERTICES];
    for k in 0..6 {
        v[k] = s[idx[k]];
        v[O + k] = outer[idx[k]];
    }
    v[IB] = [inlet, 0.0];
    v[IT] = [inlet, pitch];
    v[EB] = [outlet, 0.0];
    v[ET] = [outlet, pitch];
    // the lines from the ring to the inlet, the outlet and the cut lines
    // leave it as they would round a vane in line with the passage, turned
    // with the nose (or the tail): along the wall's normal at the leading
    // (trailing) edge, and square to it from the corners beside it; then
    // they bend to run along the passage into the inlet (outlet) and
    // across it into the cut lines. The three lines to the inlet end at
    // the leading edge's θ, the outer two as far from the middle one as
    // their corners lie across the nose's direction, so they keep their
    // order however the vane is staggered. (Ends moved further, with the
    // nose, leave the gap to one cut line thin at the inlet, its cells
    // much smaller than those across the pair: part 10 of the design note.)
    let turn = |d: P2, quarter: f64| -> P2 { [-quarter * d[1], quarter * d[0]] };
    let ends = |mid: usize, sides: [usize; 2], across: P2| -> [f64; 3] {
        let b = sides.map(|k| {
            let d = sub(v[O + k], v[O + mid]);
            d[0] * across[0] + d[1] * across[1]
        });
        let at = v[O + mid][1];
        [at + b[0], at, at + b[1]]
    };
    let at_inlet = ends(LE, [LOW, UP], turn(n_le, -1.0));
    let at_outlet = ends(TE, [TEL, TEU], turn(n_te, 1.0));
    v[I_LO] = [inlet, at_inlet[0]];
    v[I_MID] = [inlet, at_inlet[1]];
    v[I_UP] = [inlet, at_inlet[2]];
    v[E_LO] = [outlet, at_outlet[0]];
    v[E_MID] = [outlet, at_outlet[1]];
    v[E_UP] = [outlet, at_outlet[2]];
    // the lines to the cut lines reach both at the same m′
    let front = 0.5 * (v[O + LOW][0] + v[O + UP][0]);
    let back = 0.5 * (v[O + TEL][0] + v[O + TEU][0]);
    v[B_F] = [front, 0.0];
    v[T_F] = [front, pitch];
    v[B_B] = [back, 0.0];
    v[T_B] = [back, pitch];
    // each line: from its corner, the direction it leaves in, its end and
    // the direction it arrives in
    let (up_passage, down_passage, down_cut, up_cut) =
        ([-1.0, 0.0], [1.0, 0.0], [0.0, -1.0], [0.0, 1.0]);
    let lines: [(usize, P2, usize, P2); 10] = [
        (O + LOW, n_le, I_LO, up_passage),
        (O + LE, n_le, I_MID, up_passage),
        (O + UP, n_le, I_UP, up_passage),
        (O + LOW, turn(n_le, 1.0), B_F, down_cut),
        (O + UP, turn(n_le, -1.0), T_F, up_cut),
        (O + TEL, n_te, E_LO, down_passage),
        (O + TE, n_te, E_MID, down_passage),
        (O + TEU, n_te, E_UP, down_passage),
        (O + TEL, turn(n_te, -1.0), B_B, down_cut),
        (O + TEU, turn(n_te, 1.0), T_B, up_cut),
    ];
    let bent = |from: usize, leave: P2, to: usize, arrive: P2| -> Vec<P2> {
        let (a, b) = (v[from], v[to]);
        let chord = sub(b, a);
        let length = chord[0].hypot(chord[1]);
        let off = |d: P2| (d[0] * chord[1] - d[1] * chord[0]).abs() / length;
        // in line with the passage: a straight line, as before
        if length == 0.0 || (off(leave) < 1e-9 && off(arrive) < 1e-9) {
            return vec![a, b];
        }
        let h = length / 3.0;
        let (c1, c2) = (
            [a[0] + h * leave[0], a[1] + h * leave[1]],
            [b[0] - h * arrive[0], b[1] - h * arrive[1]],
        );
        (0..=BENT_POINTS)
            .map(|i| {
                let t = i as f64 / BENT_POINTS as f64;
                let w = [
                    (1.0 - t).powi(3),
                    3.0 * t * (1.0 - t).powi(2),
                    3.0 * t * t * (1.0 - t),
                    t.powi(3),
                ];
                [
                    w[0] * a[0] + w[1] * c1[0] + w[2] * c2[0] + w[3] * b[0],
                    w[0] * a[1] + w[1] * c1[1] + w[2] * c2[1] + w[3] * b[1],
                ]
            })
            .collect()
    };
    let order_ok = inlet < front
        && front < back
        && back < outlet
        && 0.0 < v[I_LO][1]
        && v[I_LO][1] < v[I_MID][1]
        && v[I_MID][1] < v[I_UP][1]
        && v[I_UP][1] < pitch
        && 0.0 < v[E_LO][1]
        && v[E_LO][1] < v[E_MID][1]
        && v[E_MID][1] < v[E_UP][1]
        && v[E_UP][1] < pitch;
    if !order_ok {
        return Err(format!(
            "the blocks round the vane's section at span share {t:.3} do not fit between the inlet, the outlet and the cut faces"
        ));
    }
    let between = |pts: &[P2], k: usize| -> Vec<P2> {
        let (a, b) = (idx[k], idx[(k + 1) % 6]);
        let end = if b == 0 { n } else { b };
        let mut out: Vec<P2> = pts[a..end].to_vec();
        out.push(pts[b % n]);
        out
    };
    let edges: Vec<([usize; 2], Vec<P2>)> = edge_list()
        .into_iter()
        .map(|(e, _, shape)| {
            let pts = match shape {
                Shape::Vane(k) => between(&s, k),
                Shape::Outer(k) => between(&outer, k),
                Shape::Straight => {
                    match lines.iter().find(|l| [l.0, l.2] == e || [l.2, l.0] == e) {
                        Some(&(from, leave, to, arrive)) => {
                            let mut pts = bent(from, leave, to, arrive);
                            if e[0] != from {
                                pts.reverse();
                            }
                            pts
                        }
                        None => vec![v[e[0]], v[e[1]]],
                    }
                }
            };
            (e, pts)
        })
        .collect();
    let p = Plane {
        t,
        vertices: v,
        edges,
        quads: quad_list(),
        section: s,
        ring,
        inlet,
        outlet,
        pitch,
    };
    // every block turns one way round its sides (the ring's the other way)
    for (q, quad) in p.quads.iter().enumerate() {
        let mut outline: Vec<P2> = Vec::new();
        for c in 0..4 {
            let (a, b) = (quad[c], quad[(c + 1) % 4]);
            let pts = p
                .edges
                .iter()
                .find_map(|(e, pts)| {
                    if *e == [a, b] {
                        Some(pts.clone())
                    } else if *e == [b, a] {
                        Some(pts.iter().rev().copied().collect())
                    } else {
                        None
                    }
                })
                .ok_or("the layout misses an edge of a block")?;
            outline.extend_from_slice(&pts[..pts.len() - 1]);
        }
        let area = signed_area(&outline);
        if !(if q < 6 { area < 0.0 } else { area > 0.0 }) {
            return Err(format!(
                "block {q} of the layout at span share {t:.3} turns the wrong way round"
            ));
        }
    }
    Ok(p)
}

/// The cells of an edge of length `length` with cells of `size`, at least
/// one; with a first cell `first` grown by `growth` from one end (or from
/// both, `ends` = 2) as many as reach `size`.
fn cells(length: f64, size: f64, first: Option<f64>, growth: f64, ends: usize) -> usize {
    let even = ((length / size).round() as usize).max(1);
    let Some(f) = first.filter(|&f| f > 0.0 && f < size) else {
        return even;
    };
    // grown cells from each end until a cell reaches the size
    let (mut n, mut covered, mut h) = (0, 0.0, f);
    while h < size && n < 200 {
        covered += h;
        h *= growth;
        n += 1;
    }
    let grown = (ends * n) as f64;
    let rest = (length - ends as f64 * covered).max(0.0);
    (grown as usize + (rest / size).ceil() as usize).max(even)
}

/// Block the passage as a stack from hub to shroud.
pub fn stack(p: &Passage, o: &StackOptions) -> Result<Stacked, String> {
    if o.stations < 2 {
        return Err("the stack needs at least two stations".into());
    }
    if !(p.pitch > 0.0 && p.pitch < std::f64::consts::PI) {
        return Err("the pitch of the passage must lie between 0 and 180°".into());
    }
    let axis = p.axis / p.axis.length();
    let e1 = p.start - axis * p.start.dot(axis);
    let e1 = e1 / e1.length();
    let frame = Frame {
        origin: p.origin,
        axis,
        e1,
        e2: axis.cross(e1),
    };
    let ch = Channel {
        hub: Polyline::new(p.hub)?,
        shroud: Polyline::new(p.shroud)?,
    };
    // the size of the passage, for tolerances
    let scale = p
        .hub
        .iter()
        .chain(p.shroud)
        .fold(0.0f64, |s, q| s.max(q[0].abs()).max(q[1].abs()))
        .max(f64::MIN_POSITIVE);
    // every vane point on its station
    let (mut ts, mut us, mut thetas) = (Vec::new(), Vec::new(), Vec::new());
    for &x in p.vane_points {
        let (q, theta) = frame.coords(x);
        let (u, t) = ch.locate(q, scale).ok_or(
            "a point of the vane lies off the channel between hub and shroud (the meridional curves do not reach it)",
        )?;
        ts.push(t);
        us.push(u);
        // angles from the first cut face, across the passage
        thetas.push(theta.rem_euclid(std::f64::consts::TAU));
    }
    // the vane's two rims, where it stands on the hub and on the shroud:
    // its open edges. On a faceted hub that curves along the passage they
    // lie a little off the meridional curve, either side of it.
    let mut used: std::collections::HashMap<(usize, usize), usize> = Default::default();
    for tri in p.vane_triangles {
        for i in 0..3 {
            let (a, b) = (tri[i], tri[(i + 1) % 3]);
            *used.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    // the span shares of the hub rim's and the shroud rim's points
    let none = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut low, mut high) = (none, none);
    for (&(a, b), _) in used.iter().filter(|(_, n)| **n == 1) {
        for t in [ts[a], ts[b]] {
            let rim = if t < 0.5 { &mut low } else { &mut high };
            *rim = (rim.0.min(t), rim.1.max(t));
        }
    }
    let on = |rim: (f64, f64), at: f64| {
        rim.0 <= rim.1 && rim.0 >= at - RIM_REACH && rim.1 <= at + RIM_REACH
    };
    if !(on(low, 0.0) && on(high, 1.0)) {
        let say = |rim: (f64, f64)| match rim.0 <= rim.1 {
            true => format!("from {:.3} to {:.3}", rim.0, rim.1),
            false => "nowhere (the vane is closed there)".to_string(),
        };
        return Err(format!(
            "the vane ends at the span shares {} and {}: the stack needs a vane that stands on the hub (0) and on the shroud (1)",
            say(low),
            say(high)
        ));
    }
    // the sections at the hub and the shroud: just inside both rims
    let reach = 1e-6;
    let (tmin, tmax) = (low.1, high.0);
    let k_last = o.stations - 1;
    let shares: Vec<f64> = (0..o.stations).map(|k| k as f64 / k_last as f64).collect();
    let mut stations = Vec::with_capacity(o.stations);
    let mut planes = Vec::with_capacity(o.stations);
    for &t in &shares {
        let st = Station::new(&ch, t)?;
        // the section just inside the vane's span at the hub and the shroud
        let level = t.clamp(tmin + reach, tmax - reach);
        let sec = section(p.vane_triangles, &ts, &us, &thetas, level)?;
        let sec: Vec<P2> = sec.iter().map(|q| [st.m_of(q[0]), q[1]]).collect();
        planes.push(plane(t, sec, 0.0, st.length(), p.pitch)?);
        stations.push(st);
    }
    let to3 = |k: usize, q: P2| -> Vec3 {
        let st = &stations[k];
        frame.point(ch.at(st.u_of(q[0]), st.t), q[1])
    };
    // the points of an edge of a plane in space: a straight line by
    // LINE_POINTS points
    let path = |k: usize, pts: &[P2]| -> Vec<Vec3> {
        if pts.len() == 2 {
            (0..=LINE_POINTS)
                .map(|i| to3(k, lerp(pts[0], pts[1], i as f64 / LINE_POINTS as f64)))
                .collect()
        } else {
            pts.iter().map(|&q| to3(k, q)).collect()
        }
    };
    let polyline_length =
        |pts: &[Vec3]| -> f64 { pts.windows(2).map(|w| (w[1] - w[0]).length()).sum() };
    // the cell size: the vane's perimeter at the middle station
    let mid = k_last / 2;
    let around: f64 = {
        let sec = &planes[mid].section;
        let mut pts: Vec<Vec3> = sec.iter().map(|&q| to3(mid, q)).collect();
        pts.push(pts[0]);
        polyline_length(&pts)
    };
    let size = around / o.cells_around.max(4) as f64;
    // counts per class from the longest edge of the class at hub and
    // shroud
    let list = edge_list();
    let index = |c: Class| CLASSES.iter().position(|x| *x == c).unwrap_or(0);
    let mut longest = [0.0f64; 8];
    for (e, (_, class, _)) in list.iter().enumerate() {
        for k in [0, k_last] {
            let l = polyline_length(&path(k, &planes[k].edges[e].1));
            longest[index(*class)] = longest[index(*class)].max(l);
        }
    }
    let mut count: Vec<usize> = longest
        .iter()
        .map(|&l| cells(l, size, None, o.max_growth, 1))
        .collect();
    // the cell across the ring at hub and shroud: the sides start from it
    // grown once
    let ring_cells = count[RING_CLASS];
    let outer_cell = |k: usize| -> f64 {
        list.iter()
            .enumerate()
            .filter(|(_, (_, class, _))| *class == Class::Ring)
            .map(|(e, _)| polyline_length(&path(k, &planes[k].edges[e].1)) / ring_cells as f64)
            .fold(f64::INFINITY, f64::min)
    };
    let beyond = [
        outer_cell(0) * o.max_growth,
        outer_cell(k_last) * o.max_growth,
    ];
    let least = |v: [f64; 2]| Some(v[0].min(v[1])).filter(|f| f.is_finite() && *f > 0.0);
    // the vane's sides, its ring's outer sides and the cut lines beside
    // them start from it at both ends: even cells along a side next to the
    // short nose and tail jump in size where they meet
    let side = index(Class::Side);
    count[side] = cells(longest[side], size, least(beyond), o.max_growth, 2);
    let count = count;
    let class_of = |a: usize, b: usize| -> usize {
        list.iter()
            .find(|(e, ..)| *e == [a, b] || *e == [b, a])
            .and_then(|(_, c, _)| CLASSES.iter().position(|x| x == c))
            .unwrap_or(0)
    };
    // the span: the longest line from hub to shroud
    let span_paths: Vec<Vec<Vec3>> = (0..VERTICES)
        .map(|v| {
            (0..o.stations)
                .map(|k| to3(k, planes[k].vertices[v]))
                .collect()
        })
        .collect();
    let span_longest = span_paths
        .iter()
        .map(|pts| polyline_length(pts))
        .fold(0.0, f64::max);
    let span_cells = cells(span_longest, size, None, o.max_growth, 2);
    // the topology: the hub station's vertices, then the shroud's
    let mut topo = BlockTopology::default();
    for k in [0, k_last] {
        for &q in &planes[k].vertices {
            topo.vertices.push(to3(k, q));
        }
    }
    let distinct = |pts: Vec<Vec3>, a: Vec3, b: Vec3| -> Vec<Vec3> {
        let tol = 1e-9 * scale;
        let mut out: Vec<Vec3> = Vec::new();
        for q in pts {
            if (q - a).length() > tol
                && (q - b).length() > tol
                && out.last().is_none_or(|l| (q - *l).length() > tol)
            {
                out.push(q);
            }
        }
        out
    };
    for (side_index, k) in [(0, 0), (1, k_last)] {
        for (e, (ends, class, _)) in list.iter().enumerate() {
            let pts = path(k, &planes[k].edges[e].1);
            let (a, b) = (
                side_index * VERTICES + ends[0],
                side_index * VERTICES + ends[1],
            );
            let through = distinct(
                pts[1..pts.len() - 1].to_vec(),
                topo.vertices[a],
                topo.vertices[b],
            );
            let distribution = match class {
                // along the vane, its ring and the cut lines beside them
                Class::Side => {
                    let at = beyond[side_index];
                    if at * (count[side] as f64) < polyline_length(&pts) {
                        Distribution::Tanh {
                            first: at,
                            last: at,
                        }
                    } else {
                        Distribution::Uniform
                    }
                }
                _ => Distribution::Uniform,
            };
            topo.edges.push(EdgeSpec {
                vertices: [a, b],
                curve: if through.is_empty() {
                    Curve::Line
                } else {
                    Curve::Spline { through }
                },
                distribution,
            });
        }
    }
    for (v, pts) in span_paths.iter().enumerate() {
        let (a, b) = (v, VERTICES + v);
        let through = distinct(
            pts[1..pts.len() - 1].to_vec(),
            topo.vertices[a],
            topo.vertices[b],
        );
        topo.edges.push(EdgeSpec {
            vertices: [a, b],
            curve: if through.is_empty() {
                Curve::Line
            } else {
                Curve::Spline { through }
            },
            distribution: Distribution::Uniform,
        });
    }
    // the blocks, right-handed: the plane's order turned over where the
    // span runs against it
    let hub_planes = &planes[0];
    for quad in &hub_planes.quads {
        let pv = |i: usize| topo.vertices[quad[i]];
        let up: Vec3 = (0..4).fold(Vec3::ZERO, |s, i| {
            s + topo.vertices[VERTICES + quad[i]] - pv(i)
        });
        let turn = (pv(2) - pv(0)).cross(pv(3) - pv(1));
        let q = if turn.dot(up) > 0.0 {
            *quad
        } else {
            [quad[0], quad[3], quad[2], quad[1]]
        };
        topo.blocks.push(BlockSpec {
            vertices: [
                q[0],
                q[1],
                q[2],
                q[3],
                VERTICES + q[0],
                VERTICES + q[1],
                VERTICES + q[2],
                VERTICES + q[3],
            ],
            cells: [
                count[class_of(q[0], q[1])],
                count[class_of(q[0], q[3])],
                span_cells,
            ],
            domain: "fluid".into(),
        });
    }
    // the patches
    let side_face = |a: usize, b: usize| [a, b, VERTICES + b, VERTICES + a];
    let hub_faces: Vec<[usize; 4]> = hub_planes.quads.clone();
    let shroud_faces: Vec<[usize; 4]> = hub_faces.iter().map(|q| q.map(|v| VERTICES + v)).collect();
    let vane_faces: Vec<[usize; 4]> = (0..6).map(|k| side_face(k, (k + 1) % 6)).collect();
    let wall: Vec<[usize; 4]> = hub_faces
        .iter()
        .chain(&shroud_faces)
        .chain(&vane_faces)
        .copied()
        .collect();
    let faces = |pairs: &[(usize, usize)]| -> Vec<[usize; 4]> {
        pairs.iter().map(|&(a, b)| side_face(a, b)).collect()
    };
    topo.patches = vec![
        PatchSpec {
            name: WALL.into(),
            faces: wall,
        },
        PatchSpec {
            name: INLET.into(),
            faces: faces(&[(IB, I_LO), (I_LO, I_MID), (I_MID, I_UP), (I_UP, IT)]),
        },
        PatchSpec {
            name: OUTLET.into(),
            faces: faces(&[(EB, E_LO), (E_LO, E_MID), (E_MID, E_UP), (E_UP, ET)]),
        },
        PatchSpec {
            name: CUT_FIRST.into(),
            faces: faces(&[(IB, B_F), (B_F, B_B), (B_B, EB)]),
        },
        PatchSpec {
            name: CUT_SECOND.into(),
            faces: faces(&[(IT, T_F), (T_F, T_B), (T_B, ET)]),
        },
    ];
    let around_cells = 2 * (count[0] + count[1] + count[2]);
    let three = [
        planes[0].clone(),
        planes[mid].clone(),
        planes[k_last].clone(),
    ];
    Ok(Stacked {
        topology: topo,
        hub_faces,
        shroud_faces,
        vane_faces,
        planes: three,
        cell_size: size,
        span_cells,
        around_cells,
        ring_cells,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    // Invariant: a loop read from its counter-clockwise start gets its six
    // ring vertices in order round it, the nose corners where its wall has
    // turned by 45° from the leading edge. A circle of 64 points about
    // (1, 0.5) in a passage from 0 to 2 with a pitch of 1 has them at 180°,
    // 225°, 315°, 0°, 45° and 135°, and the layout's 16 blocks turn one way
    // each. Breaks if the corners are searched from the wrong end or the
    // ring is laid inwards; the stack's tests see the vane only.
    #[test]
    fn a_round_section_gets_its_corners_every_45_degrees() {
        let c: Vec<P2> = (0..64)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / 64.0;
                [1.0 + 0.2 * a.cos(), 0.5 + 0.2 * a.sin()]
            })
            .collect();
        let p = plane(0.5, c, 0.0, 2.0, 1.0).unwrap();
        let angle = |v: usize| {
            let q = p.vertices[v];
            (q[1] - 0.5)
                .atan2(q[0] - 1.0)
                .to_degrees()
                .rem_euclid(360.0)
        };
        for (v, deg) in [
            (LE, 180.0),
            (LOW, 225.0),
            (TEL, 315.0),
            (TE, 0.0),
            (TEU, 45.0),
            (UP, 135.0),
        ] {
            let d = (angle(v) - deg).abs();
            assert!(d.min(360.0 - d) < 1e-6, "{v}: {}", angle(v));
        }
        // the ring outwards
        let r = dist(p.vertices[O + LE], [1.0, 0.5]);
        assert!((r - 0.2 - p.ring).abs() < 1e-9, "{r}");
        assert_eq!(p.quads.len(), 16);
        // the lines to the cut lines at the same m′ on both
        assert_eq!(p.vertices[B_F][0], p.vertices[T_F][0]);
        assert_eq!(p.vertices[B_B][0], p.vertices[T_B][0]);
    }

    /// The vane of the made-up test passage: hub radius 1, shroud 2, the
    /// axis z, a radial vane of elliptic section (0.6 by 0.06 rad about
    /// 22.5°) from z −0.6 to 0.6, its points spread by the turn of their
    /// normal at the mid radius.
    fn test_vane() -> (Vec<Vec3>, Vec<[usize; 3]>) {
        let (a, b) = (0.6, 1.5 * 0.06);
        vane(64, |phi| (b * phi.sin()).atan2(a * phi.cos()))
    }

    /// A radial vane of elliptic section (chord 1.2 along the axis, half
    /// thickness 0.06 rad) from radius 1 to 2 in ten steps, its section
    /// `around` points at the parameters `at(2π i / around)`.
    fn vane(around: usize, at: impl Fn(f64) -> f64) -> (Vec<Vec3>, Vec<[usize; 3]>) {
        bent_vane(around, at, |_| 0.0)
    }

    /// The vane of [`vane`] bent across the passage by `bend(z)` (rad).
    fn bent_vane(
        around: usize,
        at: impl Fn(f64) -> f64,
        bend: impl Fn(f64) -> f64,
    ) -> (Vec<Vec3>, Vec<[usize; 3]>) {
        let steps = 10;
        let mut points = Vec::new();
        for m in 0..=steps {
            let r = 1.0 + m as f64 / steps as f64;
            for i in 0..around {
                let psi = at(std::f64::consts::TAU * i as f64 / around as f64);
                let z = 0.6 * psi.cos();
                let theta = std::f64::consts::FRAC_PI_8 + bend(z) + 0.06 * psi.sin();
                points.push(Vec3::new(r * theta.cos(), r * theta.sin(), z));
            }
        }
        let mut triangles = Vec::new();
        for m in 0..steps {
            for i in 0..around {
                let (p, q) = (m * around + i, m * around + (i + 1) % around);
                triangles.push([p, q, q + around]);
                triangles.push([p, q + around, p + around]);
            }
        }
        (points, triangles)
    }

    fn test_stack() -> Stacked {
        let (points, triangles) = test_vane();
        stack_of(&points, &triangles)
    }

    fn stack_of(points: &[Vec3], triangles: &[[usize; 3]]) -> Stacked {
        let passage = Passage {
            origin: Vec3::ZERO,
            axis: Vec3::new(0.0, 0.0, 1.0),
            start: Vec3::new(1.0, 0.0, 0.0),
            pitch: std::f64::consts::FRAC_PI_4,
            hub: &[[-2.0, 1.0], [2.0, 1.0]],
            shroud: &[[-2.0, 2.0], [2.0, 2.0]],
            vane_points: points,
            vane_triangles: triangles,
        };
        let mut s = stack(&passage, &StackOptions::default()).unwrap();
        // the hub and the shroud are cylinders: their faces on them
        for (name, radius, faces) in [
            ("hub", 1.0, s.hub_faces.clone()),
            ("shroud", 2.0, s.shroud_faces.clone()),
        ] {
            s.topology.surfaces.push(mesh_core::block::SurfaceSpec {
                name: name.into(),
                surface: mesh_core::block::Surface::Cylinder {
                    point: Vec3::ZERO,
                    axis: Vec3::new(0.0, 0.0, 1.0),
                    radius,
                },
                faces,
            });
        }
        s
    }

    // Invariant: the test passage stacks into 16 blocks whose grid has no
    // folded cell, and every grid node of the first cut face, turned by the
    // pitch about the axis, is a node of the second cut face (a periodic
    // pair that matches node for node). Breaks if the lines to the cut
    // lines leave the ring at different m′, if the two cut sides get
    // different cell counts, or if a block is wound inside out; no other
    // test builds a stack.
    #[test]
    fn the_test_passage_stacks_into_blocks_whose_cut_faces_match_when_turned() {
        let s = test_stack();
        assert_eq!(s.topology.blocks.len(), 16);
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0);
        let patch = |name: &str| {
            s.topology
                .patches
                .iter()
                .position(|p| p.name == name)
                .unwrap()
        };
        let nodes = |p: usize| {
            let mut n: Vec<usize> = g
                .boundary
                .iter()
                .filter(|b| b.1 == p)
                .flat_map(|b| b.0)
                .collect();
            n.sort_unstable();
            n.dedup();
            n
        };
        let (first, second) = (nodes(patch(CUT_FIRST)), nodes(patch(CUT_SECOND)));
        assert_eq!(first.len(), second.len());
        let (c, sn) = (
            std::f64::consts::FRAC_PI_4.cos(),
            std::f64::consts::FRAC_PI_4.sin(),
        );
        let worst = first
            .iter()
            .map(|&i| {
                let x = g.points[i];
                let y = Vec3::new(c * x.x - sn * x.y, sn * x.x + c * x.y, x.z);
                second
                    .iter()
                    .map(|&j| (g.points[j] - y).length())
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0f64, f64::max);
        assert!(worst < 1e-9, "{worst}");
    }

    // Invariant: the cells of the test passage lean by less than 35° at
    // inner faces and at wall faces, no cell is 3 times its neighbour and
    // the scaled Jacobian stays above 0.7; its nose and tail are short
    // (one cell), its sides long. Breaks if the cells along the sides are
    // even (growth 3.7 where they meet the nose); the cut-face test sees
    // the nodes, not the cells.
    #[test]
    fn the_test_passage_has_fair_cells_with_its_sides_graded_from_the_ring() {
        let s = test_stack();
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert!(q.max_deg < 35.0, "{q:?}");
        assert!(q.max_boundary_deg < 35.0, "{q:?}");
        assert!(q.max_growth < 3.0, "{q:?}");
        assert!(q.min_scaled_jacobian > 0.7, "{q:?}");
        assert_eq!(s.span_cells, 6);
    }

    // Invariant: a vane faceted coarsely at its nose and tail (48 points
    // even in its parameter, the wall turning 66° at the nose point) keeps
    // its six corners apart at the hub and the shroud, where the section is
    // read just beside a row of the vane's vertices and the level crosses
    // two edges from each vertex 1e-7 apart. Breaks if those two points
    // stay two: the nose corner then lands on the next point, a block edge
    // of length 1e-7 and a hub face with two corners on one point. The
    // other tests use a vane spaced by the turn of its wall, whose nose
    // turns less from point to point.
    #[test]
    fn a_coarse_vane_keeps_the_corners_of_its_section_apart_at_hub_and_shroud() {
        let (points, triangles) = vane(48, |phi| phi);
        let s = stack_of(&points, &triangles);
        for plane in &s.planes {
            let chord = dist(plane.vertices[LE], plane.vertices[TE]);
            for a in 0..6 {
                for b in a + 1..6 {
                    let d = dist(plane.vertices[a], plane.vertices[b]);
                    assert!(d > 1e-3 * chord, "t {}: corners {a} {b} {d:e}", plane.t);
                }
            }
        }
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0);
    }

    // Invariant (BS-32, plan step 3): a cambered, staggered vane (the
    // test vane bent along the camber line of the cambered test part,
    // camber 40° at the mid radius, its nose 29° off the axis at the hub
    // and 48° at the shroud; 48 points round) is stacked into the 16
    // blocks of a vane in line with the passage, turned with its nose and
    // tail: the TFI grid folds no corner and its worst scaled Jacobian is
    // above 0.3, and at every station the corners of the nose lie as far
    // round on either side of the leading edge (arcs within a factor of
    // two). Its thickness is laid on across the passage, so its leading
    // edge (farthest from the trailing edge) is the corner of a nose that
    // leans to one side. Breaks if the corners turn from the normal at
    // the leading edge alone (one nose block then four times the other at
    // the hub, the grid folds), if the lines from the ring run straight
    // to the inlet (their ends cross at the shroud and the layout is
    // refused) or if the lines to the inlet end at the θ of their corners
    // (the same). The other tests have vanes in line with the passage.
    #[test]
    fn a_cambered_staggered_vane_is_stacked_as_one_in_line_turned_with_its_nose() {
        let k = 40f64.to_radians().tan() / 1.5;
        let (points, triangles) = bent_vane(
            48,
            |phi| phi,
            |z| {
                let x = z + 0.6;
                k * (x - x * x / 2.4) - k * 0.3
            },
        );
        let s = stack_of(&points, &triangles);
        for plane in &s.planes {
            let n = plane.section.len();
            let at = |v: usize| {
                plane
                    .section
                    .iter()
                    .position(|&q| q == plane.vertices[v])
                    .unwrap()
            };
            let arc = |from: usize, to: usize| -> f64 {
                (from..to)
                    .map(|i| dist(plane.section[i % n], plane.section[(i + 1) % n]))
                    .sum()
            };
            assert_eq!(at(LE), 0);
            let (low, up) = (arc(0, at(LOW)), arc(at(UP), n));
            assert!(low.max(up) < 2.0 * low.min(up), "t {}: {low} {up}", plane.t);
        }
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0, "{q:?}");
        assert!(q.min_scaled_jacobian > 0.3, "{q:?}");
    }

    /// A meridian that runs along the axis for `a` from the radius `r0`,
    /// turns outward on a quarter circle of radius `rho` and runs outward
    /// for `b`: (`a`, `r`) at the share `u` of its length (as the radial
    /// wheel test part).
    fn axial_to_radial(r0: f64, a: f64, rho: f64, b: f64, u: f64) -> P2 {
        let quarter = std::f64::consts::FRAC_PI_2 * rho;
        let l = u * (a + quarter + b);
        if l <= a {
            [l, r0]
        } else if l <= a + quarter {
            let phi = (l - a) / rho;
            [a + rho * phi.sin(), r0 + rho * (1.0 - phi.cos())]
        } else {
            [a + rho, r0 + rho + (l - a - quarter)]
        }
    }

    // Invariant (BS-32): a vane between a hub and a shroud that curve
    // from along the axis to outward (a radial wheel), read as an
    // engineer's file has it, is stacked into the 16 blocks: the
    // meridional curves are polylines of 56 pieces, and the vane's rims
    // lie on the true curves, off the polylines by the chord error of
    // their pieces (up to a thousandth of the span in the bends, nothing
    // on the straight runs). The sections at the hub and at the shroud
    // are read just inside the rims, the vane's open edges. Breaks if
    // they are read just inside
    // the lowest and the highest point of the vane instead (the level
    // then crosses the few edges at that point only: "no closed loop",
    // the state before this test), or if a rim off its curve by a chord
    // error counts as a vane that stops short. The other stacks have
    // straight meridians, which their rims lie on exactly.
    #[test]
    fn a_vane_on_a_curved_faceted_hub_is_stacked_from_its_rims() {
        use std::f64::consts::{FRAC_PI_4, FRAC_PI_8, TAU};
        let hub = |u: f64| axial_to_radial(1.0, 1.0, 2.0, 1.5, u);
        let shroud = |u: f64| axial_to_radial(2.0, 1.0, 1.5, 1.0, u);
        let (steps, around) = (10, 96);
        let mut points = Vec::new();
        for m in 0..=steps {
            let s = m as f64 / steps as f64;
            for i in 0..around {
                let a = TAU * i as f64 / around as f64;
                let u = 0.55 + 0.27 * a.cos();
                let q = lerp(hub(u), shroud(u), s);
                let theta = FRAC_PI_8 + 0.08 * a.sin() / q[1];
                points.push(Vec3::new(q[1] * theta.cos(), q[1] * theta.sin(), q[0]));
            }
        }
        let mut triangles = Vec::new();
        for m in 0..steps {
            for i in 0..around {
                let (p, q) = (m * around + i, m * around + (i + 1) % around);
                triangles.push([p, q, q + around]);
                triangles.push([p, q + around, p + around]);
            }
        }
        let line =
            |f: &dyn Fn(f64) -> P2| -> Vec<P2> { (0..=56).map(|k| f(k as f64 / 56.0)).collect() };
        let (hub_line, shroud_line) = (line(&hub), line(&shroud));
        let passage = Passage {
            origin: Vec3::ZERO,
            axis: Vec3::new(0.0, 0.0, 1.0),
            start: Vec3::new(1.0, 0.0, 0.0),
            pitch: FRAC_PI_4,
            hub: &hub_line,
            shroud: &shroud_line,
            vane_points: &points,
            vane_triangles: &triangles,
        };
        let s = stack(&passage, &StackOptions::default()).unwrap();
        assert_eq!(s.topology.blocks.len(), 16);
        // the sections at the hub and the shroud are whole: the leading
        // edge half way between the cut lines, the chord the vane's
        for plane in &s.planes {
            assert!(
                plane.section.len() > 90,
                "t {}: {}",
                plane.t,
                plane.section.len()
            );
            assert!(
                (plane.vertices[LE][1] - FRAC_PI_8).abs() < 1e-3,
                "t {}",
                plane.t
            );
            assert!(
                (plane.vertices[TE][1] - FRAC_PI_8).abs() < 1e-3,
                "t {}",
                plane.t
            );
        }
        // a vane that stops short of the shroud (its top row left out,
        // open at 0.9 of the span) is refused in words
        let short: Vec<[usize; 3]> = triangles[..2 * around * (steps - 1)].to_vec();
        let why = stack(
            &Passage {
                vane_triangles: &short,
                ..passage
            },
            &StackOptions::default(),
        )
        .unwrap_err();
        assert!(
            why.contains("stands on the hub (0) and on the shroud (1)"),
            "{why}"
        );
    }

    // Invariant: the ring's corners beside the nose and the tail stand
    // 45° from the nose's and the tail's direction, whichever point of a
    // faceted section the vane's corner fell on. A thin section (an
    // ellipse of half axes 0.5 and 0.02, 48 points) turns by more than
    // 45° from one point to the next at its nose, so the normal of the
    // point picked is 73° off the nose's direction, and how far depends
    // on the faceting; the ring's corner there lies out along the nose's
    // direction turned by 45° all the same. Breaks if the ring's corner
    // is laid out along the picked point's normal (the state before this
    // test: the block edges along the span of the radial wheel test part
    // zigzag from station to station). The round section's test above
    // has even facets of 5.6°, whose normals are within 3° of 45° either
    // way.
    #[test]
    fn the_ring_corners_of_a_thin_section_stand_45_degrees_from_its_nose() {
        let c: Vec<P2> = (0..48)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / 48.0;
                [1.0 + 0.5 * a.cos(), 0.5 + 0.02 * a.sin()]
            })
            .collect();
        let p = plane(0.5, c, 0.0, 2.0, 1.0).unwrap();
        let out = |v: usize| {
            let d = sub(p.vertices[O + v], p.vertices[v]);
            d[1].atan2(d[0]).to_degrees()
        };
        // the nose points up the passage (180°), the tail down it (0°)
        for (v, deg) in [
            (LE, 180.0),
            (LOW, 225.0),
            (TEL, 315.0),
            (TE, 0.0),
            (TEU, 45.0),
            (UP, 135.0),
        ] {
            let off = (out(v) - deg).rem_euclid(360.0);
            assert!(
                off.min(360.0 - off) < 1e-6,
                "vertex {v}: {} for {deg}",
                out(v)
            );
        }
    }
}
