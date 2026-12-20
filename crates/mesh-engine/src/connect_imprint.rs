//! The two sides of an interface of `mesh.connect` on one surface of
//! revolution: put onto it ([`snap`]) and joined into one conformal set of
//! interior faces ([`imprint`]).
//!
//! **The surface.** Both sides are bands round the axis whose outline in
//! the (r, z) half-plane (the meridian) is one straight line: a cylinder, a
//! cone or a disc. The side whose nodes lie closer to a straight line is
//! the reference: its line and the two ends of its band are the surface.
//! The nodes of both sides move onto the line, keeping their angle; the
//! nodes on the rim of a side (on an edge used by one face of the side) go
//! to the nearer end, and the inner nodes of the other side are stretched
//! along the line so that its band covers the reference band exactly. This
//! is what FoehnCraft's sliding mesh needs of the two boundaries it
//! imprints (one surface of revolution, both bands alike to round-off).
//!
//! **The imprint.** The surface is unrolled into the chart (u, m), u = θ r̄
//! the arc at the mean radius and m the length along the meridian. Every
//! face is a convex polygon there; every overlap of a face of side 0 with a
//! face of side 1 (the clip of two convex polygons, Sutherland and Hodgman
//! 1974) becomes an interior face between their cells: the supermesh of
//! Farrell and Maddison (2011), the common-refinement of Jiao and Heath
//! (2004). The corners of the overlaps are merged within a small distance
//! and mapped back onto the surface. A corner that lies on an edge of a
//! face of either side is put into every other face that has that edge (the
//! side faces of the cells next to the interface, the walls at its rim) and
//! into the overlaps along it, so every cell stays a closed polyhedron and
//! the mesh is conformal (no hanging node).

use std::collections::HashMap;
use std::f64::consts::TAU;

use mesh_core::geometry::Vec3;

/// A frame about the axis: θ, r, z of a point.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Axis {
    origin: Vec3,
    k: Vec3,
    e1: Vec3,
    e2: Vec3,
}

impl Axis {
    pub(crate) fn new(origin: Vec3, axis: Vec3) -> Self {
        let k = axis * (1.0 / axis.length());
        let ex = if k.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let e1 = ex - k * ex.dot(k);
        let e1 = e1 * (1.0 / e1.length());
        let e2 = k.cross(e1);
        Self { origin, k, e1, e2 }
    }

    /// (θ, r, z).
    fn cyl(&self, p: Vec3) -> (f64, f64, f64) {
        let v = p - self.origin;
        let (x, y) = (v.dot(self.e1), v.dot(self.e2));
        (y.atan2(x), x.hypot(y), v.dot(self.k))
    }

    fn point(&self, theta: f64, r: f64, z: f64) -> Vec3 {
        let (s, c) = theta.sin_cos();
        self.origin + self.k * z + (self.e1 * c + self.e2 * s) * r
    }
}

/// The meridian: the line a + m d in (r, z), the band m in [lo, hi].
#[derive(Clone, Copy, Debug)]
pub(crate) struct Meridian {
    a: [f64; 2],
    d: [f64; 2],
    lo: f64,
    hi: f64,
}

impl Meridian {
    fn at(&self, m: f64) -> [f64; 2] {
        [self.a[0] + m * self.d[0], self.a[1] + m * self.d[1]]
    }

    fn m_of(&self, p: [f64; 2]) -> f64 {
        (p[0] - self.a[0]) * self.d[0] + (p[1] - self.a[1]) * self.d[1]
    }

    fn off(&self, p: [f64; 2]) -> f64 {
        ((p[0] - self.a[0]) * self.d[1] - (p[1] - self.a[1]) * self.d[0]).abs()
    }

    /// Mean radius of the band (> 0 off the axis).
    fn mean_radius(&self) -> f64 {
        0.5 * (self.at(self.lo)[0] + self.at(self.hi)[0])
    }
}

/// What [`snap`] found and did.
#[derive(Clone, Debug)]
pub(crate) struct Snap {
    pub axis: Axis,
    pub meridian: Meridian,
    /// The side whose line is the surface.
    pub reference: usize,
    /// Largest distance of a node of each side from the line, before.
    pub off_line: [f64; 2],
    /// Largest move of a node of each side.
    pub moved: [f64; 2],
    /// The ends of each side's band along the meridian, before.
    pub band: [[f64; 2]; 2],
    /// Mean face size of each side.
    pub face_size: [f64; 2],
}

impl Snap {
    /// "cylinder", "cone" or "disc".
    pub(crate) fn shape(&self) -> &'static str {
        let [dr, dz] = self.meridian.d;
        if dr.abs() < 1e-9 {
            "cylinder"
        } else if dz.abs() < 1e-9 {
            "disc"
        } else {
            "cone"
        }
    }

    /// (r, z) of the two ends of the band.
    pub(crate) fn ends(&self) -> [[f64; 2]; 2] {
        [
            self.meridian.at(self.meridian.lo),
            self.meridian.at(self.meridian.hi),
        ]
    }
}

fn ring_area(points: &[Vec3], ring: &[usize]) -> f64 {
    let mut a = Vec3::ZERO;
    for (k, &p) in ring.iter().enumerate() {
        a = a + points[p].cross(points[ring[(k + 1) % ring.len()]]);
    }
    0.5 * a.length()
}

/// Line through points in the plane: centre, unit direction, largest
/// distance of a point from it.
fn fit_line(q: &[[f64; 2]]) -> ([f64; 2], [f64; 2], f64) {
    let n = q.len().max(1) as f64;
    let c = q
        .iter()
        .fold([0.0, 0.0], |s, p| [s[0] + p[0] / n, s[1] + p[1] / n]);
    let (mut sxx, mut sxy, mut syy) = (0.0, 0.0, 0.0);
    for p in q {
        let (x, y) = (p[0] - c[0], p[1] - c[1]);
        sxx += x * x;
        sxy += x * y;
        syy += y * y;
    }
    // direction of the larger eigenvalue of [[sxx sxy] [sxy syy]]
    let angle = 0.5 * (2.0 * sxy).atan2(sxx - syy);
    let d = [angle.cos(), angle.sin()];
    let off = q
        .iter()
        .map(|p| ((p[0] - c[0]) * d[1] - (p[1] - c[1]) * d[0]).abs())
        .fold(0.0, f64::max);
    (c, d, off)
}

/// Nodes on the rim of a set of faces: on an edge used by one face only.
fn rim_nodes(rings: &[&[usize]]) -> std::collections::HashSet<usize> {
    let mut count: HashMap<(usize, usize), u32> = HashMap::new();
    for ring in rings {
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            *count.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    count
        .into_iter()
        .filter(|&(_, c)| c == 1)
        .flat_map(|((a, b), _)| [a, b])
        .collect()
}

/// Put the nodes of both sides onto one surface of revolution about `axis`
/// (see the module notes). `sides` are the rings of the faces of each side.
pub(crate) fn snap(
    points: &mut [Vec3],
    sides: [&[&[usize]]; 2],
    axis: Axis,
) -> Result<Snap, String> {
    let mut nodes: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
    let mut rz: [Vec<[f64; 2]>; 2] = [Vec::new(), Vec::new()];
    let mut size = [0.0; 2];
    let mut fit = Vec::new();
    for w in 0..2 {
        if sides[w].is_empty() {
            return Err(format!("side {} has no faces", w + 1));
        }
        let mut n: Vec<usize> = sides[w].iter().flat_map(|r| r.iter().copied()).collect();
        n.sort_unstable();
        n.dedup();
        rz[w] = n
            .iter()
            .map(|&p| {
                let (_, r, z) = axis.cyl(points[p]);
                [r, z]
            })
            .collect();
        size[w] = sides[w]
            .iter()
            .map(|r| ring_area(points, r).sqrt())
            .sum::<f64>()
            / sides[w].len() as f64;
        nodes[w] = n;
        fit.push(fit_line(&rz[w]));
    }
    let reference = if fit[1].2 < fit[0].2 { 1 } else { 0 };
    let other = 1 - reference;
    let (c, d, _) = fit[reference];
    let mut meridian = Meridian {
        a: c,
        d,
        lo: 0.0,
        hi: 0.0,
    };
    let off_line = [
        rz[0].iter().map(|&p| meridian.off(p)).fold(0.0, f64::max),
        rz[1].iter().map(|&p| meridian.off(p)).fold(0.0, f64::max),
    ];
    if off_line[other] > 0.1 * size[other] {
        return Err(format!(
            "the two sides do not lie on one cylinder, cone or disc about the axis: side {} lies up to {:.3e} m from the line of side {} (faces of about {:.3e} m); only a meridian that is one straight line is supported",
            other + 1,
            off_line[other],
            reference + 1,
            size[other]
        ));
    }
    let band: Vec<[f64; 2]> = (0..2)
        .map(|w| {
            rz[w].iter().fold([f64::MAX, f64::MIN], |b, &p| {
                let m = meridian.m_of(p);
                [b[0].min(m), b[1].max(m)]
            })
        })
        .collect();
    let (lo, hi) = (band[reference][0], band[reference][1]);
    meridian.lo = lo;
    meridian.hi = hi;
    let gap = (band[other][0] - lo).abs().max((band[other][1] - hi).abs());
    if gap > 0.25 * size[other] {
        return Err(format!(
            "the two sides do not cover the same band of the surface: their ends differ by {gap:.3e} m (faces of about {:.3e} m)",
            size[other]
        ));
    }
    for e in [lo, hi] {
        if meridian.at(e)[0] <= 1e-9 * size[reference].max(1e-300) {
            return Err("the interface reaches the axis: not supported yet".into());
        }
    }
    let mut moved = [0.0f64; 2];
    for w in 0..2 {
        let rim = rim_nodes(sides[w]);
        let (blo, bhi) = (band[w][0], band[w][1]);
        let stretch = if w == reference || bhi <= blo {
            None
        } else {
            Some((hi - lo) / (bhi - blo))
        };
        for (k, &p) in nodes[w].iter().enumerate() {
            let m = meridian.m_of(rz[w][k]);
            let m2 = if rim.contains(&p) {
                let (to_lo, to_hi) = ((m - blo).abs(), (bhi - m).abs());
                if to_lo.min(to_hi) > 0.25 * size[w] {
                    return Err(format!(
                        "side {} is not a whole ring round the axis: an edge of its rim lies {:.3e} m from both ends of the band (copy the part round the axis first)",
                        w + 1,
                        to_lo.min(to_hi)
                    ));
                }
                if to_lo <= to_hi { lo } else { hi }
            } else if let Some(s) = stretch {
                lo + (m - blo) * s
            } else {
                m.clamp(lo, hi)
            };
            let [r, z] = meridian.at(m2);
            let (theta, _, _) = axis.cyl(points[p]);
            let q = axis.point(theta, r, z);
            moved[w] = moved[w].max((q - points[p]).length());
            points[p] = q;
        }
    }
    Ok(Snap {
        axis,
        meridian,
        reference,
        off_line,
        moved,
        band: [band[0], band[1]],
        face_size: size,
    })
}

/// A face of one side of an interface.
#[derive(Clone, Debug)]
pub(crate) struct SideFace {
    /// Its ring, wound out of its cell.
    pub ring: Vec<usize>,
    pub cell: usize,
}

/// The result of [`imprint`].
#[derive(Debug, Default)]
pub(crate) struct Imprinted {
    /// Points to add after the last point of the mesh, in order.
    pub new_points: Vec<Vec3>,
    /// Nodes of side 1 that coincide with a node of side 0: (node, node of
    /// side 0 it becomes).
    pub merged: Vec<(usize, usize)>,
    /// The overlaps: ring (wound from the cell of side 0 to the cell of
    /// side 1), cell of side 0, cell of side 1.
    pub pieces: Vec<(Vec<usize>, usize, usize)>,
    /// Edges of faces of the two sides (both ends, smaller id first, after
    /// the merge) → the points that lie on them, from the smaller end.
    pub edge_points: HashMap<(usize, usize), Vec<usize>>,
    /// Largest part of a face of each side not covered by overlaps, relative
    /// to its area in the chart.
    pub uncovered: [f64; 2],
    /// Overlaps dropped as degenerate (corners merged).
    pub dropped: usize,
    /// Nodes put onto a node or an edge of the other side first (their
    /// new places).
    pub moved_nodes: Vec<(usize, Vec3)>,
    /// Crossings whose two edges were not found (placed by position).
    pub loose_corners: usize,
    /// Sides of overlaps along no known edge (their points found by
    /// position).
    pub unlabelled_edges: usize,
}

/// A face in the chart.
struct ChartFace {
    /// Corners, counter-clockwise, u unwrapped about the first, lowest u in
    /// [0, period).
    poly: Vec<[f64; 2]>,
    /// The node of each corner.
    node: Vec<usize>,
    lo: [f64; 2],
    hi: [f64; 2],
    area: f64,
    /// +1 when the ring is counter-clockwise in the chart.
    sign: f64,
}

fn area2(p: &[[f64; 2]]) -> f64 {
    let n = p.len();
    (0..n)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % n]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum()
}

fn cross(o: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

fn dist(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

/// An edge of a face of one side: (side, smaller node, larger node).
type EdgeKey = (u8, usize, usize);

fn edge_key(side: u8, a: usize, b: usize) -> EdgeKey {
    (side, a.min(b), a.max(b))
}

/// What a corner of an overlap is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum PKey {
    /// A node of either side.
    Node(usize),
    /// The crossing of an edge of side 0 with an edge of side 1.
    Cross(EdgeKey, EdgeKey),
    /// A crossing whose edges were not found (kept apart by position only).
    Loose(usize),
}

/// A corner of a polygon being clipped, with the edges of the two sides it
/// lies on (as an end or inside).
#[derive(Clone, Debug)]
struct Corner {
    p: [f64; 2],
    key: PKey,
    inc: Vec<EdgeKey>,
}

/// An overlap: its corners, the edges each of its sides lies along, its
/// two faces.
struct Piece {
    ids: Vec<usize>,
    carriers: Vec<Vec<EdgeKey>>,
    r: usize,
    s: usize,
}

/// Clip the convex polygon `subject` by the convex polygon `clip` (both
/// counter-clockwise; `nodes` the nodes of the corners of `clip`, side 1).
/// A corner within `eps` of an edge's line counts as on it: it is kept and
/// lies on that edge, and a crossing is made only between a corner clearly
/// inside and one clearly outside (a crossing of an edge whose ends both lie
/// near the line would land anywhere along it). A crossing is labelled by
/// the edges that cross: an edge of each side, or two edges of `clip`,
/// whose crossing is their common corner.
fn clip(
    subject: Vec<Corner>,
    clip: &[[f64; 2]],
    nodes: &[usize],
    eps: f64,
    loose: &mut usize,
) -> Vec<Corner> {
    let mut out = subject;
    let n = clip.len();
    for i in 0..n {
        if out.len() < 3 {
            return Vec::new();
        }
        let (p, q) = (clip[i], clip[(i + 1) % n]);
        let len = dist(p, q);
        if len <= 0.0 {
            continue;
        }
        let se = edge_key(1, nodes[i], nodes[(i + 1) % n]);
        let side = |x: [f64; 2]| cross(p, q, x) / len;
        let input = std::mem::take(&mut out);
        let k = input.len();
        for j in 0..k {
            let (a, b) = (&input[j], &input[(j + 1) % k]);
            let (sa, sb) = (side(a.p), side(b.p));
            if sa >= -eps {
                let mut a2 = a.clone();
                if sa <= eps && !a2.inc.contains(&se) {
                    a2.inc.push(se);
                }
                out.push(a2);
            }
            if (sa > eps && sb < -eps) || (sa < -eps && sb > eps) {
                let carriers: Vec<EdgeKey> = a
                    .inc
                    .iter()
                    .filter(|e| b.inc.contains(e))
                    .copied()
                    .collect();
                let corner_of = |e: &EdgeKey| -> Option<usize> {
                    if e.0 != 1 {
                        return None;
                    }
                    [e.1, e.2].into_iter().find(|&c| c == se.1 || c == se.2)
                };
                let shared = carriers.iter().find_map(corner_of);
                let t = sa / (sa - sb);
                let mut x = Corner {
                    p: [
                        a.p[0] + t * (b.p[0] - a.p[0]),
                        a.p[1] + t * (b.p[1] - a.p[1]),
                    ],
                    key: PKey::Loose(0),
                    inc: carriers.clone(),
                };
                x.inc.push(se);
                if let Some(c) = shared {
                    // the common corner of two edges of `clip`
                    x.key = PKey::Node(c);
                    x.p = if c == nodes[i] { p } else { q };
                } else if let Some(&e0) = carriers.iter().find(|e| e.0 == 0) {
                    x.key = PKey::Cross(e0, se);
                } else {
                    *loose += 1;
                    x.key = PKey::Loose(*loose);
                }
                out.push(x);
            }
        }
    }
    out
}

/// Points in the chart, merged within `eps`, u periodic.
struct Store {
    period: f64,
    eps: f64,
    cell: f64,
    nu: i64,
    bins: HashMap<(i64, i64), Vec<usize>>,
    at: Vec<[f64; 2]>,
    /// The node of the mesh a point is (an original node), or None for a
    /// new point.
    node: Vec<Option<usize>>,
    side: Vec<u8>,
}

impl Store {
    fn new(period: f64, eps: f64) -> Self {
        let cell = 2.0 * eps;
        let nu = (period / cell).floor().max(1.0) as i64;
        Self {
            period,
            eps,
            cell: period / nu as f64,
            nu,
            bins: HashMap::new(),
            at: Vec::new(),
            node: Vec::new(),
            side: Vec::new(),
        }
    }

    fn norm(&self, u: f64) -> f64 {
        u.rem_euclid(self.period)
    }

    fn key(&self, p: [f64; 2]) -> (i64, i64) {
        (
            ((p[0] / self.cell).floor() as i64).rem_euclid(self.nu),
            (p[1] / self.cell).floor() as i64,
        )
    }

    fn du(&self, a: f64, b: f64) -> f64 {
        let d = (a - b).rem_euclid(self.period);
        d.min(self.period - d)
    }

    /// The nearest point within eps whose side is allowed by `ok`.
    fn find(&self, p: [f64; 2], ok: impl Fn(u8) -> bool) -> Option<usize> {
        let (ku, km) = self.key(p);
        let mut best: Option<(f64, usize)> = None;
        for i in -1..=1 {
            for j in -1..=1 {
                let k = ((ku + i).rem_euclid(self.nu), km + j);
                if let Some(b) = self.bins.get(&k) {
                    for &q in b {
                        if !ok(self.side[q]) {
                            continue;
                        }
                        let a = self.at[q];
                        let d = self.du(a[0], p[0]).hypot(a[1] - p[1]);
                        if d <= self.eps && best.is_none_or(|x| d < x.0) {
                            best = Some((d, q));
                        }
                    }
                }
            }
        }
        best.map(|x| x.1)
    }

    fn push(&mut self, p: [f64; 2], node: Option<usize>, side: u8) -> usize {
        let p = [self.norm(p[0]), p[1]];
        let id = self.at.len();
        self.at.push(p);
        self.node.push(node);
        self.side.push(side);
        let k = self.key(p);
        self.bins.entry(k).or_default().push(id);
        id
    }
}

/// Points binned in coarse cells of the chart, for "which points lie on
/// this segment".
struct Coarse {
    period: f64,
    cell: f64,
    nu: i64,
    bins: HashMap<(i64, i64), Vec<usize>>,
}

impl Coarse {
    fn new(at: &[[f64; 2]], period: f64, cell: f64) -> Self {
        let nu = (period / cell).floor().max(1.0) as i64;
        let cell = period / nu as f64;
        let mut bins: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
        for (i, p) in at.iter().enumerate() {
            let k = (
                ((p[0] / cell).floor() as i64).rem_euclid(nu),
                (p[1] / cell).floor() as i64,
            );
            bins.entry(k).or_default().push(i);
        }
        Self {
            period,
            cell,
            nu,
            bins,
        }
    }

    /// Points strictly inside the segment a–b (within eps of it), sorted
    /// from a; `a`, `b` in one unwrapped frame, `skip` the ends.
    fn on_segment(
        &self,
        at: &[[f64; 2]],
        a: [f64; 2],
        b: [f64; 2],
        eps: f64,
        skip: [usize; 2],
    ) -> Vec<usize> {
        let len = dist(a, b);
        if len <= eps {
            return Vec::new();
        }
        let (u0, u1) = (a[0].min(b[0]) - eps, a[0].max(b[0]) + eps);
        let (m0, m1) = (a[1].min(b[1]) - eps, a[1].max(b[1]) + eps);
        let (ku0, ku1) = (
            (u0 / self.cell).floor() as i64,
            (u1 / self.cell).floor() as i64,
        );
        let (km0, km1) = (
            (m0 / self.cell).floor() as i64,
            (m1 / self.cell).floor() as i64,
        );
        let mid = 0.5 * (a[0] + b[0]);
        let mut hits: Vec<(f64, usize)> = Vec::new();
        for ku in ku0..=ku1 {
            for km in km0..=km1 {
                let Some(bin) = self.bins.get(&(ku.rem_euclid(self.nu), km)) else {
                    continue;
                };
                for &q in bin {
                    if q == skip[0] || q == skip[1] {
                        continue;
                    }
                    let mut p = at[q];
                    p[0] += ((mid - p[0]) / self.period).round() * self.period;
                    let t = ((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1]))
                        / (len * len);
                    if t * len <= eps || (1.0 - t) * len <= eps {
                        continue;
                    }
                    if cross(a, b, p).abs() / len <= eps {
                        hits.push((t, q));
                    }
                }
            }
        }
        hits.sort_by(|x, y| x.0.total_cmp(&y.0));
        hits.dedup_by_key(|h| h.1);
        hits.into_iter().map(|h| h.1).collect()
    }
}

/// Put every node of one side that lies within `tol` of a node of the
/// other side onto that node, else within `tol` of the inside of an edge of
/// the other side onto that edge (side 1 onto side 0 first, then side 0
/// onto side 1). `at`: chart positions, u in [0, period). Returns the nodes
/// moved with their new positions.
fn presnap(
    at: &mut HashMap<usize, [f64; 2]>,
    sides: [&[SideFace]; 2],
    period: f64,
    tol: f64,
) -> Vec<(usize, [f64; 2])> {
    let mut moved: HashMap<usize, [f64; 2]> = HashMap::new();
    // rings (one m) and lines (one u) that both sides have, a little apart
    // in the files, made one: edges of the two sides along them would
    // otherwise cross at tiny angles, anywhere along their length
    for c in [1usize, 0] {
        let mut v: Vec<(f64, usize)> = at.iter().map(|(&n, p)| (p[c], n)).collect();
        v.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut last = f64::NEG_INFINITY;
        for &(x, n) in &v {
            if x - last > tol || groups.is_empty() {
                groups.push(Vec::new());
            }
            if let Some(g) = groups.last_mut() {
                g.push(n);
            }
            last = x;
        }
        // u wraps round: the last group joins the first
        if c == 0 && groups.len() > 1 {
            let first = at[&groups[0][0]][0];
            let lastu = at[&groups[groups.len() - 1].last().copied().unwrap_or(0)][0];
            if first + period - lastu <= tol {
                let tail = groups.pop().unwrap_or_default();
                groups[0].extend(tail);
            }
        }
        for g in groups {
            if g.len() < 2 {
                continue;
            }
            let base = at[&g[0]][c];
            let unwrap = |x: f64| {
                if c == 0 {
                    x + ((base - x) / period).round() * period
                } else {
                    x
                }
            };
            let xs: Vec<f64> = g.iter().map(|n| unwrap(at[n][c])).collect();
            let (lo, hi) = xs
                .iter()
                .fold((f64::MAX, f64::MIN), |(l, h), &x| (l.min(x), h.max(x)));
            if hi - lo > 100.0 * tol || lo == hi {
                continue;
            }
            let mut mean = xs.iter().sum::<f64>() / xs.len() as f64;
            if c == 0 {
                mean = mean.rem_euclid(period);
            }
            for n in g {
                if let Some(p) = at.get_mut(&n)
                    && p[c] != mean
                {
                    p[c] = mean;
                    moved.insert(n, *p);
                }
            }
        }
    }
    for (w, o) in [(1usize, 0usize), (0, 1)] {
        let mut edges: Vec<(usize, usize)> = Vec::new();
        let mut size = 0.0;
        for f in sides[o] {
            let k = f.ring.len();
            for i in 0..k {
                let (a, b) = (f.ring[i], f.ring[(i + 1) % k]);
                edges.push((a.min(b), a.max(b)));
            }
        }
        edges.sort_unstable();
        edges.dedup();
        for &(a, b) in &edges {
            let (pa, pb) = (at[&a], at[&b]);
            let du = (pb[0] - pa[0] + 0.5 * period).rem_euclid(period) - 0.5 * period;
            size += du.hypot(pb[1] - pa[1]);
        }
        let cell = (size / edges.len().max(1) as f64).max(tol * 10.0);
        let nu = ((period / cell).floor() as i64).max(1);
        let cu = period / nu as f64;
        let mut grid: HashMap<(i64, i64), Vec<u32>> = HashMap::new();
        for (i, &(a, b)) in edges.iter().enumerate() {
            let pa = at[&a];
            let pb = at[&b];
            let ub = pa[0] + (pb[0] - pa[0] + 0.5 * period).rem_euclid(period) - 0.5 * period;
            let (u0, u1) = (pa[0].min(ub) - tol, pa[0].max(ub) + tol);
            let (m0, m1) = (pa[1].min(pb[1]) - tol, pa[1].max(pb[1]) + tol);
            for ku in (u0 / cu).floor() as i64..=(u1 / cu).floor() as i64 {
                for km in (m0 / cu).floor() as i64..=(m1 / cu).floor() as i64 {
                    grid.entry((ku.rem_euclid(nu), km))
                        .or_default()
                        .push(i as u32);
                }
            }
        }
        let mut nodes: Vec<usize> = sides[w]
            .iter()
            .flat_map(|f| f.ring.iter().copied())
            .collect();
        nodes.sort_unstable();
        nodes.dedup();
        for n in nodes {
            let p = at[&n];
            let key = (
                ((p[0] / cu).floor() as i64).rem_euclid(nu),
                (p[1] / cu).floor() as i64,
            );
            let Some(list) = grid.get(&key) else { continue };
            let mut to_node: Option<(f64, [f64; 2])> = None;
            let mut to_edge: Option<(f64, [f64; 2])> = None;
            for &i in list {
                let (a, b) = edges[i as usize];
                let near = |q: [f64; 2]| [q[0] + ((p[0] - q[0]) / period).round() * period, q[1]];
                let (pa, pb) = (near(at[&a]), near(at[&b]));
                for q in [pa, pb] {
                    let d = dist(p, q);
                    if d <= tol && to_node.is_none_or(|x| d < x.0) {
                        to_node = Some((d, q));
                    }
                }
                let (dx, dy) = (pb[0] - pa[0], pb[1] - pa[1]);
                let l2 = dx * dx + dy * dy;
                if l2 <= 0.0 {
                    continue;
                }
                let t = ((p[0] - pa[0]) * dx + (p[1] - pa[1]) * dy) / l2;
                if t <= 0.0 || t >= 1.0 {
                    continue;
                }
                let q = [pa[0] + t * dx, pa[1] + t * dy];
                let d = dist(p, q);
                if d <= tol && to_edge.is_none_or(|x| d < x.0) {
                    to_edge = Some((d, q));
                }
            }
            if let Some((d, q)) = to_node.or(to_edge)
                && d > 0.0
            {
                let q = [q[0].rem_euclid(period), q[1]];
                at.insert(n, q);
                moved.insert(n, q);
            }
        }
    }
    moved.into_iter().collect()
}

/// Imprint side 0 onto side 1 on the surface of `snap` (see the module
/// notes). `points` already snapped; new points get ids from `first_new`.
pub(crate) fn imprint(
    points: &[Vec3],
    sides: [&[SideFace]; 2],
    snap: &Snap,
    first_new: usize,
) -> Result<Imprinted, String> {
    let mer = &snap.meridian;
    let rbar = mer.mean_radius();
    let period = TAU * rbar;
    let half = 0.5 * period;
    // the chart of a node
    let chart = |p: usize| -> [f64; 2] {
        let (theta, r, z) = snap.axis.cyl(points[p]);
        [theta * rbar, mer.m_of([r, z])]
    };
    // the tolerance of the clip and of the merge of corners, far above
    // the round-off of coordinates of a few metres
    let eps = 1e-11 * rbar;
    // nodes of one side nearer than this to a node or an edge of the other
    // side are put onto it first, so the clip never meets a node within its
    // tolerance of a line (there, which side it lies on and where an
    // edge at a small angle crosses that line would disagree)
    let snap_eps = 1e-8 * rbar;
    let mut at: HashMap<usize, [f64; 2]> = HashMap::new();
    for f in sides[0].iter().chain(sides[1].iter()) {
        for &n in &f.ring {
            at.entry(n).or_insert_with(|| {
                let c = chart(n);
                [c[0].rem_euclid(period), c[1]]
            });
        }
    }
    let snapped = presnap(&mut at, sides, period, snap_eps);
    let mut out = Imprinted::default();
    for (n, c) in &snapped {
        let [r, z] = mer.at(c[1]);
        out.moved_nodes
            .push((*n, snap.axis.point(c[0] / rbar, r, z)));
    }
    out.moved_nodes.sort_by_key(|x| x.0);
    // faces in the chart
    let mut faces: [Vec<ChartFace>; 2] = [Vec::new(), Vec::new()];
    let mut sign = [0.0f64; 2];
    for w in 0..2 {
        for (fi, f) in sides[w].iter().enumerate() {
            let mut poly: Vec<[f64; 2]> = f.ring.iter().map(|p| at[p]).collect();
            let u0 = poly[0][0];
            for q in poly.iter_mut().skip(1) {
                q[0] = u0 + (q[0] - u0 + half).rem_euclid(period) - half;
            }
            let lo_u = poly.iter().map(|q| q[0]).fold(f64::MAX, f64::min);
            let shift = lo_u.rem_euclid(period) - lo_u;
            for q in &mut poly {
                q[0] += shift;
            }
            let mut node = f.ring.clone();
            let a2 = area2(&poly);
            let s = if a2 >= 0.0 { 1.0 } else { -1.0 };
            if a2 == 0.0 {
                return Err(format!(
                    "a face of side {} has no area on the surface",
                    w + 1
                ));
            }
            if fi == 0 {
                sign[w] = s;
            } else if s != sign[w] {
                return Err(format!(
                    "the faces of side {} are not wound alike on the surface",
                    w + 1
                ));
            }
            if s < 0.0 {
                poly.reverse();
                node.reverse();
            }
            // convex (collinear corners allowed)
            let n = poly.len();
            for i in 0..n {
                let (a, b, c) = (poly[i], poly[(i + 1) % n], poly[(i + 2) % n]);
                let scale = dist(a, b) * dist(b, c);
                if cross(a, b, c) < -1e-9 * scale {
                    return Err(format!(
                        "a face of side {} is not convex on the surface (an imprint of non-convex faces is not supported)",
                        w + 1
                    ));
                }
            }
            let lo = poly
                .iter()
                .fold([f64::MAX; 2], |l, q| [l[0].min(q[0]), l[1].min(q[1])]);
            let hi = poly
                .iter()
                .fold([f64::MIN; 2], |h, q| [h[0].max(q[0]), h[1].max(q[1])]);
            if hi[0] - lo[0] >= 0.45 * period {
                return Err(format!(
                    "a face of side {} spans {:.1} degrees round the axis (at most 160 are supported)",
                    w + 1,
                    (hi[0] - lo[0]) / rbar * 180.0 / std::f64::consts::PI
                ));
            }
            faces[w].push(ChartFace {
                poly,
                node,
                lo,
                hi,
                area: 0.5 * a2.abs(),
                sign: s,
            });
        }
    }
    // side 1 in a grid of cells about its face size
    let mean = |w: usize| {
        faces[w].iter().map(|f| f.area.sqrt()).sum::<f64>() / faces[w].len().max(1) as f64
    };
    let h = mean(1).max(mean(0)).max(eps * 100.0);
    let nu = ((period / h).floor() as i64).max(1);
    let hu = period / nu as f64;
    let mut grid: HashMap<(i64, i64), Vec<u32>> = HashMap::new();
    for (i, f) in faces[1].iter().enumerate() {
        let (a, b) = ((f.lo[0] / hu).floor() as i64, (f.hi[0] / hu).floor() as i64);
        let (c, d) = ((f.lo[1] / hu).floor() as i64, (f.hi[1] / hu).floor() as i64);
        for ku in a..=b {
            for km in c..=d {
                grid.entry((ku.rem_euclid(nu), km))
                    .or_default()
                    .push(i as u32);
            }
        }
    }
    // the points: the nodes of side 0, then those of side 1 (merged with
    // a node of side 0 they meet), then the corners of the overlaps
    let mut store = Store::new(period, eps);
    let mut point_of: HashMap<usize, usize> = HashMap::new();
    for (w, side_faces) in faces.iter().enumerate() {
        for f in side_faces {
            for (k, &n) in f.node.iter().enumerate() {
                if point_of.contains_key(&n) {
                    continue;
                }
                let id = if w == 1 {
                    match store.find(f.poly[k], |s| s == 0) {
                        Some(q) => {
                            if let Some(n0) = store.node[q] {
                                out.merged.push((n, n0));
                            }
                            q
                        }
                        None => store.push(f.poly[k], Some(n), 1),
                    }
                } else {
                    store.push(f.poly[k], Some(n), 0)
                };
                point_of.insert(n, id);
            }
        }
    }
    // the overlaps, their corners labelled by what they are (a node, or the
    // crossing of an edge of each side), so a corner shared by overlaps is
    // one point whichever overlap made it first
    let mut covered = [vec![0.0; faces[0].len()], vec![0.0; faces[1].len()]];
    let mut by_key: HashMap<PKey, usize> = HashMap::new();
    let mut incidence: HashMap<usize, Vec<EdgeKey>> = HashMap::new();
    let mut raw: Vec<Piece> = Vec::new();
    let mut cand: Vec<u32> = Vec::new();
    let mut loose = 0usize;
    for (ri, r) in faces[0].iter().enumerate() {
        cand.clear();
        let (a, b) = ((r.lo[0] / hu).floor() as i64, (r.hi[0] / hu).floor() as i64);
        let (c, d) = ((r.lo[1] / hu).floor() as i64, (r.hi[1] / hu).floor() as i64);
        for ku in a..=b {
            for km in c..=d {
                if let Some(v) = grid.get(&(ku.rem_euclid(nu), km)) {
                    cand.extend_from_slice(v);
                }
            }
        }
        cand.sort_unstable();
        cand.dedup();
        let k = r.node.len();
        let subject: Vec<Corner> = (0..k)
            .map(|i| Corner {
                p: r.poly[i],
                key: PKey::Node(r.node[i]),
                inc: vec![
                    edge_key(0, r.node[(i + k - 1) % k], r.node[i]),
                    edge_key(0, r.node[i], r.node[(i + 1) % k]),
                ],
            })
            .collect();
        let rc = 0.5 * (r.lo[0] + r.hi[0]);
        for &si in &cand {
            let s = &faces[1][si as usize];
            let sc = 0.5 * (s.lo[0] + s.hi[0]);
            let shift = ((rc - sc) / period).round() * period;
            if s.lo[0] + shift > r.hi[0] + eps
                || s.hi[0] + shift < r.lo[0] - eps
                || s.lo[1] > r.hi[1] + eps
                || s.hi[1] < r.lo[1] - eps
            {
                continue;
            }
            let sp: Vec<[f64; 2]> = s.poly.iter().map(|q| [q[0] + shift, q[1]]).collect();
            let piece = clip(subject.clone(), &sp, &s.node, eps, &mut loose);
            if piece.len() < 3 {
                continue;
            }
            let pts: Vec<[f64; 2]> = piece.iter().map(|c| c.p).collect();
            let area = 0.5 * area2(&pts);
            if area <= 1e-12 * r.area.min(s.area) {
                out.dropped += 1;
                continue;
            }
            // corners as points
            let mut ids: Vec<usize> = Vec::with_capacity(piece.len());
            let mut incs: Vec<Vec<EdgeKey>> = Vec::with_capacity(piece.len());
            for c in &piece {
                let id = match c.key {
                    PKey::Node(n) => point_of[&n],
                    key => match by_key.get(&key) {
                        Some(&id) => id,
                        None => {
                            let id = match store.find(c.p, |_| true) {
                                Some(id) => id,
                                None => store.push(c.p, None, 2),
                            };
                            by_key.insert(key, id);
                            id
                        }
                    },
                };
                if ids.last() == Some(&id) {
                    if let Some(last) = incs.last_mut() {
                        last.extend(c.inc.iter().copied());
                    }
                    continue;
                }
                ids.push(id);
                incs.push(c.inc.clone());
            }
            while ids.len() > 1 && ids.first() == ids.last() {
                ids.pop();
                if let Some(extra) = incs.pop() {
                    incs[0].extend(extra);
                }
            }
            if ids.len() < 3 {
                out.dropped += 1;
                continue;
            }
            for (i, &id) in ids.iter().enumerate() {
                let node = store.node[id];
                let list = incidence.entry(id).or_default();
                for &e in &incs[i] {
                    // a node lies on the edges it ends only as their end
                    if node.is_some_and(|n| n == e.1 || n == e.2) || list.contains(&e) {
                        continue;
                    }
                    list.push(e);
                }
            }
            let n = ids.len();
            let carriers: Vec<Vec<EdgeKey>> = (0..n)
                .map(|i| {
                    incs[i]
                        .iter()
                        .filter(|e| incs[(i + 1) % n].contains(e))
                        .copied()
                        .collect()
                })
                .collect();
            covered[0][ri] += area;
            covered[1][si as usize] += area;
            raw.push(Piece {
                ids,
                carriers,
                r: ri,
                s: si as usize,
            });
        }
    }
    for w in 0..2 {
        out.uncovered[w] = faces[w]
            .iter()
            .zip(&covered[w])
            .map(|(f, &c)| ((f.area - c) / f.area).abs())
            .fold(0.0, f64::max);
    }
    out.loose_corners = loose;
    // the points on every edge of the two sides, ordered along it
    let unwrap_from = |base: f64, p: [f64; 2]| -> [f64; 2] {
        [p[0] + ((base - p[0]) / period).round() * period, p[1]]
    };
    let ends_of = |e: &EdgeKey| -> ([f64; 2], [f64; 2]) {
        let pa = store.at[point_of[&e.1]];
        let pb = unwrap_from(pa[0], store.at[point_of[&e.2]]);
        (pa, pb)
    };
    let param = |pa: [f64; 2], pb: [f64; 2], q: [f64; 2]| -> f64 {
        let q = unwrap_from(pa[0], q);
        let (dx, dy) = (pb[0] - pa[0], pb[1] - pa[1]);
        ((q[0] - pa[0]) * dx + (q[1] - pa[1]) * dy) / (dx * dx + dy * dy).max(f64::MIN_POSITIVE)
    };
    let mut on_edge: HashMap<EdgeKey, Vec<usize>> = HashMap::new();
    for (&id, list) in &incidence {
        for &e in list {
            on_edge.entry(e).or_default().push(id);
        }
    }
    for (e, list) in on_edge.iter_mut() {
        let (pa, pb) = ends_of(e);
        let (ea, eb) = (point_of[&e.1], point_of[&e.2]);
        list.retain(|&q| q != ea && q != eb);
        list.sort_by(|&x, &y| param(pa, pb, store.at[x]).total_cmp(&param(pa, pb, store.at[y])));
        list.dedup();
    }
    // mesh ids: an original node (merged to side 0), or a new point after
    // the points of the mesh
    let mut mesh_id: Vec<usize> = vec![usize::MAX; store.at.len()];
    for (q, n) in store.node.iter().enumerate() {
        if let Some(n) = n {
            mesh_id[q] = *n;
        }
    }
    let mut next = first_new;
    let mut id_of = |q: usize, out: &mut Imprinted| -> usize {
        if mesh_id[q] == usize::MAX {
            mesh_id[q] = next;
            next += 1;
            let p = store.at[q];
            let [r, z] = mer.at(p[1]);
            out.new_points.push(snap.axis.point(p[0] / rbar, r, z));
        }
        mesh_id[q]
    };
    let merged: HashMap<usize, usize> = out.merged.iter().copied().collect();
    let canon = |n: usize| merged.get(&n).copied().unwrap_or(n);
    // per edge of the mesh (an edge of side 1 whose ends both merged into
    // nodes of side 0 may be one of side 0): its points from the smaller end
    let mut lists: HashMap<(usize, usize), Vec<(f64, usize)>> = HashMap::new();
    for (e, list) in &on_edge {
        let (na, nb) = (canon(e.1), canon(e.2));
        if list.is_empty() || na == nb {
            continue;
        }
        let key = (na.min(nb), na.max(nb));
        // the smaller end's point: a node of side 0 when merged
        let first = if na < nb { e.1 } else { e.2 };
        let second = if na < nb { e.2 } else { e.1 };
        let pa = store.at[point_of[&first]];
        let pb = unwrap_from(pa[0], store.at[point_of[&second]]);
        let entry = lists.entry(key).or_default();
        for &q in list {
            if !entry.iter().any(|x| x.1 == q) {
                entry.push((param(pa, pb, store.at[q]), q));
            }
        }
    }
    let mut keys: Vec<(usize, usize)> = lists.keys().copied().collect();
    keys.sort_unstable();
    for key in keys {
        let mut list = lists.remove(&key).unwrap_or_default();
        list.sort_by(|x, y| x.0.total_cmp(&y.0));
        let ids: Vec<usize> = list.into_iter().map(|(_, q)| id_of(q, &mut out)).collect();
        out.edge_points.insert(key, ids);
    }
    // the overlaps, with the points on their edges, wound from side 0
    let coarse = Coarse::new(&store.at, period, h);
    for piece in raw {
        let Piece {
            ids,
            carriers,
            r: ri,
            s: si,
        } = piece;
        let base = store.at[ids[0]][0];
        let k = ids.len();
        let mut ring: Vec<usize> = Vec::with_capacity(k + 2);
        for i in 0..k {
            let (qa, qb) = (ids[i], ids[(i + 1) % k]);
            ring.push(id_of(qa, &mut out));
            let pa = unwrap_from(base, store.at[qa]);
            let pb = unwrap_from(pa[0], store.at[qb]);
            let between: Vec<usize> = if carriers[i].is_empty() {
                out.unlabelled_edges += 1;
                coarse.on_segment(&store.at, pa, pb, eps, [qa, qb])
            } else {
                let mut hits: Vec<(f64, usize)> = Vec::new();
                for e in &carriers[i] {
                    for &q in on_edge.get(e).map_or(&[][..], |v| v.as_slice()) {
                        if q == qa || q == qb {
                            continue;
                        }
                        let t = param(pa, pb, store.at[q]);
                        if t > 1e-12 && t < 1.0 - 1e-12 {
                            hits.push((t, q));
                        }
                    }
                }
                hits.sort_by(|x, y| x.0.total_cmp(&y.0));
                hits.dedup_by_key(|h| h.1);
                hits.into_iter().map(|h| h.1).collect()
            };
            for q in between {
                ring.push(id_of(q, &mut out));
            }
        }
        let mut seen = std::collections::HashSet::with_capacity(ring.len());
        if !ring.iter().all(|&n| seen.insert(n)) {
            return Err(format!(
                "an overlap of a face of side 1 and a face of side 2 names a point twice (near u {:.6e}, m {:.6e}): the faces meet too closely to imprint",
                store.at[ids[0]][0], store.at[ids[0]][1]
            ));
        }
        if faces[0][ri].sign < 0.0 {
            ring.reverse();
        }
        out.pieces
            .push((ring, sides[0][ri].cell, sides[1][si].cell));
    }
    Ok(out)
}

/// Put the points of `edge_points` into the edges of `ring` (ids already
/// merged); `None` when no edge of the ring has points.
pub(crate) fn grow_ring(
    ring: &[usize],
    edge_points: &HashMap<(usize, usize), Vec<usize>>,
) -> Option<Vec<usize>> {
    let k = ring.len();
    let mut out: Option<Vec<usize>> = None;
    for i in 0..k {
        let (a, b) = (ring[i], ring[(i + 1) % k]);
        let hit = edge_points.get(&(a.min(b), a.max(b)));
        if hit.is_some() && out.is_none() {
            out = Some(ring[..i].to_vec());
        }
        if let Some(o) = out.as_mut() {
            o.push(a);
            if let Some(pts) = hit {
                if a < b {
                    o.extend_from_slice(pts);
                } else {
                    o.extend(pts.iter().rev());
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keep rule (SW-18). Invariant: a clip gives the overlap of two convex
    /// faces with every corner labelled by what made it (a node of either
    /// face, or the crossing of a named edge of each), so overlaps that
    /// share a corner share its point. Breaks if a corner loses its label
    /// and is placed by position (a real mesh then named a point twice,
    /// one tangled cell); the ring test meets no crossing at a tiny angle.
    #[test]
    fn a_convex_clip_gives_the_overlap() {
        let a = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]];
        let subject: Vec<Corner> = (0..4)
            .map(|i| Corner {
                p: a[i],
                key: PKey::Node(i),
                inc: vec![edge_key(0, (i + 3) % 4, i), edge_key(0, i, (i + 1) % 4)],
            })
            .collect();
        let b = [[1.0, 1.0], [3.0, 1.0], [3.0, 3.0], [1.0, 3.0]];
        let mut loose = 0;
        let p = clip(subject, &b, &[10, 11, 12, 13], 1e-12, &mut loose);
        let pts: Vec<[f64; 2]> = p.iter().map(|c| c.p).collect();
        assert!((0.5 * area2(&pts) - 1.0).abs() < 1e-12);
        // corners: node 2 of the subject, node 10 of the clip, and the two
        // crossings of edges 1-2 / 2-3 with clip edges 13-10 / 10-11
        let keys: Vec<PKey> = p.iter().map(|c| c.key).collect();
        assert!(
            keys.contains(&PKey::Node(2)) && keys.contains(&PKey::Node(10)),
            "{keys:?}"
        );
        assert!(
            keys.contains(&PKey::Cross(edge_key(0, 1, 2), edge_key(1, 10, 11))),
            "{keys:?}"
        );
        assert_eq!(loose, 0);
    }

    /// Keep rule (SW-18). Invariant: points on an edge go into every face
    /// that has the edge, in the order of that face's direction along it,
    /// so both faces name them alike and the cells stay closed. Breaks if
    /// the points go in one fixed order: one of two neighbours then winds
    /// back on itself; the ring test has no face that runs an edge 2 -> 1.
    #[test]
    fn points_on_an_edge_go_into_every_ring_that_has_it() {
        let mut e = HashMap::new();
        e.insert((1, 2), vec![7, 8]);
        // ring 0 1 2 3 runs 1 -> 2: the points from 1
        assert_eq!(grow_ring(&[0, 1, 2, 3], &e).unwrap(), [0, 1, 7, 8, 2, 3]);
        // ring 2 1 5 runs 2 -> 1: the points from 2
        assert_eq!(grow_ring(&[2, 1, 5], &e).unwrap(), [2, 8, 7, 1, 5]);
        assert!(grow_ring(&[3, 4, 5], &e).is_none());
    }
}
