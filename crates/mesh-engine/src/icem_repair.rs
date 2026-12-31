//! The handedness of imported ICEM CFD blocks, and the places of the
//! vertices the import had to guess.
//!
//! **Handedness.** Two blocks that share a face see it from opposite sides,
//! so the turn of one block follows from that of its neighbour. The turns
//! are carried from block to block through the shared faces; the sign of the
//! whole follows from the volumes of all blocks. One corner alone (the rule
//! of version 1.1) turns a block round when just that corner is folded.
//!
//! **Guessed vertices.** A block is refused when the three edges at one of
//! its corners do not form a right-handed frame. Where a guessed vertex has
//! a part in that, it is moved until every corner of its blocks reaches a
//! smallest scaled Jacobian: one vertex at a time, over the blocks around
//! it, as in local mesh smoothing by optimisation (L. Freitag, M. Jones,
//! P. Plassmann, "An efficient parallel algorithm for mesh smoothing", 4th
//! International Meshing Roundtable, 1995; N. Amenta, M. Bern, D. Eppstein,
//! "Optimal point placement for mesh smoothing", J. Algorithms 30, 1999),
//! with the pattern search of R. Hooke and T. A. Jeeves ("Direct search
//! solution of numerical and statistical problems", J. ACM 8, 1961), which
//! needs no derivative. A vertex on a curve of the geometry moves along it,
//! one on a surface on it. Vertices the file lists never move.

use std::collections::{BTreeMap, HashMap};

use mesh_algorithms::block::distribution::Evaluator;
use mesh_core::block::Curve;
use mesh_core::geometry::Vec3;

use crate::icem_curves::{self, Surface, distance};

type P = [f64; 3];

/// A corner of a block beside a vertex that moves: its three edges, and
/// which of them end in that vertex (from which other one).
type Touched = ([P; 3], [Option<(usize, usize)>; 3]);

/// The faces of a block, each listed counter-clockwise seen from outside.
pub const FACES: [[usize; 4]; 6] = [
    [0, 3, 2, 1],
    [4, 5, 6, 7],
    [0, 1, 5, 4],
    [2, 3, 7, 6],
    [0, 4, 7, 3],
    [1, 2, 6, 5],
];

/// The three neighbours of each corner, in right-handed order.
const CORNERS: [[usize; 3]; 8] = [
    [1, 3, 4],
    [2, 0, 5],
    [3, 1, 6],
    [0, 2, 7],
    [7, 5, 0],
    [4, 6, 1],
    [5, 7, 2],
    [6, 4, 3],
];

/// Every corner of a repaired block reaches this scaled Jacobian where the
/// guessed vertices allow it (1 is a right-angled corner, 0 a flat one).
pub const TARGET: f64 = 0.15;

/// A block edge shorter than this, over the middle one of the three edges
/// opposite to it, has no width: a guess on a curve can end up at the vertex
/// at the curve's end. (The thinnest wall layers of the samples have 0.03.)
const PINCHED: f64 = 0.02;

/// How long such an edge should be. Any other edge up to this length does
/// not get shorter.
const SHORT: f64 = 0.03;

/// What a corner that only bending an edge can open is opened to.
const FLAT: f64 = 0.02;

/// Rounds over the guessed vertices.
const SWEEPS: usize = 60;

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn norm(a: P) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

/// The determinant of three directions over the product of their lengths.
fn scaled(a: P, b: P, c: P) -> f64 {
    let det = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0]);
    det / (norm(a) * norm(b) * norm(c)).max(1e-300)
}

/// Which blocks have to swap two axes to be right-handed.
pub fn left_handed(blocks: &[[usize; 8]], at: impl Fn(usize) -> P) -> Vec<bool> {
    // each face: its blocks, and whether they list it in the direction that
    // starts at its smallest vertex towards the smaller neighbour
    let mut faces: BTreeMap<[usize; 4], Vec<(usize, bool)>> = BTreeMap::new();
    for (b, v) in blocks.iter().enumerate() {
        for f in FACES {
            let q = f.map(|i| v[i]);
            let mut key = q;
            key.sort_unstable();
            let first = q.iter().position(|&x| x == key[0]).unwrap_or(0);
            let forward = q[(first + 1) % 4] < q[(first + 3) % 4];
            faces.entry(key).or_default().push((b, forward));
        }
    }
    let mut next: Vec<Vec<(usize, bool)>> = vec![Vec::new(); blocks.len()];
    for two in faces.values() {
        if let [(a, fa), (b, fb)] = two[..] {
            // two right-handed blocks run round their face in opposite turns
            next[a].push((b, fa == fb));
            next[b].push((a, fa == fb));
        }
    }
    let volume = |b: usize| -> f64 {
        let p = blocks[b].map(&at);
        CORNERS
            .iter()
            .enumerate()
            .map(|(c, e)| {
                let [x, y, z] = e.map(|k| sub(p[k], p[c]));
                scaled(x, y, z) * norm(x) * norm(y) * norm(z)
            })
            .sum()
    };
    let mut turned: Vec<Option<bool>> = vec![None; blocks.len()];
    let mut out = vec![false; blocks.len()];
    for start in 0..blocks.len() {
        if turned[start].is_some() {
            continue;
        }
        turned[start] = Some(false);
        let mut group = vec![start];
        let mut k = 0;
        while k < group.len() {
            let b = group[k];
            k += 1;
            for &(n, differs) in &next[b] {
                if turned[n].is_none() {
                    turned[n] = turned[b].map(|t| t != differs);
                    group.push(n);
                }
            }
        }
        // by the count of blocks, not by their volume: a few large blocks
        // with a guessed vertex must not decide
        let vote: i64 = group
            .iter()
            .map(|&b| {
                let right = (volume(b) > 0.0) != (turned[b] == Some(true));
                if right { 1 } else { -1 }
            })
            .sum();
        for b in group {
            out[b] = (turned[b] == Some(true)) != (vote < 0);
        }
    }
    out
}

/// Where a guessed vertex may go.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Freedom<'a> {
    /// Along a curve of the geometry.
    Curve(&'a [P]),
    /// On the surfaces of the geometry.
    Surface,
    /// Anywhere.
    Free,
}

/// What the repair did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Repaired {
    /// Blocks with a folded corner before and after.
    pub folded: [usize; 2],
    /// Vertices moved, and the longest way.
    pub moved: usize,
    pub farthest: f64,
}

/// The inner points of an edge on a curve.
const POINTS: usize = 7;

/// The directions in which an edge from `a` to `z` through `mid` leaves its
/// ends: the tangents of the spline, as the block check measures them.
fn tangents(a: P, z: P, mid: Vec<P>) -> [P; 2] {
    let v = |p: P| Vec3::new(p[0], p[1], p[2]);
    let curve = Curve::Spline {
        through: mid.into_iter().map(v).collect(),
    };
    Evaluator::new(v(a), v(z), &curve).map_or([sub(z, a), sub(a, z)], |e| {
        [true, false].map(|start| {
            let t = e.end_tangent(start);
            [t.x, t.y, t.z]
        })
    })
}

/// The blocks, the places of their vertices and the curves of their edges.
struct Layout<'a, 'm, T> {
    blocks: &'a [[usize; 8]],
    at: &'m mut HashMap<usize, P>,
    tie: T,
    /// See [`Layout::limits`].
    limits: HashMap<Edge, f64>,
}

impl<'a, T: Fn(usize, usize) -> Option<&'a [P]>> Layout<'a, '_, T> {
    /// The directions in which the edge `a`-`z` leaves its two ends.
    fn leaves(&self, a: usize, z: usize) -> [P; 2] {
        let (pa, pz) = (self.at[&a], self.at[&z]);
        let mid = (self.tie)(a, z).and_then(|p| icem_curves::piece(p, pa, pz, POINTS));
        match mid {
            Some(mid) => tangents(pa, pz, mid),
            None => [sub(pz, pa), sub(pa, pz)],
        }
    }

    fn directions(&self, b: usize, c: usize) -> [P; 3] {
        let v = &self.blocks[b];
        CORNERS[c].map(|k| self.leaves(v[c], v[k])[0])
    }

    /// The scaled Jacobian of a corner of a block.
    fn corner(&self, b: usize, c: usize) -> f64 {
        let [x, y, z] = self.directions(b, c);
        scaled(x, y, z)
    }

    /// The middle length of the three edges opposite to the edge between
    /// the corners `a` and `z` of block `b`.
    fn across(&self, b: usize, a: usize, z: usize) -> f64 {
        let v = &self.blocks[b];
        for axis in EDGES {
            if let Some(own) = axis.iter().position(|e| *e == (a, z) || *e == (z, a)) {
                let mut l: Vec<f64> = (0..4)
                    .filter(|k| *k != own)
                    .map(|k| distance(self.at[&v[axis[k].0]], self.at[&v[axis[k].1]]))
                    .collect();
                l.sort_by(f64::total_cmp);
                return l[1];
            }
        }
        0.0
    }

    /// Whether a side of the block has (nearly) no width.
    fn pinched(&self, b: usize) -> bool {
        let v = &self.blocks[b];
        EDGES.iter().flatten().any(|&(a, z)| {
            distance(self.at[&v[a]], self.at[&v[z]]) < PINCHED * self.across(b, a, z)
        })
    }

    /// The least each edge of the blocks may measure, over the middle one of
    /// those opposite to it.
    fn limits(&self) -> HashMap<Edge, f64> {
        let mut out: HashMap<Edge, f64> = HashMap::new();
        for (b, v) in self.blocks.iter().enumerate() {
            for (a, z) in EDGES.into_iter().flatten() {
                let own = distance(self.at[&v[a]], self.at[&v[z]]);
                let share = own / self.across(b, a, z).max(1e-300);
                let least = if share < PINCHED {
                    SHORT
                } else {
                    share.min(SHORT)
                };
                let l = out.entry(key(v[a], v[z])).or_insert(least);
                *l = l.min(least);
            }
        }
        out
    }

    fn folded(&self) -> Vec<bool> {
        (0..self.blocks.len())
            .map(|b| (0..8).any(|c| self.corner(b, c) <= 0.0))
            .collect()
    }

    /// Move one vertex to where the corners around it lack least of the
    /// target; `true` when it moved.
    fn improve(&mut self, n: usize, bs: &[usize], way: Freedom, surfaces: &[Surface]) -> bool {
        // the corners a move of `n` changes, and which of their edges end in it
        let mut touched: Vec<Touched> = Vec::new();
        let mut ends: Vec<usize> = Vec::new();
        // the shortest the edges to those may be
        let mut least: Vec<(usize, f64)> = Vec::new();
        for &b in bs {
            let v = &self.blocks[b];
            let own = v.iter().position(|x| *x == n).unwrap_or(0);
            for c in [own, CORNERS[own][0], CORNERS[own][1], CORNERS[own][2]] {
                let which = CORNERS[c].map(|k| {
                    let other = if v[c] == n {
                        v[k]
                    } else if v[k] == n {
                        v[c]
                    } else {
                        return None;
                    };
                    let e = ends.iter().position(|x| *x == other).unwrap_or_else(|| {
                        ends.push(other);
                        ends.len() - 1
                    });
                    Some((e, usize::from(v[c] != n)))
                });
                touched.push((self.directions(b, c), which));
            }
            for k in CORNERS[own] {
                if let Some(e) = ends.iter().position(|x| *x == v[k]) {
                    let share = self.limits.get(&key(n, v[k])).copied().unwrap_or(0.0);
                    least.push((e, share * self.across(b, own, k)));
                }
            }
        }
        let lack = |me: &Self| -> f64 {
            let now: Vec<[P; 2]> = ends.iter().map(|&e| me.leaves(n, e)).collect();
            touched
                .iter()
                .map(|(d, which)| {
                    let [x, y, z] =
                        [0, 1, 2].map(|k| which[k].map_or(d[k], |(e, side)| now[e][side]));
                    (TARGET - scaled(x, y, z)).max(0.0).powi(2)
                })
                .sum::<f64>()
                + least
                    .iter()
                    .filter(|(_, l)| *l > 0.0)
                    .map(|&(e, l)| {
                        let own = distance(me.at[&n], me.at[&ends[e]]);
                        (TARGET * (1.0 - own / l).max(0.0)).powi(2)
                    })
                    .sum::<f64>()
        };
        let before = lack(self);
        if before <= 0.0 {
            return false;
        }
        let mut now = before;
        let size = ends
            .iter()
            .map(|e| distance(self.at[&n], self.at[e]))
            .fold(0.0, f64::max);
        let around = [match way {
            Freedom::Surface => icem_curves::near(surfaces, self.at[&n], size),
            _ => icem_curves::near(&[], self.at[&n], 0.0),
        }];
        let mut step = 0.25 * size;
        while step > 1e-4 * size && now > 0.0 {
            let p = self.at[&n];
            let mut best = (now, p);
            let ways: Vec<P> = ends
                .iter()
                .map(|e| sub(self.at[e], p))
                .chain([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
                .filter(|d| norm(*d) > 0.0)
                .map(|d| d.map(|x| x / norm(d)))
                .flat_map(|d| [d, d.map(|x| -x)])
                .collect();
            for d in ways {
                let q = [0, 1, 2].map(|k| p[k] + step * d[k]);
                let foot = match way {
                    Freedom::Curve(poly) => icem_curves::nearest(poly, q),
                    Freedom::Surface => icem_curves::nearest_on_surfaces(&around, q, 2.0 * step),
                    Freedom::Free => Some((q, 0.0)),
                };
                let Some((q, _)) = foot else { continue };
                self.at.insert(n, q);
                let l = lack(self);
                if l < best.0 {
                    best = (l, q);
                }
            }
            self.at.insert(n, best.1);
            if best.0 < now * (1.0 - 1e-6) {
                now = best.0;
            } else {
                step *= 0.5;
            }
        }
        now < before
    }
}

/// Move the vertices of `free` until every corner of the blocks around them
/// reaches [`TARGET`], or no move helps any more. `tie` gives the curve the edge between
/// two vertices follows.
pub fn unfold<'a>(
    blocks: &'a [[usize; 8]],
    at: &mut HashMap<usize, P>,
    free: &BTreeMap<usize, Freedom>,
    surfaces: &[Surface],
    tie: impl Fn(usize, usize) -> Option<&'a [P]>,
) -> Repaired {
    let mut around: HashMap<usize, Vec<usize>> = HashMap::new();
    for (b, v) in blocks.iter().enumerate() {
        for n in v {
            around.entry(*n).or_default().push(b);
        }
    }
    let start: BTreeMap<usize, P> = free.keys().map(|n| (*n, at[n])).collect();
    let mut me = Layout {
        blocks,
        at,
        tie,
        limits: HashMap::new(),
    };
    me.limits = me.limits();
    let folded = me.folded();
    let mut out = Repaired::default();
    out.folded[0] = folded.iter().filter(|f| **f).count();
    // only folded blocks and those with a side of no width start the repair: a guess that gives valid blocks
    // stays, until a neighbour's move brings it below the target
    let mut active: std::collections::BTreeSet<usize> = (0..blocks.len())
        .filter(|b| folded[*b] || me.pinched(*b))
        .flat_map(|b| blocks[b])
        .filter(|n| free.contains_key(n))
        .collect();
    for _ in 0..SWEEPS {
        let mut gained = Vec::new();
        for &n in &active {
            if me.improve(n, &around[&n], free[&n], surfaces) {
                gained.push(n);
            }
        }
        if gained.is_empty() {
            break;
        }
        active.extend(
            gained
                .iter()
                .flat_map(|n| &around[n])
                .flat_map(|b| blocks[*b])
                .filter(|n| free.contains_key(n)),
        );
    }
    out.folded[1] = me.folded().iter().filter(|f| **f).count();
    for (n, s) in &start {
        let d = distance(*s, at[n]);
        if d > 0.0 {
            out.moved += 1;
            out.farthest = out.farthest.max(d);
        }
    }
    out
}

/// The edges of a block, axis after axis, all along the axis.
const EDGES: [[(usize, usize); 4]; 3] = [
    [(0, 1), (3, 2), (7, 6), (4, 5)],
    [(0, 3), (1, 2), (5, 6), (4, 7)],
    [(0, 4), (1, 5), (2, 6), (3, 7)],
];

pub type Edge = (usize, usize);

fn key(a: usize, z: usize) -> Edge {
    (a.min(z), a.max(z))
}

/// The way of a block edge between its ends: its offsets from the chord at
/// even steps, from the lower to the higher vertex.
pub type Bend = [P; POINTS];

fn chord(a: P, z: P, k: usize) -> P {
    let t = (k + 1) as f64 / (POINTS + 1) as f64;
    [0, 1, 2].map(|i| a[i] + t * (z[i] - a[i]))
}

/// What [`shape_edges`] did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Shaped {
    /// Edges on a curve, on a surface, and between those.
    pub on_curves: usize,
    pub on_surfaces: usize,
    pub between: usize,
    /// The bend of every edge that is not straight.
    pub bends: BTreeMap<Edge, Bend>,
}

/// What [`open_corners`] did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Opened {
    /// Edges bent back towards their chord to open a corner, and the
    /// largest distance that moved one.
    pub straightened: usize,
    pub off_shape: f64,
    /// Blocks with a folded corner.
    pub folded: usize,
}

/// The ways of the block edges. An edge the file ties to a curve follows
/// it. Every other edge takes the bend of the edges opposite to it, weighted
/// by one over their distance and in the ratio of their lengths (a discrete
/// Laplace equation), first over the faces on the boundary and on the
/// geometry, from the tied edges, then, from all of those, through the
/// blocks: from curves to surfaces to volumes, as transfinite interpolation
/// (W. J. Gordon, C. A. Hall, Int. J. Numer. Methods Eng. 7, 1973). So the
/// thin blocks beside a curved wall follow the wall. An edge of a face on
/// the geometry goes onto the surfaces `on` gives for it. Where such a way folds a corner, it is bent back
/// towards the chord as little as opens the corner.
pub fn shape_edges<'a>(
    blocks: &[[usize; 8]],
    at: &HashMap<usize, P>,
    tie: impl Fn(usize, usize) -> Option<&'a [P]>,
    on_geometry: impl Fn(&[usize; 4]) -> bool,
    on: impl Fn(usize, usize) -> Vec<&'a Surface>,
) -> Shaped {
    // the edges opposite to each edge: across the faces on the geometry or
    // the boundary, and across every face
    let mut count: HashMap<[usize; 4], usize> = HashMap::new();
    for v in blocks {
        for f in FACES {
            let mut q = f.map(|i| v[i]);
            q.sort_unstable();
            *count.entry(q).or_default() += 1;
        }
    }
    let mut sheets = Opposite::new();
    let mut opposite = Opposite::new();
    for v in blocks {
        for axis in EDGES {
            for k in 0..4 {
                let (a, z) = (v[axis[k].0], v[axis[k].1]);
                sheets.entry(key(a, z)).or_default();
                for other in [(k + 1) % 4, (k + 3) % 4] {
                    let (b, y) = (v[axis[other].0], v[axis[other].1]);
                    let apart = distance(at[&a], at[&b]) + distance(at[&z], at[&y]);
                    let link = Link {
                        to: key(b, y),
                        same: (a < z) == (b < y),
                        weight: apart.max(1e-100).powi(-2),
                    };
                    let mut q = [a, z, b, y];
                    q.sort_unstable();
                    if count[&q] == 1 || on_geometry(&q) {
                        sheets.entry(key(a, z)).or_default().push(link);
                    }
                    opposite.entry(key(a, z)).or_default().push(link);
                }
            }
        }
    }
    let length = |e: &Edge| distance(at[&e.0], at[&e.1]);
    let mut out = Shaped::default();
    // the bend of each edge over its length
    let mut bends: BTreeMap<Edge, Bend> = BTreeMap::new();
    let mut fixed: BTreeMap<Edge, bool> = BTreeMap::new();
    for e in opposite.keys() {
        let poly = tie(e.0, e.1);
        let (a, z) = (at[&e.0], at[&e.1]);
        let mut bend: Bend = [[0.0; 3]; POINTS];
        if let Some(mid) = poly.and_then(|p| icem_curves::piece(p, a, z, POINTS)) {
            for (k, m) in mid.iter().enumerate() {
                bend[k] = sub(*m, chord(a, z, k)).map(|x| x / length(e));
            }
            out.on_curves += 1;
        }
        bends.insert(*e, bend);
        fixed.insert(*e, poly.is_some());
    }
    spread(&sheets, &fixed, &mut bends);
    for e in opposite.keys().filter(|e| !fixed[e]) {
        let surfaces = on(e.0, e.1);
        let (a, z) = (at[&e.0], at[&e.1]);
        if let Some(bend) = bends.get_mut(e)
            && !surfaces.is_empty()
        {
            let mut moved = *bend;
            let mut held = true;
            for (k, m) in moved.iter_mut().enumerate() {
                let c = chord(a, z, k);
                let mut p = [0, 1, 2].map(|i| c[i] + m[i] * length(e));
                // onto each of the surfaces of two faces that meet in it
                for _ in 0..if surfaces.len() > 1 { 10 } else { 1 } {
                    for s in &surfaces {
                        match icem_curves::nearest_on_surfaces(
                            std::slice::from_ref(*s),
                            p,
                            REACH * length(e),
                        ) {
                            Some((foot, _)) => p = foot,
                            None => held = false,
                        }
                    }
                }
                let new = sub(p, c).map(|x| x / length(e));
                held &= distance(new, *m) <= REACH;
                *m = new;
            }
            // the points go on from end to end, or the edge keeps its way
            let ahead = |k: usize, m: &P| -> f64 {
                let d = sub(z, a);
                let t = (k + 1) as f64 / (POINTS + 1) as f64;
                t + (m[0] * d[0] + m[1] * d[1] + m[2] * d[2]) / length(e)
            };
            let steps: Vec<f64> = std::iter::once(0.0)
                .chain(moved.iter().enumerate().map(|(k, m)| ahead(k, m)))
                .chain([1.0])
                .collect();
            if held
                && steps
                    .windows(2)
                    .all(|w| w[1] - w[0] > 0.3 / (POINTS + 1) as f64)
            {
                *bend = moved;
                out.on_surfaces += 1;
            }
        }
    }
    let known: BTreeMap<Edge, bool> = fixed
        .iter()
        .map(|(e, tied)| (*e, *tied || !sheets[e].is_empty()))
        .collect();
    spread(&opposite, &known, &mut bends);
    bends.retain(|_, b| b.iter().any(|p| norm(*p) > 1e-3));
    out.between = bends.keys().filter(|e| !fixed[e]).count();
    out.bends = bends;
    out
}

/// Bend edges back towards their chords where their ways fold a corner of a
/// block, as little as opens it. `tied` tells the edges on a curve.
pub fn open_corners(
    blocks: &[[usize; 8]],
    at: &HashMap<usize, P>,
    bends: &mut BTreeMap<Edge, Bend>,
    tied: impl Fn(usize, usize) -> bool,
) -> Opened {
    let fixed: BTreeMap<Edge, bool> = bends.keys().map(|e| (*e, tied(e.0, e.1))).collect();
    let mut out = Opened::default();
    let mut me = Ways {
        blocks,
        at,
        bends: std::mem::take(bends),
        share: BTreeMap::new(),
    };
    let mut around: HashMap<usize, Vec<usize>> = HashMap::new();
    for (b, v) in blocks.iter().enumerate() {
        for n in v {
            around.entry(*n).or_default().push(b);
        }
    }
    for _ in 0..10 {
        for b in 0..blocks.len() {
            for c in 0..8 {
                if me.corner(b, c) <= 0.0 {
                    me.straighten(b, c, &around, &fixed);
                }
            }
        }
    }
    out.folded = (0..blocks.len())
        .filter(|b| (0..8).any(|c| me.corner(*b, c) <= 0.0))
        .count();
    out.straightened = me.share.len();
    for (e, bend) in &me.bends {
        let share = me.share.get(e).copied().unwrap_or(1.0);
        let most = bend.iter().map(|p| norm(*p)).fold(0.0, f64::max) * distance(at[&e.0], at[&e.1]);
        out.off_shape = out.off_shape.max((1.0 - share) * most);
        if share > 0.0 {
            bends.insert(*e, bend.map(|p| p.map(|x| x * share)));
        }
    }
    out
}

/// How far an edge goes to a surface, over its length: the surfaces are read
/// without their trims, and one that only passes by must not catch the edge.
const REACH: f64 = 0.1;

const SHAPE_SWEEPS: usize = 400;

/// An edge opposite to another one in a block face.
#[derive(Clone, Copy, Debug)]
struct Link {
    to: Edge,
    /// Both run from the lower to the higher vertex in the same direction.
    same: bool,
    weight: f64,
}

type Opposite = BTreeMap<Edge, Vec<Link>>;

/// Give every edge that is not `fixed` the mean bend of its links.
fn spread(links: &Opposite, fixed: &BTreeMap<Edge, bool>, bends: &mut BTreeMap<Edge, Bend>) {
    for _ in 0..SHAPE_SWEEPS {
        let mut change: f64 = 0.0;
        for (e, near) in links {
            if fixed[e] || near.is_empty() {
                continue;
            }
            let mut sum: Bend = [[0.0; 3]; POINTS];
            let mut weight = 0.0;
            for l in near {
                let from = bends[&l.to];
                for (k, s) in sum.iter_mut().enumerate() {
                    let f = from[if l.same { k } else { POINTS - 1 - k }];
                    *s = [0, 1, 2].map(|i| s[i] + l.weight * f[i]);
                }
                weight += l.weight;
            }
            let new = sum.map(|s| s.map(|x| x / weight));
            for (n, o) in new.iter().zip(&bends[e]) {
                change = change.max(distance(*n, *o));
            }
            bends.insert(*e, new);
        }
        if change < 1e-5 {
            break;
        }
    }
}

/// The blocks with the ways of their edges.
struct Ways<'a> {
    blocks: &'a [[usize; 8]],
    at: &'a HashMap<usize, P>,
    bends: BTreeMap<Edge, Bend>,
    /// Of an edge bent back: the share of its bend it keeps.
    share: BTreeMap<Edge, f64>,
}

impl Ways<'_> {
    fn points(&self, e: &Edge, share: f64) -> Vec<P> {
        let (a, z) = (self.at[&e.0], self.at[&e.1]);
        let l = distance(a, z) * share;
        self.bends[e]
            .iter()
            .enumerate()
            .map(|(k, m)| {
                let c = chord(a, z, k);
                [0, 1, 2].map(|i| c[i] + m[i] * l)
            })
            .collect()
    }

    fn corner(&self, b: usize, c: usize) -> f64 {
        let v = &self.blocks[b];
        let [x, y, w] = CORNERS[c].map(|k| {
            let (a, z) = (v[c], v[k]);
            let e = key(a, z);
            let share = self.share.get(&e).copied().unwrap_or(1.0);
            if share > 0.0 && self.bends.contains_key(&e) {
                tangents(self.at[&e.0], self.at[&e.1], self.points(&e, share))[usize::from(a > z)]
            } else {
                sub(self.at[&z], self.at[&a])
            }
        });
        scaled(x, y, w)
    }

    /// Bend an edge of a folded corner back towards its chord, as little as
    /// opens the corner without folding another; an edge between the walls
    /// before one on the geometry.
    fn straighten(
        &mut self,
        b: usize,
        c: usize,
        around: &HashMap<usize, Vec<usize>>,
        tied: &BTreeMap<Edge, bool>,
    ) {
        let v = self.blocks[b];
        let mut best: Option<((bool, f64), Edge, f64)> = None;
        for k in CORNERS[c] {
            let e = key(v[c], v[k]);
            let Some(bend) = self.bends.get(&e) else {
                continue;
            };
            let most = bend.iter().map(|p| norm(*p)).fold(0.0, f64::max)
                * distance(self.at[&e.0], self.at[&e.1]);
            let corners: Vec<(usize, usize)> = around[&e.0]
                .iter()
                .filter(|b| self.blocks[**b].contains(&e.1))
                .flat_map(|&b| {
                    [e.0, e.1]
                        .map(|n| (b, self.blocks[b].iter().position(|x| *x == n).unwrap_or(0)))
                })
                .collect();
            let had = self.share.get(&e).copied();
            let old: Vec<f64> = corners.iter().map(|&(b, c)| self.corner(b, c)).collect();
            for step in 1..=20 {
                let share = 1.0 - 0.05 * f64::from(step);
                if had.is_some_and(|h| h <= share) {
                    continue;
                }
                self.share.insert(e, share);
                let harm = corners
                    .iter()
                    .zip(&old)
                    .any(|(&(b, c), o)| self.corner(b, c) < o.min(FLAT) - 1e-12);
                if self.corner(b, c) >= FLAT && !harm {
                    let cost = (tied[&e], (1.0 - share) * most);
                    if best.is_none_or(|(o, _, _)| cost < o) {
                        best = Some((cost, e, share));
                    }
                    break;
                }
            }
            match had {
                Some(h) => self.share.insert(e, h),
                None => self.share.remove(&e),
            };
        }
        if let Some((_, e, share)) = best {
            self.share.insert(e, share);
            return;
        }
        // no edge alone opens it: all edges of the corner off the curves
        for step in 1..=20 {
            let share = 1.0 - 0.05 * f64::from(step);
            for k in CORNERS[c] {
                let e = key(v[c], v[k]);
                if self.bends.contains_key(&e) && !tied[&e] {
                    let s = self.share.entry(e).or_insert(1.0);
                    *s = s.min(share);
                }
            }
            if self.corner(b, c) >= FLAT {
                break;
            }
        }
    }
}

/// For every edge that `own` does not name (either way round), the nearest
/// edge of `own` it runs opposite to, through as few blocks as there are:
/// `(edge, source)`, both listed in the same direction.
pub fn nearest_opposite(
    blocks: &[[usize; 8]],
    at: &HashMap<usize, P>,
    own: &[Edge],
) -> BTreeMap<Edge, Edge> {
    // by the edge from its lower to its higher vertex: the source so listed
    // that both run the same way
    let mut source: BTreeMap<Edge, Edge> =
        own.iter().map(|&(a, z)| (key(a, z), key(a, z))).collect();
    let named: std::collections::BTreeSet<Edge> = own.iter().copied().collect();
    let mut next: BTreeMap<Edge, Vec<(Edge, bool, f64)>> = BTreeMap::new();
    for v in blocks {
        for axis in EDGES {
            for k in 0..4 {
                let (a, z) = (v[axis[k].0], v[axis[k].1]);
                for other in [(k + 1) % 4, (k + 3) % 4] {
                    let (b, y) = (v[axis[other].0], v[axis[other].1]);
                    let apart = distance(at[&a], at[&b]) + distance(at[&z], at[&y]);
                    next.entry(key(a, z))
                        .or_default()
                        .push((key(b, y), (a < z) == (b < y), apart));
                }
            }
        }
    }
    loop {
        let found: Vec<(Edge, Edge)> = next
            .iter()
            .filter(|(e, _)| !source.contains_key(*e))
            .filter_map(|(e, near)| {
                let (from, same, _) = near
                    .iter()
                    .filter(|(o, _, _)| source.contains_key(o))
                    .min_by(|a, b| a.2.total_cmp(&b.2))?;
                let (a, z) = source[from];
                Some((*e, if *same { (a, z) } else { (z, a) }))
            })
            .collect();
        if found.is_empty() {
            break;
        }
        source.extend(found);
    }
    source
        .into_iter()
        .filter(|(e, _)| !named.contains(e) && !named.contains(&(e.1, e.0)))
        .map(|(e, s)| {
            // as `own` lists the source
            if named.contains(&s) {
                (e, s)
            } else {
                ((e.1, e.0), (s.1, s.0))
            }
        })
        .collect()
}

/// A structured part of the blocking (a superblock): its vertices in order,
/// and what a copy of it has in common with it (its layout and family).
pub struct Part {
    pub list: Vec<usize>,
    /// Its block edges, by the places of their ends in the list.
    pub edges: Vec<(usize, usize)>,
    /// The number of its first block; the others follow, in the same order
    /// in every copy.
    pub first: usize,
    pub blocks: usize,
    pub layout: String,
}

/// What [`lend`] did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Lent {
    /// Blocks whose inside folds or nearly folds, before and after.
    pub folded: [usize; 2],
    /// Vertices that moved, and the farthest.
    pub moved: usize,
    pub farthest: f64,
    /// Edges that took the way of their copies.
    pub edges: usize,
}

/// A rotation and a shift.
#[derive(Clone, Copy)]
struct Motion {
    turn: [P; 3],
    from: P,
    to: P,
}

impl Motion {
    fn of(&self, p: P) -> P {
        let d = sub(p, self.from);
        [0, 1, 2].map(|i| {
            self.to[i] + self.turn[i][0] * d[0] + self.turn[i][1] * d[1] + self.turn[i][2] * d[2]
        })
    }
}

/// The motion that carries the first point of every pair nearest to the
/// second (least squares, by the unit quaternion: B. K. P. Horn, J. Opt.
/// Soc. Am. A 4, 1987; the largest eigenvector by power iteration).
fn motion(pairs: &[(P, P)]) -> Option<Motion> {
    let n = pairs.len() as f64;
    if pairs.len() < 4 {
        return None;
    }
    let mean = |f: &dyn Fn(&(P, P)) -> P| {
        [0, 1, 2].map(|i| pairs.iter().map(|p| f(p)[i]).sum::<f64>() / n)
    };
    let (from, to) = (mean(&|p| p.0), mean(&|p| p.1));
    let mut s = [[0.0; 3]; 3];
    let mut size = 0.0;
    for (a, b) in pairs {
        let (a, b) = (sub(*a, from), sub(*b, to));
        size += norm(a) * norm(b);
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] += a[i] * b[j];
            }
        }
    }
    let [x, y, z] = s;
    let m = [
        [x[0] + y[1] + z[2], y[2] - z[1], z[0] - x[2], x[1] - y[0]],
        [y[2] - z[1], x[0] - y[1] - z[2], x[1] + y[0], z[0] + x[2]],
        [z[0] - x[2], x[1] + y[0], y[1] - x[0] - z[2], y[2] + z[1]],
        [x[1] - y[0], z[0] + x[2], y[2] + z[1], z[2] - x[0] - y[1]],
    ];
    // no eigenvalue is below -size, so all of the shifted ones are positive
    let mut q = [0.5, 0.5, 0.5, 0.5];
    for start in 0..4 {
        let mut v = [0.1; 4];
        v[start] = 1.0;
        for _ in 0..500 {
            let w: [f64; 4] =
                std::array::from_fn(|i| size * v[i] + (0..4).map(|j| m[i][j] * v[j]).sum::<f64>());
            let l = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            if l.is_nan() || l <= 0.0 {
                return None;
            }
            v = w.map(|x| x / l);
        }
        let value = |v: &[f64; 4]| -> f64 {
            (0..4)
                .map(|i| v[i] * (0..4).map(|j| m[i][j] * v[j]).sum::<f64>())
                .sum()
        };
        if start == 0 || value(&v) > value(&q) {
            q = v;
        }
    }
    let [w, x, y, z] = q;
    Some(Motion {
        turn: [
            [
                w * w + x * x - y * y - z * z,
                2.0 * (x * y - w * z),
                2.0 * (x * z + w * y),
            ],
            [
                2.0 * (x * y + w * z),
                w * w - x * x + y * y - z * z,
                2.0 * (y * z - w * x),
            ],
            [
                2.0 * (x * z - w * y),
                2.0 * (y * z + w * x),
                w * w - x * x - y * y + z * z,
            ],
        ],
        from,
        to,
    })
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v.get(v.len() / 2).copied().unwrap_or(0.0)
}

/// Two parts are copies when their listed vertices, carried onto each
/// other, lie within this share of the part's size (in the median).
const COPY: f64 = 0.02;

/// Rounds of [`lend`].
const ROUNDS: usize = 8;

/// The inner points of every edge from its bend.
pub fn ways_of(at: &HashMap<usize, P>, bends: &BTreeMap<Edge, Bend>) -> BTreeMap<Edge, Vec<P>> {
    bends
        .iter()
        .map(|(e, bend)| {
            let (a, z) = (at[&e.0], at[&e.1]);
            let l = distance(a, z);
            let points = bend
                .iter()
                .enumerate()
                .map(|(k, m)| {
                    let c = chord(a, z, k);
                    [0, 1, 2].map(|i| c[i] + m[i] * l)
                })
                .collect();
            (*e, points)
        })
        .collect()
}

/// A block with a corner of this scaled Jacobian or less inside is as good
/// as folded (1 is a right angle; two faces in one plane have 0).
const FLATTENED: f64 = 0.03;

/// Whether the inside of a block folds, or comes close to it: a grid of
/// even cells interpolated from its twelve edges (transfinite interpolation,
/// Gordon & Hall 1973) has a corner of [`FLATTENED`] or less.
fn folds(v: &[usize; 8], at: &HashMap<usize, P>, ways: &BTreeMap<Edge, Vec<P>>) -> bool {
    const N: usize = POINTS + 1;
    // the corner of the block with the ends of the three axes
    const SLOT: [[[usize; 2]; 2]; 2] = [[[0, 4], [3, 7]], [[1, 5], [2, 6]]];
    let along = |axis: usize, s: usize, t: usize| -> Vec<P> {
        let slot = |r: usize| match axis {
            0 => SLOT[r][s][t],
            1 => SLOT[s][r][t],
            _ => SLOT[s][t][r],
        };
        let (a, z) = (v[slot(0)], v[slot(1)]);
        let mut mid = ways
            .get(&key(a, z))
            .cloned()
            .unwrap_or_else(|| (0..POINTS).map(|k| chord(at[&a], at[&z], k)).collect());
        if a > z && ways.contains_key(&key(a, z)) {
            mid.reverse();
        }
        std::iter::once(at[&a]).chain(mid).chain([at[&z]]).collect()
    };
    let edges: [[[Vec<P>; 2]; 2]; 3] = std::array::from_fn(|axis| {
        std::array::from_fn(|s| std::array::from_fn(|t| along(axis, s, t)))
    });
    let point = |c: [usize; 3]| -> P {
        let u = c.map(|x| x as f64 / N as f64);
        let w = |x: f64, s: usize| if s == 1 { x } else { 1.0 - x };
        let mut p = [0.0; 3];
        for s in 0..2 {
            for t in 0..2 {
                for (q, f) in [
                    (edges[0][s][t][c[0]], w(u[1], s) * w(u[2], t)),
                    (edges[1][s][t][c[1]], w(u[0], s) * w(u[2], t)),
                    (edges[2][s][t][c[2]], w(u[0], s) * w(u[1], t)),
                ] {
                    p = [0, 1, 2].map(|i| p[i] + f * q[i]);
                }
                for r in 0..2 {
                    let f = -2.0 * w(u[0], r) * w(u[1], s) * w(u[2], t);
                    let q = at[&v[SLOT[r][s][t]]];
                    p = [0, 1, 2].map(|i| p[i] + f * q[i]);
                }
            }
        }
        p
    };
    let grid: Vec<P> = (0..(N + 1).pow(3))
        .map(|k| point([k % (N + 1), k / (N + 1) % (N + 1), k / (N + 1).pow(2)]))
        .collect();
    let node = |c: [usize; 3]| grid[c[0] + (N + 1) * (c[1] + (N + 1) * c[2])];
    (0..N.pow(3) * 8).any(|k| {
        let (cell, s) = (k / 8, k % 8);
        let side = [s & 1, s >> 1 & 1, s >> 2];
        let c = [cell % N, cell / N % N, cell / N.pow(2)];
        let own: [usize; 3] = std::array::from_fn(|d| c[d] + side[d]);
        let e: [P; 3] = std::array::from_fn(|d| {
            let (mut lo, mut hi) = (own, own);
            lo[d] = c[d];
            hi[d] = c[d] + 1;
            sub(node(hi), node(lo))
        });
        let j = scaled(e[0], e[1], e[2]);
        j.is_nan() || j <= FLATTENED
    })
}

/// The motions between the copies of each part that has some: `(part, copy,
/// motion of the copy onto the part)`.
fn copies(
    parts: &[Part],
    at: &HashMap<usize, P>,
    listed: &impl Fn(usize) -> bool,
) -> Vec<(usize, usize, Motion)> {
    let mut groups: BTreeMap<(&str, usize), Vec<usize>> = BTreeMap::new();
    for (k, p) in parts.iter().enumerate() {
        groups.entry((&p.layout, p.list.len())).or_default().push(k);
    }
    let mut out = Vec::new();
    for group in groups.values() {
        for &k in group {
            let own = &parts[k].list;
            for &c in group.iter().filter(|c| **c != k) {
                let mut pairs: Vec<(P, P)> = parts[c]
                    .list
                    .iter()
                    .zip(own)
                    .filter(|(a, b)| listed(**a) && listed(**b))
                    .map(|(a, b)| (at[a], at[b]))
                    .collect();
                // twice more without the listed vertices that do not fit
                let mut found = motion(&pairs);
                for _ in 0..2 {
                    let Some(m) = found else { break };
                    let off = |p: &(P, P)| distance(m.of(p.0), p.1);
                    let limit = 3.0 * median(pairs.iter().map(off).collect());
                    let good: Vec<(P, P)> =
                        pairs.iter().filter(|p| off(p) <= limit).copied().collect();
                    if good.len() < 4 || good.len() == pairs.len() {
                        break;
                    }
                    pairs = good;
                    found = motion(&pairs);
                }
                let Some(m) = found else { continue };
                let size = pairs
                    .iter()
                    .map(|p| distance(p.1, m.to))
                    .fold(0.0f64, f64::max);
                let off = median(pairs.iter().map(|p| distance(m.of(p.0), p.1)).collect());
                if off <= COPY * size {
                    out.push((k, c, m));
                }
            }
        }
    }
    out
}

/// Where a block folds inside, take its guessed vertices and the ways of its
/// edges from the copies of its part that do not. The blocking of a machine
/// repeats one passage around the axis; every copy has its vertices guessed
/// on its own, from geometry that differs a little, and here and there one
/// goes wrong. A vertex goes to the median of its places in the good copies,
/// carried over by the motion between the listed vertices of the two; what
/// is good stays. `held` names the edges that follow a curve of the file.
pub fn lend(
    blocks: &[[usize; 8]],
    parts: &[Part],
    at: &mut HashMap<usize, P>,
    bends: &mut BTreeMap<Edge, Bend>,
    listed: impl Fn(usize) -> bool,
    held: impl Fn(usize, usize) -> bool,
) -> Lent {
    let mut out = Lent::default();
    let start = at.clone();
    let folded = |at: &HashMap<usize, P>, bends: &BTreeMap<Edge, Bend>| -> Vec<bool> {
        let ways = ways_of(at, bends);
        blocks.iter().map(|v| folds(v, at, &ways)).collect()
    };
    let count = |f: &[bool]| f.iter().filter(|x| **x).count();
    let mut bad = folded(at, bends);
    out.folded = [count(&bad); 2];
    if out.folded[0] == 0 {
        return out;
    }
    let motions = copies(parts, at, &listed);
    let mut best = (out.folded[0], at.clone(), bends.clone());
    let mut took = std::collections::BTreeSet::new();
    // a block that folds in most copies too has no good one to learn from,
    // and its vertices would only spoil the blocks around it
    let mut hopeful = vec![false; blocks.len()];
    for (k, part) in parts.iter().enumerate() {
        for i in 0..part.blocks {
            let of: Vec<bool> = motions
                .iter()
                .filter(|(own, _, _)| *own == k)
                .map(|(_, c, _)| bad[parts[*c].first + i])
                .collect();
            hopeful[part.first + i] = 2 * count(&of) < of.len();
        }
    }
    for _ in 0..ROUNDS {
        let mut sick = std::collections::BTreeSet::new();
        let mut sick_edges = std::collections::BTreeSet::new();
        for (v, _) in blocks
            .iter()
            .zip(bad.iter().zip(&hopeful))
            .filter(|(_, (b, h))| **b && **h)
        {
            sick.extend(v.iter().copied());
            sick_edges.extend(EDGES.iter().flatten().map(|&(a, z)| key(v[a], v[z])));
        }
        let mut places: BTreeMap<usize, Vec<P>> = BTreeMap::new();
        let mut turns: BTreeMap<Edge, Vec<Bend>> = BTreeMap::new();
        for (k, c, m) in &motions {
            let (own, other) = (&parts[*k].list, &parts[*c].list);
            for (b, a) in own.iter().zip(other) {
                if sick.contains(b) && !listed(*b) && !sick.contains(a) {
                    places.entry(*b).or_default().push(m.of(at[a]));
                }
            }
            for &(i, j) in &parts[*k].edges {
                let (e, f) = (key(own[i], own[j]), key(other[i], other[j]));
                if !sick_edges.contains(&e) || held(e.0, e.1) || sick_edges.contains(&f) {
                    continue;
                }
                let mut bend = bends.get(&f).copied().unwrap_or([[0.0; 3]; POINTS]);
                if (own[i] < own[j]) != (other[i] < other[j]) {
                    bend.reverse();
                }
                turns
                    .entry(e)
                    .or_default()
                    .push(bend.map(|d| [0, 1, 2].map(|i| dot(m.turn[i], d))));
            }
        }
        if places.is_empty() && turns.is_empty() {
            break;
        }
        for (n, p) in places {
            at.insert(
                n,
                [0, 1, 2].map(|i| median(p.iter().map(|x| x[i]).collect())),
            );
        }
        for (e, b) in turns {
            let bend = std::array::from_fn(|k| {
                [0, 1, 2].map(|i| median(b.iter().map(|x| x[k][i]).collect()))
            });
            took.insert(e);
            bends.insert(e, bend);
        }
        bad = folded(at, bends);
        let now = count(&bad);
        if now < best.0 {
            best = (now, at.clone(), bends.clone());
        }
        if now == 0 {
            break;
        }
    }
    (out.folded[1], *at, *bends) = best;
    out.edges = took.len();
    for (n, p) in &start {
        let d = distance(*p, at[n]);
        if d > 0.0 {
            out.moved += 1;
            out.farthest = out.farthest.max(d);
        }
    }
    out
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two by two by two unit blocks, their 27 vertices numbered from
    /// `first`; the middle one is number 13.
    fn lattice(first: usize) -> (Vec<[usize; 8]>, HashMap<usize, P>) {
        let n = |i: usize, j: usize, k: usize| first + i + 3 * (j + 3 * k);
        let mut at = HashMap::new();
        for q in 0..27 {
            let c = [q % 3, q / 3 % 3, q / 9];
            at.insert(first + q, c.map(|x| x as f64));
        }
        let blocks = (0..8)
            .map(|b| {
                let (i, j, k) = (b % 2, b / 2 % 2, b / 4);
                [
                    n(i, j, k),
                    n(i + 1, j, k),
                    n(i + 1, j + 1, k),
                    n(i, j + 1, k),
                    n(i, j, k + 1),
                    n(i + 1, j, k + 1),
                    n(i + 1, j + 1, k + 1),
                    n(i, j + 1, k + 1),
                ]
            })
            .collect();
        (blocks, at)
    }

    /// Invariant: a block listed the wrong way round is found from its
    /// neighbours, and one that only has a folded corner is not turned.
    /// Breaking change: the sign of one corner decides (as in 1.1).
    #[test]
    fn the_turn_of_a_block_follows_from_its_neighbours() {
        let (mut blocks, mut at) = lattice(0);
        // the same block with its first two axes swapped
        let b = blocks[3];
        blocks[3] = [b[0], b[3], b[2], b[1], b[4], b[7], b[6], b[5]];
        // folds corner 0 of the first block, the corner that decided
        at.insert(0, [1.2, 1.2, 0.0]);
        let turned = left_handed(&blocks, |n| at[&n]);
        assert_eq!(turned, (0..8).map(|b| b == 3).collect::<Vec<_>>());
    }

    /// Invariant: a guessed vertex that folds its blocks moves until none is
    /// folded; one that has slid onto its neighbour gets its width back;
    /// one that is right stays to the last bit. Listed vertices never move.
    #[test]
    fn a_guessed_vertex_goes_where_its_blocks_are_valid() {
        let (blocks, right) = lattice(0);
        let free = BTreeMap::from([(13, Freedom::Free)]);
        for (guess, folded) in [([2.3, 1.1, 1.0], true), ([1.999, 1.0, 1.0], false)] {
            let mut at = right.clone();
            at.insert(13, guess);
            let done = unfold(&blocks, &mut at, &free, &[], |_, _| None);
            assert_eq!(done.folded[0] > 0, folded, "{done:?}");
            assert_eq!(done.folded[1], 0);
            assert_eq!(done.moved, 1);
            assert!(distance(at[&13], right[&14]) > 0.02, "{:?}", at[&13]);
            assert!(right.iter().all(|(n, p)| *n == 13 || at[n] == *p));
        }
        let mut at = right.clone();
        at.insert(13, [1.2, 0.9, 1.1]);
        let before = at.clone();
        unfold(&blocks, &mut at, &free, &[], |_, _| None);
        assert_eq!(at, before);
    }

    /// Invariant: where one of several copies of a part folds, its guessed
    /// vertex takes the place it has in the others, turned about the axis,
    /// and the good copies stay. Breaking change: every copy moves to the
    /// mean, or the motion between the copies is not taken into account.
    #[test]
    fn a_folded_copy_takes_its_vertex_from_the_good_ones() {
        let turn = |p: P, by: f64| {
            let (s, c) = by.sin_cos();
            let (x, y) = (p[0] + 5.0, p[1]);
            [c * x - s * y, s * x + c * y, p[2]]
        };
        let (mut blocks, mut at, mut parts) = (Vec::new(), HashMap::new(), Vec::new());
        for c in 0..4usize {
            let (own, mut places) = lattice(27 * c);
            // a guess that is not the middle, the same in every copy
            places.insert(27 * c + 13, [1.2, 0.9, 1.1]);
            at.extend(places.iter().map(|(n, p)| (*n, turn(*p, 1.3 * c as f64))));
            let mut edges = std::collections::BTreeSet::new();
            for v in &own {
                edges.extend(EDGES.iter().flatten().map(|&(a, z)| key(v[a], v[z])));
            }
            parts.push(Part {
                list: (27 * c..27 * (c + 1)).collect(),
                edges: edges.iter().map(|e| (e.0 - 27 * c, e.1 - 27 * c)).collect(),
                first: blocks.len(),
                blocks: own.len(),
                layout: "2 2 2".into(),
            });
            blocks.extend(own);
        }
        let right = at.clone();
        let sick = 27 * 2 + 13;
        at.insert(sick, turn([2.6, 0.9, 1.1], 2.6));
        let mut bends = BTreeMap::new();
        let listed = |n: usize| n % 27 != 13;
        let done = lend(&blocks, &parts, &mut at, &mut bends, listed, |_, _| false);
        assert!(done.folded[0] > 0 && done.folded[1] == 0, "{done:?}");
        assert_eq!(done.moved, 1);
        assert!(distance(at[&sick], right[&sick]) < 1e-9);
        assert!(right.iter().all(|(n, p)| *n == sick || at[n] == *p));
    }

    /// Invariant: an edge whose bend folds a corner is bent back towards its
    /// chord only as far as opens the corner; a bend that folds nothing
    /// stays as it is.
    #[test]
    fn an_edge_is_bent_back_only_where_it_folds() {
        let (blocks, at) = lattice(0);
        let gentle: Bend = std::array::from_fn(|_| [0.0, 0.05, 0.0]);
        // runs back past its own start before it turns round
        let back: Bend = std::array::from_fn(|k| if k == 0 { [-0.3, 0.0, 0.0] } else { [0.0; 3] });
        let mut bends = BTreeMap::from([((0, 1), back), ((25, 26), gentle)]);
        let done = open_corners(&blocks, &at, &mut bends, |_, _| false);
        assert_eq!((done.straightened, done.folded), (1, 0));
        assert_eq!(bends[&(25, 26)], gentle);
        let left = bends.get(&(0, 1)).map_or(0.0, |b| b[0][0]);
        assert!(left > -0.125, "{left}");
    }
}
