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

    fn folded(&self) -> Vec<bool> {
        (0..self.blocks.len())
            .map(|b| (0..8).any(|c| self.corner(b, c) <= 0.0))
            .collect()
    }

    /// Move one vertex to where the corners around it lack least of the
    /// target; `true` when it moved.
    fn improve(&mut self, n: usize, bs: &[usize], way: Freedom, surfaces: &[Surface]) -> bool {
        // the corners a move of `n` changes, and which of their edges end in it
        let mut touched: Vec<([P; 3], [Option<(usize, usize)>; 3])> = Vec::new();
        let mut ends: Vec<usize> = Vec::new();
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
                .sum()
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
    let mut me = Layout { blocks, at, tie };
    let folded = me.folded();
    let mut out = Repaired::default();
    out.folded[0] = folded.iter().filter(|f| **f).count();
    // only folded blocks start the repair: a guess that gives valid blocks
    // stays, until a neighbour's move brings it below the target
    let mut active: std::collections::BTreeSet<usize> = (0..blocks.len())
        .filter(|b| folded[*b])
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

type Edge = (usize, usize);

fn key(a: usize, z: usize) -> Edge {
    (a.min(z), a.max(z))
}

/// The way of a block edge between its ends: its offsets from the chord at
/// even steps, from the lower to the higher vertex.
type Bend = [P; POINTS];

fn chord(a: P, z: P, k: usize) -> P {
    let t = (k + 1) as f64 / (POINTS + 1) as f64;
    [0, 1, 2].map(|i| a[i] + t * (z[i] - a[i]))
}

/// What [`shape_edges`] did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Shaped {
    /// The inner points of every edge that is not straight, by its lower
    /// and higher vertex, in that order.
    pub through: BTreeMap<Edge, Vec<P>>,
    /// Edges on a curve, on a surface, and between those.
    pub on_curves: usize,
    pub on_surfaces: usize,
    pub between: usize,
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
                        weight: 1.0 / apart.max(1e-300),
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
    let mut me = Ways {
        blocks,
        at,
        bends,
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
        let most = bend.iter().map(|p| norm(*p)).fold(0.0, f64::max) * length(e);
        out.off_shape = out.off_shape.max((1.0 - share) * most);
        if share > 0.0 {
            out.through.insert(*e, me.points(e, share));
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
