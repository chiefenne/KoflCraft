//! Cells for the patches of a cross field: counts of cells that fit
//! round every patch, and a grid in each (PL-19, ALG-16;
//! research/mesher-2d.md, step 2 part 3f).
//!
//! The patches ([`super::patches`]) are a T-mesh: a line that stopped on
//! another leaves a node on a side of the patch beyond. A grid of quads
//! needs a whole number of cells on every edge, and round every patch
//! the same number on the two sides that face each other. Counts chosen
//! edge by edge do not fit; the counts that fit are found on the
//! *strips* (Campen, Bommes & Kobbelt 2015):
//!
//! With every line traced on to the wall, the lines cut the section into
//! faces without a node on a side, and the faces line up in strips: from
//! a face through the side that faces the one it was entered by, until a
//! wall. Any whole number of cells across each strip, none included,
//! fits everywhere. An edge of the patches is crossed by the strips of
//! the pieces it is made of and has the sum of their cells.
//!
//! A line that never gets to a wall stops on another one also here. The
//! face it stopped at has a node on a side: the strips through that side
//! have as many cells in sum as those through the side that faces it
//! (part 3j).
//!
//! A strip gets the cells its pieces ask for at the size of the mesh
//! there: the mean of what they ask, or with [`Options::finest`] what
//! the piece that asks for the most asks. A strip thinner than half a
//! cell gets none: the lines on its two sides then lie in the same line
//! of the grid. An edge of the patches whose strips all got none gets
//! one cell.
//!
//! Each patch is then a grid of its counts, one block of the grid
//! ([`Grid::blocks`]). An edge has a node where a line of the field
//! crosses it between two strips that have cells (part 3h): the two
//! sides of a patch then have their nodes at the same lines of the
//! field, and the lines of the grid follow the field there.
//! Between two such nodes the nodes cut the piece into parts that each
//! ask for the same number of cells (closer together where the cells
//! asked for are small). The nodes inside are laid by transfinite
//! interpolation (Gordon & Hall 1973), and the free nodes are smoothed
//! by the caller ([`Grid::smooth`]).
//!
//! The field is laid on a copy of the walls: tight roundings are corners
//! there, and the walls are sampled anew ([`super::field::of`]). With
//! the loops of the inside as the wall layers left them ([`Walls`],
//! [`lay_on`]) the cells have their wall nodes on those loops (part 3g):
//! every node of the patches on a wall goes to the point of its loop
//! nearest to it, an edge on a wall follows the loop between its two
//! nodes, and a line that ends on a wall is bent to its new end over
//! its last edge. Where the wall layers need a node (a corner the field
//! has none at, the two ends of the top of a fan), an edge has a node:
//! the node nearest to such a point is moved onto it, and the nodes
//! between two that were moved keep their shares of the way between
//! them. An edge with fewer cells than such points and one gets more
//! through its strips.

use std::collections::{BTreeMap, HashMap};

use super::block_quads::Inside;
use super::blocks::{Block, Grid, Part};
use super::patches::{self, Kind, On, Patches};
use super::{P2, add, dist, dot, scale, sub};
use crate::block::cross_field::Field;

/// The loops of the inside as the wall layers left them, in the order of
/// the loops of the field ([`super::field::order`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Walls {
    pub loops: Vec<Vec<P2>>,
    /// Per loop and point: the cells must have a node here.
    pub must: Vec<Vec<bool>>,
}

impl Walls {
    /// The loops of an inside, with a node at every corner and at every
    /// point the wall layers need one.
    pub fn of(inside: &Inside) -> Self {
        let order = super::field::order(inside);
        let marked = |marks: &[Vec<bool>], k: usize, i: usize| {
            marks
                .get(k)
                .and_then(|m| m.get(i))
                .copied()
                .unwrap_or(false)
        };
        Self {
            loops: order.iter().map(|&k| inside.loops[k].clone()).collect(),
            must: order
                .iter()
                .map(|&k| {
                    (0..inside.loops[k].len())
                        .map(|i| marked(&inside.sharp, k, i) || marked(&inside.pinned, k, i))
                        .collect()
                })
                .collect(),
        }
    }
}

/// How the patches get their cells.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Options {
    pub patches: patches::Options,
    /// Along a strip the place that asks for the most cells across it
    /// decides; without it the mean of what all its places ask.
    pub finest: bool,
}

/// The patches of a field with their cells.
#[derive(Clone, Debug)]
pub struct Laid {
    pub patches: Patches,
    /// The cells along each edge of the patches.
    pub counts: Vec<usize>,
    /// The strips of the faces of all lines traced to the wall.
    pub strips: usize,
    /// The strips that got no cell.
    pub empty: usize,
    /// The edges that got a cell although their strips asked for none.
    pub raised: usize,
    /// The cells that were added because an edge on a wall had fewer
    /// cells than pieces between the points that must have a node.
    pub added: usize,
    /// How far the farthest node of the patches on a wall was moved to
    /// get onto its loop, in cells of the size there ([`lay_on`]; 0
    /// without).
    pub moved: f64,
    /// The cells of all patches; the stretch of a cell is its patch.
    pub grid: Grid,
}

/// The cells a path asks for: its length in cells of the size there.
pub(super) fn asks(points: &[P2], cell: &dyn Fn(P2) -> f64) -> f64 {
    points
        .windows(2)
        .map(|w| dist(w[0], w[1]) / cell(scale(add(w[0], w[1]), 0.5)))
        .sum()
}

/// Where a path is cut into `n` pieces that each ask for the same
/// number of cells, as shares of its length: closer together where the
/// cells asked for are small.
fn shares(points: &[P2], n: usize, cell: &dyn Fn(P2) -> f64) -> Vec<f64> {
    let pieces: Vec<f64> = points.windows(2).map(|w| asks(w, cell)).collect();
    let lengths: Vec<f64> = points.windows(2).map(|w| dist(w[0], w[1])).collect();
    let total: f64 = pieces.iter().sum();
    let whole: f64 = lengths.iter().sum();
    if pieces.is_empty() || whole <= 0.0 {
        return (1..n).map(|i| i as f64 / n as f64).collect();
    }
    let mut out = Vec::with_capacity(n.saturating_sub(1));
    let (mut k, mut before, mut way) = (0, 0.0, 0.0);
    for i in 1..n {
        let want = total * i as f64 / n as f64;
        while k + 1 < pieces.len() && before + pieces[k] < want {
            before += pieces[k];
            way += lengths[k];
            k += 1;
        }
        let t = if pieces[k] > 0.0 {
            ((want - before) / pieces[k]).clamp(0.0, 1.0)
        } else {
            0.0
        };
        out.push((way + t * lengths[k]) / whole);
    }
    out
}

/// The points of a path at these shares of its length. Where the path
/// has `stations` (points of it that must be among them, in its order),
/// the point nearest to each station is moved onto it, and the points
/// between two that were moved keep their places between the two.
pub(super) fn at_shares(points: &[P2], shares: &[f64], stations: &[P2]) -> Result<Vec<P2>, String> {
    let mut way = vec![0.0];
    for w in points.windows(2) {
        way.push(way[way.len() - 1] + dist(w[0], w[1]));
    }
    let whole = way[way.len() - 1];
    let mut at: Vec<f64> = shares.iter().map(|t| t * whole).collect();
    if !stations.is_empty() {
        if at.len() < stations.len() {
            return Err(
                "an edge on a wall has fewer cells than points that must have a node".into(),
            );
        }
        // the node for each station, and how far along the path it is
        let mut fixed: Vec<(usize, f64)> = Vec::with_capacity(stations.len() + 1);
        let (mut from_point, mut from_node) = (1, 0);
        for (k, station) in stations.iter().enumerate() {
            let i = (from_point..points.len().saturating_sub(1))
                .find(|&i| points[i] == *station)
                .ok_or("a point that must have a node is not on its edge")?;
            from_point = i + 1;
            // the stations after it need a node each
            let last = at.len() - (stations.len() - k);
            let j = (from_node..=last)
                .min_by(|&a, &b| (at[a] - way[i]).abs().total_cmp(&(at[b] - way[i]).abs()))
                .ok_or("a point that must have a node has no node")?;
            from_node = j + 1;
            fixed.push((j, way[i]));
        }
        fixed.push((at.len(), whole));
        let old = at.clone();
        // the node before, where it was and where it is
        let (mut first, mut was, mut is) = (0, 0.0, 0.0);
        for &(j, to) in &fixed {
            let was_to = old.get(j).copied().unwrap_or(whole);
            for i in first..j {
                at[i] = if was_to > was {
                    is + (old[i] - was) * (to - is) / (was_to - was)
                } else {
                    is + (to - is) * (i - first + 1) as f64 / (j - first + 1) as f64
                };
            }
            if let Some(node) = at.get_mut(j) {
                *node = to;
            }
            (first, was, is) = (j + 1, was_to, to);
        }
    }
    let mut k = 0;
    Ok(at
        .iter()
        .map(|&s| {
            while k + 2 < way.len() && way[k + 1] < s {
                k += 1;
            }
            let piece = way[k + 1] - way[k];
            let t = if piece > 0.0 {
                ((s - way[k]) / piece).clamp(0.0, 1.0)
            } else {
                0.0
            };
            add(points[k], scale(sub(points[k + 1], points[k]), t))
        })
        .collect())
}

/// The patches moved from the walls of the field onto the loops of the
/// inside. Comes back with the points of every edge on a wall that must
/// have a node (none for the other edges) and with how far the farthest
/// node was moved, in cells.
fn onto(
    found: &mut Patches,
    walls: &Walls,
    cell: &dyn Fn(P2) -> f64,
) -> Result<(Vec<Vec<P2>>, f64), String> {
    let along: Vec<Vec<f64>> = walls
        .loops
        .iter()
        .map(|ring| {
            let n = ring.len();
            let mut at = Vec::with_capacity(n + 1);
            let mut s = 0.0;
            for i in 0..n {
                at.push(s);
                s += dist(ring[i], ring[(i + 1) % n]);
            }
            at.push(s);
            at
        })
        .collect();
    // a point of loop k nearest to p: how far along the loop, and where
    let nearest = |k: usize, p: P2| -> (f64, P2) {
        let ring = &walls.loops[k];
        let n = ring.len();
        let mut best = (f64::INFINITY, 0.0, p);
        for i in 0..n {
            let (a, b) = (ring[i], ring[(i + 1) % n]);
            let ab = sub(b, a);
            let l2 = dot(ab, ab);
            let t = if l2 > 0.0 {
                (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            // on a point of the loop when it is the nearest: the point
            // itself, to the bit
            let q = if t == 0.0 {
                a
            } else if t == 1.0 {
                b
            } else {
                add(a, scale(ab, t))
            };
            let d = dist(p, q);
            if d < best.0 {
                best = (d, along[k][i] + t * (along[k][i + 1] - along[k][i]), q);
            }
        }
        (best.1, best.2)
    };
    let mut place: Vec<Option<(f64, P2)>> = vec![None; found.nodes.len()];
    let mut covered = vec![0.0; walls.loops.len()];
    let mut stations: Vec<Vec<P2>> = vec![Vec::new(); found.edges.len()];
    let mut walls_of_field = 0;
    for (e, edge) in found.edges.iter_mut().enumerate() {
        let On::Wall(k) = edge.on else {
            continue;
        };
        walls_of_field = walls_of_field.max(k + 1);
        let ring = walls
            .loops
            .get(k)
            .filter(|ring| ring.len() >= 3)
            .ok_or("the field has a loop that the inside has not")?;
        for &node in &edge.nodes {
            if place[node].is_none() {
                place[node] = Some(nearest(k, found.nodes[node].at));
            }
        }
        let (Some((from, first)), Some((to, last))) = (place[edge.nodes[0]], place[edge.nodes[1]])
        else {
            continue;
        };
        let n = ring.len();
        let lap = along[k][n];
        let tol = 1e-9 * lap;
        let forward = (to - from).rem_euclid(lap);
        if forward <= tol || forward >= lap - tol {
            return Err(
                "two nodes of the patches fall on one point of a loop of the inside".into(),
            );
        }
        covered[k] += forward;
        // the points of the loop between the two nodes
        let mut points = vec![first];
        let mut i = along[k].partition_point(|&s| s <= from) % n;
        for _ in 0..n {
            let ahead = (along[k][i] - from).rem_euclid(lap);
            if ahead >= forward - tol {
                break;
            }
            if ahead > tol {
                points.push(ring[i]);
                if walls
                    .must
                    .get(k)
                    .and_then(|m| m.get(i))
                    .copied()
                    .unwrap_or(false)
                {
                    stations[e].push(ring[i]);
                }
            }
            i = (i + 1) % n;
        }
        points.push(last);
        edge.points = points;
    }
    if walls_of_field != walls.loops.len() {
        return Err("the inside has a loop that the field has not".into());
    }
    for (k, &length) in covered.iter().enumerate() {
        let lap = along[k][walls.loops[k].len()];
        if (length - lap).abs() > 1e-6 * lap {
            return Err(
                "the nodes of the patches on a wall are not in the order of the loop of the inside"
                    .into(),
            );
        }
    }
    // a line that ends on a wall is bent to its new end over its last
    // edge
    let shift: Vec<P2> = (0..found.nodes.len())
        .map(|n| place[n].map_or([0.0, 0.0], |(_, q)| sub(q, found.nodes[n].at)))
        .collect();
    for edge in found.edges.iter_mut() {
        if !matches!(edge.on, On::Line(_)) {
            continue;
        }
        let (a, b) = (shift[edge.nodes[0]], shift[edge.nodes[1]]);
        if a == [0.0, 0.0] && b == [0.0, 0.0] {
            continue;
        }
        let mut s = vec![0.0];
        for w in edge.points.windows(2) {
            s.push(s[s.len() - 1] + dist(w[0], w[1]));
        }
        let total = s[s.len() - 1];
        for (point, &s) in edge.points.iter_mut().zip(&s) {
            let t = if total > 0.0 { s / total } else { 0.0 };
            *point = add(*point, add(scale(a, 1.0 - t), scale(b, t)));
        }
    }
    let mut moved: f64 = 0.0;
    for (n, node) in found.nodes.iter_mut().enumerate() {
        if let Some((_, q)) = place[n] {
            moved = moved.max(dist(node.at, q) / cell(q));
            node.at = q;
        }
    }
    Ok((stations, moved))
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// The cells across each strip: of `wants` (what a strip asks for, and
/// how many of its pieces ask) the nearest whole numbers, no less than
/// `least`, for which every row of `balances` sums to zero (a factor per
/// strip: the cells through the two sides of a face that face each
/// other).
///
/// Without a balance every strip has its own number. With them a strip
/// per row follows from the others, and those start at what they ask for
/// and go up or down by one, alone or two at a time, while that brings
/// all strips nearer to what they ask.
pub(super) fn settled(
    wants: &[(f64, usize)],
    balances: &[Vec<i64>],
    least: &[usize],
) -> Result<Vec<usize>, String> {
    let n = wants.len();
    // each row solved for a strip of factor 1 that no other row has
    let mut rows = balances.to_vec();
    let mut follows: Vec<(usize, usize)> = Vec::new();
    for r in 0..rows.len() {
        if rows[r].iter().all(|&f| f == 0) {
            continue;
        }
        let k = (0..n)
            .find(|&k| rows[r][k].abs() == 1)
            .ok_or("no whole numbers of cells fit round the patches")?;
        let sign = rows[r][k];
        rows[r].iter_mut().for_each(|f| *f *= sign);
        let row = rows[r].clone();
        for (other, line) in rows.iter_mut().enumerate() {
            let times = line[k];
            if other != r && times != 0 {
                line.iter_mut().zip(&row).for_each(|(f, g)| *f -= times * g);
            }
        }
        follows.push((r, k));
    }
    let free: Vec<usize> = (0..n)
        .filter(|k| follows.iter().all(|(_, f)| f != k))
        .collect();
    let mut x: Vec<i64> = wants
        .iter()
        .zip(least)
        .map(|(w, &l)| (w.0.round() as i64).max(l as i64))
        .collect();
    let follow = |x: &mut [i64]| {
        for &(r, k) in &follows {
            x[k] = -free.iter().map(|&f| rows[r][f] * x[f]).sum::<i64>();
        }
    };
    // cells short of the least a strip must have, then how far all are
    // from what they ask
    let cost = |x: &[i64]| -> (i64, f64) {
        let short = x.iter().zip(least).map(|(&x, &l)| (l as i64 - x).max(0));
        let off = x
            .iter()
            .zip(wants)
            .map(|(&x, w)| w.1 as f64 * (x as f64 - w.0).powi(2));
        (short.sum(), off.sum())
    };
    if !follows.is_empty() {
        follow(&mut x);
        let mut steps: Vec<Vec<(usize, i64)>> = Vec::new();
        for (i, &a) in free.iter().enumerate() {
            for da in [-1, 1] {
                steps.push(vec![(a, da)]);
                for &b in &free[i + 1..] {
                    steps.extend([-1, 1].map(|db| vec![(a, da), (b, db)]));
                }
            }
        }
        let mut now = cost(&x);
        loop {
            let mut best = None;
            for step in &steps {
                let mut next = x.clone();
                step.iter().for_each(|&(k, d)| next[k] += d);
                follow(&mut next);
                let c = cost(&next);
                if c.0 < now.0 || c.0 == now.0 && c.1 < now.1 - 1e-9 {
                    now = c;
                    best = Some(next);
                }
            }
            match best {
                Some(next) => x = next,
                None => break,
            }
        }
        if now.0 > 0 {
            return Err("no whole numbers of cells fit round the patches".into());
        }
    }
    Ok(x.iter().map(|&x| x.max(0) as usize).collect())
}

/// The edges of `fine` each edge of `coarse` is made of: the same line
/// or wall, within its span.
fn pieces(coarse: &Patches, fine: &Patches, laps: &[f64], tol: f64) -> Vec<Vec<usize>> {
    let mut by_place: HashMap<(bool, usize), Vec<usize>> = HashMap::new();
    let place = |on: On| match on {
        On::Line(l) => (true, l),
        On::Wall(k) => (false, k),
    };
    for (f, edge) in fine.edges.iter().enumerate() {
        by_place.entry(place(edge.on)).or_default().push(f);
    }
    coarse
        .edges
        .iter()
        .map(|e| {
            let candidates = by_place.get(&place(e.on)).map_or(&[][..], |v| &v[..]);
            candidates
                .iter()
                .copied()
                .filter(|&f| {
                    let piece = &fine.edges[f];
                    match e.on {
                        On::Line(_) => {
                            piece.span[0] >= e.span[0] - tol && piece.span[1] <= e.span[1] + tol
                        }
                        On::Wall(k) => {
                            // forward along the loop, over its start
                            let forward = |a: f64, b: f64| {
                                let d = (b - a).rem_euclid(laps[k]);
                                if d > laps[k] - tol { 0.0 } else { d }
                            };
                            forward(e.span[0], piece.span[0])
                                + forward(piece.span[0], piece.span[1])
                                <= forward(e.span[0], e.span[1]) + tol
                        }
                    }
                })
                .collect()
        })
        .collect()
}

/// The patches of a field with counts that fit and a grid in each
/// patch. `cell` is the size of a cell at a place.
///
/// Refused when the lines of the field are no layout (a face without
/// four corners, with the lines stopped on one another or all traced to
/// the wall), and with what [`Patches::of`] refuses.
pub fn lay(field: &Field, cell: &dyn Fn(P2) -> f64, o: &Options) -> Result<Laid, String> {
    laid(field, None, cell, o)
}

/// The same with the wall nodes of the cells on the loops of the inside
/// as the wall layers left them, and a node at every point of them that
/// must have one.
///
/// Refused also when the walls of the field do not follow these loops:
/// a loop too many or too few, nodes on a wall that are not in the order
/// of its loop, two of them on one point.
pub fn lay_on(
    field: &Field,
    walls: &Walls,
    cell: &dyn Fn(P2) -> f64,
    o: &Options,
) -> Result<Laid, String> {
    laid(field, Some(walls), cell, o)
}

fn laid(
    field: &Field,
    walls: Option<&Walls>,
    cell: &dyn Fn(P2) -> f64,
    o: &Options,
) -> Result<Laid, String> {
    let mut coarse = Patches::of(field, cell, &o.patches)?;
    if !coarse.complete() {
        return Err(format!(
            "the lines of the cross field are no layout: {} of their faces have no four corners",
            coarse.odd.len()
        ));
    }
    let traced = patches::Options {
        stop: false,
        ..o.patches
    };
    let fine = Patches::of(field, cell, &traced)?;
    if !fine.complete() {
        return Err(format!(
            "with all lines of the cross field traced to the wall, {} faces have no four corners: no strips to count cells on",
            fine.odd.len()
        ));
    }

    // the strips: the two sides of a face that face each other are
    // crossed by the same strip
    let mut strip: Vec<usize> = (0..fine.edges.len()).collect();
    // a face with a node on a side, where a line that never gets to a
    // wall stopped: strips end there, and the strips through the one side
    // have as many cells as those through the other
    let mut uneven: Vec<[&[usize]; 2]> = Vec::new();
    for patch in &fine.patches {
        for s in 0..2 {
            let (a, b) = (&patch.sides[s], &patch.sides[s + 2]);
            if a.len() != 1 || b.len() != 1 {
                uneven.push([a, b]);
                continue;
            }
            let (a, b) = (find(&mut strip, a[0] / 2), find(&mut strip, b[0] / 2));
            strip[a] = b;
        }
    }
    let asked: Vec<f64> = fine.edges.iter().map(|e| asks(&e.points, cell)).collect();
    // of each strip: the sum, the number and the most of what is asked
    let mut wanted: BTreeMap<usize, (f64, usize, f64)> = BTreeMap::new();
    for (f, &asks) in asked.iter().enumerate() {
        let w = wanted.entry(find(&mut strip, f)).or_insert((0.0, 0, 0.0));
        *w = (w.0 + asks, w.1 + 1, w.2.max(asks));
    }
    // the strips by number: what each asks for and how many pieces ask
    let number: HashMap<usize, usize> = wanted.keys().enumerate().map(|(i, &s)| (s, i)).collect();
    let of_piece: Vec<usize> = (0..fine.edges.len())
        .map(|f| number[&find(&mut strip, f)])
        .collect();
    let wants: Vec<(f64, usize)> = wanted
        .values()
        .map(|&(sum, n, most)| (if o.finest { most } else { sum / n as f64 }, n))
        .collect();
    let balances: Vec<Vec<i64>> = uneven
        .iter()
        .map(|sides| {
            let mut row = vec![0; wants.len()];
            for (side, sign) in sides.iter().zip([1, -1]) {
                for h in *side {
                    row[of_piece[h / 2]] += sign;
                }
            }
            row
        })
        .collect();
    let mut least = vec![0; wants.len()];
    let mut cells = settled(&wants, &balances, &least)?;

    // the edges of the patches as pieces of the strips
    let outline = field.outline();
    let laps: Vec<f64> = (0..=field.holes())
        .map(|k| outline.arc[outline.first[k + 1]] - outline.arc[outline.first[k]])
        .collect();
    let tol = 1e-9 * outline.perimeter();
    let length = |points: &[P2]| -> f64 { points.windows(2).map(|w| dist(w[0], w[1])).sum() };
    let within = pieces(&coarse, &fine, &laps, tol);
    for (e, inside) in within.iter().enumerate() {
        let whole = length(&coarse.edges[e].points);
        let parts: f64 = inside.iter().map(|&f| length(&fine.edges[f].points)).sum();
        if (whole - parts).abs() > 1e-6 * whole.max(outline.perimeter() * 1e-6) {
            return Err(
                "an edge of the patches is not made of the pieces all lines cut it into".into(),
            );
        }
    }
    let (stations, moved) = match walls {
        Some(walls) => onto(&mut coarse, walls, cell)?,
        None => (vec![Vec::new(); coarse.edges.len()], 0.0),
    };
    let (mut raised, mut added) = (0, 0);
    let counts = loop {
        let counts: Vec<usize> = within
            .iter()
            .map(|inside| inside.iter().map(|&f| cells[of_piece[f]]).sum::<usize>())
            .collect();
        // an edge has a cell at least, and one for each of its pieces
        // between the points that must have a node
        let Some(e) = (0..counts.len()).find(|&e| counts[e] <= stations[e].len()) else {
            break counts;
        };
        // the strip that asks for the most gets a cell
        let most = within[e]
            .iter()
            .copied()
            .max_by(|&a, &b| asked[a].total_cmp(&asked[b]))
            .ok_or("an edge of the patches without a piece")?;
        least[of_piece[most]] = cells[of_piece[most]] + 1;
        cells = settled(&wants, &balances, &least)?;
        if counts[e] == 0 {
            raised += 1;
        } else {
            added += 1;
        }
    };

    // The nodes of each edge of the patches, as shares of its length: a
    // node where a line of the field crosses it between two strips that
    // have cells, and in each piece the nodes its sizes ask for. The
    // edges on the two sides of a patch then have their nodes at the same
    // lines of the field, and the lines of the grid follow the field.
    let mut spacing: Vec<Vec<f64>> = Vec::with_capacity(coarse.edges.len());
    for (e, inside) in within.iter().enumerate() {
        let edge = &coarse.edges[e];
        // how far along the edge a piece starts
        let start = |f: usize| -> f64 {
            let from = fine.edges[f].span[0];
            match edge.on {
                On::Line(_) => from - edge.span[0],
                On::Wall(k) => {
                    let ahead = (from - edge.span[0]).rem_euclid(laps[k]);
                    if ahead > laps[k] - tol { 0.0 } else { ahead }
                }
            }
        };
        let mut ordered = inside.clone();
        ordered.sort_by(|&a, &b| start(a).total_cmp(&start(b)));
        let mut widths: Vec<f64> = Vec::with_capacity(counts[e]);
        for f in ordered {
            let n = cells[of_piece[f]];
            if n == 0 {
                continue;
            }
            let piece = &fine.edges[f].points;
            let mut cuts = vec![0.0];
            cuts.extend(shares(piece, n, cell));
            cuts.push(1.0);
            let long = length(piece);
            widths.extend(cuts.windows(2).map(|w| long * (w[1] - w[0])));
        }
        let whole: f64 = widths.iter().sum();
        let mut way = 0.0;
        spacing.push(
            widths[..widths.len().saturating_sub(1)]
                .iter()
                .map(|w| {
                    way += w;
                    if whole > 0.0 { way / whole } else { 0.0 }
                })
                .collect(),
        );
    }

    let grid = grid(&coarse, &counts, &stations, &spacing)?;
    Ok(Laid {
        counts,
        strips: cells.len(),
        empty: cells.iter().filter(|&&n| n == 0).count(),
        raised,
        added,
        moved,
        grid,
        patches: coarse,
    })
}

/// The grid of the patches with these cells along their edges: first the
/// nodes on the walls, which stay, then those on the lines and inside
/// the patches.
pub(super) fn grid(
    found: &Patches,
    counts: &[usize],
    stations: &[Vec<P2>],
    spacing: &[Vec<f64>],
) -> Result<Grid, String> {
    let mut nodes: Vec<P2> = Vec::new();
    let mut of_node: Vec<usize> = vec![usize::MAX; found.nodes.len()];
    let mut along: Vec<Vec<usize>> = vec![Vec::new(); found.edges.len()];
    let mut free_from = 0;
    for on_wall in [true, false] {
        for (n, node) in found.nodes.iter().enumerate() {
            if matches!(node.kind, Kind::Corner { .. } | Kind::OnWall(_)) == on_wall {
                of_node[n] = nodes.len();
                nodes.push(node.at);
            }
        }
        for (e, edge) in found.edges.iter().enumerate() {
            if matches!(edge.on, On::Wall(_)) != on_wall {
                continue;
            }
            if spacing[e].len() + 1 != counts[e] {
                return Err("an edge of the patches has not a node for each of its cells".into());
            }
            for at in at_shares(&edge.points, &spacing[e], &stations[e])? {
                along[e].push(nodes.len());
                nodes.push(at);
            }
        }
        if on_wall {
            free_from = nodes.len();
        }
    }
    // the nodes along a half-edge, without its last
    let run = |h: usize| -> Vec<usize> {
        let edge = &found.edges[h / 2];
        let mut out = vec![of_node[edge.nodes[h % 2]]];
        if h.is_multiple_of(2) {
            out.extend(&along[h / 2]);
        } else {
            out.extend(along[h / 2].iter().rev());
        }
        out
    };
    let mut cells: Vec<[usize; 4]> = Vec::new();
    let mut stretch: Vec<usize> = Vec::new();
    let mut blocks: Vec<Block> = Vec::new();
    for (number, patch) in found.patches.iter().enumerate() {
        // the nodes of each side, from its first corner to its last
        let side = |s: usize| -> Vec<usize> {
            let mut out: Vec<usize> = patch.sides[s].iter().flat_map(|&h| run(h)).collect();
            out.push(of_node[found.tail(patch.sides[(s + 1) % 4][0])]);
            out
        };
        let (bottom, right) = (side(0), side(1));
        let (mut top, mut left) = (side(2), side(3));
        top.reverse();
        left.reverse();
        let (n, m) = (bottom.len() - 1, right.len() - 1);
        if top.len() != n + 1 || left.len() != m + 1 {
            return Err("the cells do not fit round a patch".into());
        }
        // the places of the nodes on the sides
        let place = |side: &[usize]| -> Vec<P2> { side.iter().map(|&v| nodes[v]).collect() };
        let (b, r, t, l) = (place(&bottom), place(&right), place(&top), place(&left));
        let corners = [b[0], b[n], t[n], t[0]];
        let mut ids = vec![vec![usize::MAX; m + 1]; n + 1];
        for i in 0..=n {
            ids[i][0] = bottom[i];
            ids[i][m] = top[i];
        }
        ids[0].copy_from_slice(&left);
        ids[n].copy_from_slice(&right);
        for i in 1..n {
            for j in 1..m {
                let (u, v) = (i as f64 / n as f64, j as f64 / m as f64);
                let mut at = [0.0, 0.0];
                for (point, weight) in [
                    (b[i], 1.0 - v),
                    (t[i], v),
                    (l[j], 1.0 - u),
                    (r[j], u),
                    (corners[0], -(1.0 - u) * (1.0 - v)),
                    (corners[1], -u * (1.0 - v)),
                    (corners[2], -u * v),
                    (corners[3], -(1.0 - u) * v),
                ] {
                    at = add(at, scale(point, weight));
                }
                ids[i][j] = nodes.len();
                nodes.push(at);
            }
        }
        blocks.push(Block {
            stretch: number,
            part: Part::Patch,
            first: cells.len(),
            sides: [bottom, top, left, right],
        });
        for i in 0..n {
            for j in 0..m {
                cells.push([ids[i][j], ids[i + 1][j], ids[i + 1][j + 1], ids[i][j + 1]]);
                stretch.push(number);
            }
        }
    }
    Ok(Grid {
        nodes,
        cells,
        free_from,
        stretch,
        blocks,
    })
}

#[cfg(test)]
mod tests {
    use super::settled;

    /// Keeps: the cells across the strips are the whole numbers nearest
    /// to what the strips ask for that balance on every face with a node
    /// on a side, none below its least, and numbers that cannot balance
    /// are refused.
    /// Breaks when: the balance is dropped (5, 3, 3), a strip is rounded
    /// by itself and the rest follows blindly (a strip of the rest with
    /// fewer than no cells), the number of pieces does not weigh, the
    /// least is forgotten, or a strip that would have to be empty and
    /// must have a cell is handed on.
    /// No other test sees it: on whole sections one balance is met, and
    /// a wrong count shows only as a coarser block.
    #[test]
    fn the_cells_of_the_strips_balance_and_stay_near_what_is_asked() {
        // no balance: each strip by itself
        assert_eq!(settled(&[(4.6, 1), (0.2, 1)], &[], &[0, 1]), Ok(vec![5, 1]));
        // the first strip faces the other two
        let face = [vec![1, -1, -1]];
        let none = [0, 0, 0];
        // many pieces ask for 5 in the first, one each for 3 and 3
        assert_eq!(
            settled(&[(5.0, 9), (3.4, 1), (2.6, 1)], &face, &none),
            Ok(vec![5, 3, 2])
        );
        // the others weigh: the first gives way
        assert_eq!(
            settled(&[(5.0, 1), (3.0, 9), (3.0, 9)], &face, &none),
            Ok(vec![6, 3, 3])
        );
        // the one that follows must not fall below none
        assert_eq!(
            settled(&[(0.0, 1), (5.0, 2), (2.0, 1)], &[vec![1, 1, -1]], &none),
            Ok(vec![0, 4, 4])
        );
        // a least number holds and moves the rest with it
        assert_eq!(
            settled(&[(5.0, 9), (3.0, 1), (2.0, 1)], &face, &[0, 0, 4]),
            Ok(vec![5, 1, 4])
        );
        // a strip that faces itself and another: the other is empty
        let itself = [vec![0, -1]];
        assert_eq!(
            settled(&[(3.0, 1), (1.8, 3)], &itself, &[0, 0]),
            Ok(vec![3, 0])
        );
        assert!(settled(&[(3.0, 1), (1.8, 3)], &itself, &[0, 1]).is_err());
    }
}
