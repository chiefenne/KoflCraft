//! Blocks that are given, not laid: the block lines of a proposal come
//! back as the blocks of a mesh (PL-23).
//!
//! A proposal ([`super::proposal`]) lists corners, the edges between
//! them with their paths and cells, and for every block the edges of its
//! four sides. That is a T-mesh like the patches of the cross field
//! ([`super::patches`]), and it gets its cells the same way
//! ([`super::patch_grid`]): the two sides of a block that face each
//! other have the same number of cells, so the numbers belong to *rows*
//! of blocks that hang together across their sides, and where a block
//! ends on the side of another the numbers of the rows add up (Campen,
//! Bommes & Kobbelt 2015).
//!
//! What was asked for by hand holds; every other row stays as near as it
//! can to the cells it had. When the sizes of the cells changed since the
//! blocks were written, a row follows them: each edge keeps with its
//! cells how many the sizes asked for then ([`Edge::asked`]), and gets
//! more or fewer in the same ratio as they ask now. With the sizes
//! unchanged the ratio is 1 and every number stays.
//!
//! The file keeps the blocks as they were laid, before the whole mesh is
//! smoothed ([`super::quads::Blocks::laid_at`]), at twice the size of the
//! cells. Laid again with the same sizes they give the same mesh, and a
//! change of one block does not smooth all others once more.
//!
//! The corners on a wall go to the nearest point of what the wall layers
//! leave now, onto a point that must have a node when one is within half
//! a cell, and the edges there follow the wall. The nodes on an edge keep
//! their spacing.

use std::collections::HashMap;

use super::block_quads::Inside;
use super::blocks::{Grid, Part};
use super::patch_grid::{self, Walls};
use super::patches::{self, Kind, On, Patches};
use super::proposal::{Across, Proposal};
use super::quads::{Blocks, Pattern, Report};
use super::{CellKind, Mesh2, P2, add, cross, dist, dot, scale, sub};

/// A corner on a wall is moved onto a point that must have a node when
/// that is within this many cells of the size there.
const SNAP: f64 = 0.5;
/// How much more what was asked for by hand weighs than the rest.
const BY_HAND: usize = 1_000_000;

/// A corner of the given blocks.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Corner {
    pub at: P2,
    /// On what the wall layers leave, or on the boundary of the section
    /// where it has no layers.
    pub on_wall: bool,
    /// Where it lies in the finished mesh, which is what a picture shows.
    pub seen: P2,
    /// An inner corner that was put here by hand: the smoothing leaves it.
    pub held: bool,
}

/// An edge between two corners.
#[derive(Clone, Debug, PartialEq)]
pub struct Edge {
    pub corners: [usize; 2],
    /// Its nodes from the first corner to the second.
    pub points: Vec<P2>,
    pub on_wall: bool,
    /// The cells the sizes asked for along it when it was written.
    pub asked: f64,
}

/// A given block.
#[derive(Clone, Debug, PartialEq)]
pub struct Block {
    /// Its four sides counter-clockwise, each the edges in the order of
    /// the side, with whether they run the way the side does.
    pub sides: [Vec<(usize, bool)>; 4],
    pub pattern: Pattern,
    pub part: Part,
    /// The cells asked for by hand along sides 0 and 2, and along sides 1
    /// and 3, in the finished mesh.
    pub by_hand: [Option<usize>; 2],
    /// Its nodes in rows, the first along side 0 and the last along side
    /// 2, each from side 3 to side 1: where the cells of the block start
    /// from. Without them they start between its sides.
    pub rows: Vec<Vec<P2>>,
}

/// The blocks of a proposal as they are laid, at twice the size: every
/// cell is split once in the finished mesh, so an edge has twice as many
/// cells there.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Given {
    pub corners: Vec<Corner>,
    pub edges: Vec<Edge>,
    pub blocks: Vec<Block>,
}

impl Given {
    /// The blocks of a proposal as they can be given back: `proposal` is
    /// that of the blocks `report` has in `mesh`, and `cell` the size at a
    /// place the mesh was made with, at twice the size of its cells
    /// ([`super::block_quads::inside_with_size`]).
    pub fn of(
        mesh: &Mesh2,
        report: &Report,
        proposal: &Proposal,
        cell: &dyn Fn(P2) -> f64,
    ) -> Self {
        let mut on_wall = vec![false; mesh.nodes.len()];
        for (cell, kind) in mesh.cells.iter().zip(&mesh.kinds) {
            if *kind == CellKind::Layer {
                cell.iter().for_each(|&v| on_wall[v] = true);
            }
        }
        for edge in &mesh.boundary {
            edge.nodes.iter().for_each(|&v| on_wall[v] = true);
        }
        // the cells over a fan of wall layers are none of the layers
        let walls =
            |e: &&super::proposal::Edge| matches!(e.across, Across::Layers | Across::Boundary);
        for edge in proposal.edges.iter().filter(walls) {
            edge.nodes.iter().for_each(|&v| on_wall[v] = true);
        }
        let none = Blocks::default();
        let blocks = report.blocks.as_ref().unwrap_or(&none);
        // every second node of the finished mesh is one the blocks were
        // laid with
        let start = |v: usize| blocks.laid_at.get(&v).copied().unwrap_or(mesh.nodes[v]);
        let laid =
            |nodes: &[usize]| -> Vec<P2> { nodes.iter().step_by(2).map(|&v| start(v)).collect() };
        Self {
            corners: proposal
                .corners
                .iter()
                .map(|c| Corner {
                    at: start(c.node),
                    on_wall: on_wall[c.node],
                    seen: mesh.nodes[c.node],
                    held: blocks.held.contains(&c.node),
                })
                .collect(),
            edges: proposal
                .edges
                .iter()
                .map(|e| {
                    let points = laid(&e.nodes);
                    Edge {
                        corners: e.corners,
                        asked: patch_grid::asks(&points, cell),
                        points,
                        on_wall: matches!(e.across, Across::Layers | Across::Boundary),
                    }
                })
                .collect(),
            blocks: blocks
                .laid
                .iter()
                .zip(&proposal.block_edges)
                .map(|(block, sides)| Block {
                    sides: sides.clone(),
                    pattern: block.pattern,
                    part: block.part,
                    by_hand: [None; 2],
                    rows: rows(mesh, block)
                        .iter()
                        .step_by(2)
                        .map(|row| laid(row))
                        .collect(),
                })
                .collect(),
        }
    }

    /// Whether the parts fit together: every number names something, the
    /// sides of a block close round it, and the numbers of cells asked for
    /// by hand are even.
    pub fn check(&self) -> Result<(), String> {
        if self.blocks.is_empty() {
            return Err("there is no block".into());
        }
        let finite = |p: &P2| p[0].is_finite() && p[1].is_finite();
        if !self
            .corners
            .iter()
            .all(|c| finite(&c.at) && finite(&c.seen))
        {
            return Err("a corner has no place".into());
        }
        for (e, edge) in self.edges.iter().enumerate() {
            let number = e + 1;
            if edge.corners.iter().any(|&c| c >= self.corners.len()) {
                return Err(format!("edge {number} names a corner that is not there"));
            }
            if edge.points.len() < 2 {
                return Err(format!("edge {number} has no cell"));
            }
            if !edge.points.iter().all(finite) || !(edge.asked.is_finite() && edge.asked > 0.0) {
                return Err(format!("edge {number} has a number that is none"));
            }
        }
        for (b, block) in self.blocks.iter().enumerate() {
            let number = b + 1;
            let mut round: Vec<[usize; 2]> = Vec::new();
            for &(e, forward) in block.sides.iter().flatten() {
                let Some(edge) = self.edges.get(e) else {
                    return Err(format!("block {number} names an edge that is not there"));
                };
                let [a, c] = edge.corners;
                round.push(if forward { [a, c] } else { [c, a] });
            }
            if block.sides.iter().any(Vec::is_empty) {
                return Err(format!("block {number} has a side without an edge"));
            }
            if (0..round.len()).any(|k| round[k][1] != round[(k + 1) % round.len()][0]) {
                return Err(format!("the sides of block {number} do not close round it"));
            }
            let across = block.rows.first().map_or(0, Vec::len);
            if !block.rows.is_empty()
                && (block.rows.len() < 2
                    || across < 2
                    || block.rows.iter().any(|row| row.len() != across)
                    || !block.rows.iter().flatten().all(finite))
            {
                return Err(format!("the nodes of block {number} are no grid"));
            }
            for cells in block.by_hand.into_iter().flatten() {
                if cells < 2 || !cells.is_multiple_of(2) {
                    return Err(format!(
                        "block {number} is given {cells} cells; a number of cells is even, 2 at least"
                    ));
                }
            }
        }
        Ok(())
    }

    /// The places of the inner corners that were moved by hand.
    pub fn held(&self) -> impl Iterator<Item = P2> + '_ {
        self.corners
            .iter()
            .filter(|c| c.held && !c.on_wall)
            .map(|c| c.at)
    }

    /// Whether each edge on a wall runs forward along its loop: a block
    /// walks round with its inside on the left, as the loops do.
    fn forward(&self) -> Vec<bool> {
        let mut forward: Vec<bool> = vec![true; self.edges.len()];
        for &(e, way) in self.blocks.iter().flat_map(|b| b.sides.iter().flatten()) {
            if self.edges[e].on_wall {
                forward[e] = way;
            }
        }
        forward
    }

    /// The cells of a block along sides 0 and 2, and along sides 1 and 3,
    /// in the finished mesh as it was written.
    pub fn cells(&self, block: usize) -> [usize; 2] {
        [0, 1].map(|d| {
            self.blocks[block].sides[d]
                .iter()
                .map(|&(e, _)| 2 * (self.edges[e].points.len() - 1))
                .sum()
        })
    }
}

/// The nodes of a block of a mesh in rows, from its side 0 to its side 2.
fn rows(mesh: &Mesh2, block: &super::quads::Block) -> Vec<Vec<usize>> {
    // the cell of the block that walks along an edge this way
    let mut walks: HashMap<(usize, usize), [usize; 2]> = HashMap::new();
    for &q in &block.quads {
        if let [a, b, c, d] = mesh.cells[q][..] {
            for [a, b, c, d] in [[a, b, c, d], [b, c, d, a], [c, d, a, b], [d, a, b, c]] {
                walks.insert((a, b), [d, c]);
            }
        }
    }
    let mut row = block.sides[0].clone();
    let mut out = Vec::with_capacity(block.cells[1] + 1);
    loop {
        out.push(row.clone());
        if out.len() > block.cells[1] {
            return out;
        }
        let mut next = Vec::with_capacity(row.len());
        for w in row.windows(2) {
            let Some(&[left, right]) = walks.get(&(w[0], w[1])) else {
                return Vec::new();
            };
            if next.is_empty() {
                next.push(left);
            }
            next.push(right);
        }
        row = next;
    }
}

/// A place in the rows of a block, `u` of the way along them and `v` of
/// the way across.
fn within(rows: &[Vec<P2>], u: f64, v: f64) -> P2 {
    let cut = |x: f64, cells: usize| {
        let x = x * cells as f64;
        let k = (x.floor() as usize).min(cells - 1);
        (k, x - k as f64)
    };
    let (j, t) = cut(v, rows.len() - 1);
    let (i, s) = cut(u, rows[0].len() - 1);
    let along = |row: &[P2]| add(scale(row[i], 1.0 - s), scale(row[i + 1], s));
    add(
        scale(along(&rows[j]), 1.0 - t),
        scale(along(&rows[j + 1]), t),
    )
}

/// The cells of every edge at twice the size.
///
/// `ratio` is by how much the sizes ask for more cells along an edge than
/// when it was written, `least` the fewest it can have.
fn counts(given: &Given, ratio: &[f64], least: &[usize]) -> Result<Vec<usize>, String> {
    // the edges that have the same number of cells: the only edges on two
    // sides that face each other
    let mut row: Vec<usize> = (0..given.edges.len()).collect();
    fn find(row: &mut [usize], mut i: usize) -> usize {
        while row[i] != i {
            row[i] = row[row[i]];
            i = row[i];
        }
        i
    }
    let mut uneven: Vec<[&[(usize, bool)]; 2]> = Vec::new();
    for block in &given.blocks {
        for d in 0..2 {
            match (&block.sides[d][..], &block.sides[d + 2][..]) {
                ([a], [b]) => {
                    let (a, b) = (find(&mut row, a.0), find(&mut row, b.0));
                    row[a] = b;
                }
                (a, b) => uneven.push([a, b]),
            }
        }
    }
    let mut number: HashMap<usize, usize> = HashMap::new();
    let of_edge: Vec<usize> = (0..given.edges.len())
        .map(|e| {
            let next = number.len();
            *number.entry(find(&mut row, e)).or_insert(next)
        })
        .collect();
    let rows = number.len();
    let mut wants = vec![(0.0, 0usize); rows];
    let mut fewest = vec![1usize; rows];
    for (e, edge) in given.edges.iter().enumerate() {
        let w = &mut wants[of_edge[e]];
        w.0 += (edge.points.len() - 1) as f64 * ratio[e];
        w.1 += 1;
        fewest[of_edge[e]] = fewest[of_edge[e]].max(least[e]);
    }
    for w in &mut wants {
        w.0 /= w.1.max(1) as f64;
    }
    // what is asked for by hand: on a side of one edge the number of its
    // row, on a longer side a number of its own that the rows add up to
    let mut sums: Vec<(usize, usize)> = Vec::new();
    for (b, block) in given.blocks.iter().enumerate() {
        for d in 0..2 {
            let Some(cells) = block.by_hand[d] else {
                continue;
            };
            let single = [&block.sides[d], &block.sides[d + 2]]
                .into_iter()
                .find(|side| side.len() == 1);
            let number = match single {
                Some(side) => of_edge[side[0].0],
                None => {
                    sums.push((b, d));
                    wants.push((0.0, 0));
                    fewest.push(1);
                    wants.len() - 1
                }
            };
            wants[number] = (0.5 * cells as f64, BY_HAND);
        }
    }
    let count = wants.len();
    let mut balances: Vec<Vec<i64>> = Vec::new();
    for sides in &uneven {
        let mut balance = vec![0; count];
        for (side, sign) in sides.iter().zip([1, -1]) {
            for (e, _) in *side {
                balance[of_edge[*e]] += sign;
            }
        }
        balances.push(balance);
    }
    for (k, &(b, d)) in sums.iter().enumerate() {
        let mut balance = vec![0; count];
        balance[rows + k] = -1;
        for (e, _) in &given.blocks[b].sides[d] {
            balance[of_edge[*e]] += 1;
        }
        balances.push(balance);
    }
    let cells = patch_grid::settled(&wants, &balances, &fewest)?;
    Ok(of_edge.iter().map(|&r| cells[r]).collect())
}

/// The nodes between the ends of a path as shares of its length, `n`
/// cells: where the nodes it has would lie, were it cut into `n` with the
/// same spacing.
fn spaced(points: &[P2], n: usize) -> Vec<f64> {
    let mut way = vec![0.0];
    for w in points.windows(2) {
        way.push(way[way.len() - 1] + dist(w[0], w[1]));
    }
    let old = points.len() - 1;
    let whole = way[old];
    (1..n)
        .map(|i| {
            let k = i * old / n;
            let t = (i * old % n) as f64 / n as f64;
            let at = way[k] + t * (way[(k + 1).min(old)] - way[k]);
            if whole > 0.0 {
                at / whole
            } else {
                i as f64 / n as f64
            }
        })
        .collect()
}

/// A place on a loop: how far along it, and where.
#[derive(Clone, Copy)]
struct OnLoop {
    ring: usize,
    along: f64,
    at: P2,
}

/// The loops the wall layers leave, with the way along each.
struct Rings<'a> {
    walls: &'a Walls,
    way: Vec<Vec<f64>>,
}

impl<'a> Rings<'a> {
    fn of(walls: &'a Walls) -> Self {
        let way = walls
            .loops
            .iter()
            .map(|ring| {
                let mut way = vec![0.0];
                for i in 0..ring.len() {
                    way.push(way[i] + dist(ring[i], ring[(i + 1) % ring.len()]));
                }
                way
            })
            .collect();
        Self { walls, way }
    }

    fn lap(&self, ring: usize) -> f64 {
        self.way[ring][self.walls.loops[ring].len()]
    }

    /// The nearest place of loop `ring`.
    fn nearest(&self, ring: usize, p: P2) -> Option<OnLoop> {
        let points = &self.walls.loops[ring];
        let n = points.len();
        (0..n)
            .map(|i| {
                let (a, b) = (points[i], points[(i + 1) % n]);
                let ab = sub(b, a);
                let l2 = dot(ab, ab);
                let t = if l2 > 0.0 {
                    (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let (along, at) = if t == 0.0 {
                    (self.way[ring][i], a)
                } else if t == 1.0 {
                    (self.way[ring][(i + 1) % n], b)
                } else {
                    let (from, to) = (self.way[ring][i], self.way[ring][i + 1]);
                    (from + t * (to - from), add(a, scale(ab, t)))
                };
                OnLoop { ring, along, at }
            })
            .min_by(|a, b| dist(a.at, p).total_cmp(&dist(b.at, p)))
    }

    /// The points of the loop strictly between two places of it, walking
    /// forward, and those that must have a node.
    fn between(&self, from: OnLoop, to: OnLoop) -> (Vec<P2>, Vec<P2>) {
        let ring = &self.walls.loops[from.ring];
        let way = &self.way[from.ring];
        let lap = self.lap(from.ring);
        let tol = 1e-9 * lap;
        let forward = (to.along - from.along).rem_euclid(lap);
        let n = ring.len();
        let first = way[..n].partition_point(|&s| s <= from.along);
        let (mut points, mut must) = (Vec::new(), Vec::new());
        for i in (first..first + n).map(|i| i % n) {
            let ahead = (way[i] - from.along).rem_euclid(lap);
            if ahead <= tol {
                continue;
            }
            if ahead >= forward - tol {
                break;
            }
            points.push(ring[i]);
            if self.walls.must[from.ring][i] {
                must.push(ring[i]);
            }
        }
        (points, must)
    }
}

/// Where the corners on a wall lie on the loops: every corner on the loop
/// that its edges on a wall lie on (`ring`), or on the nearest, and then
/// onto the points that must have a node, each the corner nearest to it.
fn on_loops(
    given: &Given,
    rings: &Rings<'_>,
    cell: &dyn Fn(P2) -> f64,
) -> Result<Vec<Option<OnLoop>>, String> {
    let loops = rings.walls.loops.len();
    // the loop an edge on a wall lies on: the one its points are nearest
    // to together
    let mut ring_of: Vec<Option<usize>> = vec![None; given.corners.len()];
    for edge in given.edges.iter().filter(|e| e.on_wall) {
        let off = |ring: usize| -> f64 {
            edge.points
                .iter()
                .filter_map(|&p| rings.nearest(ring, p).map(|q| dist(p, q.at)))
                .sum()
        };
        let ring = (0..loops).min_by(|&a, &b| off(a).total_cmp(&off(b)));
        for c in edge.corners {
            if ring_of[c].is_some() && ring_of[c] != ring {
                return Err(format!("corner {} lies on two walls", c + 1));
            }
            ring_of[c] = ring;
        }
    }
    let mut places: Vec<Option<OnLoop>> = given
        .corners
        .iter()
        .zip(&ring_of)
        .map(|(corner, ring)| match (corner.on_wall, ring) {
            (false, _) => None,
            (true, Some(ring)) => rings.nearest(*ring, corner.at),
            (true, None) => (0..loops)
                .filter_map(|ring| rings.nearest(ring, corner.at))
                .min_by(|a, b| dist(a.at, corner.at).total_cmp(&dist(b.at, corner.at))),
        })
        .collect();
    for ring in 0..loops {
        for (i, &p) in rings.walls.loops[ring].iter().enumerate() {
            if !rings.walls.must[ring][i] {
                continue;
            }
            let along = rings.way[ring][i];
            // the blocks were laid with a node here
            let there = |q: &P2| dist(*q, p) < 1e-6 * cell(p);
            if given
                .edges
                .iter()
                .any(|e| e.on_wall && e.points.iter().any(there))
            {
                continue;
            }
            let apart = |q: &OnLoop| {
                let d = (q.along - along).rem_euclid(rings.lap(ring));
                d.min(rings.lap(ring) - d)
            };
            let nearest = places
                .iter_mut()
                .flatten()
                .filter(|q| q.ring == ring)
                .min_by(|a, b| apart(a).total_cmp(&apart(b)));
            if let Some(q) = nearest
                && apart(q) < SNAP * cell(p)
            {
                *q = OnLoop { ring, along, at: p };
            }
        }
    }
    Ok(places)
}

/// The given blocks on the inside the wall layers leave, before they get
/// their cells.
struct Placed {
    /// The corners on a wall.
    places: Vec<Option<OnLoop>>,
    edges: Vec<patches::Edge>,
    /// Per edge: the points of it that must have a node.
    stations: Vec<Vec<P2>>,
    /// Per edge: by how much the sizes ask for more cells than when it was
    /// written.
    ratio: Vec<f64>,
}

impl Placed {
    /// The cells of every edge at twice the size; what is asked for by
    /// hand must hold.
    fn counts(&self, given: &Given) -> Result<Vec<usize>, String> {
        let least: Vec<usize> = self.stations.iter().map(|s| s.len() + 1).collect();
        let counts = counts(given, &self.ratio, &least)?;
        for (b, block) in given.blocks.iter().enumerate() {
            for d in 0..2 {
                let got = 2 * block.sides[d]
                    .iter()
                    .map(|&(e, _)| counts[e])
                    .sum::<usize>();
                if let Some(asked) = block.by_hand[d]
                    && got != asked
                {
                    return Err(format!(
                        "block {} cannot have {asked} cells there; {got} is the nearest that fits the blocks beside it and the corners of the wall",
                        b + 1
                    ));
                }
            }
        }
        Ok(counts)
    }
}

fn placed(given: &Given, inside: &Inside, cell: &dyn Fn(P2) -> f64) -> Result<Placed, String> {
    let walls = Walls {
        loops: inside.loops.clone(),
        must: inside
            .sharp
            .iter()
            .zip(&inside.pinned)
            .map(|(sharp, pinned)| sharp.iter().zip(pinned).map(|(a, b)| *a || *b).collect())
            .collect(),
    };
    let rings = Rings::of(&walls);
    let places = on_loops(given, &rings, cell)?;
    let at = |c: usize| places[c].map_or(given.corners[c].at, |q| q.at);

    let forward = given.forward();
    let mut stations: Vec<Vec<P2>> = vec![Vec::new(); given.edges.len()];
    let mut edges: Vec<patches::Edge> = Vec::with_capacity(given.edges.len());
    for (e, edge) in given.edges.iter().enumerate() {
        let [a, b] = edge.corners;
        let on_loop = if edge.on_wall {
            match (places[a], places[b]) {
                (Some(a), Some(b)) => Some((a, b)),
                _ => {
                    return Err(format!(
                        "edge {} lies on a wall and its corners do not",
                        e + 1
                    ));
                }
            }
        } else {
            None
        };
        let points = match on_loop {
            Some((from, to)) => {
                let (first, last) = if forward[e] { (from, to) } else { (to, from) };
                if dist(first.at, last.at) <= 1e-9 * rings.lap(first.ring) {
                    return Err(format!(
                        "corners {} and {} fall on one point of a wall",
                        a + 1,
                        b + 1
                    ));
                }
                let (between, must) = rings.between(first, last);
                let mut points = vec![first.at];
                points.extend(between);
                points.push(last.at);
                stations[e] = must;
                if !forward[e] {
                    points.reverse();
                    stations[e].reverse();
                }
                points
            }
            // bent to where its corners are now
            None => {
                let n = edge.points.len() - 1;
                let (from, to) = (sub(at(a), edge.points[0]), sub(at(b), edge.points[n]));
                (0..=n)
                    .map(|k| {
                        let t = k as f64 / n as f64;
                        add(edge.points[k], add(scale(from, 1.0 - t), scale(to, t)))
                    })
                    .collect()
            }
        };
        edges.push(patches::Edge {
            nodes: [a, b],
            points,
            on: match on_loop {
                Some((from, _)) => On::Wall(from.ring),
                None => On::Line(e),
            },
            span: [0.0, 0.0],
        });
    }
    let ratio: Vec<f64> = given
        .edges
        .iter()
        .map(|e| patch_grid::asks(&e.points, cell) / e.asked)
        .collect();
    Ok(Placed {
        places,
        edges,
        stations,
        ratio,
    })
}

/// Whether a place lies in what the wall layers leave.
fn covers(loops: &[Vec<P2>], p: P2) -> bool {
    let crossed = loops
        .iter()
        .flat_map(|ring| (0..ring.len()).map(move |i| (ring[i], ring[(i + 1) % ring.len()])))
        .filter(|(a, b)| {
            (a[1] > p[1]) != (b[1] > p[1])
                && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
        })
        .count();
    crossed % 2 == 1
}

/// Move corners to new places by hand: `moves` are a corner and the place
/// it is wanted at. A corner on a wall goes to the nearest place of its
/// wall and stays between the corners beside it there; one inside goes to
/// the place itself and is held there. Comes back with the places they
/// got. Refused when a place is outside the section or past the next
/// corner of the wall, and for a corner that lies in a corner of the wall
/// itself: the cell there would be left with a flat side.
pub fn move_corners(
    given: &mut Given,
    moves: &[(usize, P2)],
    inside: &Inside,
    cell: &dyn Fn(P2) -> f64,
) -> Result<Vec<P2>, String> {
    given.check()?;
    let walls = Walls {
        loops: inside.loops.clone(),
        must: inside.sharp.clone(),
    };
    let rings = Rings::of(&walls);
    let mut places = on_loops(given, &rings, cell)?;
    let was = places.clone();
    for &(c, to) in moves {
        if c >= given.corners.len() {
            return Err(format!(
                "there is no corner {}; the corners have the numbers 1 to {}",
                c + 1,
                given.corners.len()
            ));
        }
        match places[c] {
            Some(q) => {
                let ring = &inside.loops[q.ring];
                let n = ring.len();
                let in_corner = (0..n).any(|i| {
                    let (a, p, b) = (ring[(i + n - 1) % n], ring[i], ring[(i + 1) % n]);
                    inside.sharp[q.ring][i]
                        && dist(p, q.at) < 1e-6 * cell(p)
                        && cross(sub(p, a), sub(b, p)) > 0.0
                });
                if in_corner {
                    return Err(format!(
                        "corner {} lies in a corner of the wall, which needs a corner of a block",
                        c + 1
                    ));
                }
                places[c] = rings.nearest(q.ring, to);
            }
            None if !covers(&inside.loops, to) => {
                return Err(format!(
                    "corner {} would lie at x {:.6}, y {:.6}, outside the section or in its wall layers",
                    c + 1,
                    to[0],
                    to[1]
                ));
            }
            None => {
                let corner = &mut given.corners[c];
                (corner.at, corner.held) = (to, true);
            }
        }
    }
    // along every edge on a wall the corners come in the order they had:
    // the way each went is shorter than half a lap
    let forward = given.forward();
    for (e, edge) in given.edges.iter().enumerate().filter(|(_, e)| e.on_wall) {
        let [a, b] = if forward[e] {
            edge.corners
        } else {
            [edge.corners[1], edge.corners[0]]
        };
        if a == b || !moves.iter().any(|m| m.0 == a || m.0 == b) {
            continue;
        }
        let (Some(from), Some(to), Some(new_from), Some(new_to)) =
            (was[a], was[b], places[a], places[b])
        else {
            continue;
        };
        let lap = rings.lap(from.ring);
        let went = |old: OnLoop, new: OnLoop| {
            let d = (new.along - old.along).rem_euclid(lap);
            if d > 0.5 * lap { d - lap } else { d }
        };
        let long = (to.along - from.along).rem_euclid(lap);
        let left = long + went(to, new_to) - went(from, new_from);
        if left <= 1e-6 * lap {
            let (c, other) = if moves.iter().any(|m| m.0 == a) {
                (a, b)
            } else {
                (b, a)
            };
            return Err(format!(
                "corner {} would pass corner {}, the next one on its wall",
                c + 1,
                other + 1
            ));
        }
    }
    for &(c, _) in moves {
        if let Some(q) = places[c] {
            given.corners[c].at = q.at;
        }
    }
    Ok(moves.iter().map(|m| given.corners[m.0].at).collect())
}

impl Given {
    /// Cut edge `e` in two at its node `at`: a new corner and a new edge
    /// (the second part), in every block that has it.
    fn cut_edge(&mut self, e: usize, at: usize, cell: &dyn Fn(P2) -> f64) -> usize {
        let corner = self.corners.len();
        let new = self.edges.len();
        let edge = &mut self.edges[e];
        let place = edge.points[at];
        let second = edge.points[at..].to_vec();
        edge.points.truncate(at + 1);
        let (a, b) = (
            patch_grid::asks(&edge.points, cell),
            patch_grid::asks(&second, cell),
        );
        let share = if a + b > 0.0 { a / (a + b) } else { 0.5 };
        let (asked, end, on_wall) = (edge.asked, edge.corners[1], edge.on_wall);
        edge.asked = asked * share;
        edge.corners[1] = corner;
        self.edges.push(Edge {
            corners: [corner, end],
            points: second,
            on_wall,
            asked: asked * (1.0 - share),
        });
        self.corners.push(Corner {
            at: place,
            on_wall,
            seen: place,
            held: false,
        });
        for side in self.blocks.iter_mut().flat_map(|b| b.sides.iter_mut()) {
            if let Some(k) = side.iter().position(|s| s.0 == e) {
                if side[k].1 {
                    side.insert(k + 1, (new, true));
                } else {
                    side.insert(k, (new, false));
                }
            }
        }
        corner
    }

    /// The corner at node `station` of side `s` of a block, made when
    /// there is none, and how many edges of the side come before it.
    fn corner_at(
        &mut self,
        block: usize,
        s: usize,
        station: usize,
        cell: &dyn Fn(P2) -> f64,
    ) -> (usize, usize) {
        let mut before = 0;
        for (k, (e, forward)) in self.blocks[block].sides[s].clone().into_iter().enumerate() {
            let n = self.edges[e].points.len() - 1;
            if station < before + n {
                let into = station - before;
                if into == 0 {
                    return (self.edges[e].corners[usize::from(!forward)], k);
                }
                let at = if forward { into } else { n - into };
                return (self.cut_edge(e, at, cell), k + 1);
            }
            before += n;
        }
        let side = &self.blocks[block].sides[s];
        let (e, forward) = side[side.len() - 1];
        (self.edges[e].corners[usize::from(forward)], side.len())
    }

    /// Cut a block in two across its direction `d`, at the line of nodes
    /// nearest to `share` of the way along it: the first part keeps the
    /// number, the second is the last block. The cut ends on the sides of
    /// the block; the blocks beside it stay whole, with a corner more.
    pub fn split(
        &mut self,
        block: usize,
        d: usize,
        share: f64,
        cell: &dyn Fn(P2) -> f64,
    ) -> Result<(), String> {
        let n = self.cells(block)[d] / 2;
        let at = ((share * n as f64).round() as usize).clamp(1, n.saturating_sub(1).max(1));
        self.cut(block, d, at, cell).map(|_| ())
    }

    /// [`Given::split`] through the whole row: the cut runs on into the
    /// block on the other side of each end, until it meets a wall, a place
    /// without a block or a corner where a line of the blocks goes on.
    /// Comes back with the block each new one was cut from, in the order
    /// they were added.
    pub fn split_row(
        &mut self,
        block: usize,
        d: usize,
        share: f64,
        cell: &dyn Fn(P2) -> f64,
    ) -> Result<Vec<usize>, String> {
        let n = self.cells(block)[d] / 2;
        let at = ((share * n as f64).round() as usize).clamp(1, n.saturating_sub(1).max(1));
        let mut ends = self.cut(block, d, at, cell)?.to_vec();
        let mut cut_from = vec![block];
        while let Some(corner) = ends.pop() {
            // the block that has the corner inside one of its sides
            let Some((next, s, before)) = self.across(corner) else {
                continue;
            };
            let n = self.cells(next)[s % 2] / 2;
            let at = if s < 2 { before } else { n - before };
            let [from, to] = self.cut(next, s % 2, at, cell)?;
            ends.push(if from == corner { to } else { from });
            cut_from.push(next);
        }
        Ok(cut_from)
    }

    /// The block and its side that have a corner between two edges of the
    /// side, and the cells of the side before it.
    fn across(&self, corner: usize) -> Option<(usize, usize, usize)> {
        self.blocks.iter().enumerate().find_map(|(b, block)| {
            block.sides.iter().enumerate().find_map(|(s, side)| {
                let mut before = 0;
                side[..side.len() - 1].iter().find_map(|&(e, forward)| {
                    before += self.edges[e].points.len() - 1;
                    (self.edges[e].corners[usize::from(forward)] == corner)
                        .then_some((b, s, before))
                })
            })
        })
    }

    /// Cut a block in two at node `cut` along its direction `d`; comes back
    /// with the corners at the ends of the cut.
    fn cut(
        &mut self,
        block: usize,
        d: usize,
        cut: usize,
        cell: &dyn Fn(P2) -> f64,
    ) -> Result<[usize; 2], String> {
        self.check()?;
        let number = block + 1;
        let has = self.cells(block)[d];
        let n = has / 2;
        if n < 2 || self.blocks[block].by_hand[d].is_some_and(|c| c < 4) {
            return Err(format!(
                "block {number} has {has} cells there, and each part needs 2 at least; set 4 or more first"
            ));
        }
        let (from, before) = self.corner_at(block, d, cut, cell);
        let (to, after) = self.corner_at(block, d + 2, n - cut, cell);
        let rows = &self.blocks[block].rows;
        let fits = |rows: &[Vec<P2>]| match d {
            0 => rows.first().is_some_and(|r| r.len() == n + 1),
            _ => rows.len() == n + 1,
        };
        // the cut from its corner on side `d` to the one opposite, along
        // the nodes the block has there
        let (mut points, parts) = if !fits(rows) {
            let m = (self.cells(block)[1 - d] / 2).max(1);
            let (a, b) = (self.corners[from].at, self.corners[to].at);
            let straight = (0..=m)
                .map(|k| add(a, scale(sub(b, a), k as f64 / m as f64)))
                .collect();
            (straight, [Vec::new(), Vec::new()])
        } else if d == 0 {
            let column: Vec<P2> = rows.iter().map(|r| r[cut]).collect();
            let first = rows.iter().map(|r| r[..=cut].to_vec()).collect();
            let second = rows.iter().map(|r| r[cut..].to_vec()).collect();
            (column, [first, second])
        } else {
            let mut row = rows[cut].clone();
            row.reverse();
            (row, [rows[..=cut].to_vec(), rows[cut..].to_vec()])
        };
        let last = points.len() - 1;
        points[0] = self.corners[from].at;
        points[last] = self.corners[to].at;
        let e = self.edges.len();
        self.edges.push(Edge {
            corners: [from, to],
            asked: patch_grid::asks(&points, cell),
            points,
            on_wall: false,
        });
        let old = self.blocks[block].clone();
        let (s, t) = (&old.sides[d], &old.sides[d + 2]);
        let mut sides = [old.sides.clone(), old.sides.clone()];
        sides[0][d] = s[..before].to_vec();
        sides[1][d] = s[before..].to_vec();
        sides[1][d + 2] = t[..after].to_vec();
        sides[0][d + 2] = t[after..].to_vec();
        // side 1 of the first part and side 3 of the second, or side 2 of
        // the first and side 0 of the second
        sides[0][d + 1] = vec![(e, true)];
        sides[1][(d + 3) % 4] = vec![(e, false)];
        let mut hands = [old.by_hand; 2];
        if let Some(cells) = old.by_hand[d] {
            let half = cells / 2;
            let first = ((half * cut) as f64 / n as f64).round() as usize;
            let first = first.clamp(1, half - 1);
            hands[0][d] = Some(2 * first);
            hands[1][d] = Some(2 * (half - first));
        }
        let [first, second] = sides;
        let [rows, more] = parts;
        self.blocks[block] = Block {
            sides: first,
            by_hand: hands[0],
            rows,
            ..old.clone()
        };
        self.blocks.push(Block {
            sides: second,
            by_hand: hands[1],
            rows: more,
            ..old
        });
        self.check()?;
        Ok([from, to])
    }

    /// Take blocks out, with the edges and corners no other block has.
    /// The rest keep their order. What they leave open gets free quads.
    pub fn delete(&mut self, blocks: &[usize]) {
        let mut number = 0..;
        self.blocks
            .retain(|_| number.next().is_some_and(|b: usize| !blocks.contains(&b)));
        let mut used = vec![false; self.edges.len()];
        for &(e, _) in self.blocks.iter().flat_map(|b| b.sides.iter().flatten()) {
            used[e] = true;
        }
        let edge_of = renumbered(&used);
        let mut number = used.iter();
        self.edges.retain(|_| number.next() == Some(&true));
        for (e, _) in self
            .blocks
            .iter_mut()
            .flat_map(|b| b.sides.iter_mut().flatten())
        {
            *e = edge_of[*e];
        }
        let mut used = vec![false; self.corners.len()];
        for edge in &self.edges {
            edge.corners.iter().for_each(|&c| used[c] = true);
        }
        let corner_of = renumbered(&used);
        let mut number = used.iter();
        self.corners.retain(|_| number.next() == Some(&true));
        for edge in &mut self.edges {
            edge.corners = edge.corners.map(|c| corner_of[c]);
        }
    }
}

/// The new number of each of the used ones when the others go.
fn renumbered(used: &[bool]) -> Vec<usize> {
    let mut next = 0;
    used.iter()
        .map(|&u| {
            let number = next;
            next += usize::from(u);
            number
        })
        .collect()
}

/// What was asked for by hand before and does not fit what `now` (blocks
/// and directions) asks for is let go: comes back with those. Refused when
/// what is asked for now does not hold by itself.
pub fn settle(
    given: &mut Given,
    now: &[(usize, usize)],
    inside: &Inside,
    cell: &dyn Fn(P2) -> f64,
) -> Result<Vec<(usize, usize)>, String> {
    given.check()?;
    let placed = placed(given, inside, cell)?;
    let mut before = Vec::new();
    for (b, block) in given.blocks.iter_mut().enumerate() {
        for (d, asked) in block.by_hand.iter_mut().enumerate() {
            if !now.contains(&(b, d))
                && let Some(cells) = asked.take()
            {
                before.push((b, d, cells));
            }
        }
    }
    placed.counts(given)?;
    let mut gone = Vec::new();
    for (b, d, cells) in before {
        given.blocks[b].by_hand[d] = Some(cells);
        if placed.counts(given).is_err() {
            given.blocks[b].by_hand[d] = None;
            gone.push((b, d));
        }
    }
    Ok(gone)
}

/// The grid of the given blocks on the inside the wall layers leave, at
/// twice the size of the cells: `cell` is that size at a place. The
/// stretch of a cell is the number of its block.
pub fn lay(given: &Given, inside: &Inside, cell: &dyn Fn(P2) -> f64) -> Result<Grid, String> {
    given.check()?;
    let placed = placed(given, inside, cell)?;
    let counts = placed.counts(given)?;
    let Placed {
        places,
        edges,
        stations,
        ..
    } = placed;
    let at = |c: usize| places[c].map_or(given.corners[c].at, |q| q.at);
    let spacing: Vec<Vec<f64>> = given
        .edges
        .iter()
        .zip(&counts)
        .map(|(e, &n)| spaced(&e.points, n))
        .collect();
    let found = Patches {
        nodes: (0..given.corners.len())
            .map(|c| patches::Node {
                at: at(c),
                kind: match places[c] {
                    Some(q) => Kind::OnWall(q.along),
                    None => Kind::Crossing,
                },
            })
            .collect(),
        edges,
        patches: given
            .blocks
            .iter()
            .map(|block| patches::Patch {
                sides: [0, 1, 2, 3].map(|s| {
                    block.sides[s]
                        .iter()
                        .map(|&(e, forward)| 2 * e + usize::from(!forward))
                        .collect()
                }),
            })
            .collect(),
        ..Patches::default()
    };
    let mut grid = patch_grid::grid(&found, &counts, &stations, &spacing)?;
    for number in 0..grid.blocks.len() {
        let block = &given.blocks[number];
        grid.blocks[number].part = block.part;
        if block.rows.is_empty() {
            continue;
        }
        // the nodes inside start where they were, moved as the sides of
        // the block are
        let laid = &grid.blocks[number];
        let ([n, m], first) = (laid.counts(), laid.first);
        let node = |i: usize, j: usize| match (i == n, j == m) {
            (false, false) => grid.cells[first + i * m + j][0],
            (true, false) => grid.cells[first + (i - 1) * m + j][1],
            (true, true) => grid.cells[first + (i - 1) * m + j - 1][2],
            (false, true) => grid.cells[first + i * m + j - 1][3],
        };
        let was =
            |i: usize, j: usize| within(&block.rows, i as f64 / n as f64, j as f64 / m as f64);
        let off = |i: usize, j: usize| sub(grid.nodes[node(i, j)], was(i, j));
        let mut moved = Vec::with_capacity((n - 1) * (m - 1));
        for i in 1..n {
            for j in 1..m {
                let (u, v) = (i as f64 / n as f64, j as f64 / m as f64);
                let mut at = was(i, j);
                for (point, weight) in [
                    (off(i, 0), 1.0 - v),
                    (off(i, m), v),
                    (off(0, j), 1.0 - u),
                    (off(n, j), u),
                    (off(0, 0), -(1.0 - u) * (1.0 - v)),
                    (off(n, 0), -u * (1.0 - v)),
                    (off(n, m), -u * v),
                    (off(0, m), -(1.0 - u) * v),
                ] {
                    at = add(at, scale(point, weight));
                }
                moved.push((node(i, j), at));
            }
        }
        for (node, at) in moved {
            grid.nodes[node] = at;
        }
    }
    Ok(grid)
}
