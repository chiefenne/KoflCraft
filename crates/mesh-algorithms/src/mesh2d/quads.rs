//! All quads without blocks: the free quads (PL-18, the backup of the
//! blocks, and the classical method the blocks are measured against).
//!
//! The mesh is built as the mixed one, at twice the size: wall layers two
//! at a time, triangles in the rest. Then
//!
//! 1. the triangles are joined in pairs to quads, row by row from the
//!    walls inwards ([`pair`]);
//! 2. every cell is split once, a quad into four and a triangle into
//!    three quads ([`split`]), which leaves quads only, at the size asked,
//!    joined node to node everywhere;
//! 3. the inside is smoothed without folding a cell ([`super::relax`]).
//!
//! Splitting every cell once is the step that makes the method always end
//! with quads only: no count of edges has to be even beforehand, and a fan
//! at a sharp tip stays a fan (the triangle at the tip becomes kites).
//! The new nodes of the wall lie on its curve, and the new nodes between
//! two layers at the height the growth asks, so the layers come out as
//! asked: first height, growth and count. An odd count cannot be built
//! from layers two at a time: it gets one layer more, at the same first
//! height and the same thickness (a smaller growth), and the report says
//! so.
//!
//! Joining triangles in pairs and splitting is the scheme of the
//! indirect quad meshers (Lee and Lo 1994; Borouchaki and Frey 1998;
//! Remacle et al., *Blossom-Quad*, IJNME 89, 2012), built here from the
//! papers. The rows come from the triangles themselves: the frontal fill
//! lays them in rows along the walls (Rebay 1993), and joining within a
//! row gives quads in rows.

use std::collections::{HashMap, VecDeque};

pub use super::blocks::Part;
use super::layers::{Fan, Piece};
use super::outline::Prepared;
use super::quality::scaled_jacobian;
use super::relax::{self, Relaxed};
use super::{
    BoundaryEdge, CellKind, LayerSpec, Loop, Mesh2, Options, Outline, P2, Refusal, add, cross, dot,
    fill, left, outline, scale, sub,
};

/// The fan of an all-quad mesh: sectors of 30° to 45°, none narrower.
/// The cell at the tip is a kite with the sector as its sharpest corner,
/// so its scaled Jacobian is the sine of the sector, 0.5 to 0.71.
pub const FAN: Fan = Fan {
    sector: [std::f64::consts::FRAC_PI_6, std::f64::consts::FRAC_PI_4],
    keep_narrowest: true,
};

/// Two triangles are joined when the quad they make has a scaled Jacobian
/// of at least this (no corner below 27° or above 153°). Left single, a
/// triangle becomes three quads that are as good as the triangle is.
const JOIN: f64 = 0.45;

/// Descent steps of the smoothing at most.
pub(crate) const STEPS: usize = 300;

/// A chain of pairs between two single triangles is looked for among
/// this many triangles at most.
const CHAIN: usize = 400;

/// The layers of a boundary that were built otherwise than asked.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LayerChange {
    pub boundary: usize,
    pub asked: LayerSpec,
    pub built: LayerSpec,
}

/// Inner nodes where not four cells meet.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Irregular {
    pub three: usize,
    pub five: usize,
    /// Two, or six and more.
    pub other: usize,
}

impl Irregular {
    pub fn total(&self) -> usize {
        self.three + self.five + self.other
    }
}

/// What the free quads were made of.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Report {
    /// Pairs of triangles joined to a quad before the split.
    pub pairs: usize,
    /// Triangles left single: each is three quads round a node of three.
    pub singles: usize,
    pub irregular: Irregular,
    /// The fewest inner nodes with three or five cells any quad mesh of
    /// this outline has ([`least_irregular`]).
    pub least_irregular: usize,
    /// The boundaries with an odd count of layers.
    pub layers: Vec<LayerChange>,
    pub smoothing: Relaxed,
    /// The blocks of the inside, when it was meshed in blocks
    /// ([`super::block_quads`]).
    pub blocks: Option<Blocks>,
    /// The regions of the inside that have free quads in a mesh of
    /// blocks, the largest first.
    pub regions: Vec<Region>,
    /// Why the whole inside has free quads though blocks were asked for.
    pub backup: Option<Refusal>,
}

/// A region of the inside with free quads in a mesh of blocks: the blocks
/// could not be made there, or left a cell below the limit.
#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    /// Why the blocks were given up here and where: the first reason
    /// found.
    pub why: Refusal,
    /// The other reasons found here, each kind once.
    pub also: Vec<Refusal>,
    /// The stretches of blocks that were taken out here.
    pub stretches: usize,
    /// Its quads: their numbers among the cells of the mesh.
    pub cells: Vec<usize>,
    pub area: f64,
    /// Its share of the area of the whole mesh.
    pub share: f64,
    /// The least scaled Jacobian of its quads.
    pub least: f64,
    /// The box round it.
    pub min: P2,
    pub max: P2,
}

/// The blocks the inside was meshed in.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Blocks {
    pub blocks: usize,
    /// The stretches of the centre lines by their pattern.
    pub along: usize,
    pub across: usize,
    pub stems: usize,
    /// The stretches with cells between the two limits of the scaled
    /// Jacobian ([`super::quality::KEPT`] and [`super::quality::GOOD`]),
    /// the poorest first.
    pub flagged: Vec<Flagged>,
    /// Every block as it lies in the finished mesh.
    pub laid: Vec<Block>,
    /// Where the nodes the blocks were laid with lay before the mesh was
    /// smoothed: every second node of the finished mesh along a side of a
    /// block, by its number.
    pub laid_at: HashMap<usize, P2>,
    /// The nodes of the finished mesh at the inner corners moved by hand,
    /// which the smoothing left where they were put.
    pub held: Vec<usize>,
    /// Whether the blocks were given ([`super::given`]) and not laid by
    /// the mesher.
    pub given: bool,
}

/// A block of the inside as it lies in the finished mesh (PL-22: what the
/// proposal shows).
#[derive(Clone, Debug, PartialEq)]
pub struct Block {
    /// The stretch of the centre lines it belongs to.
    pub stretch: usize,
    /// How the cells of that stretch run.
    pub pattern: Pattern,
    pub part: Part,
    /// Its cells along sides 0 and 2, and along sides 1 and 3: for a
    /// block beside a wall, along the wall and away from it.
    pub cells: [usize; 2],
    /// Its four sides counter-clockwise round the block, each the nodes
    /// of the mesh from one corner to the next, both corners included.
    /// Side 0 of a block beside a wall lies on the wall layers.
    pub sides: [Vec<usize>; 4],
    /// Its cells: their numbers among the cells of the mesh.
    pub quads: Vec<usize>,
    /// The least scaled Jacobian of its cells.
    pub least: f64,
}

/// How the cells of a stretch of blocks run against its centre line.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pattern {
    /// Along it, between two walls that are nearly parallel.
    Along,
    /// Across it, where the walls open like a wedge.
    Across,
    /// No centre line: a patch between lines of the cross field, its
    /// cells along them.
    Patch,
}

/// A stretch of blocks with cells that are kept but not good.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Flagged {
    /// The centre of its poorest cell.
    pub at: P2,
    pub least: f64,
    /// How many of its cells are below the good limit.
    pub cells: usize,
}

/// The growth that gives `count` layers the thickness of `spec` from the
/// same first height.
fn growth_for(spec: LayerSpec, count: usize) -> f64 {
    let asked = spec.total() / spec.first;
    let sum = |g: f64| (0..count).map(|k| g.powi(k as i32)).sum::<f64>();
    let (mut lo, mut hi) = (0.0, spec.growth);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if sum(mid) < asked {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The layers as they are built (an even count) and, from them, the
/// layers of the mesh at twice the size: two layers in one.
fn two_at_a_time(spec: LayerSpec) -> (LayerSpec, LayerSpec) {
    let mut built = spec;
    if spec.count % 2 == 1 {
        built.count += 1;
        // the same thickness from the same first height, never with
        // layers that shrink away from the wall
        if spec.count > 1 && spec.growth > 1.0 {
            built.growth = growth_for(spec, built.count).max(1.0);
        }
    }
    let twice = LayerSpec {
        first: built.first * (1.0 + built.growth),
        growth: built.growth * built.growth,
        count: built.count / 2,
    };
    (built, twice)
}

/// The options of the mesh at twice the size, the first heights asked by
/// boundary, and the layers that changed.
pub(crate) fn twice(options: &Options) -> (Options, Vec<Option<f64>>, Vec<LayerChange>) {
    let mut coarse = options.clone();
    coarse.size.max *= 2.0;
    coarse.size.min *= 2.0;
    coarse.size.per_circle *= 0.5;
    coarse.size.across_gap *= 0.5;
    // the same slope of the size per length
    coarse.size.growth = 2.0 * options.size.growth - 1.0;
    for zone in &mut coarse.size.zones {
        zone.size *= 2.0;
    }
    let mut firsts = Vec::with_capacity(options.layers.len());
    let mut changes = Vec::new();
    for (boundary, spec) in options.layers.iter().enumerate() {
        let valid = spec.filter(|s| s.count > 0 && s.first > 0.0 && s.growth > 0.0);
        firsts.push(valid.map(|s| s.first));
        if let Some(asked) = valid {
            let (built, two) = two_at_a_time(asked);
            coarse.layers[boundary] = Some(two);
            if built != asked {
                changes.push(LayerChange {
                    boundary,
                    asked,
                    built,
                });
            }
        }
    }
    (coarse, firsts, changes)
}

/// The fewest inner nodes with three or five cells a quad mesh of the
/// outline can have, when each corner of the outline gets the number of
/// cells its angle asks (one at a square corner, three at a reentrant
/// one, four at a tip).
///
/// A quad mesh obeys Σ (4 − cells at an inner node) + Σ (2 − cells at a
/// boundary node) = 4 χ, with χ = 1 − holes (Euler's formula; the count
/// behind the index of a cross field, Bunin 2008). The corners fix the
/// second sum, so the first is known, and each node of three or five
/// takes one from it.
pub fn least_irregular(prepared: &Prepared) -> usize {
    let chi = 2 - prepared.loops.len() as i64;
    let mut corners = 0i64;
    for l in &prepared.loops {
        let n = l.edges.len();
        for e in 0..n {
            let t_in = l.edges[(e + n - 1) % n].curve.tangent(1.0);
            let t_out = l.edges[e].curve.tangent(0.0);
            let turn = cross(t_in, t_out).atan2(dot(t_in, t_out));
            let inside = std::f64::consts::PI - turn;
            let cells = (inside / std::f64::consts::FRAC_PI_2)
                .round()
                .clamp(1.0, 4.0) as i64;
            corners += 2 - cells;
        }
    }
    (4 * chi - corners).unsigned_abs() as usize
}

/// The inner nodes of a mesh where not four cells meet.
pub fn irregular(mesh: &Mesh2) -> Irregular {
    let mut cells = vec![0usize; mesh.nodes.len()];
    for cell in &mesh.cells {
        for &v in cell {
            cells[v] += 1;
        }
    }
    let mut on_boundary = vec![false; mesh.nodes.len()];
    for e in &mesh.boundary {
        on_boundary[e.nodes[0]] = true;
        on_boundary[e.nodes[1]] = true;
    }
    let mut out = Irregular::default();
    for (v, &n) in cells.iter().enumerate() {
        if on_boundary[v] || n == 0 {
            continue;
        }
        match n {
            4 => {}
            3 => out.three += 1,
            5 => out.five += 1,
            _ => out.other += 1,
        }
    }
    out
}

/// How the triangles are joined in pairs.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Pairing {
    /// Within the rows the frontal fill lays, then best first, then
    /// along chains of pairs between two single triangles. The method in
    /// use.
    #[default]
    Rows,
    /// The pairs that give the best quads first (Borouchaki and Frey
    /// 1998): the classical method the rows were measured against
    /// (ALG-16, research/mesher-2d.md).
    BestFirst,
    /// Best first, then along chains: what the chains alone are worth.
    BestFirstChains,
}

/// The cells of a mesh with its triangles of the inside joined in pairs.
pub(crate) struct Paired {
    pub cells: Vec<Vec<usize>>,
    pub kinds: Vec<CellKind>,
    /// The cell of the mesh each cell is, or one of the two triangles it
    /// was joined from.
    pub source: Vec<usize>,
    pub pairs: usize,
    pub singles: usize,
}

/// Join the triangles of the inside in pairs.
///
/// The frontal fill lays its triangles in rows along the boundary of the
/// inside: in a row, triangles that stand on the row below alternate with
/// triangles that hang from the row above. Counted in steps from that
/// boundary, the first have an even number 2 r and the second 2 r + 1, so
/// a triangle with an even number is joined with a neighbour one step
/// further, which is always a triangle of its own row: the quad lies in
/// the row, two of its sides along it. Which of the two neighbours it is
/// alternates from one row to the next, so the quads of two rows lean
/// against each other and the smoothing can stand them upright. What this
/// leaves is joined best first; a triangle without a partner stays.
///
/// Only the triangles from cell `from` on are joined: the cells before
/// stay as they are (the blocks and the caps of a mesh of blocks).
pub(crate) fn pair(mesh: &Mesh2, pairing: Pairing, from: usize) -> Paired {
    let is_free =
        |ci: usize| ci >= from && mesh.kinds[ci] == CellKind::Fill && mesh.cells[ci].len() == 3;
    let mut on: HashMap<(usize, usize), usize> = HashMap::new();
    for (ci, cell) in mesh.cells.iter().enumerate() {
        if is_free(ci) {
            for k in 0..3 {
                on.insert((cell[k], cell[(k + 1) % 3]), ci);
            }
        }
    }
    // the triangle across edge k of triangle ci
    let across = |ci: usize, k: usize| -> Option<usize> {
        let c = &mesh.cells[ci];
        on.get(&(c[(k + 1) % 3], c[k])).copied()
    };
    const FAR: usize = usize::MAX;
    let mut steps = vec![FAR; mesh.cells.len()];
    let mut queue = VecDeque::new();
    for (ci, step) in steps.iter_mut().enumerate() {
        if is_free(ci) && (0..3).any(|k| across(ci, k).is_none()) {
            *step = 0;
            queue.push_back(ci);
        }
    }
    while let Some(ci) = queue.pop_front() {
        for k in 0..3 {
            if let Some(other) = across(ci, k)
                && steps[other] == FAR
            {
                steps[other] = steps[ci] + 1;
                queue.push_back(other);
            }
        }
    }
    // the quad of triangle ci and the one across its edge k
    let quad = |ci: usize, k: usize| -> Option<(usize, [usize; 4], f64)> {
        let c = &mesh.cells[ci];
        let (a, b, o) = (c[k], c[(k + 1) % 3], c[(k + 2) % 3]);
        let other = across(ci, k)?;
        let d = mesh.cells[other]
            .iter()
            .copied()
            .find(|&v| v != a && v != b)?;
        let q = [a, d, b, o];
        Some((other, q, scaled_jacobian(&q.map(|v| mesh.nodes[v]))))
    };
    let mut partner: Vec<Option<usize>> = vec![None; mesh.cells.len()];
    let mut order: Vec<usize> = (0..mesh.cells.len())
        .filter(|&ci| {
            pairing == Pairing::Rows
                && is_free(ci)
                && steps[ci] != FAR
                && steps[ci].is_multiple_of(2)
        })
        .collect();
    order.sort_by_key(|&ci| (steps[ci], ci));
    for ci in order {
        if partner[ci].is_some() {
            continue;
        }
        // the edge the triangle stands on
        let Some(base) = (0..3).find(|&k| match across(ci, k) {
            None => true,
            Some(other) => steps[other] + 1 == steps[ci],
        }) else {
            continue;
        };
        let ahead = (steps[ci] / 2).is_multiple_of(2);
        let tries = if ahead {
            [(base + 1) % 3, (base + 2) % 3]
        } else {
            [(base + 2) % 3, (base + 1) % 3]
        };
        for k in tries {
            if let Some((other, _, value)) = quad(ci, k)
                && partner[other].is_none()
                && steps[other] == steps[ci] + 1
                && value >= JOIN
            {
                partner[ci] = Some(other);
                partner[other] = Some(ci);
                break;
            }
        }
    }
    // what is left, best first
    let mut left_over: Vec<(f64, usize, usize)> = Vec::new();
    for ci in 0..mesh.cells.len() {
        if !is_free(ci) || partner[ci].is_some() {
            continue;
        }
        for k in 0..3 {
            if let Some((other, _, value)) = quad(ci, k)
                && other > ci
                && partner[other].is_none()
                && value >= JOIN
            {
                left_over.push((value, ci, other));
            }
        }
    }
    left_over.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
    for (_, ci, other) in left_over {
        if partner[ci].is_none() && partner[other].is_none() {
            partner[ci] = Some(other);
            partner[other] = Some(ci);
        }
    }
    // Two single triangles with a chain of pairs between them: the pairs
    // along the chain are taken apart and joined anew, one step along, so
    // that the two singles get partners (an augmenting path of the
    // matching, Berge 1957; found breadth first, the shortest chain
    // first, and without the blossoms of Edmonds 1965, so a chain round
    // an odd ring of triangles may be missed).
    let mut seen = vec![usize::MAX; mesh.cells.len()];
    let mut came: Vec<(usize, usize)> = vec![(0, 0); mesh.cells.len()];
    for start in 0..mesh.cells.len() {
        if pairing == Pairing::BestFirst || !is_free(start) || partner[start].is_some() {
            continue;
        }
        let mut queue = VecDeque::from([start]);
        seen[start] = start;
        let mut visited = 1;
        let mut found = None;
        'search: while let Some(u) = queue.pop_front() {
            for k in 0..3 {
                let Some((v, _, value)) = quad(u, k) else {
                    continue;
                };
                if value < JOIN || seen[v] == start {
                    continue;
                }
                match partner[v] {
                    None => {
                        found = Some((u, v));
                        break 'search;
                    }
                    Some(w) if seen[w] != start => {
                        seen[v] = start;
                        seen[w] = start;
                        came[w] = (u, v);
                        queue.push_back(w);
                        visited += 2;
                    }
                    Some(_) => {}
                }
            }
            if visited > CHAIN {
                break;
            }
        }
        if let Some((mut u, mut v)) = found {
            loop {
                partner[u] = Some(v);
                partner[v] = Some(u);
                if u == start {
                    break;
                }
                (u, v) = came[u];
            }
        }
    }
    let mut out = Paired {
        cells: Vec::with_capacity(mesh.cells.len()),
        kinds: Vec::with_capacity(mesh.cells.len()),
        source: Vec::with_capacity(mesh.cells.len()),
        pairs: 0,
        singles: 0,
    };
    for (ci, cell) in mesh.cells.iter().enumerate() {
        if !is_free(ci) {
            out.cells.push(cell.clone());
            out.kinds.push(mesh.kinds[ci]);
            out.source.push(ci);
        }
    }
    for (ci, cell) in mesh.cells.iter().enumerate() {
        if !is_free(ci) {
            continue;
        }
        match partner[ci] {
            None => {
                out.singles += 1;
                out.cells.push(cell.clone());
                out.kinds.push(CellKind::Fill);
                out.source.push(ci);
            }
            Some(other) if other > ci => {
                if let Some((_, q, _)) = (0..3)
                    .filter_map(|k| quad(ci, k))
                    .find(|&(o, _, _)| o == other)
                {
                    out.pairs += 1;
                    out.cells.push(q.to_vec());
                    out.kinds.push(CellKind::Fill);
                    out.source.push(ci);
                }
            }
            Some(_) => {}
        }
    }
    out
}

/// The nodes of the split mesh while it is made.
struct Nodes<'a> {
    points: Vec<P2>,
    /// A node of the outline or of the layers: it stays where it is.
    held: Vec<bool>,
    /// The node on an edge, by its two ends (the lower index first).
    middle: HashMap<(usize, usize), usize>,
    /// The growth of the stack by node of the mesh at twice the size, 0
    /// for a node that is no layer node above its wall.
    growth: &'a [f64],
}

pub(crate) fn key(a: usize, b: usize) -> (usize, usize) {
    if a < b { (a, b) } else { (b, a) }
}

impl Nodes<'_> {
    fn at(&self, v: usize) -> P2 {
        self.points[v]
    }

    fn push(&mut self, p: P2, held: bool) -> usize {
        self.points.push(p);
        self.held.push(held);
        self.points.len() - 1
    }

    /// The node on the edge a-b: the one it has, or a new one at `p`.
    fn on_edge(&mut self, a: usize, b: usize, p: impl FnOnce(&Self) -> P2, held: bool) -> usize {
        if let Some(&m) = self.middle.get(&key(a, b)) {
            if held {
                self.held[m] = true;
            }
            return m;
        }
        let p = p(self);
        let m = self.push(p, held);
        self.middle.insert(key(a, b), m);
        m
    }

    /// How far up the edge from `lower` to `upper` of a column the node
    /// between its two layers sits: the upper layer is the lower one
    /// times the growth, and the growth of the layers two at a time is
    /// its square.
    fn share(&self, upper: usize) -> f64 {
        let g = self.growth.get(upper).copied().unwrap_or(0.0);
        if g > 0.0 { 1.0 / (1.0 + g.sqrt()) } else { 0.5 }
    }

    fn on_column(&mut self, lower: usize, upper: usize) -> usize {
        let f = self.share(upper);
        self.on_edge(
            lower,
            upper,
            |n| add(n.at(lower), scale(sub(n.at(upper), n.at(lower)), f)),
            true,
        )
    }
}

/// Split every cell once: a quad into four quads, a triangle into three.
///
/// `mesh` is the mesh at twice the size with the cells of `paired`;
/// `pieces` and `growth` are those of its layers.
pub(crate) fn split(
    mesh: &Mesh2,
    paired: &Paired,
    growth: &[f64],
    pieces: &[Piece],
    loops: &[Loop],
) -> Mesh2 {
    let mut nodes = Nodes {
        points: mesh.nodes.clone(),
        held: (0..mesh.nodes.len()).map(|v| v < mesh.free_from).collect(),
        middle: HashMap::new(),
        growth,
    };
    // the edges that run up a column, as (lower, upper)
    let mut columns: HashMap<(usize, usize), (usize, usize)> = HashMap::new();
    for (cell, kind) in paired.cells.iter().zip(&paired.kinds) {
        if *kind != CellKind::Layer {
            continue;
        }
        let sides: &[(usize, usize)] = match cell.len() {
            4 => &[(1, 2), (0, 3)],
            3 => &[(0, 1), (0, 2)],
            _ => &[],
        };
        for &(lower, upper) in sides {
            columns.insert(key(cell[lower], cell[upper]), (cell[lower], cell[upper]));
        }
    }
    // the boundary: the new node lies on the curve
    for (edge, piece) in mesh.boundary.iter().zip(pieces) {
        let [a, b] = edge.nodes;
        let Some(curve) = loops
            .get(piece.loop_index)
            .and_then(|l| l.edges.get(piece.edge))
            .map(|e| &e.curve)
        else {
            continue;
        };
        let t = match columns.get(&key(a, b)) {
            // a column that runs along an open edge
            Some(&(lower, upper)) => {
                let (from, to) = if lower == a {
                    (piece.t[0], piece.t[1])
                } else {
                    (piece.t[1], piece.t[0])
                };
                from + (to - from) * nodes.share(upper)
            }
            None => 0.5 * (piece.t[0] + piece.t[1]),
        };
        nodes.on_edge(a, b, |_| curve.point(t), true);
    }
    let mut cells: Vec<Vec<usize>> = Vec::with_capacity(4 * paired.cells.len());
    let mut kinds: Vec<CellKind> = Vec::with_capacity(4 * paired.cells.len());
    // Where the new node of a layer edge sits against the middle of its
    // chord, along the chord and across it, as shares of its length. On a
    // curved wall the new node of the wall lies off the chord; the new
    // nodes above it are moved alike, each in the frame of its own chord,
    // so the new column stands as its two neighbours do and the layers
    // keep their heights.
    let mut aside = [0.0, 0.0];
    for (cell, kind) in paired.cells.iter().zip(&paired.kinds) {
        let centre;
        let middles: Vec<usize>;
        match (*kind, cell.len()) {
            (CellKind::Layer, 4) => {
                let [a, b, c, d] = [cell[0], cell[1], cell[2], cell[3]];
                let chord = |n: &Nodes, from: usize, to: usize, aside: [f64; 2]| -> P2 {
                    let along = sub(n.at(to), n.at(from));
                    let middle = add(n.at(from), scale(along, 0.5));
                    add(
                        middle,
                        add(scale(along, aside[0]), scale(left(along), aside[1])),
                    )
                };
                let below = nodes.on_edge(a, b, |n| chord(n, a, b, aside), true);
                if nodes.growth.get(a).copied().unwrap_or(0.0) == 0.0 {
                    // the first layer: the node on the wall is there
                    let along = sub(nodes.at(b), nodes.at(a));
                    let off = sub(nodes.at(below), add(nodes.at(a), scale(along, 0.5)));
                    let l2 = dot(along, along);
                    aside = if l2 > 0.0 {
                        [dot(off, along) / l2, dot(off, left(along)) / l2]
                    } else {
                        [0.0, 0.0]
                    };
                }
                let above = nodes.on_edge(d, c, |n| chord(n, d, c, aside), true);
                let right = nodes.on_column(b, c);
                let left_side = nodes.on_column(a, d);
                let f = 0.5 * (nodes.share(c) + nodes.share(d));
                let p = add(
                    nodes.at(below),
                    scale(sub(nodes.at(above), nodes.at(below)), f),
                );
                centre = nodes.push(p, true);
                middles = vec![below, right, above, left_side];
            }
            (CellKind::Layer, 3) => {
                // the tip of a fan: the two sides are columns
                let [a, b, c] = [cell[0], cell[1], cell[2]];
                aside = [0.0, 0.0];
                let first = nodes.on_column(a, b);
                let top = nodes.on_edge(b, c, |n| scale(add(n.at(b), n.at(c)), 0.5), true);
                let second = nodes.on_column(a, c);
                let p = scale(
                    add(add(nodes.at(first), nodes.at(top)), nodes.at(second)),
                    1.0 / 3.0,
                );
                centre = nodes.push(p, true);
                middles = vec![first, top, second];
            }
            _ => {
                let n = cell.len();
                middles = (0..n)
                    .map(|k| {
                        let (a, b) = (cell[k], cell[(k + 1) % n]);
                        nodes.on_edge(a, b, |x| scale(add(x.at(a), x.at(b)), 0.5), false)
                    })
                    .collect();
                let sum = middles.iter().fold([0.0, 0.0], |s, &m| add(s, nodes.at(m)));
                centre = nodes.push(scale(sum, 1.0 / n as f64), false);
            }
        }
        let n = cell.len();
        for k in 0..n {
            cells.push(vec![cell[k], middles[k], centre, middles[(k + n - 1) % n]]);
            kinds.push(*kind);
        }
    }
    let mut boundary = Vec::with_capacity(2 * mesh.boundary.len());
    for edge in &mesh.boundary {
        let [a, b] = edge.nodes;
        match nodes.middle.get(&key(a, b)) {
            Some(&m) => {
                boundary.push(BoundaryEdge {
                    nodes: [a, m],
                    boundary: edge.boundary,
                });
                boundary.push(BoundaryEdge {
                    nodes: [m, b],
                    boundary: edge.boundary,
                });
            }
            None => boundary.push(*edge),
        }
    }
    // the nodes that stay first, then the free nodes of the inside
    let mut number = vec![0usize; nodes.points.len()];
    let mut points = Vec::with_capacity(nodes.points.len());
    for held in [true, false] {
        for (v, &p) in nodes.points.iter().enumerate() {
            if nodes.held[v] == held {
                number[v] = points.len();
                points.push(p);
            }
        }
    }
    let free_from = nodes.held.iter().filter(|&&h| h).count();
    for cell in &mut cells {
        for v in cell.iter_mut() {
            *v = number[*v];
        }
    }
    for edge in &mut boundary {
        edge.nodes = edge.nodes.map(|v| number[v]);
    }
    Mesh2 {
        nodes: points,
        cells,
        kinds,
        boundary,
        free_from,
        squeezed: mesh.squeezed.clone(),
        corners: mesh.corners.clone(),
    }
}

/// Mesh an outline with quads only: quad layers at the boundaries that
/// have a layer specification, free quads in the rest.
pub fn mesh(outline: &Outline, options: &Options) -> Result<(Mesh2, Report), Refusal> {
    mesh_with(outline, options, Pairing::Rows)
}

/// [`mesh`] with the triangles joined as `pairing` says.
pub fn mesh_with(
    outline: &Outline,
    options: &Options,
    pairing: Pairing,
) -> Result<(Mesh2, Report), Refusal> {
    let prepared = outline::prepare(outline)?;
    let (coarse, firsts, layers) = twice(options);
    let (layered, inside) = super::rings(&prepared, &coarse, &firsts, 2.0, FAN)?;
    let pieces = layered.pieces.clone();
    let growth = layered.growth.clone();
    let mut mixed = fill::fill(layered, &inside, &coarse)?;
    // a squeezed stack is reported with the first height of the mesh
    for s in &mut mixed.squeezed {
        if let Some(Some(first)) = firsts.get(s.boundary) {
            s.first_height = s.factor * first;
        }
    }
    let paired = pair(&mixed, pairing, 0);
    let mut mesh = split(&mixed, &paired, &growth, &pieces, &prepared.loops);
    let smoothing = relax::relax(&mut mesh.nodes, &mesh.cells, mesh.free_from, STEPS);
    let report = Report {
        pairs: paired.pairs,
        singles: paired.singles,
        irregular: irregular(&mesh),
        least_irregular: least_irregular(&prepared),
        layers,
        smoothing,
        blocks: None,
        regions: Vec::new(),
        backup: None,
    };
    Ok((mesh, report))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Invariant: an even count of layers is built as asked, an odd one
    /// gets one layer more at the same first height and thickness.
    /// A change that halves the count without the extra layer, or that
    /// keeps the growth (a thicker stack), breaks it; the mesh tests only
    /// see cells, not the heights asked.
    #[test]
    fn layers_two_at_a_time_keep_first_height_and_thickness() {
        let even = LayerSpec {
            first: 0.1,
            growth: 1.2,
            count: 6,
        };
        let (built, two) = two_at_a_time(even);
        assert_eq!(built, even);
        assert_eq!(two.count, 3);
        assert!((two.total() - even.total()).abs() < 1e-12);
        assert!((two.first - 0.1 * 2.2).abs() < 1e-12);
        let odd = LayerSpec {
            first: 0.1,
            growth: 1.2,
            count: 5,
        };
        let (built, two) = two_at_a_time(odd);
        assert_eq!(built.count, 6);
        assert_eq!(built.first, odd.first);
        assert!(built.growth > 1.0 && built.growth < 1.2);
        assert!((built.total() - odd.total()).abs() < 1e-9 * odd.total());
        assert!((two.total() - odd.total()).abs() < 1e-9 * odd.total());
        // few layers: the growth would fall below 1, the stack grows a
        // little instead
        let few = LayerSpec {
            first: 0.1,
            growth: 1.2,
            count: 3,
        };
        let (built, _) = two_at_a_time(few);
        assert_eq!((built.count, built.growth), (4, 1.0));
    }

    /// Rows of triangles between x = 0 and x = `columns`, `rows` high: in
    /// each row the nodes of the upper line stand half a step aside.
    fn rows_of_triangles(columns: usize, rows: usize) -> Mesh2 {
        let h = 3f64.sqrt() / 2.0;
        let mut nodes = Vec::new();
        let at = |r: usize, i: usize| r * (columns + 2) + i;
        for r in 0..=rows {
            for i in 0..columns + 2 {
                // an odd line has a node at each end and the others half
                // a step aside
                let x = if r.is_multiple_of(2) {
                    (i as f64).min(columns as f64)
                } else if i == 0 {
                    0.0
                } else {
                    (i as f64 - 0.5).min(columns as f64)
                };
                nodes.push([x, r as f64 * h]);
            }
        }
        let mut cells = Vec::new();
        for r in 0..rows {
            let (lower, upper): (Vec<usize>, Vec<usize>) = {
                let line = |r: usize| -> Vec<usize> {
                    let n = if r.is_multiple_of(2) {
                        columns + 1
                    } else {
                        columns + 2
                    };
                    (0..n).map(|i| at(r, i)).collect()
                };
                (line(r), line(r + 1))
            };
            // walk the two lines from left to right, always closing the
            // triangle on the line that is behind
            let (mut i, mut j) = (0, 0);
            while i + 1 < lower.len() || j + 1 < upper.len() {
                let lower_next = lower.get(i + 1).map(|&v| nodes[v][0]);
                let upper_next = upper.get(j + 1).map(|&v| nodes[v][0]);
                let step_lower = match (lower_next, upper_next) {
                    (Some(a), Some(b)) => a <= b,
                    (Some(_), None) => true,
                    _ => false,
                };
                if step_lower {
                    cells.push(vec![lower[i], lower[i + 1], upper[j]]);
                    i += 1;
                } else {
                    cells.push(vec![lower[i], upper[j + 1], upper[j]]);
                    j += 1;
                }
            }
        }
        let kinds = vec![CellKind::Fill; cells.len()];
        Mesh2 {
            free_from: nodes.len(),
            nodes,
            cells,
            kinds,
            ..Mesh2::default()
        }
    }

    /// Invariant: triangles that lie in rows along a boundary are joined
    /// within their rows, and none is left over: away from the two ends
    /// of the strip, where rows from three sides meet, every quad has two
    /// sides along the rows. A pairing that joined across the line
    /// between two rows (diamonds standing on a corner), or greedy by
    /// quality alone (all pairs are equally good here), breaks it; the
    /// mesh tests only see that the cells are valid.
    #[test]
    fn triangles_in_rows_are_joined_within_their_rows() {
        let columns = 12;
        let mesh = rows_of_triangles(columns, 2);
        assert_eq!(mesh.cells.len() % 2, 0);
        let paired = pair(&mesh, Pairing::Rows, 0);
        assert_eq!((paired.pairs, paired.singles), (mesh.cells.len() / 2, 0));
        let h = 3f64.sqrt() / 2.0;
        let mut inner = 0;
        for cell in &paired.cells {
            assert_eq!(cell.len(), 4);
            if cell
                .iter()
                .any(|&v| mesh.nodes[v][0] < 2.0 || mesh.nodes[v][0] > columns as f64 - 2.0)
            {
                continue;
            }
            inner += 1;
            // two nodes on one line and two on the next
            let mut lines: Vec<i64> = cell
                .iter()
                .map(|&v| (mesh.nodes[v][1] / h).round() as i64)
                .collect();
            lines.sort_unstable();
            assert_eq!(
                (
                    lines[1] - lines[0],
                    lines[2] - lines[1],
                    lines[3] - lines[2]
                ),
                (0, 1, 0),
                "{cell:?}"
            );
        }
        assert!(
            inner >= 2 * (columns - 6),
            "{inner} quads away from the ends"
        );
        // best first has no order among pairs that are all alike, and
        // leaves triangles single between the pairs it happened to make
        let classical = pair(&mesh, Pairing::BestFirst, 0);
        assert!(classical.singles > 0, "{}", classical.singles);
    }

    /// Invariant: only the triangles from a given cell on are joined
    /// (PL-17: the free quads of a place lie between blocks that stay as
    /// they are). Two rows of triangles, the lower row first: joined from
    /// the first cell of the upper row on, the lower row is left as it is,
    /// cell by cell, and the upper row gets its quads from its own
    /// triangles alone. A pairing that looked at every triangle would join
    /// across the line between the two rows wherever that pair is the
    /// better one; in a mesh of blocks the cells before are quads and
    /// caps, so only a cap (a triangle on a fan) would show it.
    #[test]
    fn only_the_triangles_from_a_cell_on_are_joined() {
        let mesh = rows_of_triangles(12, 2);
        let h = 3f64.sqrt() / 2.0;
        let lower = |ci: usize| mesh.cells[ci].iter().all(|&v| mesh.nodes[v][1] < 1.5 * h);
        let from = mesh.cells.len() / 2;
        assert!((0..from).all(lower) && !(from..mesh.cells.len()).any(lower));
        let paired = pair(&mesh, Pairing::Rows, from);
        assert_eq!(&paired.cells[..from], &mesh.cells[..from]);
        assert_eq!(paired.source[..from], (0..from).collect::<Vec<_>>()[..]);
        // a row has an odd count of triangles: one stays single
        assert_eq!(from % 2, 1);
        assert_eq!((paired.pairs, paired.singles), (from / 2, 1));
        assert_eq!(paired.cells.len(), from + from / 2 + 1);
        for (cell, &source) in paired.cells.iter().zip(&paired.source).skip(from) {
            assert!(source >= from, "{cell:?} from {source}");
            assert!(
                cell.iter().all(|&v| mesh.nodes[v][1] > 0.5 * h),
                "{cell:?} reaches into the lower row"
            );
        }
        // joined from the start, the single of each row finds the other
        let all = pair(&mesh, Pairing::Rows, 0);
        assert_eq!((all.pairs, all.singles), (from, 0));
    }

    /// Invariant: the fewest nodes of three or five cells follow from
    /// the holes and the corners of the outline alone: none for a square
    /// or a ring, four for a disc, one more for each further hole... A
    /// count that took a hole for a corner, or the sign of a reentrant
    /// corner wrongly, breaks it; nothing else compares it with a known
    /// number.
    #[test]
    fn the_fewest_irregular_nodes_follow_from_holes_and_corners() {
        use super::super::{Curve, Edge};
        let ring = |points: &[P2]| Loop {
            edges: (0..points.len())
                .map(|i| Edge {
                    curve: Curve::line(points[i], points[(i + 1) % points.len()]),
                    boundary: 0,
                })
                .collect(),
        };
        let circle = |c: P2, r: f64| {
            let (a, b) = ([c[0] + r, c[1]], [c[0] - r, c[1]]);
            Loop {
                edges: vec![
                    Edge {
                        curve: Curve::arc(c, a, b, true),
                        boundary: 0,
                    },
                    Edge {
                        curve: Curve::arc(c, b, a, true),
                        boundary: 0,
                    },
                ],
            }
        };
        let square = ring(&[[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]);
        let least = |loops: Vec<Loop>| {
            let prepared = outline::prepare(&Outline { loops }).unwrap();
            least_irregular(&prepared)
        };
        assert_eq!(least(vec![square.clone()]), 0);
        assert_eq!(least(vec![circle([0.0, 0.0], 1.0)]), 4);
        // an L: five square corners and a reentrant one
        assert_eq!(
            least(vec![ring(&[
                [0.0, 0.0],
                [2.0, 0.0],
                [2.0, 1.0],
                [1.0, 1.0],
                [1.0, 2.0],
                [0.0, 2.0]
            ])]),
            0
        );
        // a square with a round hole: four corners, no disc left
        assert_eq!(least(vec![square.clone(), circle([2.0, 2.0], 0.5)]), 4);
        // a ring
        assert_eq!(
            least(vec![circle([0.0, 0.0], 2.0), circle([0.0, 0.0], 1.0)]),
            0
        );
    }
}
