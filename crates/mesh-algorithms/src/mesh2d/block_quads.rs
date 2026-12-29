//! Quads only, with the inside in blocks (PL-17 to PL-21).
//!
//! The wall layers are those of the mesh of free quads ([`super::quads`]):
//! two layers at a time at twice the size, every cell split once at the
//! end. What the layers leave is divided into blocks along its centre
//! lines ([`super::blocks`]), at twice the size too.
//!
//! The blocks choose where the nodes on the tops of the layers are: a
//! block has the same number of cells on its two walls, so the number of
//! columns over a wall is not the wall's own to choose. The columns of
//! the layers are therefore set anew, one under each wall node of the
//! blocks ([`join`]): a column between two columns of the layer builder
//! has its foot on the curve of the wall and its nodes where a straight
//! line between the nodes of the two neighbours puts them, moved as a
//! whole by what the wall is bent between the two feet. The cells of a
//! valid stack stay valid under that.
//!
//! Some nodes the blocks must have: where the tops of a chain of layers
//! meet an edge without layers, where two boundaries meet, and over the
//! first and the last column of a fan. They are pinned on the boundary of
//! the inside ([`super::centreline::Axis::pinned`]).
//!
//! The split leaves quads only, whatever the blocks and the fans are made
//! of: a quad gives four, the triangle at the tip of a fan three. Every
//! cell of the result is measured.
//!
//! The blocks are tried stretch by stretch of the centre lines (PL-17,
//! PL-21). Blocks that are laid with folded cells are untangled first
//! ([`relax::untangle`]) and stay when they come out good. A stretch that
//! cannot be built, cannot be joined to the layers or leaves a cell
//! below the limit of [`quality::KEPT`] is taken out, and what the blocks
//! leave open is filled with free quads: triangles at twice the size,
//! joined in pairs and split with all other cells, so they meet the
//! blocks and the layers node to node. The report lists these places
//! with the reason, the cells and the share of the area
//! ([`Report::regions`]). Only when no block can be kept is the mesh of
//! free quads returned for the whole inside ([`Report::backup`]).

use std::collections::{HashMap, HashSet};

use super::blocks::{Grid, Kind, Layout, Left};
use super::centreline::{Axis, Marks, Options as AxisOptions};
use super::given::Given;
use super::layers::{Layered, Piece, Strip};
use super::quads::{self, Block, Blocks, Flagged, Pairing, Pattern, Region, Report};
use super::size::SizeField;
use super::{
    BoundaryEdge, CellKind, Loop, Mesh2, Options, Outline, P2, Refusal, add, cross, dist, dot,
    fill, norm, outline, patch_grid, quality, relax, scale, sub,
};
use crate::block::cross_field::Options as FieldOptions;

/// A wall node of the blocks this close to a node they must have, in
/// cells of the size there, is moved onto it.
const SNAP: f64 = 0.45;

/// What lies between a node of the loop round the inside and the next.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Segment {
    /// The tops of column `column` of strip `strip` and of the next.
    Top { strip: usize, column: usize },
    /// Boundary edge `edge` of the layers: a piece of an edge without
    /// layers.
    Open { edge: usize },
}

/// The loops round the inside as the layer builder left them.
struct Core {
    /// Per loop, per node: what follows it.
    segments: Vec<Vec<Segment>>,
    /// Per loop, per node: a sharp corner, and a node the blocks must
    /// have though it is none.
    marks: Marks,
    /// The strip and the column a node is the top of.
    top_of: HashMap<usize, (usize, usize)>,
}

/// A wall that turns by more than this at a point has a corner there
/// (20°, the corner angle of the centre lines).
const CORNER: f64 = 0.349_065_850_398_865_9;

/// Whether the loop turns by more than the corner angle where its edge
/// `edge` starts.
fn turns_at(l: &Loop, edge: usize) -> bool {
    let n = l.edges.len();
    let t_in = l.edges[(edge + n - 1) % n].curve.tangent(1.0);
    let t_out = l.edges[edge].curve.tangent(0.0);
    cross(t_in, t_out).atan2(dot(t_in, t_out)).abs() > CORNER
}

/// Whether two columns of a strip, one after the other, are of one fan.
fn fan(strip: &Strip, a: usize, b: usize) -> bool {
    strip.columns[a][0] == strip.columns[b][0]
}

fn core(layered: &Layered, loops: &[Loop]) -> Result<Core, Refusal> {
    let mut top_of = HashMap::new();
    for (s, strip) in layered.strips.iter().enumerate() {
        for (j, column) in strip.columns.iter().enumerate() {
            if let Some(&top) = column.last() {
                top_of.insert(top, (s, j));
            }
        }
    }
    let edge_of: HashMap<(usize, usize), usize> = layered
        .boundary
        .iter()
        .enumerate()
        .map(|(i, e)| ((e.nodes[0], e.nodes[1]), i))
        .collect();
    let mut segments = Vec::with_capacity(layered.core.len());
    for ring in &layered.core {
        let n = ring.len();
        let mut of_ring = Vec::with_capacity(n);
        for i in 0..n {
            let (a, b) = (ring[i], ring[(i + 1) % n]);
            let top = match (top_of.get(&a), top_of.get(&b)) {
                (Some(&(s, j)), Some(&(t, k))) if s == t => {
                    let columns = layered.strips[s].columns.len();
                    let follows =
                        k == j + 1 || (layered.strips[s].closed && k == 0 && j + 1 == columns);
                    follows.then_some(Segment::Top {
                        strip: s,
                        column: j,
                    })
                }
                _ => None,
            };
            let segment = match (top, edge_of.get(&(a, b))) {
                (Some(top), _) => top,
                (None, Some(&edge)) => Segment::Open { edge },
                (None, None) => {
                    return Err(Refusal::new(
                        "the wall layers end with their side open to the inside; the blocks cannot be joined to such a side yet",
                        Some(layered.nodes[a]),
                    ));
                }
            };
            of_ring.push(segment);
        }
        segments.push(of_ring);
    }
    // The loop round the inside is made of straight pieces from top to
    // top, also over a curved wall: its turns say nothing. A corner is
    // where the wall has one, at every top of a fan (each of its pieces
    // is one cell), and where a chain of layers ends.
    let mut marks = Marks::default();
    for of_ring in &segments {
        let n = of_ring.len();
        let mut sharp = Vec::with_capacity(n);
        let mut pinned = Vec::with_capacity(n);
        for i in 0..n {
            let (corner, pin) = match (of_ring[(i + n - 1) % n], of_ring[i]) {
                (
                    Segment::Top {
                        strip: s,
                        column: a,
                    },
                    Segment::Top {
                        strip: t,
                        column: b,
                    },
                ) if s == t => {
                    let strip = &layered.strips[s];
                    let next = (b + 1) % strip.columns.len();
                    let foot = strip.feet[b];
                    let corner = fan(strip, a, b)
                        || fan(strip, b, next)
                        || (foot.t == 0.0 && turns_at(&loops[strip.loop_index], foot.edge));
                    (corner, strip.feet[a].boundary != foot.boundary)
                }
                (Segment::Open { edge: e }, Segment::Open { edge: f }) => {
                    let (p, q) = (layered.pieces[e], layered.pieces[f]);
                    let joint = p.loop_index != q.loop_index || p.edge != q.edge;
                    (
                        joint && turns_at(&loops[q.loop_index], q.edge),
                        joint && layered.boundary[e].boundary != layered.boundary[f].boundary,
                    )
                }
                _ => (true, false),
            };
            sharp.push(corner);
            pinned.push(pin && !corner);
        }
        marks.sharp.push(sharp);
        marks.pinned.push(pinned);
    }
    Ok(Core {
        segments,
        marks,
        top_of,
    })
}

/// Where a wall node of the blocks lies on the loops round the inside.
#[derive(Clone, Copy, Debug)]
struct Place {
    ring: usize,
    /// The node of the loop before it, or the node it lies on.
    at: usize,
    /// How far it is on the way to the next node: 0 on the node, below 1.
    share: f64,
}

/// A column of the joined layers.
struct Column {
    nodes: Vec<usize>,
    edge: usize,
    t: f64,
    boundary: usize,
    /// The wall nodes of the blocks between its top and the top of the
    /// next column, when the two are neighbours in a fan.
    extra: Vec<usize>,
    /// The wall node it stands under.
    wall: usize,
}

/// The mesh at twice the size: the layers with their columns under the
/// wall nodes of the blocks, and the blocks.
struct Joined {
    mesh: Mesh2,
    /// By node: the growth of the stack of a layer node above its wall.
    growth: Vec<f64>,
    /// By boundary edge: where it lies on its curve.
    pieces: Vec<Piece>,
    /// The stretch of the blocks each cell belongs to, none for a cell of
    /// the layers.
    stretch: Vec<Option<usize>>,
    /// For every cell of the layers: the wall nodes its two columns stand
    /// under.
    under: Vec<[usize; 2]>,
    /// The node of the mesh for every node of the grid of the blocks.
    of_grid: Vec<usize>,
    /// The first cell of the blocks: they follow the layers in the order
    /// of the grid.
    blocks_from: usize,
}

/// Why the layers and the blocks cannot be joined, and the wall nodes of
/// the blocks where: the stretches that have them are the ones to take
/// out. Without a node the blocks are not to blame.
struct Failure {
    why: Refusal,
    nodes: Vec<usize>,
    /// The stretch of a cell of the blocks that is to blame itself.
    stretch: Option<usize>,
}

impl Failure {
    fn at(message: &str, at: Option<P2>, nodes: &[usize]) -> Self {
        Self {
            why: Refusal::new(message, at),
            nodes: nodes.to_vec(),
            stretch: None,
        }
    }
}

/// The parameter where the piece of wall between two columns ends on the
/// edge of the first.
fn end_of(from: (usize, f64), to: (usize, f64)) -> f64 {
    if to.0 == from.0 && to.1 > from.1 {
        to.1
    } else {
        1.0
    }
}

/// Where the wall edge from one foot to another lies: on one curve, or,
/// across the joints of curves of one boundary, the parameter of its
/// middle (twice, on the curve the middle is on).
fn piece_between(
    l: &Loop,
    loop_index: usize,
    boundary: usize,
    from: (usize, f64),
    to: (usize, f64),
) -> Result<Piece, Refusal> {
    let n = l.edges.len();
    let mut spans: Vec<(usize, f64, f64)> = Vec::new();
    let (mut e, mut t) = from;
    loop {
        if e == to.0 && to.1 > t {
            spans.push((e, t, to.1));
            break;
        }
        if t < 1.0 {
            spans.push((e, t, 1.0));
        }
        e = (e + 1) % n;
        t = 0.0;
        if e == to.0 && to.1 == 0.0 {
            break;
        }
        if spans.len() > n + 1 {
            return Err(Refusal::new(
                "the feet of two columns of the wall layers are not in order",
                Some(l.edges[from.0].curve.point(from.1)),
            ));
        }
    }
    if spans.iter().any(|s| l.edges[s.0].boundary != boundary) {
        return Err(Refusal::new(
            "the blocks have no node where two boundaries meet",
            Some(l.edges[from.0].curve.point(from.1)),
        ));
    }
    match spans.as_slice() {
        [] => Err(Refusal::new(
            "two columns of the wall layers stand on one point of the wall",
            Some(l.edges[from.0].curve.point(from.1)),
        )),
        [(edge, t0, t1)] => Ok(Piece {
            loop_index,
            edge: *edge,
            t: [*t0, *t1],
        }),
        _ => {
            let length = |s: &(usize, f64, f64)| l.edges[s.0].curve.length() * (s.2 - s.1);
            let mut left = 0.5 * spans.iter().map(length).sum::<f64>();
            let mut middle = (spans[0].0, spans[0].1);
            for s in &spans {
                let here = length(s);
                if left <= here && here > 0.0 {
                    middle = (s.0, s.1 + (s.2 - s.1) * left / here);
                    break;
                }
                left -= here;
                middle = (s.0, s.2);
            }
            Ok(Piece {
                loop_index,
                edge: middle.0,
                t: [middle.1, middle.1],
            })
        }
    }
}

/// Join the layers and the blocks of the inside, node to node.
///
/// `grid` is on the loops `layered.core`; `size` is the size the blocks
/// were made with. The blocks need not cover the inside: where no block
/// lies on a piece of a loop, the nodes of the loop stay as the layer
/// builder set them, each with its column.
fn join(
    layered: &Layered,
    core: &Core,
    loops: &[Loop],
    grid: &Grid,
    size: &dyn Fn(P2) -> f64,
) -> Result<Joined, Failure> {
    let rings: Vec<Vec<P2>> = layered
        .core
        .iter()
        .map(|ring| ring.iter().map(|&v| layered.nodes[v]).collect())
        .collect();
    // how far along its loop each node of the core is
    let along: Vec<Vec<f64>> = rings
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
    let scale_of = rings
        .iter()
        .flatten()
        .fold(0.0f64, |m, p| m.max(p[0].abs()).max(p[1].abs()))
        .max(1e-300);

    // every wall node of the blocks on its segment
    let mut places: Vec<Place> = Vec::with_capacity(grid.free_from);
    for (w, &p) in grid.nodes[..grid.free_from].iter().enumerate() {
        let mut best: Option<(f64, Place)> = None;
        'rings: for (r, ring) in rings.iter().enumerate() {
            let n = ring.len();
            for i in 0..n {
                let (a, b) = (ring[i], ring[(i + 1) % n]);
                let ab = sub(b, a);
                let l2 = dot(ab, ab);
                let share = if l2 > 0.0 {
                    (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let d = dist(p, add(a, scale(ab, share)));
                if best.is_none_or(|(least, _)| d < least) {
                    best = Some((
                        d,
                        Place {
                            ring: r,
                            at: i,
                            share,
                        },
                    ));
                    if d <= 1e-13 * scale_of {
                        break 'rings;
                    }
                }
            }
        }
        let Some((d, mut place)) = best else {
            return Err(Failure::at("the inside has no boundary", Some(p), &[]));
        };
        if d > 1e-7 * scale_of {
            return Err(Failure::at(
                "a wall node of the blocks is not on the boundary of the inside",
                Some(p),
                &[w],
            ));
        }
        let n = rings[place.ring].len();
        let length = along[place.ring][place.at + 1] - along[place.ring][place.at];
        if place.share * length <= 1e-9 * scale_of {
            place.share = 0.0;
        } else if (1.0 - place.share) * length <= 1e-9 * scale_of {
            place.at = (place.at + 1) % n;
            place.share = 0.0;
        }
        places.push(place);
    }
    let position = |place: &Place| {
        let a = &along[place.ring];
        a[place.at] + place.share * (a[place.at + 1] - a[place.at])
    };

    // The pieces of the loops that a block lies on: from one wall node of
    // a block to the next. The nodes of a loop within such a piece give
    // way to the nodes of the blocks; all others stay.
    let mut sides: HashMap<(usize, usize), usize> = HashMap::new();
    for cell in &grid.cells {
        for k in 0..4 {
            sides.insert((cell[k], cell[(k + 1) % 4]), 0);
        }
    }
    // per loop and node: the two wall nodes of the piece it lies within
    let mut within: Vec<Vec<Option<[usize; 2]>>> =
        rings.iter().map(|ring| vec![None; ring.len()]).collect();
    for cell in &grid.cells {
        for k in 0..4 {
            let (a, b) = (cell[k], cell[(k + 1) % 4]);
            if a >= grid.free_from || b >= grid.free_from || sides.contains_key(&(b, a)) {
                continue;
            }
            let (from, to) = (places[a], places[b]);
            let r = from.ring;
            let n = rings[r].len();
            let total = along[r][n];
            let ahead = (position(&to) - position(&from)).rem_euclid(total);
            if to.ring != r || ahead > 0.5 * total {
                return Err(Failure::at(
                    "a side of a block does not follow the boundary of the inside",
                    Some(grid.nodes[a]),
                    &[a, b],
                ));
            }
            // the nodes after `from` and before `to`
            let end = if to.share > 0.0 {
                (to.at + 1) % n
            } else {
                to.at
            };
            let mut i = (from.at + 1) % n;
            let mut steps = 0;
            while i != end && steps < n {
                within[r][i] = Some([a, b]);
                i = (i + 1) % n;
                steps += 1;
            }
        }
    }

    // the nodes the blocks must have where they lie on the loop: one
    // there, or one close by that is moved there
    for r in 0..rings.len() {
        let total = along[r][rings[r].len()];
        for i in 0..rings[r].len() {
            if !(core.marks.sharp[r][i] || core.marks.pinned[r][i]) {
                continue;
            }
            let Some(piece) = within[r][i] else {
                continue;
            };
            let here = along[r][i];
            let mut nearest: Option<(f64, usize)> = None;
            for (w, place) in places.iter().enumerate() {
                if place.ring != r {
                    continue;
                }
                let d = (position(place) - here).abs();
                let d = d.min(total - d);
                if nearest.is_none_or(|(least, _)| d < least) {
                    nearest = Some((d, w));
                }
            }
            match nearest {
                Some((d, w)) if d <= SNAP * size(rings[r][i]) => {
                    places[w] = Place {
                        ring: r,
                        at: i,
                        share: 0.0,
                    };
                    within[r][i] = None;
                }
                _ => {
                    return Err(Failure::at(
                        "the blocks have no node where the wall layers need one",
                        Some(rings[r][i]),
                        &piece,
                    ));
                }
            }
        }
    }

    // Every other node of a loop that no block lies over stays: the wall
    // node of a block close by is moved onto it, or it is a wall node of
    // its own (numbered after those of the blocks).
    for r in 0..rings.len() {
        let n = rings[r].len();
        let total = along[r][n];
        let mut taken = vec![false; n];
        for place in places.iter().filter(|p| p.ring == r && p.share == 0.0) {
            taken[place.at] = true;
        }
        // the wall nodes of the blocks on this loop, in its order
        let mut on_ring: Vec<usize> = (0..grid.free_from)
            .filter(|&w| places[w].ring == r)
            .collect();
        on_ring.sort_by(|&a, &b| position(&places[a]).total_cmp(&position(&places[b])));
        for i in 0..n {
            if within[r][i].is_some() || taken[i] {
                continue;
            }
            let here = along[r][i];
            let after = on_ring.partition_point(|&w| position(&places[w]) < here);
            let mut nearest: Option<(f64, usize)> = None;
            if !on_ring.is_empty() {
                for k in [after + on_ring.len() - 1, after] {
                    let w = on_ring[k % on_ring.len()];
                    if places[w].share == 0.0 {
                        // on a node of the loop already
                        continue;
                    }
                    let d = (position(&places[w]) - here).abs();
                    let d = d.min(total - d);
                    if nearest.is_none_or(|(least, _)| d < least) {
                        nearest = Some((d, w));
                    }
                }
            }
            let stays = Place {
                ring: r,
                at: i,
                share: 0.0,
            };
            match nearest {
                Some((d, w)) if d <= SNAP * size(rings[r][i]) => places[w] = stays,
                _ => places.push(stays),
            }
            taken[i] = true;
        }
    }

    // the wall nodes of each loop in its order
    let mut order: Vec<Vec<usize>> = vec![Vec::new(); rings.len()];
    for (w, place) in places.iter().enumerate() {
        order[place.ring].push(w);
    }
    for of_ring in &mut order {
        of_ring.sort_by(|&a, &b| {
            (places[a].at, places[a].share)
                .partial_cmp(&(places[b].at, places[b].share))
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        for pair in of_ring.windows(2) {
            let (a, b) = (places[pair[0]], places[pair[1]]);
            if a.at == b.at && a.share == b.share {
                return Err(Failure::at(
                    "two wall nodes of the blocks lie on one point",
                    Some(rings[a.ring][a.at]),
                    pair,
                ));
            }
        }
    }

    let mut nodes: Vec<P2> = Vec::new();
    let mut growth: Vec<f64> = Vec::new();
    let mut cells: Vec<Vec<usize>> = Vec::new();
    let mut under: Vec<[usize; 2]> = Vec::new();
    // the cells of a fan with nodes of the blocks on their tops
    let mut caps: Vec<Vec<usize>> = Vec::new();
    let mut under_caps: Vec<[usize; 2]> = Vec::new();
    let mut boundary: Vec<BoundaryEdge> = Vec::new();
    let mut pieces: Vec<Piece> = Vec::new();
    // the new number of each wall node
    let mut number: Vec<Option<usize>> = vec![None; places.len()];
    // the new number of a node of the layer builder that is kept
    let mut kept: HashMap<usize, usize> = HashMap::new();
    let edge_of: HashMap<(usize, usize), usize> = layered
        .boundary
        .iter()
        .enumerate()
        .map(|(i, e)| ((e.nodes[0], e.nodes[1]), i))
        .collect();

    // the columns of every strip, one under each wall node on its tops
    let mut on_strip: Vec<Vec<(usize, f64, usize)>> = vec![Vec::new(); layered.strips.len()];
    for of_ring in &order {
        for &w in of_ring {
            let place = places[w];
            if place.share == 0.0 {
                if let Some(&(s, j)) = core.top_of.get(&layered.core[place.ring][place.at]) {
                    on_strip[s].push((j, 0.0, w));
                }
            } else if let Segment::Top { strip, column } = core.segments[place.ring][place.at] {
                on_strip[strip].push((column, place.share, w));
            }
        }
    }
    for (s, strip) in layered.strips.iter().enumerate() {
        let wanted = &mut on_strip[s];
        wanted.sort_by(|a, b| {
            (a.0, a.1)
                .partial_cmp(&(b.0, b.1))
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let n = strip.columns.len();
        let l = &loops[strip.loop_index];
        let all: Vec<usize> = wanted.iter().map(|x| x.2).collect();
        let refuse = |at: usize| {
            Err(Failure::at(
                "the blocks have too few nodes on the top of a wall's layers",
                strip
                    .columns
                    .get(at)
                    .and_then(|c| c.last())
                    .map(|&v| layered.nodes[v]),
                &all,
            ))
        };
        if n < 2 || wanted.len() < if strip.closed { 3 } else { 2 } {
            return refuse(0);
        }
        if !strip.closed {
            let (first, last) = (wanted[0], wanted[wanted.len() - 1]);
            if (first.0, first.1) != (0, 0.0) {
                return refuse(0);
            }
            if (last.0, last.1) != (n - 1, 0.0) {
                return refuse(n - 1);
            }
        }
        let mut columns: Vec<Column> = Vec::with_capacity(wanted.len());
        for &(j, u, w) in wanted.iter() {
            let next = (j + 1) % n;
            let (from, to) = (&strip.columns[j], &strip.columns[next]);
            let count = from.len() - 1;
            let foot = strip.feet[j];
            // A piece of a fan is one cell at the tip, as wide as the
            // fan was divided: a column of its own under a node of the
            // blocks on its top would halve the angle of that cell. The
            // node stays on the top, and the cell below it gets one
            // corner more.
            if u > 0.0
                && from[0] == to[0]
                && let Some(before) = columns.last_mut()
            {
                let (a, b) = (layered.nodes[from[count]], layered.nodes[to[count]]);
                let id = nodes.len();
                nodes.push(add(a, scale(sub(b, a), u)));
                growth.push(0.0);
                number[w] = Some(id);
                before.extra.push(id);
                continue;
            }
            let mut column = Vec::with_capacity(count + 1);
            // The foot of a column between two built ones lies on the
            // wall itself, not on the chord between their feet.
            let (t, base);
            if u == 0.0 || from[0] == to[0] {
                // a built column, or one inside a fan: the same foot
                t = foot.t;
                base = layered.nodes[from[0]];
            } else {
                let other = strip.feet[next];
                t = foot.t + u * (end_of((foot.edge, foot.t), (other.edge, other.t)) - foot.t);
                base = l.edges[foot.edge].curve.point(t);
            }
            let (base_a, base_b) = (layered.nodes[from[0]], layered.nodes[to[0]]);
            for k in 0..=count {
                let old = (u == 0.0 || (k == 0 && from[0] == to[0])).then_some(from[k]);
                if let Some(id) = old.and_then(|v| kept.get(&v)) {
                    column.push(*id);
                    continue;
                }
                let (a, b) = (layered.nodes[from[k]], layered.nodes[to[k]]);
                let (ga, gb) = (layered.growth[from[k]], layered.growth[to[k]]);
                let (p, g) = match old {
                    Some(_) => (a, ga),
                    None => {
                        // Each node stands as far from its foot as the
                        // nodes of the two built columns stand from
                        // theirs, in the direction between the two: on a
                        // curved wall a node on the chord between its
                        // neighbours would stand lower than its layer.
                        let (da, db) = (sub(a, base_a), sub(b, base_b));
                        let between = add(da, scale(sub(db, da), u));
                        let far = norm(da) + u * (norm(db) - norm(da));
                        let length = norm(between);
                        let offset = if length > 1e-9 * far {
                            scale(between, far / length)
                        } else {
                            between
                        };
                        (add(base, offset), ga + u * (gb - ga))
                    }
                };
                let id = nodes.len();
                nodes.push(p);
                growth.push(if k == 0 { 0.0 } else { g });
                if let Some(v) = old {
                    kept.insert(v, id);
                }
                column.push(id);
            }
            number[w] = column.last().copied();
            columns.push(Column {
                nodes: column,
                edge: foot.edge,
                t,
                boundary: foot.boundary,
                extra: Vec::new(),
                wall: w,
            });
        }
        let pairs = if strip.closed {
            columns.len()
        } else {
            columns.len() - 1
        };
        for c in 0..pairs {
            let (this, next) = (&columns[c], &columns[(c + 1) % columns.len()]);
            let both = [this.wall, next.wall];
            let shared = this.nodes[0] == next.nodes[0];
            let top = this.nodes.len() - 2;
            for k in 0..=top {
                if k == top && !this.extra.is_empty() {
                    // The top cell with one or two nodes more on its top:
                    // a triangle beside each node and a quad for the
                    // rest, so that no cell has a straight corner. The
                    // split makes quads of them.
                    let (a, b) = (this.nodes[k], next.nodes[k]);
                    let (c, d) = (next.nodes[k + 1], this.nodes[k + 1]);
                    match (this.extra.as_slice(), shared && k == 0) {
                        ([m], false) => {
                            caps.push(vec![a, *m, d]);
                            caps.push(vec![a, b, c, *m]);
                        }
                        ([m, n], false) => {
                            caps.push(vec![a, *m, d]);
                            caps.push(vec![a, b, *n, *m]);
                            caps.push(vec![b, c, *n]);
                        }
                        _ => {
                            return Err(Failure::at(
                                "the blocks put more nodes on a piece of a fan than its cells can take",
                                Some(nodes[d]),
                                &both,
                            ));
                        }
                    }
                    under_caps.resize(caps.len(), both);
                } else if shared && k == 0 {
                    cells.push(vec![this.nodes[0], next.nodes[1], this.nodes[1]]);
                    under.push(both);
                } else {
                    cells.push(vec![
                        this.nodes[k],
                        next.nodes[k],
                        next.nodes[k + 1],
                        this.nodes[k + 1],
                    ]);
                    under.push(both);
                }
            }
            if !shared {
                boundary.push(BoundaryEdge {
                    nodes: [this.nodes[0], next.nodes[0]],
                    boundary: this.boundary,
                });
                pieces.push(
                    piece_between(
                        l,
                        strip.loop_index,
                        this.boundary,
                        (this.edge, this.t),
                        (next.edge, next.t),
                    )
                    .map_err(|why| Failure {
                        why,
                        nodes: both.to_vec(),
                        stretch: None,
                    })?,
                );
            }
        }
        // the columns that run along an edge without layers are on it
        for (j, foot) in strip.feet.iter().enumerate() {
            if !foot.along {
                continue;
            }
            let column = &strip.columns[j];
            for pair in column.windows(2) {
                let found = [(pair[0], pair[1]), (pair[1], pair[0])]
                    .into_iter()
                    .find_map(|key| edge_of.get(&key).map(|&i| (key, i)));
                let (Some(((a, _), i)), Some(&na), Some(&nb)) =
                    (found, kept.get(&pair[0]), kept.get(&pair[1]))
                else {
                    return refuse(j);
                };
                let (from, to) = if a == pair[0] { (na, nb) } else { (nb, na) };
                boundary.push(BoundaryEdge {
                    nodes: [from, to],
                    boundary: layered.boundary[i].boundary,
                });
                pieces.push(layered.pieces[i]);
            }
        }
    }

    let layer_cells = cells.len();
    cells.append(&mut caps);
    under.append(&mut under_caps);

    // the edges without layers, from one wall node to the next
    for (r, of_ring) in order.iter().enumerate() {
        let n = rings[r].len();
        let segments = &core.segments[r];
        let mut node_of = |w: usize, p: P2, nodes: &mut Vec<P2>, growth: &mut Vec<f64>| -> usize {
            *number[w].get_or_insert_with(|| {
                nodes.push(p);
                growth.push(0.0);
                nodes.len() - 1
            })
        };
        for (k, &w) in of_ring.iter().enumerate() {
            let v = of_ring[(k + 1) % of_ring.len()];
            let (from, to) = (places[w], places[v]);
            let Segment::Open { edge: first } = segments[from.at] else {
                continue;
            };
            // the last segment of the way
            let last = if to.share > 0.0 {
                to.at
            } else {
                (to.at + n - 1) % n
            };
            let piece = layered.pieces[first];
            let mut i = from.at;
            loop {
                let same = match segments[i] {
                    Segment::Open { edge } => {
                        let p = layered.pieces[edge];
                        p.loop_index == piece.loop_index && p.edge == piece.edge
                    }
                    Segment::Top { .. } => false,
                };
                if !same {
                    return Err(Failure::at(
                        "the blocks have no node at an end of an edge without layers",
                        Some(rings[r][i]),
                        &[w, v],
                    ));
                }
                if i == last {
                    break;
                }
                i = (i + 1) % n;
            }
            let Segment::Open { edge: end } = segments[last] else {
                continue;
            };
            let end = layered.pieces[end];
            let t0 = piece.t[0] + from.share * (piece.t[1] - piece.t[0]);
            let t1 = if to.share > 0.0 {
                end.t[0] + to.share * (end.t[1] - end.t[0])
            } else {
                end.t[1]
            };
            let curve = &loops[piece.loop_index].edges[piece.edge].curve;
            let point = |place: Place, t: f64| {
                if place.share == 0.0 {
                    rings[r][place.at]
                } else {
                    curve.point(t)
                }
            };
            let a = node_of(w, point(from, t0), &mut nodes, &mut growth);
            let b = node_of(v, point(to, t1), &mut nodes, &mut growth);
            boundary.push(BoundaryEdge {
                nodes: [a, b],
                boundary: layered.boundary[first].boundary,
            });
            pieces.push(Piece {
                loop_index: piece.loop_index,
                edge: piece.edge,
                t: [t0, t1],
            });
        }
    }

    // the blocks
    let free_from = nodes.len();
    let mut stretch: Vec<Option<usize>> = vec![None; cells.len()];
    let mut kinds = vec![CellKind::Layer; cells.len()];
    for kind in &mut kinds[layer_cells..] {
        *kind = CellKind::Fill;
    }
    let mut new_of = Vec::with_capacity(grid.nodes.len());
    for (w, id) in number[..grid.free_from].iter().enumerate() {
        match id {
            Some(id) => new_of.push(*id),
            None => {
                return Err(Failure::at(
                    "a wall node of the blocks has no place on the wall layers",
                    Some(grid.nodes[w]),
                    &[w],
                ));
            }
        }
    }
    for &p in &grid.nodes[grid.free_from..] {
        new_of.push(nodes.len());
        nodes.push(p);
        growth.push(0.0);
    }
    let blocks_from = cells.len();
    for (cell, &of) in grid.cells.iter().zip(&grid.stretch) {
        cells.push(cell.iter().map(|&v| new_of[v]).collect());
        kinds.push(CellKind::Fill);
        stretch.push(Some(of));
    }
    let mesh = Mesh2 {
        nodes,
        cells,
        kinds,
        boundary,
        free_from,
        squeezed: layered.squeezed.clone(),
        corners: layered.corners.clone(),
    };
    // nothing folded before the split
    for (ci, cell) in mesh.cells.iter().enumerate() {
        let points: Vec<P2> = cell.iter().map(|&v| mesh.nodes[v]).collect();
        if quality::scaled_jacobian(&points) <= 0.0 {
            let mut failure = Failure::at(
                "a cell is folded where the wall layers and the blocks are joined",
                Some(quality::centroid(&points).1),
                under.get(ci).map_or(&[], |both| both.as_slice()),
            );
            failure.stretch = stretch[ci];
            return Err(failure);
        }
    }
    Ok(Joined {
        mesh,
        growth,
        pieces,
        stretch,
        under,
        of_grid: new_of,
        blocks_from,
    })
}

/// The region the blocks of the inside are laid in: what the wall layers
/// leave, at twice the size.
#[derive(Clone, Debug, Default)]
pub struct Inside {
    /// Its loops, the region on the left of each: the outline
    /// counter-clockwise, bodies clockwise.
    pub loops: Vec<Vec<P2>>,
    /// Per loop and point: a sharp corner.
    pub sharp: Vec<Vec<bool>>,
    /// Per loop and point: no corner, but a point the wall layers need a
    /// node of the blocks at (the ends of the top of a fan, the end of a
    /// chain of layers).
    pub pinned: Vec<Vec<bool>>,
}

/// The region [`mesh`] lays its blocks in, with its corners: what a
/// layout of another kind has to fill to be measured against them.
pub fn inside(outline: &Outline, options: &Options) -> Result<Inside, Refusal> {
    inside_with_size(outline, options).map(|(inside, _)| inside)
}

/// The region [`mesh`] lays its blocks in ([`inside`]) and the size of a
/// cell at every place of it, at twice the size asked: the cells the
/// blocks are laid with.
pub fn inside_with_size(
    outline: &Outline,
    options: &Options,
) -> Result<(Inside, SizeField), Refusal> {
    let prepared = outline::prepare(outline)?;
    let (coarse, firsts, _) = quads::twice(options);
    let (layered, size) = super::rings(&prepared, &coarse, &firsts, 2.0, quads::FAN)?;
    let core = core(&layered, &prepared.loops)?;
    let loops = layered
        .core
        .iter()
        .map(|ring| ring.iter().map(|&v| layered.nodes[v]).collect())
        .collect();
    Ok((
        Inside {
            loops,
            sharp: core.marks.sharp,
            pinned: core.marks.pinned,
        },
        size,
    ))
}

/// The blocks of the inside at twice the size, as [`mesh`] lays them,
/// and their grid or why there is none.
pub fn layout(
    outline: &Outline,
    options: &Options,
) -> Result<(Layout, Result<Grid, Refusal>), Refusal> {
    let prepared = outline::prepare(outline)?;
    let (coarse, firsts, _) = quads::twice(options);
    let (layered, inside) = super::rings(&prepared, &coarse, &firsts, 2.0, quads::FAN)?;
    let core = core(&layered, &prepared.loops)?;
    let size = |p: P2| inside.at(p);
    let layout = laid(&layered, &core, &size)?;
    let grid = layout.grid(&size);
    Ok((layout, grid))
}

fn laid(layered: &Layered, core: &Core, size: &dyn Fn(P2) -> f64) -> Result<Layout, Refusal> {
    let loops: Vec<Vec<P2>> = layered
        .core
        .iter()
        .map(|ring| ring.iter().map(|&v| layered.nodes[v]).collect())
        .collect();
    let axis = Axis::of_marked(&loops, &core.marks, size, &AxisOptions::default())?;
    Ok(Layout::of(axis, size))
}

/// The lines the blocks of the inside are laid along (PL-19).
#[derive(Clone, Copy, Debug)]
enum Lines<'a> {
    /// The centre lines of the inside ([`super::blocks`]).
    Centre,
    /// The lines of its cross field, joined into patches
    /// ([`super::patch_grid`]).
    Field,
    /// Blocks that were given ([`super::given`]).
    Given(&'a Given),
}

/// The wall points the cross field of the inside is laid with: the
/// number its layouts are measured at (research/mesher-2d.md).
pub const FIELD_WALL_POINTS: usize = 400;

/// The blocks a mesh is made of.
enum Source {
    CentreLines(Box<Layout>),
    /// The patches of the cross field, each a stretch of its own: a
    /// point in the middle of each.
    Patches(Vec<P2>),
    /// Given blocks, each a stretch of its own: a point in the middle of
    /// each, and how its cells run.
    Given(Vec<P2>, Vec<Pattern>),
}

impl Source {
    fn stretches(&self) -> usize {
        match self {
            Self::CentreLines(layout) => layout.stretches.len(),
            Self::Patches(middles) | Self::Given(middles, _) => middles.len(),
        }
    }
}

/// What the wall layers leave, with the points that need a node.
fn region(layered: &Layered, core: &Core) -> Inside {
    Inside {
        loops: layered
            .core
            .iter()
            .map(|ring| ring.iter().map(|&v| layered.nodes[v]).collect())
            .collect(),
        sharp: core.marks.sharp.clone(),
        pinned: core.marks.pinned.clone(),
    }
}

/// The patches of the cross field of the inside with their cells, the
/// wall nodes on the loops as the wall layers left them.
fn patches(
    layered: &Layered,
    core: &Core,
    size: &dyn Fn(P2) -> f64,
) -> Result<(Source, Grid), Refusal> {
    let region = region(layered, core);
    let o = FieldOptions {
        wall_points: FIELD_WALL_POINTS,
        ..FieldOptions::default()
    };
    let field = super::field::of(&region, &o).map_err(|why| Refusal::new(why, None))?;
    let laid = patch_grid::lay_on(
        &field,
        &patch_grid::Walls::of(&region),
        size,
        &patch_grid::Options::default(),
    )
    .map_err(|why| Refusal::new(why, None))?;
    let middles = middles(&laid.grid, laid.patches.patches.len());
    Ok((Source::Patches(middles), laid.grid))
}

/// The middle of the cells of each of the `count` stretches of a grid.
fn middles(grid: &Grid, count: usize) -> Vec<P2> {
    let mut middles = vec![([0.0, 0.0], 0usize); count];
    for (cell, &of) in grid.cells.iter().zip(&grid.stretch) {
        for &v in cell {
            middles[of] = (add(middles[of].0, grid.nodes[v]), middles[of].1 + 1);
        }
    }
    middles
        .into_iter()
        .map(|(sum, n)| scale(sum, 1.0 / n.max(1) as f64))
        .collect()
}

/// What is done with blocks that are laid with folded cells (measured
/// against each other in research/mesher-2d.md, ALG-16).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Folded {
    /// The blocks are untangled first ([`relax::untangle`]). A stretch
    /// that stays folded is taken out and gets free quads, and so does a
    /// stretch that was laid folded and has a cell below
    /// [`quality::GOOD`] in the finished mesh: blocks that do not fit
    /// their place stay only when they come out good.
    #[default]
    UntangleToGood,
    /// As [`Folded::UntangleToGood`], but an untangled stretch stays like
    /// any other, with its cells above [`quality::KEPT`].
    Untangle,
    /// No untangling: the stretches with a folded cell are taken out and
    /// get free quads.
    FreeQuads,
}

/// Descent steps of the untangling at most.
const UNTANGLE: usize = 2000;

/// The edges round what the cells of a mesh leave open, each with the
/// opening on its left.
fn open_edges(mesh: &Mesh2) -> Vec<[usize; 2]> {
    let mut sides: HashSet<(usize, usize)> = HashSet::new();
    for cell in &mesh.cells {
        let n = cell.len();
        for k in 0..n {
            sides.insert((cell[k], cell[(k + 1) % n]));
        }
    }
    let outline: HashSet<(usize, usize)> = mesh
        .boundary
        .iter()
        .map(|e| (e.nodes[0], e.nodes[1]))
        .collect();
    let mut open = Vec::new();
    // an edge of the outline without a cell on it
    for e in &mesh.boundary {
        if !sides.contains(&(e.nodes[0], e.nodes[1])) {
            open.push(e.nodes);
        }
    }
    // a side of a cell without a cell across it
    for cell in &mesh.cells {
        let n = cell.len();
        for k in 0..n {
            let (a, b) = (cell[k], cell[(k + 1) % n]);
            if !sides.contains(&(b, a)) && !outline.contains(&(a, b)) {
                open.push([b, a]);
            }
        }
    }
    open
}

/// The triangles in groups that hang together across their sides: the
/// group of each, and the number of groups.
fn groups(triangles: &[[usize; 3]]) -> (Vec<usize>, usize) {
    let mut across: HashMap<(usize, usize), usize> = HashMap::new();
    for (t, triangle) in triangles.iter().enumerate() {
        for k in 0..3 {
            across.insert((triangle[k], triangle[(k + 1) % 3]), t);
        }
    }
    const NONE: usize = usize::MAX;
    let mut group = vec![NONE; triangles.len()];
    let mut count = 0;
    for start in 0..triangles.len() {
        if group[start] != NONE {
            continue;
        }
        group[start] = count;
        let mut stack = vec![start];
        while let Some(t) = stack.pop() {
            for k in 0..3 {
                let (a, b) = (triangles[t][k], triangles[t][(k + 1) % 3]);
                if let Some(&other) = across.get(&(b, a))
                    && group[other] == NONE
                {
                    group[other] = count;
                    stack.push(other);
                }
            }
        }
        count += 1;
    }
    (group, count)
}

/// What a cell of the finished mesh was made from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Origin {
    Layer,
    /// A cell of a fan with a node of the blocks on its top: the cell of
    /// the mesh at twice the size.
    Cap(usize),
    /// A cell of the blocks of a stretch.
    Block(usize),
    /// A free quad of a region.
    Free(usize),
}

/// The mesh of the asked size from the joined layers and blocks.
struct Finished {
    mesh: Mesh2,
    /// Its nodes at the corners that were held.
    held: Vec<usize>,
    smoothing: relax::Relaxed,
    pairs: usize,
    singles: usize,
    /// Per cell of the mesh.
    origin: Vec<Origin>,
    /// The triangles that filled what the blocks left open, at twice the
    /// size, each with its region.
    filled: Vec<([P2; 3], usize)>,
    regions: usize,
    /// Of every cell at twice the size before the free quads: the first
    /// of the cells it was split into (four for a quad, each with a corner
    /// of the cell as its first node, in the order of the corners).
    first: Vec<usize>,
    /// The node of the mesh for every node at twice the size.
    of_coarse: Vec<usize>,
    /// The node of the mesh on the middle of an edge at twice the size.
    middle: HashMap<(usize, usize), usize>,
}

/// Fill what the cells of a mesh leave open with triangles of the sizes
/// of the edges round it (the nodes of those edges stay): the region of
/// each triangle added, and the number of regions. An opening that the
/// triangles do not close is refused: its edges cross, so the cells round
/// it are not where they belong.
fn fill_open(mesh: &mut Mesh2, coarse: &Options) -> Result<(Vec<usize>, usize), Refusal> {
    let open = open_edges(mesh);
    if open.is_empty() {
        return Ok((Vec::new(), 0));
    }
    // the triangles follow the edges they start from
    let mut order: Vec<usize> = Vec::new();
    let mut lengths: HashMap<usize, (f64, f64)> = HashMap::new();
    for &[a, b] in &open {
        let l = dist(mesh.nodes[a], mesh.nodes[b]);
        for v in [a, b] {
            let entry = lengths.entry(v).or_insert_with(|| {
                order.push(v);
                (0.0, 0.0)
            });
            entry.0 += l;
            entry.1 += 1.0;
        }
    }
    let front: Vec<(P2, f64)> = order
        .iter()
        .map(|v| (mesh.nodes[*v], lengths[v].0 / lengths[v].1))
        .collect();
    let field = SizeField::inside(&front, &coarse.size);
    let triangles = fill::triangles(&mut mesh.nodes, &open, &field, coarse)?;
    let (region_of, regions) = groups(&triangles);
    for triangle in &triangles {
        mesh.cells.push(triangle.to_vec());
        mesh.kinds.push(CellKind::Fill);
    }
    // every side has its neighbour now
    if let Some(&[a, _]) = open_edges(mesh).first() {
        return Err(Refusal::new(
            "what the blocks leave open could not be filled with free quads",
            Some(mesh.nodes[a]),
        ));
    }
    Ok((region_of, regions))
}

/// Fill what the blocks leave open with triangles, join those in pairs,
/// split every cell once and smooth.
fn finish(
    joined: &Joined,
    coarse: &Options,
    loops: &[Loop],
    held: &[usize],
) -> Result<Finished, Refusal> {
    let mut mesh = joined.mesh.clone();
    let made = mesh.cells.len();
    let (region_of, regions) = fill_open(&mut mesh, coarse)?;
    let filled: Vec<([P2; 3], usize)> = mesh.cells[made..]
        .iter()
        .zip(&region_of)
        .map(|(cell, &region)| ([0, 1, 2].map(|k| mesh.nodes[cell[k]]), region))
        .collect();
    let paired = quads::pair(&mesh, Pairing::Rows, made);
    let mut fine = quads::split(&mesh, &paired, &joined.growth, &joined.pieces, loops);
    // every cell: a quad gave four, a triangle three, in the order of the
    // cells at twice the size
    let mut origin = Vec::with_capacity(fine.cells.len());
    let mut first = Vec::with_capacity(made);
    let mut of_coarse = vec![usize::MAX; mesh.nodes.len()];
    let mut middle = HashMap::new();
    for (cell, &source) in paired.cells.iter().zip(&paired.source) {
        // the cell split at corner k: that corner, the middle of the side
        // to the next corner, the centre, the middle of the side before
        let at = origin.len();
        if source < made {
            first.push(at);
        }
        let n = cell.len();
        for k in 0..n {
            of_coarse[cell[k]] = fine.cells[at + k][0];
            middle.insert(
                quads::key(cell[k], cell[(k + 1) % n]),
                fine.cells[at + k][1],
            );
        }
        let of = if source >= made {
            Origin::Free(region_of[source - made])
        } else if let Some(stretch) = joined.stretch[source] {
            Origin::Block(stretch)
        } else if mesh.kinds[source] == CellKind::Layer {
            Origin::Layer
        } else {
            Origin::Cap(source)
        };
        for _ in 0..cell.len() {
            origin.push(of);
        }
    }
    let held: Vec<usize> = held.iter().map(|&v| of_coarse[joined.of_grid[v]]).collect();
    let smoothing = relax::relax_around(
        &mut fine.nodes,
        &fine.cells,
        fine.free_from,
        &held,
        quads::STEPS,
    );
    Ok(Finished {
        mesh: fine,
        held,
        smoothing,
        pairs: paired.pairs,
        singles: paired.singles,
        origin,
        filled,
        regions,
        first,
        of_coarse,
        middle,
    })
}

/// How far a point is from a triangle, 0 inside it.
fn off_triangle(p: P2, t: &[P2; 3]) -> f64 {
    let side = |a: P2, b: P2| cross(sub(b, a), sub(p, a));
    let s = [side(t[0], t[1]), side(t[1], t[2]), side(t[2], t[0])];
    if s.iter().all(|&x| x >= 0.0) || s.iter().all(|&x| x <= 0.0) {
        return 0.0;
    }
    (0..3)
        .map(|k| super::curve::segment_distance(p, t[k], t[(k + 1) % 3]))
        .fold(f64::INFINITY, f64::min)
}

/// The stretches taken out of the blocks, and why.
struct Taken {
    out: Vec<bool>,
    left: Vec<Left>,
}

impl Taken {
    fn take(&mut self, stretch: usize, why: Refusal) {
        if !std::mem::replace(&mut self.out[stretch], true) {
            self.left.push(Left {
                stretch: Some(stretch),
                why,
            });
        }
    }
}

/// The stretches with a folded cell at these places of the nodes, each
/// with the centre of its first.
fn folded_stretches(grid: &Grid, nodes: &[P2]) -> Vec<(usize, P2)> {
    let mut found: Vec<(usize, P2)> = Vec::new();
    for (cell, &of) in grid.cells.iter().zip(&grid.stretch) {
        let q = cell.map(|v| nodes[v]);
        if quality::scaled_jacobian(&q) <= 0.0 && !found.iter().any(|f| f.0 == of) {
            let centre = scale(add(add(q[0], q[1]), add(q[2], q[3])), 0.25);
            found.push((of, centre));
        }
    }
    found
}

/// The blocks of the grid as they lie in the finished mesh: their sides
/// along its edges, their cells among its cells.
fn blocks_in(grid: &Grid, source: &Source, joined: &Joined, finished: &Finished) -> Vec<Block> {
    let mesh = &finished.mesh;
    // a side at twice the size as nodes of the mesh, with the nodes on the
    // middles of its edges
    let side = |nodes: &[usize]| -> Vec<usize> {
        let mut out = Vec::with_capacity(2 * nodes.len());
        for (k, &v) in nodes.iter().enumerate() {
            let here = joined.of_grid[v];
            if k > 0
                && let Some(&m) = finished
                    .middle
                    .get(&quads::key(joined.of_grid[nodes[k - 1]], here))
            {
                out.push(m);
            }
            out.push(finished.of_coarse[here]);
        }
        out
    };
    let back = |mut nodes: Vec<usize>| {
        nodes.reverse();
        nodes
    };
    grid.blocks
        .iter()
        .map(|block| {
            let [bottom, top, left, right] = &block.sides;
            let [columns, rows] = block.counts();
            let mut sides = [side(bottom), side(right), back(side(top)), back(side(left))];
            let mut area = 0.0;
            for nodes in &sides {
                for pair in nodes.windows(2) {
                    area += cross(mesh.nodes[pair[0]], mesh.nodes[pair[1]]);
                }
            }
            if area < 0.0 {
                // the other way round, the bottom still first: bottom
                // from right to left, left, top, right from top to bottom
                let [bottom, right, top, left] = sides;
                sides = [back(bottom), back(left), back(top), back(right)];
            }
            let quads: Vec<usize> = (0..columns * rows)
                .flat_map(|cell| {
                    let first = finished.first[joined.blocks_from + block.first + cell];
                    first..first + 4
                })
                .collect();
            let least = quads
                .iter()
                .map(|&q| {
                    let points: Vec<P2> = mesh.cells[q].iter().map(|&v| mesh.nodes[v]).collect();
                    quality::scaled_jacobian(&points)
                })
                .fold(f64::INFINITY, f64::min);
            Block {
                stretch: block.stretch,
                pattern: match source {
                    Source::CentreLines(layout) => match layout.stretches[block.stretch].kind {
                        Kind::Along => Pattern::Along,
                        Kind::Across { .. } | Kind::Stem { .. } => Pattern::Across,
                    },
                    Source::Patches(_) => Pattern::Patch,
                    Source::Given(_, patterns) => patterns[block.stretch],
                },
                part: block.part,
                cells: [2 * columns, 2 * rows],
                sides,
                quads,
                least,
            }
        })
        .collect()
}

/// The mesh from blocks, or why there is none.
///
/// The blocks are tried stretch by stretch. A stretch that cannot be
/// built, cannot be joined to the wall layers or leaves a cell below the
/// limit is taken out, and what the blocks leave open is filled with free
/// quads: triangles at twice the size, joined in pairs, split with all
/// other cells. The mesh is measured again after every stretch taken out.
fn blocked(
    outline: &Outline,
    options: &Options,
    folded: Folded,
    lines: Lines<'_>,
) -> Result<(Mesh2, Report), Refusal> {
    let prepared = outline::prepare(outline)?;
    let (coarse, firsts, layers) = quads::twice(options);
    let (layered, inside) = super::rings(&prepared, &coarse, &firsts, 2.0, quads::FAN)?;
    let core = core(&layered, &prepared.loops)?;
    let size = |p: P2| inside.at(p);
    let (source, mut grid, left) = match lines {
        Lines::Centre => {
            let layout = laid(&layered, &core, &size)?;
            let (grid, left) = layout.grid_where_possible(&size);
            (Source::CentreLines(Box::new(layout)), grid, left)
        }
        Lines::Field => {
            let (source, grid) = patches(&layered, &core, &size)?;
            (source, grid, Vec::new())
        }
        Lines::Given(given) => {
            let grid = super::given::lay(given, &region(&layered, &core), &size)
                .map_err(|why| Refusal::new(why, None))?;
            let patterns = given.blocks.iter().map(|b| b.pattern).collect();
            let middles = middles(&grid, given.blocks.len());
            (Source::Given(middles, patterns), grid, Vec::new())
        }
    };
    // the nodes of the grid at the inner corners moved by hand
    let moved: Vec<P2> = match lines {
        Lines::Given(given) => given.held().collect(),
        Lines::Centre | Lines::Field => Vec::new(),
    };
    let by_hand = |grid: &Grid| -> Vec<usize> {
        (grid.free_from..grid.nodes.len())
            .filter(|&v| moved.contains(&grid.nodes[v]))
            .collect()
    };
    let mut taken = Taken {
        out: vec![false; source.stretches()],
        left,
    };
    for at in &taken.left {
        if let Some(stretch) = at.stretch {
            taken.out[stretch] = true;
        }
    }
    let no_blocks = |taken: &Taken| {
        taken.left.first().map_or_else(
            || Refusal::new("the inside has no blocks", None),
            |first| first.why.clone(),
        )
    };
    let mut flagged: Vec<Flagged>;
    // the stretches that were laid folded and are in order by untangling
    let mut untangled: HashSet<usize> = HashSet::new();
    let (joined, finished) = loop {
        if grid.cells.is_empty() {
            return Err(no_blocks(&taken));
        }
        // cells that the blocks are laid with folded
        let raw = folded_stretches(&grid, &grid.nodes);
        if !raw.is_empty() {
            let mut drop = raw.clone();
            if folded != Folded::FreeQuads {
                let cells: Vec<Vec<usize>> = grid.cells.iter().map(|c| c.to_vec()).collect();
                // The nodes on the boundary stay, and so do the nodes
                // round a place without blocks: nothing lies there yet
                // that would keep the blocks from spreading into it.
                let mut sides: HashSet<(usize, usize)> = HashSet::new();
                for cell in &grid.cells {
                    for k in 0..4 {
                        sides.insert((cell[k], cell[(k + 1) % 4]));
                    }
                }
                let mut held: Vec<bool> =
                    (0..grid.nodes.len()).map(|v| v < grid.free_from).collect();
                for v in by_hand(&grid) {
                    held[v] = true;
                }
                for &(a, b) in &sides {
                    if !sides.contains(&(b, a)) {
                        held[a] = true;
                        held[b] = true;
                    }
                }
                let (moved, _) = relax::untangle(&grid.nodes, &cells, &held, UNTANGLE);
                let still = folded_stretches(&grid, &moved);
                if still.is_empty() {
                    grid.nodes = moved;
                    untangled.extend(drop.drain(..).map(|d| d.0));
                } else {
                    // the stretches that were folded and stay so; when
                    // those are in order now, the ones they pulled over
                    drop.retain(|d| still.iter().any(|s| s.0 == d.0));
                    if drop.is_empty() {
                        drop = still;
                    }
                }
            }
            if !drop.is_empty() {
                for (stretch, at) in drop {
                    taken.take(
                        stretch,
                        Refusal::new("a cell of the blocks is folded as they are laid", Some(at)),
                    );
                }
                grid.without(&taken.out);
                continue;
            }
        }
        let joined = match join(&layered, &core, &prepared.loops, &grid, &size) {
            Ok(joined) => joined,
            Err(failure) => {
                let mut stretches: Vec<usize> = failure.stretch.into_iter().collect();
                for (cell, &of) in grid.cells.iter().zip(&grid.stretch) {
                    if cell.iter().any(|v| failure.nodes.contains(v)) && !stretches.contains(&of) {
                        stretches.push(of);
                    }
                }
                if stretches.is_empty() {
                    return Err(failure.why);
                }
                for stretch in stretches {
                    taken.take(stretch, failure.why.clone());
                }
                grid.without(&taken.out);
                continue;
            }
        };
        let finished = finish(&joined, &coarse, &prepared.loops, &by_hand(&grid))?;
        // every cell of the blocks is measured; the free quads are what
        // is left when a block fails, and are reported as they are
        let mut failing: Vec<(usize, f64, P2)> = Vec::new();
        let mut worst: HashMap<usize, Flagged> = HashMap::new();
        for (cell, of) in finished.mesh.cells.iter().zip(&finished.origin) {
            let points: Vec<P2> = cell.iter().map(|&v| finished.mesh.nodes[v]).collect();
            let q = quality::scaled_jacobian(&points);
            let at = quality::centroid(&points).1;
            let stretches: Vec<usize> = match *of {
                Origin::Layer => {
                    if q <= 0.0 {
                        return Err(Refusal::new(
                            "a cell of the wall layers is folded",
                            Some(at),
                        ));
                    }
                    continue;
                }
                Origin::Free(_) => continue,
                Origin::Block(stretch) => vec![stretch],
                Origin::Cap(source) => {
                    // the stretches that put a node on the top of the fan
                    let nodes = joined.under[source];
                    let mut stretches = Vec::new();
                    for (block, &stretch) in grid.cells.iter().zip(&grid.stretch) {
                        if block.iter().any(|v| nodes.contains(v)) && !stretches.contains(&stretch)
                        {
                            stretches.push(stretch);
                        }
                    }
                    stretches
                }
            };
            let limit = match *of {
                Origin::Block(stretch)
                    if folded == Folded::UntangleToGood && untangled.contains(&stretch) =>
                {
                    quality::GOOD
                }
                _ => quality::KEPT,
            };
            if q < limit {
                if stretches.is_empty() {
                    return Err(Refusal::new(
                        format!(
                            "a cell of a fan has a scaled Jacobian of {q:.2}, below the limit of {}",
                            quality::KEPT
                        ),
                        Some(at),
                    ));
                }
                for stretch in stretches {
                    match failing.iter_mut().find(|f| f.0 == stretch) {
                        Some(f) if q < f.1 => (f.1, f.2) = (q, at),
                        Some(_) => {}
                        None => failing.push((stretch, q, at)),
                    }
                }
            } else if q < quality::GOOD {
                // a cell of a fan counts with the stretches of no number
                let key = match *of {
                    Origin::Block(stretch) => stretch,
                    _ => usize::MAX,
                };
                let entry = worst.entry(key).or_insert(Flagged {
                    at,
                    least: q,
                    cells: 0,
                });
                entry.cells += 1;
                if q < entry.least {
                    entry.least = q;
                    entry.at = at;
                }
            }
        }
        if failing.is_empty() {
            flagged = worst.into_values().collect();
            break (joined, finished);
        }
        for (stretch, q, at) in failing {
            let why = if q <= 0.0 {
                "a cell of the blocks is folded".to_string()
            } else if q >= quality::KEPT {
                format!(
                    "a cell of the blocks that were laid folded has a scaled Jacobian of {q:.2} after untangling, below the good limit of {}",
                    quality::GOOD
                )
            } else {
                format!(
                    "a cell of the blocks has a scaled Jacobian of {q:.2}, below the limit of {}",
                    quality::KEPT
                )
            };
            taken.take(stretch, Refusal::new(why, Some(at)));
        }
        grid.without(&taken.out);
    };
    flagged.sort_by(|a, b| {
        a.least
            .partial_cmp(&b.least)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let laid = blocks_in(&grid, &source, &joined, &finished);
    let mut laid_at = HashMap::with_capacity(grid.nodes.len());
    for &v in grid.cells.iter().flatten() {
        laid_at.insert(finished.of_coarse[joined.of_grid[v]], grid.nodes[v]);
    }
    // the regions of free quads: what they are, and why the blocks were
    // given up there
    let mesh = finished.mesh;
    let mut regions: Vec<Region> = (0..finished.regions)
        .map(|_| Region {
            why: Refusal::new("no block covers this place", None),
            also: Vec::new(),
            stretches: 0,
            cells: Vec::new(),
            area: 0.0,
            share: 0.0,
            least: f64::INFINITY,
            min: [f64::INFINITY; 2],
            max: [f64::NEG_INFINITY; 2],
        })
        .collect();
    let mut centre = vec![[0.0, 0.0]; regions.len()];
    let mut total = 0.0;
    for (ci, (cell, of)) in mesh.cells.iter().zip(&finished.origin).enumerate() {
        let points: Vec<P2> = cell.iter().map(|&v| mesh.nodes[v]).collect();
        let (area, at) = quality::centroid(&points);
        total += area;
        let Origin::Free(r) = *of else {
            continue;
        };
        let region = &mut regions[r];
        region.cells.push(ci);
        region.area += area;
        region.least = region.least.min(quality::scaled_jacobian(&points));
        centre[r] = add(centre[r], scale(at, area));
        for p in points {
            for k in 0..2 {
                region.min[k] = region.min[k].min(p[k]);
                region.max[k] = region.max[k].max(p[k]);
            }
        }
    }
    for (region, centre) in regions.iter_mut().zip(&centre) {
        region.share = if total > 0.0 {
            region.area / total
        } else {
            0.0
        };
        if region.area > 0.0 {
            region.why.at = Some(scale(*centre, 1.0 / region.area));
        }
    }
    let mut explained = vec![false; regions.len()];
    for at in &taken.left {
        // a point of the place without blocks: on the centre line of the
        // stretch, or where the reason points
        let point = match (at.stretch, &source) {
            (Some(index), Source::CentreLines(layout)) => {
                let stretch = &layout.stretches[index];
                let stations = &layout.axis.branches[stretch.branch].stations;
                Some(stations[(stretch.from + stretch.to) / 2].centre)
            }
            (Some(index), Source::Patches(middles) | Source::Given(middles, _)) => {
                middles.get(index).copied()
            }
            (None, _) => at.why.at,
        };
        let Some(point) = point else {
            continue;
        };
        let nearest = finished
            .filled
            .iter()
            .map(|(triangle, region)| (off_triangle(point, triangle), *region))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        let Some((_, r)) = nearest else {
            continue;
        };
        if at.stretch.is_some() {
            regions[r].stretches += 1;
        }
        if !std::mem::replace(&mut explained[r], true) {
            regions[r].why = at.why.clone();
        } else if regions[r].why.message != at.why.message
            && !regions[r].also.iter().any(|w| w.message == at.why.message)
        {
            regions[r].also.push(at.why.clone());
        }
    }
    regions.retain(|r| !r.cells.is_empty());
    regions.sort_by(|a, b| b.area.total_cmp(&a.area));

    // the blocks that are kept, and of the stretches of centre lines
    // those along, across and stems
    let counted = match &source {
        Source::CentreLines(layout) => {
            let kept = |f: &dyn Fn(&Kind) -> bool| {
                layout
                    .stretches
                    .iter()
                    .enumerate()
                    .filter(|(i, s)| !taken.out[*i] && f(&s.kind))
                    .count()
            };
            [
                layout
                    .stretches
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| !taken.out[*i])
                    .map(|(_, s)| Layout::blocks_of(s))
                    .sum(),
                kept(&|k| matches!(k, Kind::Along)),
                kept(&|k| matches!(k, Kind::Across { .. })),
                kept(&|k| matches!(k, Kind::Stem { .. })),
            ]
        }
        Source::Patches(_) | Source::Given(..) => {
            [taken.out.iter().filter(|&&out| !out).count(), 0, 0, 0]
        }
    };
    let report = Report {
        pairs: finished.pairs,
        singles: finished.singles,
        irregular: quads::irregular(&mesh),
        least_irregular: quads::least_irregular(&prepared),
        layers,
        smoothing: finished.smoothing,
        blocks: Some(Blocks {
            blocks: counted[0],
            along: counted[1],
            across: counted[2],
            stems: counted[3],
            flagged,
            laid,
            laid_at,
            held: finished.held,
            given: matches!(source, Source::Given(..)),
        }),
        regions,
        backup: None,
    };
    Ok((mesh, report))
}

/// Mesh an outline with quads only: quad layers at the boundaries that
/// have a layer specification, and the rest in blocks along its centre
/// lines. Where a block cannot be made or leaves a cell below the limit,
/// that place gets free quads and `Report::regions` says why and where.
/// When no block can be made at all, the whole inside gets free quads
/// ([`quads::mesh`]) and `Report::backup` says why.
pub fn mesh(outline: &Outline, options: &Options) -> Result<(Mesh2, Report), Refusal> {
    mesh_with(outline, options, Folded::default())
}

/// [`mesh`] with the blocks that are laid folded dealt with as `folded`
/// says.
pub fn mesh_with(
    outline: &Outline,
    options: &Options,
    folded: Folded,
) -> Result<(Mesh2, Report), Refusal> {
    match blocked(outline, options, folded, Lines::Centre) {
        Ok(done) => Ok(done),
        Err(why) => {
            let (mesh, mut report) = quads::mesh_with(outline, options, Pairing::Rows)?;
            report.backup = Some(why);
            Ok((mesh, report))
        }
    }
}

/// [`mesh`] without the backup for the whole inside: the mesh from
/// blocks, with free quads where a block fails, or why there is none.
pub fn mesh_from_blocks(outline: &Outline, options: &Options) -> Result<(Mesh2, Report), Refusal> {
    blocked(outline, options, Folded::default(), Lines::Centre)
}

/// The mesh with the inside in the patches of its cross field in place
/// of the blocks along its centre lines (PL-19): the same wall layers,
/// the same join to them, the same check of every cell, and free quads
/// where a patch fails. Refused when the field has no layout.
pub fn mesh_from_patches(outline: &Outline, options: &Options) -> Result<(Mesh2, Report), Refusal> {
    blocked(outline, options, Folded::default(), Lines::Field)
}

/// The mesh with the inside in blocks that are given (PL-23): the same
/// wall layers, the same join to them, the same check of every cell, and
/// free quads where a block fails. In [`Block::stretch`] every block that
/// was kept has its number among the given ones.
pub fn mesh_from_given(
    outline: &Outline,
    options: &Options,
    given: &Given,
) -> Result<(Mesh2, Report), Refusal> {
    blocked(outline, options, Folded::default(), Lines::Given(given))
}

/// [`mesh_from_blocks`] with the blocks that are laid folded dealt with
/// as `folded` says.
pub fn mesh_from_blocks_with(
    outline: &Outline,
    options: &Options,
    folded: Folded,
) -> Result<(Mesh2, Report), Refusal> {
    blocked(outline, options, folded, Lines::Centre)
}

#[cfg(test)]
mod tests {
    use super::super::size::SizeOptions;
    use super::super::{BoundaryEdge, Placement};
    use super::*;

    /// A grid of unit squares, `columns` by `rows`, without the cells
    /// named in `out` (column, row): the outline edges all round, also
    /// where a cell is missing.
    fn grid_without(columns: usize, rows: usize, out: &[(usize, usize)]) -> Mesh2 {
        let at = |i: usize, j: usize| j * (columns + 1) + i;
        let mut mesh = Mesh2::default();
        for j in 0..=rows {
            for i in 0..=columns {
                mesh.nodes.push([i as f64, j as f64]);
            }
        }
        for j in 0..rows {
            for i in 0..columns {
                if !out.contains(&(i, j)) {
                    mesh.cells
                        .push(vec![at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)]);
                    mesh.kinds.push(CellKind::Fill);
                }
            }
        }
        let mut edge = |a: usize, b: usize| {
            mesh.boundary.push(BoundaryEdge {
                nodes: [a, b],
                boundary: 0,
            });
        };
        for i in 0..columns {
            edge(at(i, 0), at(i + 1, 0));
            edge(at(i + 1, rows), at(i, rows));
        }
        for j in 0..rows {
            edge(at(columns, j), at(columns, j + 1));
            edge(at(0, j + 1), at(0, j));
        }
        mesh.free_from = mesh.nodes.len();
        mesh
    }

    fn coarse() -> Options {
        Options {
            size: SizeOptions {
                max: 1.0,
                min: 0.1,
                per_circle: 32.0,
                across_gap: 8.0,
                growth: 1.2,
                zones: Vec::new(),
            },
            layers: Vec::new(),
            fan_above: 1.0,
            smoothing: 3,
            placement: Placement::Frontal,
        }
    }

    fn area_of(mesh: &Mesh2, cells: &[Vec<usize>]) -> f64 {
        cells
            .iter()
            .map(|cell| {
                let points: Vec<P2> = cell.iter().map(|&v| mesh.nodes[v]).collect();
                quality::centroid(&points).0
            })
            .sum()
    }

    /// Keep: what the blocks leave open is found from the cells alone and
    /// filled place by place (PL-17): a grid of squares with a hole of
    /// four cells inside, a hole of one cell, and a cell missing at a
    /// corner of the outline gets triangles in exactly these three
    /// places, in three regions, and is one covering of the rectangle
    /// again; the cells that were there and their nodes stay. An opening
    /// that was looked for only between cells (not at the outline), or
    /// regions counted over all triangles as one, breaks it; the wing has
    /// its openings inside and its two regions far apart.
    #[test]
    fn what_the_cells_leave_open_is_filled_place_by_place() {
        let out = [(2, 1), (3, 1), (2, 2), (3, 2), (6, 2), (0, 0)];
        let mut mesh = grid_without(8, 4, &out);
        let before = mesh.clone();
        // each opening has its edges with the opening on their left
        let open = open_edges(&mesh);
        assert_eq!(open.len(), 8 + 4 + 4);
        let (region_of, regions) = fill_open(&mut mesh, &coarse()).expect("filled");
        assert_eq!(regions, 3);
        assert!(open_edges(&mesh).is_empty());
        let made = before.cells.len();
        assert_eq!(&mesh.cells[..made], &before.cells[..]);
        assert_eq!(&mesh.nodes[..before.nodes.len()], &before.nodes[..]);
        assert_eq!(region_of.len(), mesh.cells.len() - made);
        assert!((area_of(&mesh, &mesh.cells) - 32.0).abs() < 1e-9);
        // the area of each region is the area of its opening
        let mut areas = vec![0.0; regions];
        for (cell, &region) in mesh.cells[made..].iter().zip(&region_of) {
            assert_eq!(cell.len(), 3);
            areas[region] += area_of(&mesh, std::slice::from_ref(cell));
        }
        areas.sort_by(f64::total_cmp);
        for (area, exact) in areas.iter().zip([1.0, 1.0, 4.0]) {
            assert!((area - exact).abs() < 1e-9, "{areas:?}");
        }
        // nothing open, nothing filled
        let mut whole = grid_without(3, 2, &[]);
        assert!(open_edges(&whole).is_empty());
        assert_eq!(fill_open(&mut whole, &coarse()).unwrap(), (Vec::new(), 0));
        assert_eq!(whole.cells.len(), 6);
    }

    /// Keep: an opening that the triangles do not close is refused with
    /// its place (AG-08: no mesh with a hole is handed on as a mesh). Two
    /// nodes on the rim of a hole of two cells change places, as when
    /// blocks are pulled into a place that has none: the edges round the
    /// hole cross, the fill covers only what lies within an odd number of
    /// them, and sides are left without a neighbour. Without the check
    /// the mesh goes on to the split with these sides open; this was seen
    /// on the wing while the untangling moved the rim, and the test of
    /// the outlines has no such case any more.
    #[test]
    fn an_opening_whose_edges_cross_is_refused() {
        let mut mesh = grid_without(6, 3, &[(2, 1), (3, 1)]);
        // the two upper corners of the hole change places
        let at = |i: usize, j: usize| j * 7 + i;
        mesh.nodes.swap(at(2, 2), at(4, 2));
        let refused = fill_open(&mut mesh, &coarse()).expect_err("the edges cross");
        assert!(refused.message.contains("could not be filled"), "{refused}");
        let place = refused.at.expect("the place");
        assert!(
            (1.0..=5.0).contains(&place[0]) && (0.0..=3.0).contains(&place[1]),
            "{place:?}"
        );
    }
}
