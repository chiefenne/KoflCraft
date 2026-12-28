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
//! cell of the result is measured. When the blocks cannot be made, cannot
//! be joined or leave a cell below the limit of [`quality::KEPT`], the
//! mesh of free quads is returned and the report says why and where.

use std::collections::HashMap;

use super::blocks::{Grid, Kind, Layout};
use super::centreline::{Axis, Marks, Options as AxisOptions};
use super::layers::{Layered, Piece, Strip};
use super::quads::{self, Blocks, Flagged, Paired, Pairing, Report};
use super::{
    BoundaryEdge, CellKind, Loop, Mesh2, Options, Outline, P2, Refusal, add, cross, dist, dot,
    norm, outline, quality, relax, scale, sub,
};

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
/// were made with.
fn join(
    layered: &Layered,
    core: &Core,
    loops: &[Loop],
    grid: &Grid,
    size: &dyn Fn(P2) -> f64,
) -> Result<Joined, Refusal> {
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
    for &p in &grid.nodes[..grid.free_from] {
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
            return Err(Refusal::new("the inside has no boundary", Some(p)));
        };
        if d > 1e-7 * scale_of {
            return Err(Refusal::new(
                "a wall node of the blocks is not on the boundary of the inside",
                Some(p),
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

    // the nodes the blocks must have: one there, or one close by that is
    // moved there
    for r in 0..rings.len() {
        let total = along[r][rings[r].len()];
        for i in 0..rings[r].len() {
            if !(core.marks.sharp[r][i] || core.marks.pinned[r][i]) {
                continue;
            }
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
                }
                _ => {
                    return Err(Refusal::new(
                        "the blocks have no node where the wall layers need one",
                        Some(rings[r][i]),
                    ));
                }
            }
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
                return Err(Refusal::new(
                    "two wall nodes of the blocks lie on one point",
                    Some(grid.nodes[pair[0]]),
                ));
            }
        }
    }

    let mut nodes: Vec<P2> = Vec::new();
    let mut growth: Vec<f64> = Vec::new();
    let mut cells: Vec<Vec<usize>> = Vec::new();
    // the cells of a fan with nodes of the blocks on their tops
    let mut caps: Vec<Vec<usize>> = Vec::new();
    let mut boundary: Vec<BoundaryEdge> = Vec::new();
    let mut pieces: Vec<Piece> = Vec::new();
    // the new number of each wall node of the blocks
    let mut number: Vec<Option<usize>> = vec![None; grid.free_from];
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
        let refuse = |at: usize| {
            Err(Refusal::new(
                "the blocks have too few nodes on the top of a wall's layers",
                strip
                    .columns
                    .get(at)
                    .and_then(|c| c.last())
                    .map(|&v| layered.nodes[v]),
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
            });
        }
        let pairs = if strip.closed {
            columns.len()
        } else {
            columns.len() - 1
        };
        for c in 0..pairs {
            let (this, next) = (&columns[c], &columns[(c + 1) % columns.len()]);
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
                            return Err(Refusal::new(
                                "the blocks put more nodes on a piece of a fan than its cells can take",
                                Some(nodes[d]),
                            ));
                        }
                    }
                } else if shared && k == 0 {
                    cells.push(vec![this.nodes[0], next.nodes[1], this.nodes[1]]);
                } else {
                    cells.push(vec![
                        this.nodes[k],
                        next.nodes[k],
                        next.nodes[k + 1],
                        this.nodes[k + 1],
                    ]);
                }
            }
            if !shared {
                boundary.push(BoundaryEdge {
                    nodes: [this.nodes[0], next.nodes[0]],
                    boundary: this.boundary,
                });
                pieces.push(piece_between(
                    l,
                    strip.loop_index,
                    this.boundary,
                    (this.edge, this.t),
                    (next.edge, next.t),
                )?);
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
                    return Err(Refusal::new(
                        "the blocks have no node at an end of an edge without layers",
                        Some(rings[r][i]),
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
    for (w, id) in number.iter().enumerate() {
        match id {
            Some(id) => new_of.push(*id),
            None => {
                return Err(Refusal::new(
                    "a wall node of the blocks has no place on the wall layers",
                    Some(grid.nodes[w]),
                ));
            }
        }
    }
    for &p in &grid.nodes[grid.free_from..] {
        new_of.push(nodes.len());
        nodes.push(p);
        growth.push(0.0);
    }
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
    for cell in &mesh.cells {
        let points: Vec<P2> = cell.iter().map(|&v| mesh.nodes[v]).collect();
        if quality::scaled_jacobian(&points) <= 0.0 {
            return Err(Refusal::new(
                "a cell is folded where the wall layers and the blocks are joined",
                Some(quality::centroid(&points).1),
            ));
        }
    }
    Ok(Joined {
        mesh,
        growth,
        pieces,
        stretch,
    })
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

/// The mesh from blocks, or why there is none.
fn blocked(outline: &Outline, options: &Options) -> Result<(Mesh2, Report), Refusal> {
    let prepared = outline::prepare(outline)?;
    let (coarse, firsts, layers) = quads::twice(options);
    let (layered, inside) = super::rings(&prepared, &coarse, &firsts, 2.0, quads::FAN)?;
    let core = core(&layered, &prepared.loops)?;
    let size = |p: P2| inside.at(p);
    let layout = laid(&layered, &core, &size)?;
    let grid = layout.grid(&size)?;
    let joined = join(&layered, &core, &prepared.loops, &grid, &size)?;
    let paired = Paired {
        cells: joined.mesh.cells.clone(),
        kinds: joined.mesh.kinds.clone(),
        pairs: 0,
        singles: 0,
    };
    let mut mesh = quads::split(
        &joined.mesh,
        &paired,
        &joined.growth,
        &joined.pieces,
        &prepared.loops,
    );
    let smoothing = relax::relax(&mut mesh.nodes, &mesh.cells, mesh.free_from, quads::STEPS);

    // every cell: a quad gave four, a triangle three, in the order of the
    // cells at twice the size
    let mut stretch_of = Vec::with_capacity(mesh.cells.len());
    for (cell, of) in joined.mesh.cells.iter().zip(&joined.stretch) {
        for _ in 0..cell.len() {
            stretch_of.push(*of);
        }
    }
    let mut worst: HashMap<usize, Flagged> = HashMap::new();
    for ((cell, kind), of) in mesh.cells.iter().zip(&mesh.kinds).zip(&stretch_of) {
        let points: Vec<P2> = cell.iter().map(|&v| mesh.nodes[v]).collect();
        let q = quality::scaled_jacobian(&points);
        let at = quality::centroid(&points).1;
        if *kind == CellKind::Layer {
            if q <= 0.0 {
                return Err(Refusal::new(
                    "a cell of the wall layers is folded",
                    Some(at),
                ));
            }
            continue;
        }
        if q < quality::KEPT {
            return Err(Refusal::new(
                format!(
                    "a cell of the blocks has a scaled Jacobian of {q:.2}, below the limit of {}",
                    quality::KEPT
                ),
                Some(at),
            ));
        }
        if q < quality::GOOD {
            // a cell of a fan counts with the stretches of no number
            let entry = worst.entry(of.unwrap_or(usize::MAX)).or_insert(Flagged {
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
    let mut flagged: Vec<Flagged> = worst.into_values().collect();
    flagged.sort_by(|a, b| {
        a.least
            .partial_cmp(&b.least)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let count = |f: &dyn Fn(&Kind) -> bool| layout.stretches.iter().filter(|s| f(&s.kind)).count();
    let report = Report {
        pairs: 0,
        singles: 0,
        irregular: quads::irregular(&mesh),
        least_irregular: quads::least_irregular(&prepared),
        layers,
        smoothing,
        blocks: Some(Blocks {
            blocks: layout.blocks(),
            along: count(&|k| matches!(k, Kind::Along)),
            across: count(&|k| matches!(k, Kind::Across { .. })),
            stems: count(&|k| matches!(k, Kind::Stem { .. })),
            flagged,
        }),
        backup: None,
    };
    Ok((mesh, report))
}

/// Mesh an outline with quads only: quad layers at the boundaries that
/// have a layer specification, and the rest in blocks along its centre
/// lines. Where the blocks cannot be made or leave a cell below the limit
/// the rest gets free quads instead ([`quads::mesh`]) and
/// `Report::backup` says why.
pub fn mesh(outline: &Outline, options: &Options) -> Result<(Mesh2, Report), Refusal> {
    match blocked(outline, options) {
        Ok(done) => Ok(done),
        Err(why) => {
            let (mesh, mut report) = quads::mesh_with(outline, options, Pairing::Rows)?;
            report.backup = Some(why);
            Ok((mesh, report))
        }
    }
}

/// [`mesh`] without the backup: the mesh from blocks, or why there is
/// none.
pub fn mesh_from_blocks(outline: &Outline, options: &Options) -> Result<(Mesh2, Report), Refusal> {
    blocked(outline, options)
}
