//! The patches of the cross field of the inside of a 2D part: the lines
//! of the field and the walls of all loops as one graph, and its faces
//! (PL-19, ALG-16; research/mesher-2d.md, step 2 part 3e).
//!
//! A field ([`super::field::of`]) gives lines from its corners on the
//! walls and from its singular points in the flow. Traced to the wall,
//! every line crosses every line of the other direction, and lines of
//! one direction run side by side where two corners almost face each
//! other: far more faces than a block layout needs, many thinner than a
//! cell. Two rules, both from the literature on quad layouts, make the
//! lines the edges of a layout:
//!
//! 1. *A line that passes a corner or a singular point within a cell
//!    ends there* ([`Options::reach`]). Between the line and the line
//!    that leaves that place the other way a block would have no room
//!    for a cell; the line stands for that one, which is left out. This
//!    is the freedom of Lyon, Campen & Kobbelt 2021: two singular places
//!    of a layout that almost face each other may be put face to face
//!    (an edge of length zero in their T-mesh). The line is bent to its
//!    new end over its whole length. In a section without a corner this is
//!    what ends the lines at all: they run from one singular point to the
//!    next and on round the section, off each by a fraction of a cell. A
//!    line that comes back to the point it left ends there.
//! 2. *A line stops where it meets a line that was there first*, all
//!    lines growing at the same speed (the motorcycle graph of Eppstein,
//!    Goodrich, Kim & Tamstorf 2008, the T-mesh of Campen, Bommes &
//!    Kobbelt 2015). The line that was there first runs on.
//!
//! What is left is a planar graph. A face of it has a corner at every
//! node on its way round, but for the node where another line stopped on
//! the far side of the line the face runs along: that node lies on a
//! side of the face (a T). In a field without a singular point inside a
//! face, every face has four corners: a *patch*. The patches with the
//! nodes on their sides are a T-mesh; cell counts that fit round every
//! patch make it a block layout.
//!
//! Sources (papers only, no code read): D. Eppstein, M. T. Goodrich,
//! E. Kim, R. Tamstorf, "Motorcycle graphs: canonical quad mesh
//! partitioning", Computer Graphics Forum 27(5), 2008; M. Campen,
//! D. Bommes, L. Kobbelt, "Quantized global parametrization", ACM Trans.
//! Graph. 34(6), 2015; M. Lyon, M. Campen, L. Kobbelt, "Quad layouts via
//! constrained T-mesh quantization", Computer Graphics Forum 40(2), 2021;
//! R. Viertel, B. Osting, M. Staten, "Coarse quad layouts through robust
//! simplification of cross field separatrix partitions", 2019.

use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;

use super::{P2, add, cross, dist, dot, norm, scale, sub, unit};
use crate::block::cross_field::{Catch, End, Field, Start};
use crate::block::propose::NEAR_WALL;

/// How the lines of a field are made into patches.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    /// A line that passes a corner or a singular point closer than this
    /// many cells ends there (and never closer than the field tells
    /// apart: [`NEAR_WALL`] of its mesh sizes).
    pub reach: f64,
    /// ... when the place is no further off the line than this share of
    /// the way the line has come: the line is bent by no more. With 0 a
    /// line ends only at a place it runs into.
    pub bend: f64,
    /// A line stops where it meets a line that was there first. Without
    /// it every line runs on to the wall through the lines it meets: the
    /// partition by all lines of the field, the classical layout this
    /// one is measured against. A line that never gets to a wall (round
    /// and round a section without a corner) stops all the same.
    pub stop: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            reach: 0.5,
            bend: 1.0 / 3.0,
            stop: true,
        }
    }
}

/// What a node of the patches is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    /// A singular point of the field in the flow, with its index in
    /// quarter turns: three blocks meet at +1, five at −1.
    Point(i32),
    /// A corner on a wall: a wall point of the field with the quarter
    /// turns the layout takes there (+1 one block, 0 two, −1 three).
    Corner { wall_point: usize, quarters: i32 },
    /// Where a line ends on a wall, at this arc length.
    OnWall(f64),
    /// Where a line stopped on another line: a corner of the two patches
    /// beside the line that stopped, a point on a side of the third.
    Tee,
    /// Where two lines cross and both run on: a corner of four patches.
    Crossing,
}

/// A node of the patches.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Node {
    pub at: P2,
    pub kind: Kind,
}

/// What an edge lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum On {
    /// A line of the field (its number among the lines that were kept).
    Line(usize),
    /// The wall of a loop (0 the outline, then the bodies), walked with
    /// the section on the left.
    Wall(usize),
}

/// An edge of the patches with its path. Half-edge 2e runs along edge e,
/// 2e + 1 against it.
#[derive(Clone, Debug, PartialEq)]
pub struct Edge {
    pub nodes: [usize; 2],
    pub points: Vec<P2>,
    pub on: On,
    /// From where to where it runs: on a line the lengths along the line
    /// from its start, on a wall the arc lengths (the second is the
    /// smaller one where the edge runs over the start of its loop).
    pub span: [f64; 2],
}

/// A face with four corners: its four sides counter-clockwise, each the
/// half-edges from one corner to the next. A side of more than one
/// half-edge has nodes on it where lines of the neighbours stopped.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Patch {
    pub sides: [Vec<usize>; 4],
}

/// A face that is no patch: its half-edges in order and which of them
/// leave a corner of it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Odd {
    pub half_edges: Vec<usize>,
    pub corners: Vec<bool>,
}

/// The patches of a field.
#[derive(Clone, Debug, Default)]
pub struct Patches {
    pub nodes: Vec<Node>,
    pub edges: Vec<Edge>,
    pub patches: Vec<Patch>,
    /// The faces without four corners: a layout has none.
    pub odd: Vec<Odd>,
    /// The lines the field gave.
    pub traced: usize,
    /// The lines that are edges of the patches.
    pub lines: usize,
    /// Lines that ended at a corner or a point they passed.
    pub joined: usize,
    /// Lines that stopped on another line.
    pub stopped: usize,
}

/// A place lines leave: a singular point or a wall point of the field.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Key {
    Point(usize),
    Corner(usize),
}

/// Where a line ends.
#[derive(Clone, Copy, Debug, PartialEq)]
enum To {
    Place(Key),
    Wall(f64),
    /// On this line, this far along it.
    Line(usize, f64),
    /// Nowhere yet: traced on and on without meeting a wall.
    Nowhere,
}

struct Track {
    from: Key,
    to: To,
    points: Vec<P2>,
    alive: bool,
    /// It stands for the line of the place it ends at and is not left
    /// out for another.
    held: bool,
}

/// The length of a path up to each of its points.
fn lengths(points: &[P2]) -> Vec<f64> {
    let mut s = Vec::with_capacity(points.len());
    let mut total = 0.0;
    s.push(0.0);
    for w in points.windows(2) {
        total += dist(w[0], w[1]);
        s.push(total);
    }
    s
}

/// The point of the segment a to b nearest to p, and its distance.
fn nearest_on(a: P2, b: P2, p: P2) -> (P2, f64) {
    let d = sub(b, a);
    let l = dot(d, d);
    let t = if l > 0.0 {
        (dot(sub(p, a), d) / l).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let q = add(a, scale(d, t));
    (q, dist(p, q))
}

/// How far p is from a path.
fn off(points: &[P2], p: P2) -> f64 {
    points
        .windows(2)
        .map(|w| nearest_on(w[0], w[1], p).1)
        .fold(f64::INFINITY, f64::min)
}

/// The point of a path at the length `s` along it.
fn at_length(points: &[P2], along: &[f64], s: f64) -> P2 {
    let k = along
        .partition_point(|&a| a <= s)
        .clamp(1, points.len() - 1)
        - 1;
    let l = along[k + 1] - along[k];
    let t = if l > 0.0 {
        ((s - along[k]) / l).clamp(0.0, 1.0)
    } else {
        0.0
    };
    add(points[k], scale(sub(points[k + 1], points[k]), t))
}

/// Where a path first passes `p` closer than `reach`: the segment, the
/// point on it and the distance, at the first least distance on the way.
fn pass(points: &[P2], p: P2, reach: f64) -> Option<(usize, P2, f64)> {
    let mut best: Option<(usize, P2, f64)> = None;
    for k in 0..points.len() - 1 {
        let (q, d) = nearest_on(points[k], points[k + 1], p);
        match best {
            Some((_, _, least)) if d < least => best = Some((k, q, d)),
            Some(_) => break,
            None if d < reach => best = Some((k, q, d)),
            None => {}
        }
    }
    best
}

/// A path that ends `offset` further: every point is moved by its share
/// of the way, so the path is bent as a whole and keeps its start.
fn bent(points: &[P2], offset: P2, from: f64) -> Vec<P2> {
    let along = lengths(points);
    let total = along[along.len() - 1];
    let span = (total - from).max(1e-300);
    points
        .iter()
        .zip(&along)
        .map(|(&p, &s)| add(p, scale(offset, ((s - from) / span).clamp(0.0, 1.0))))
        .collect()
}

/// Where two segments cross, as their parameters.
fn crossing(a: P2, b: P2, c: P2, d: P2) -> Option<(f64, f64)> {
    let (e, f) = (sub(b, a), sub(d, c));
    let det = cross(e, f);
    if det.abs() < 1e-300 {
        return None;
    }
    let s = cross(sub(c, a), f) / det;
    let t = cross(sub(c, a), e) / det;
    ((0.0..1.0).contains(&s) && (0.0..1.0).contains(&t)).then_some((s, t))
}

/// Whether a path crosses itself.
fn meets_itself(points: &[P2]) -> bool {
    let segments: Vec<&[P2]> = points.windows(2).collect();
    segments.iter().enumerate().any(|(i, a)| {
        segments[(i + 2).min(segments.len())..]
            .iter()
            .any(|b| crossing(a[0], a[1], b[0], b[1]).is_some())
    })
}

/// A crossing of two lines: each line and how far along it, and where.
struct Crossing {
    lines: [usize; 2],
    along: [f64; 2],
    at: P2,
}

/// All crossings of the paths of the lines that are alive.
fn crossings(tracks: &[Track], along: &[Vec<f64>], h: f64) -> Vec<Crossing> {
    let cell = 2.0 * h;
    let key = |p: P2| ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64);
    let mut grid: HashMap<(i64, i64), Vec<(usize, usize)>> = HashMap::new();
    for (l, track) in tracks.iter().enumerate() {
        if !track.alive {
            continue;
        }
        for k in 0..track.points.len() - 1 {
            let (a, b) = (key(track.points[k]), key(track.points[k + 1]));
            for i in a.0.min(b.0)..=a.0.max(b.0) {
                for j in a.1.min(b.1)..=a.1.max(b.1) {
                    grid.entry((i, j)).or_default().push((l, k));
                }
            }
        }
    }
    let mut cells: Vec<&Vec<(usize, usize)>> = grid.values().collect();
    cells.sort();
    let mut seen: HashSet<[usize; 4]> = HashSet::new();
    let mut found = Vec::new();
    for cell in cells {
        for (i, &(a, ka)) in cell.iter().enumerate() {
            for &(b, kb) in &cell[i + 1..] {
                if a == b {
                    continue;
                }
                let ((a, ka), (b, kb)) = if a < b {
                    ((a, ka), (b, kb))
                } else {
                    ((b, kb), (a, ka))
                };
                if !seen.insert([a, ka, b, kb]) {
                    continue;
                }
                let (pa, pb) = (&tracks[a].points, &tracks[b].points);
                if let Some((s, t)) = crossing(pa[ka], pa[ka + 1], pb[kb], pb[kb + 1]) {
                    found.push(Crossing {
                        lines: [a, b],
                        along: [
                            along[a][ka] + s * (along[a][ka + 1] - along[a][ka]),
                            along[b][kb] + t * (along[b][kb + 1] - along[b][kb]),
                        ],
                        at: add(pa[ka], scale(sub(pa[ka + 1], pa[ka]), s)),
                    });
                }
            }
        }
    }
    found.sort_by(|x, y| {
        (x.lines, x.along[0])
            .partial_cmp(&(y.lines, y.along[0]))
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    found
}

/// The piece of a path between two lengths along it.
fn piece(points: &[P2], along: &[f64], from: f64, to: f64) -> Vec<P2> {
    let mut out = vec![at_length(points, along, from)];
    for (p, &s) in points.iter().zip(along) {
        if s > from && s < to {
            out.push(*p);
        }
    }
    out.push(at_length(points, along, to));
    out.dedup_by(|a, b| dist(*a, *b) == 0.0);
    out
}

impl Patches {
    /// The patches of a field. `cell` is the size of a cell at a place
    /// (the mesh the blocks are laid in, at twice the size asked).
    ///
    /// Refused when a line of the field does not end (at a wall, at a
    /// place it passes or on another line), when no line or
    /// only one reaches a loop (a patch would go all the way round it)
    /// or when the field has no line at all. Faces without four corners
    /// are not refused but listed ([`Patches::odd`]).
    pub fn of(field: &Field, cell: &dyn Fn(P2) -> f64, o: &Options) -> Result<Self, String> {
        let outline = field.outline();
        let h = field.mesh_size();
        let perimeter = outline.perimeter();
        let quarters = field.corner_turns();
        let place = |key: Key| match key {
            Key::Point(i) => field.singular[i].at,
            Key::Corner(i) => outline.points[i],
        };
        let reach = |p: P2| (o.reach * cell(p)).max(NEAR_WALL * h);

        // the lines as the field traced them
        // free of the trace's own catching: rule 1 decides where a line
        // ends at a place
        let traced = field.separatrices_with(Catch {
            point: 0.0,
            corner: 0.0,
        });
        let mut tracks: Vec<Track> = Vec::with_capacity(traced.len());
        for line in &traced {
            let from = match line.start {
                Start::Singular(i) => Key::Point(i),
                Start::Corner(i) => Key::Corner(i),
            };
            let to = match line.end {
                End::Singular(j) => To::Place(Key::Point(j)),
                End::Wall(arc) => {
                    // the trace ends a line at a corner it comes close to
                    match (0..outline.points.len())
                        .find(|&i| outline.sharp[i] && outline.arc[i] == arc)
                    {
                        Some(i) => To::Place(Key::Corner(i)),
                        None => To::Wall(arc.rem_euclid(perimeter)),
                    }
                }
                // a section without a corner has lines that run from one
                // singular point to the next and on round the section, a
                // little off each point they pass: rule 1 ends them there
                End::Open => To::Nowhere,
            };
            if line.points.len() < 2 {
                return Err("a line of the cross field has no length".into());
            }
            tracks.push(Track {
                from,
                to,
                points: line.points.clone(),
                alive: true,
                held: false,
            });
        }
        if tracks.is_empty() {
            return Err(
                "the cross field has no line: the section has no corner and no singular point to lay patches from"
                    .into(),
            );
        }

        let unending: Vec<bool> = tracks.iter().map(|t| t.to == To::Nowhere).collect();

        // rule 1: a line that passes a place within reach ends there
        let joined = join(&mut tracks, &place, &reach, o.bend, &|p| outline.inside(p));

        // rule 2: a line stops where it meets one that was there first
        let along: Vec<Vec<f64>> = tracks.iter().map(|t| lengths(&t.points)).collect();
        let shares = |a: usize, b: usize, at: P2| {
            let ends = |t: &Track| {
                let mut keys = vec![t.from];
                if let To::Place(key) = t.to {
                    keys.push(key);
                }
                keys
            };
            let of_b = ends(&tracks[b]);
            ends(&tracks[a])
                .iter()
                .any(|key| of_b.contains(key) && dist(place(*key), at) < 2.5 * h)
        };
        let mut events: Vec<Crossing> = crossings(&tracks, &along, h)
            .into_iter()
            .filter(|c| !shares(c.lines[0], c.lines[1], c.at))
            .collect();
        let total: Vec<f64> = along.iter().map(|s| s[s.len() - 1]).collect();
        // a line that ends at a place stands for the line that left that
        // place too: it grows from both ends
        let time = |l: usize, s: f64| {
            if tracks[l].held {
                s.min(total[l] - s)
            } else {
                s
            }
        };
        events.sort_by(|x, y| {
            let when =
                |c: &Crossing| time(c.lines[0], c.along[0]).max(time(c.lines[1], c.along[1]));
            when(x).total_cmp(&when(y))
        });
        let mut stop: Vec<f64> = total.clone();
        // where two lines cross and both run on: the lines, how far along
        let mut crossed: Vec<([usize; 2], [f64; 2], P2)> = Vec::new();
        let mut ends: Vec<Option<To>> = vec![None; tracks.len()];
        let mut stopped = 0;
        // the event a line stopped at
        let mut stopped_at: Vec<Option<usize>> = vec![None; tracks.len()];
        for (number, event) in events.iter().enumerate() {
            let [a, b] = event.lines;
            let [ta, tb] = event.along;
            if ta > stop[a] || tb > stop[b] {
                continue;
            }
            let (first, later, at_first, at_later) = if time(a, ta) <= time(b, tb) {
                (a, b, ta, tb)
            } else {
                (b, a, tb, ta)
            };
            if tracks[later].held {
                // both of its halves stop here, one on either side
                crossed.push((event.lines, event.along, event.at));
                continue;
            }
            stop[later] = at_later;
            ends[later] = Some(To::Line(first, at_first));
            stopped_at[later] = Some(number);
            stopped += 1;
        }
        if !o.stop {
            // every line runs on to the wall; only one that never gets
            // there stops where it does among lines that stop
            for l in 0..tracks.len() {
                if tracks[l].to != To::Nowhere && ends[l].take().is_some() {
                    stop[l] = total[l];
                    stopped_at[l] = None;
                    stopped -= 1;
                }
            }
            crossed = events
                .iter()
                .enumerate()
                .filter(|(number, event)| {
                    (0..2).all(|k| {
                        let l = event.lines[k];
                        event.along[k] <= stop[l] && stopped_at[l] != Some(*number)
                    })
                })
                .map(|(_, event)| (event.lines, event.along, event.at))
                .collect();
        }
        for (track, end) in tracks.iter_mut().zip(ends) {
            if let Some(end) = end {
                track.to = end;
            }
        }
        for (l, track) in tracks.iter_mut().enumerate() {
            if track.alive
                && let To::Line(..) = track.to
            {
                track.points = piece(&track.points, &along[l], 0.0, stop[l]);
            }
        }
        // neither at a place it passed nor on another line
        if (tracks.iter().zip(&unending))
            .any(|(t, &u)| t.alive && (t.to == To::Nowhere || u && meets_itself(&t.points)))
        {
            return Err("a line of the cross field does not end (it spirals)".into());
        }
        // a node on a line beyond where that line stopped later is gone
        // with the line (the line stopped there as the later of two, so
        // none lies beyond)
        let along: Vec<Vec<f64>> = tracks.iter().map(|t| lengths(&t.points)).collect();

        // the nodes
        let mut nodes: Vec<Node> = Vec::new();
        let mut node_of: HashMap<Key, usize> = HashMap::new();
        for (i, s) in field.singular.iter().enumerate() {
            node_of.insert(Key::Point(i), nodes.len());
            nodes.push(Node {
                at: s.at,
                kind: Kind::Point(s.index),
            });
        }
        // on each loop: the arc length and the node
        let loops = outline.first.len() - 1;
        let mut on_wall: Vec<Vec<(f64, usize)>> = vec![Vec::new(); loops];
        for i in 0..outline.points.len() {
            if outline.sharp[i] {
                node_of.insert(Key::Corner(i), nodes.len());
                on_wall[outline.loop_of(i)].push((outline.arc[i], nodes.len()));
                nodes.push(Node {
                    at: outline.points[i],
                    kind: Kind::Corner {
                        wall_point: i,
                        quarters: quarters[i],
                    },
                });
            }
        }
        let loop_at = |arc: f64| {
            (0..loops)
                .find(|&k| arc < outline.arc[outline.first[k + 1]])
                .unwrap_or(loops - 1)
        };
        // the last node of each line
        let mut last: Vec<usize> = vec![usize::MAX; tracks.len()];
        for (l, track) in tracks.iter().enumerate() {
            if !track.alive {
                continue;
            }
            match track.to {
                To::Place(key) => last[l] = node_of[&key],
                To::Wall(arc) => {
                    last[l] = nodes.len();
                    on_wall[loop_at(arc)].push((arc, nodes.len()));
                    nodes.push(Node {
                        at: outline.at_arc(arc),
                        kind: Kind::OnWall(arc),
                    });
                }
                To::Line(..) | To::Nowhere => {}
            }
        }
        // where a line stopped on another: the node is on both
        let mut on_line: Vec<Vec<(f64, usize)>> = vec![Vec::new(); tracks.len()];
        for (l, track) in tracks.iter().enumerate() {
            if !track.alive {
                continue;
            }
            if let To::Line(first, at_first) = track.to {
                let at = track.points[track.points.len() - 1];
                last[l] = nodes.len();
                on_line[first].push((at_first, nodes.len()));
                nodes.push(Node {
                    at,
                    kind: Kind::Tee,
                });
            }
        }

        for (lines, at_each, at) in crossed {
            for k in 0..2 {
                on_line[lines[k]].push((at_each[k], nodes.len()));
            }
            nodes.push(Node {
                at,
                kind: Kind::Crossing,
            });
        }

        // the edges: the pieces of the lines and of the walls between nodes
        let mut edges: Vec<Edge> = Vec::new();
        let mut number = 0;
        for (l, track) in tracks.iter().enumerate() {
            if !track.alive {
                continue;
            }
            let total = along[l][along[l].len() - 1];
            let mut on: Vec<(f64, usize)> = vec![(0.0, node_of[&track.from])];
            on.extend(on_line[l].iter().filter(|(s, _)| *s < total));
            on.sort_by(|a, b| a.0.total_cmp(&b.0));
            on.push((total, last[l]));
            for w in on.windows(2) {
                let ((s0, n0), (s1, n1)) = (w[0], w[1]);
                if n0 == n1 {
                    continue;
                }
                let mut points = piece(&track.points, &along[l], s0, s1);
                let end = points.len() - 1;
                points[0] = nodes[n0].at;
                points[end] = nodes[n1].at;
                edges.push(Edge {
                    nodes: [n0, n1],
                    points,
                    on: On::Line(number),
                    span: [s0, s1],
                });
            }
            number += 1;
        }
        for (k, on) in on_wall.iter_mut().enumerate() {
            match on.len() {
                0 if k == 0 => {
                    return Err("no line of the cross field reaches the outline of the section: a patch would go all the way round".into());
                }
                0 => {
                    return Err("no line of the cross field reaches a body in the flow: a patch would go all the way round it".into());
                }
                1 => {
                    return Err("a single line of the cross field reaches a loop: the patch round it would have that line on two of its sides, which is not built".into());
                }
                _ => {}
            }
            on.sort_by(|a, b| a.0.total_cmp(&b.0));
            for i in 0..on.len() {
                let (a, b) = (on[i], on[(i + 1) % on.len()]);
                edges.push(Edge {
                    nodes: [a.1, b.1],
                    points: outline.between(a.0, b.0),
                    on: On::Wall(k),
                    span: [a.0, b.0],
                });
            }
        }

        // the faces and their corners
        let straight = |arriving: usize, leaving: usize| {
            let node = edges[leaving / 2].nodes[leaving % 2];
            match (
                edges[arriving / 2].on,
                edges[leaving / 2].on,
                nodes[node].kind,
            ) {
                (On::Line(a), On::Line(b), Kind::Tee) => a == b,
                _ => false,
            }
        };
        let mut patches = Vec::new();
        let mut odd = Vec::new();
        for face in faces(nodes.len(), &edges, 0.5 * h)? {
            let n = face.len();
            let corners: Vec<bool> = (0..n)
                .map(|i| !straight(face[(i + n - 1) % n], face[i]))
                .collect();
            let count = corners.iter().filter(|c| **c).count();
            if count != 4 {
                odd.push(Odd {
                    half_edges: face,
                    corners,
                });
                continue;
            }
            let start = corners.iter().position(|c| *c).unwrap_or(0);
            let mut sides: [Vec<usize>; 4] = Default::default();
            let mut side = 0;
            for i in 0..n {
                let at = (start + i) % n;
                if i > 0 && corners[at] {
                    side += 1;
                }
                sides[side].push(face[at]);
            }
            patches.push(Patch { sides });
        }
        Ok(Self {
            nodes,
            edges,
            patches,
            odd,
            traced: traced.len(),
            lines: number,
            joined,
            stopped,
        })
    }

    /// Whether every face is a patch: the lines are a layout.
    pub fn complete(&self) -> bool {
        self.odd.is_empty() && !self.patches.is_empty()
    }

    /// The node a half-edge leaves.
    pub fn tail(&self, half_edge: usize) -> usize {
        self.edges[half_edge / 2].nodes[half_edge % 2]
    }

    /// The path of a half-edge, from its tail.
    pub fn path(&self, half_edge: usize) -> Vec<P2> {
        let mut p = self.edges[half_edge / 2].points.clone();
        if half_edge % 2 == 1 {
            p.reverse();
        }
        p
    }

    /// The length of a half-edge.
    pub fn length(&self, half_edge: usize) -> f64 {
        self.edges[half_edge / 2]
            .points
            .windows(2)
            .map(|w| dist(w[0], w[1]))
            .sum()
    }

    /// The four corners of a patch, counter-clockwise.
    pub fn corners(&self, patch: &Patch) -> [usize; 4] {
        [0, 1, 2, 3].map(|s| self.tail(patch.sides[s][0]))
    }

    /// The lengths of the four sides of a patch.
    pub fn sides(&self, patch: &Patch) -> [f64; 4] {
        [0, 1, 2, 3].map(|s| patch.sides[s].iter().map(|&h| self.length(h)).sum())
    }

    /// How wide a patch is: the mean of its two shorter sides that face
    /// each other.
    pub fn width(&self, patch: &Patch) -> f64 {
        let l = self.sides(patch);
        (0.5 * (l[0] + l[2])).min(0.5 * (l[1] + l[3]))
    }

    /// The angle inside a patch at each of its corners.
    pub fn angles(&self, patch: &Patch, clear: f64) -> [f64; 4] {
        let heading = |half_edge: usize| {
            let p = self.path(half_edge);
            let far = p
                .iter()
                .skip(1)
                .find(|q| dist(**q, p[0]) >= clear)
                .unwrap_or(&p[p.len() - 1]);
            unit(sub(*far, p[0]))
        };
        [0, 1, 2, 3].map(|s| {
            let leaving = heading(patch.sides[s][0]);
            let before = &patch.sides[(s + 3) % 4];
            let back = heading(before[before.len() - 1] ^ 1);
            // from the way out, counter-clockwise round to the way back
            let a = cross(leaving, back).atan2(dot(leaving, back));
            if a < 0.0 {
                a + std::f64::consts::TAU
            } else {
                a
            }
        })
    }

    /// The nodes on the sides of patches: where a line stopped.
    pub fn tees(&self) -> usize {
        self.nodes.iter().filter(|n| n.kind == Kind::Tee).count()
    }

    /// A picture: the patches tinted, the faces that are none in red,
    /// the walls, the lines and the nodes (a corner or a point where
    /// three blocks meet filled, five open; a node on a side as a small
    /// square).
    pub fn svg(&self, width: f64) -> String {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in self.edges.iter().flat_map(|e| &e.points) {
            lo = [lo[0].min(p[0]), lo[1].min(p[1])];
            hi = [hi[0].max(p[0]), hi[1].max(p[1])];
        }
        let s = (width - 20.0) / (hi[0] - lo[0]).max(1e-300);
        let at = |p: P2| (10.0 + s * (p[0] - lo[0]), 10.0 + s * (hi[1] - p[1]));
        let mut out = String::new();
        let _ = writeln!(
            out,
            r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0}" height="{:.0}" font-family="sans-serif">"#,
            20.0 + s * (hi[1] - lo[1])
        );
        let tints = [
            "#e7f5ff", "#fff3bf", "#d3f9d8", "#f3d9fa", "#ffe8cc", "#e5dbff",
        ];
        let ring = |out: &mut String, half_edges: &[usize], fill: &str| {
            let _ = write!(out, r#"<path fill="{fill}" stroke="none" d=""#);
            let mut first = true;
            for &h in half_edges {
                for p in self.path(h) {
                    let (x, y) = at(p);
                    let _ = write!(out, "{}{x:.1},{y:.1}", if first { "M" } else { "L" });
                    first = false;
                }
            }
            let _ = writeln!(out, r#"Z"/>"#);
        };
        for (i, patch) in self.patches.iter().enumerate() {
            let all: Vec<usize> = patch.sides.iter().flatten().copied().collect();
            ring(&mut out, &all, tints[i % tints.len()]);
        }
        for face in &self.odd {
            ring(&mut out, &face.half_edges, "#ffa8a8");
        }
        for edge in &self.edges {
            let (colour, wide) = match edge.on {
                On::Wall(_) => ("#0b2e6b", 1.6),
                On::Line(_) => ("#495057", 0.9),
            };
            let _ = write!(
                out,
                r#"<path fill="none" stroke="{colour}" stroke-width="{wide}" d=""#
            );
            for (i, &p) in edge.points.iter().enumerate() {
                let (x, y) = at(p);
                let _ = write!(out, "{}{x:.1},{y:.1}", if i == 0 { "M" } else { "L" });
            }
            let _ = writeln!(out, r#""/>"#);
        }
        for node in &self.nodes {
            let (x, y) = at(node.at);
            match node.kind {
                Kind::Point(index)
                | Kind::Corner {
                    quarters: index, ..
                } => {
                    let lines = matches!(node.kind, Kind::Point(_)) || index < 1;
                    if !lines {
                        continue;
                    }
                    let fill = if index > 0 { "#2f9e44" } else { "#ffffff" };
                    let stroke = if index > 0 { "#2f9e44" } else { "#e03131" };
                    let _ = writeln!(
                        out,
                        r#"<circle cx="{x:.1}" cy="{y:.1}" r="3.2" fill="{fill}" stroke="{stroke}" stroke-width="1.4"/>"#
                    );
                }
                Kind::Tee => {
                    let _ = writeln!(
                        out,
                        r##"<rect x="{:.1}" y="{:.1}" width="4.4" height="4.4" fill="#495057"/>"##,
                        x - 2.2,
                        y - 2.2
                    );
                }
                Kind::OnWall(_) | Kind::Crossing => {}
            }
        }
        out.push_str("</svg>\n");
        out
    }
}

/// Rule 1: every line that passes a place lines leave (a singular point
/// or a corner with lines) within reach, by no more than `bend` of the
/// way it has come, ends there, when a line of that place runs back
/// beside it: that line is left out. The closest passes go first. The
/// number of lines that ended so.
fn join(
    tracks: &mut [Track],
    place: &dyn Fn(Key) -> P2,
    reach: &dyn Fn(P2) -> f64,
    bend: f64,
    inside: &dyn Fn(P2) -> bool,
) -> usize {
    let places: Vec<Key> = {
        let mut keys: Vec<Key> = tracks.iter().map(|t| t.from).collect();
        keys.sort_by_key(|k| match k {
            Key::Point(i) => (0, *i),
            Key::Corner(i) => (1, *i),
        });
        keys.dedup();
        keys
    };
    /// A line passing a place: where on the line, how close.
    #[derive(Clone, Copy)]
    struct Pass {
        key: Key,
        segment: usize,
        at: P2,
        off: f64,
        along: f64,
    }
    let passes: Vec<Vec<Pass>> = tracks
        .iter()
        .map(|track| {
            let along = lengths(&track.points);
            let mut found: Vec<Pass> = Vec::new();
            for &key in &places {
                let p = place(key);
                // the place it left counts once it has been away from it:
                // a line that went once round the section
                let away = if key == track.from {
                    let clear = |q: &P2| dist(*q, p) > 2.0 * reach(p);
                    match track.points.iter().position(clear) {
                        Some(away) => away,
                        None => continue,
                    }
                } else {
                    0
                };
                if let Some((segment, at, off)) = pass(&track.points[away..], p, reach(p)) {
                    let segment = away + segment;
                    let so_far = along[segment] + dist(track.points[segment], at);
                    if off <= bend * so_far {
                        found.push(Pass {
                            key,
                            segment,
                            at,
                            off,
                            along: so_far,
                        });
                    }
                }
            }
            found.sort_by(|a, b| a.along.total_cmp(&b.along));
            found
        })
        .collect();
    // the line of the place that runs back beside the passing line, all
    // the way from the place to where the passing line starts
    let partner = |tracks: &[Track], line: usize, pass: &Pass| -> Option<usize> {
        let track = &tracks[line];
        let p = place(pass.key);
        let d = unit(sub(
            track.points[pass.segment + 1],
            track.points[pass.segment],
        ));
        let within = 2.0 * reach(p);
        (0..tracks.len())
            .filter(|&other| {
                let t = &tracks[other];
                other != line
                    && t.alive
                    && !t.held
                    && t.from == pass.key
                    && dot(unit(sub(t.points[1], t.points[0])), d) < -0.5
            })
            .map(|other| {
                let gap = track.points[..=pass.segment]
                    .iter()
                    .map(|&q| off(&tracks[other].points, q))
                    .fold(0.0, f64::max);
                (gap, other)
            })
            .filter(|(gap, _)| *gap < within)
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, other)| other)
    };
    let mut joined = 0;
    loop {
        // of every line its first pass with a line to stand for
        let mut best: Option<(f64, usize, Pass, usize)> = None;
        for line in 0..tracks.len() {
            if !tracks[line].alive || tracks[line].held {
                continue;
            }
            for pass in &passes[line] {
                if let Some(other) = partner(tracks, line, pass) {
                    if best.as_ref().is_none_or(|b| pass.off < b.0) {
                        best = Some((pass.off, line, *pass, other));
                    }
                    break;
                }
            }
        }
        let Some((_, line, pass, other)) = best else {
            break;
        };
        tracks[other].alive = false;
        tracks[line].held = true;
        let mut points: Vec<P2> = tracks[line].points[..=pass.segment].to_vec();
        points.push(pass.at);
        points.dedup_by(|a, b| dist(*a, *b) == 0.0);
        points.push(place(pass.key));
        tracks[line].points = points;
        tracks[line].to = To::Place(pass.key);
        joined += 1;
    }
    // every line that ends at a place with a jump is bent to it
    for track in tracks.iter_mut() {
        if !track.alive || !matches!(track.to, To::Place(_)) || track.points.len() < 3 {
            continue;
        }
        let n = track.points.len();
        let (end, before) = (track.points[n - 1], track.points[n - 2]);
        let offset = sub(end, before);
        if norm(offset) == 0.0 {
            continue;
        }
        let shown = &track.points[..n - 1];
        let total = lengths(shown)[n - 2];
        // over the whole line, or over less of it where the whole would
        // leave the section
        for from in [0.0, 0.5, 0.75, 0.875] {
            let moved = bent(shown, offset, from * total);
            if moved.iter().skip(1).take(n - 3).all(|p| inside(*p)) {
                track.points = moved;
                break;
            }
        }
    }
    joined
}

/// The faces of the planar graph of the edges, each as its half-edges in
/// order with the face on their left. At a node the half-edges that
/// leave are sorted by their heading, taken `clear` along their path;
/// the next half-edge of a face is the one clockwise from the way back.
/// The faces outside the section (beyond the outline, inside a body) are
/// left out. Refused when a face has a hole: a ring of patches round a
/// body no line reaches from outside.
fn faces(nodes: usize, edges: &[Edge], clear: f64) -> Result<Vec<Vec<usize>>, String> {
    let tail = |h: usize| edges[h / 2].nodes[h % 2];
    let path = |h: usize| -> Vec<P2> {
        let mut p = edges[h / 2].points.clone();
        if h % 2 == 1 {
            p.reverse();
        }
        p
    };
    let heading = |h: usize| -> f64 {
        let p = path(h);
        let far = p
            .iter()
            .skip(1)
            .find(|q| dist(**q, p[0]) >= clear)
            .unwrap_or(&p[p.len() - 1]);
        let d = sub(*far, p[0]);
        d[1].atan2(d[0])
    };
    let mut out: Vec<Vec<(f64, usize)>> = vec![Vec::new(); nodes];
    for h in 0..2 * edges.len() {
        out[tail(h)].push((heading(h), h));
    }
    for o in &mut out {
        o.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    let next = |h: usize| -> usize {
        let o = &out[tail(h ^ 1)];
        let at = o.iter().position(|&(_, x)| x == h ^ 1).unwrap_or(0);
        o[(at + o.len() - 1) % o.len()].1
    };
    let mut seen = vec![false; 2 * edges.len()];
    let mut found = Vec::new();
    for first in 0..2 * edges.len() {
        if seen[first] {
            continue;
        }
        let mut face = Vec::new();
        let mut area = 0.0;
        let mut h = first;
        while !seen[h] {
            seen[h] = true;
            face.push(h);
            let p = path(h);
            area += 0.5 * p.windows(2).map(|w| cross(w[0], w[1])).sum::<f64>();
            h = next(h);
        }
        // against a wall: beyond the outline or inside a body
        let outside = face
            .iter()
            .any(|&h| h % 2 == 1 && matches!(edges[h / 2].on, On::Wall(_)));
        if outside {
            continue;
        }
        if area <= 0.0 {
            return Err("the lines of the cross field leave a body in the flow that none of them reaches from the rest: a patch would go all the way round it".into());
        }
        found.push(face);
    }
    Ok(found)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keeps: a path that crosses itself is seen, also where its last
    /// segment crosses its first, and one that only turns is not.
    /// Breaks when: segments that follow each other count, or the last
    /// one is left out.
    /// No other test sees it: the lines of the test sections meet
    /// another line before they meet themselves.
    #[test]
    fn a_path_that_crosses_itself_is_seen() {
        let hook = [[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [2.0, 2.0]];
        assert!(!meets_itself(&hook));
        let mut loop_ = hook.to_vec();
        loop_.push([2.0, -1.0]);
        assert!(meets_itself(&loop_));
    }

    /// The walls of a square section with a square body in it, as edges:
    /// the outline counter-clockwise (nodes 0 to 3), the body clockwise
    /// (nodes 4 to 7, starting from the same corner).
    fn walls() -> Vec<Edge> {
        let outer = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        let inner = [[1.0, 1.0], [1.0, 3.0], [3.0, 3.0], [3.0, 1.0]];
        let mut edges = Vec::new();
        for (k, ring) in [outer, inner].iter().enumerate() {
            for i in 0..4 {
                edges.push(Edge {
                    nodes: [4 * k + i, 4 * k + (i + 1) % 4],
                    points: vec![ring[i], ring[(i + 1) % 4]],
                    on: On::Wall(k),
                    span: [i as f64, (i + 1) as f64],
                });
            }
        }
        edges
    }

    /// Keeps: the faces are the faces of the section only, each walked
    /// with the face on its left, and a body that no line links to the
    /// rest is refused in words. A square body in a square section with
    /// a line from each of its corners to the corner of the outline
    /// beside it has four faces of four half-edges each (the faces
    /// beyond the outline and inside the body are left out); without the
    /// lines the one face of the section would have the body for a hole,
    /// which no patch can have.
    /// Breaks when: the faces outside the section are handed on (six
    /// faces), the next half-edge at a node is taken counter-clockwise
    /// from the way back (the faces come out as the two walls), or a
    /// face with a hole is handed on as a face of the four half-edges of
    /// the outline (a patch that covers the body).
    /// No other test sees it: on the parts of the other tests every body
    /// is reached by lines, and a section without a line is refused
    /// before its faces are walked.
    #[test]
    fn a_body_no_line_links_to_the_rest_is_refused() {
        let alone = walls();
        let refused = faces(8, &alone, 0.1).expect_err("a face with a hole");
        assert!(refused.contains("body"), "{refused}");

        let mut linked = walls();
        // the body's corners in the order of the outline's
        for (number, (body, outline)) in [(4, 0), (7, 1), (6, 2), (5, 3)].into_iter().enumerate() {
            let at = |n: usize| linked[n].points[0];
            linked.push(Edge {
                nodes: [body, outline],
                points: vec![at(body), at(outline)],
                on: On::Line(number),
                span: [0.0, 1.0],
            });
        }
        let found = faces(8, &linked, 0.1).expect("four faces");
        assert_eq!(found.len(), 4);
        for face in &found {
            assert_eq!(face.len(), 4);
            // one piece of the outline, one of the body, two lines
            let on = |wanted: fn(&On) -> bool| {
                face.iter().filter(|&&h| wanted(&linked[h / 2].on)).count()
            };
            assert_eq!(on(|o| *o == On::Wall(0)), 1);
            assert_eq!(on(|o| *o == On::Wall(1)), 1);
            assert_eq!(on(|o| matches!(o, On::Line(_))), 2);
            // with the face on the left: the outline is walked along
            assert!(
                face.iter()
                    .all(|&h| h % 2 == 0 || matches!(linked[h / 2].on, On::Line(_)))
            );
        }
    }
}
