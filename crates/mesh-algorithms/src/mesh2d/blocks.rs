//! Blocks along the centre lines of a region, and their cell counts
//! (PL-19, PL-20).
//!
//! The method is the one of Cheny, Corman, Ledoux, Ray and Sokolov ("Planar
//! quad meshing with guarantees", 2026) with its templates laid over whole
//! stretches of a centre line instead of over short pieces of it, and with
//! the counts taken from the structure of the templates instead of a
//! general quantization. `research/mesher-2d.md` has the derivation.
//!
//! A branch of the centre lines runs between two walls, a on its left and
//! b on its right. Every point of it has a radius to either wall. Where the
//! two radii are nearly in line (the walls nearly parallel, medial angle of
//! 135° or more) the cells run **along** the centre line: one block on
//! either side between wall and centre line. Where they are not (the walls
//! open like a wedge) the cells run **across**: the centre line is the
//! diagonal of a block (the kite), and beside it lie two blocks along the
//! walls that are as high as the radius at the narrow end. A sharp corner
//! is the start of such a stretch with a radius of zero.
//!
//! Counts. Let n be the number of cells on a radius, between wall and
//! centre line. Along a stretch it stays as it is. Across a stretch from
//! the narrow end to the wide end it grows by the number of cells along
//! the **other** wall: the lines that leave the other wall cross the centre
//! line and run on beside this wall. So the counts along the walls of every
//! across stretch follow from the n of its two ends, the counts along an
//! along stretch are free, and where branches meet a radius has one n for
//! both branches beside it. Choosing the n (from the radius over the cell
//! size) fixes a mesh that fits together everywhere; no line of it ends
//! inside the region.

use std::collections::HashMap;

use super::centreline::{ALONG, Axis, Station, Tip};
use super::{P2, Refusal, add, cross, dist, dot, scale, sub};

/// How the cells of a stretch run.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Along the centre line: the walls are nearly parallel.
    Along,
    /// Across it, the radius growing from the first station to the last
    /// (`up`) or falling.
    Across { up: bool },
    /// No cells of its own: the centre line between two bodies that runs
    /// out into open space, up to the junction at its wide end. Seen from
    /// there the two bodies are one, and the two radii of the junction to
    /// them would be nearly the same line. Both are replaced by one line:
    /// the centre line back to the narrow end of the stretch and the radius
    /// there. The blocks of the branches on either side lie against it.
    Stem { up: bool },
}

/// A branch ends in a stem where its two radii at the junction are closer
/// together than this.
const STEM_AT: f64 = 50.0 * std::f64::consts::PI / 180.0;
/// The stem starts where the angle between the radii falls below this.
const STEM_FROM: f64 = std::f64::consts::FRAC_PI_2;

/// A run of stations of one branch with one kind of blocks.
#[derive(Clone, Debug)]
pub struct Stretch {
    pub branch: usize,
    /// The first and the last station.
    pub from: usize,
    pub to: usize,
    pub kind: Kind,
    /// Cells on the radius at the first and at the last station, for the
    /// wall on the left (a) and on the right (b): `levels[end][side]`.
    pub levels: [[usize; 2]; 2],
    /// Cells along wall a and along wall b.
    pub cells: [usize; 2],
}

/// Where a radius meets the boundary: at a point of it, moved by a share
/// of the way to the next point of the wall in the direction of the branch
/// (negative: towards the point before).
///
/// The centre lines are found from points on the boundary, so that a
/// radius steps from point to point while its centre moves steadily. The
/// share makes its foot move steadily too (see `share`). At a sharp
/// corner it stays on the corner, as the true radius does.
#[derive(Clone, Copy, Debug)]
pub struct Contact {
    pub point: usize,
    pub shift: f64,
}

/// The blocks of a region: its centre lines cut into stretches, with the
/// counts of each.
#[derive(Clone, Debug)]
pub struct Layout {
    pub axis: Axis,
    /// Per branch and side, the contact of every station.
    pub contacts: Vec<[Vec<Contact>; 2]>,
    pub stretches: Vec<Stretch>,
    /// The stretches whose across blocks had to be given up for counts
    /// that fit (made along stretches).
    pub given_up: usize,
}

/// How the cells of the sizes asked add up along a straight line: pairs of
/// the share of the way and the number of cells up to there.
///
/// The size grows from a wall by a factor per cell, so one over the size
/// falls steeply next to the wall: the line is halved until Simpson's rule
/// and the trapezoid agree on a piece.
fn profile(from: P2, to: P2, size: &dyn Fn(P2) -> f64) -> Vec<(f64, f64)> {
    const TOLERANCE: f64 = 0.02;
    const DEPTH: usize = 14;
    let length = dist(from, to);
    let inverse = |t: f64| 1.0 / size(add(from, scale(sub(to, from), t))).max(1e-300);
    let mut out = vec![(0.0, 0.0)];
    // pieces still to do, the last one first: (start, end, values, depth)
    let mut pieces = vec![(0.0, 1.0, inverse(0.0), inverse(1.0), 0usize)];
    while let Some((t0, t1, f0, f1, depth)) = pieces.pop() {
        let middle = 0.5 * (t0 + t1);
        let fm = inverse(middle);
        let trapezoid = 0.5 * (f0 + f1);
        let simpson = (f0 + 4.0 * fm + f1) / 6.0;
        if depth >= DEPTH || (trapezoid - simpson).abs() <= TOLERANCE * simpson {
            let cells = out[out.len() - 1].1;
            out.push((
                middle,
                cells + length * (middle - t0) * (5.0 * f0 + 8.0 * fm - f1) / 12.0,
            ));
            out.push((t1, cells + length * (t1 - t0) * simpson));
        } else {
            pieces.push((middle, t1, fm, f1, depth + 1));
            pieces.push((t0, middle, f0, fm, depth + 1));
        }
    }
    out
}

/// The number of cells on a radius: its length over the cell size on it.
fn cells_on(from: P2, to: P2, size: &dyn Fn(P2) -> f64) -> f64 {
    profile(from, to, size).last().map_or(0.0, |p| p.1)
}

/// The next point of a wall in the direction of its branch: wall a (side
/// 0) runs against its loop, wall b with it.
fn onward(axis: &Axis, side: usize, point: usize) -> usize {
    if side == 0 {
        axis.previous[point]
    } else {
        axis.next[point]
    }
}

fn backward(axis: &Axis, side: usize, point: usize) -> usize {
    onward(axis, 1 - side, point)
}

/// Whether two points of the boundary are at most `steps` points apart.
fn near(axis: &Axis, p: usize, q: usize, steps: usize) -> bool {
    let (mut forwards, mut backwards) = (p, p);
    for _ in 0..=steps {
        if forwards == q || backwards == q {
            return true;
        }
        forwards = axis.next[forwards];
        backwards = axis.previous[backwards];
    }
    false
}

fn place(axis: &Axis, side: usize, contact: Contact) -> P2 {
    let p = axis.points[contact.point];
    let towards = if contact.shift > 0.0 {
        onward(axis, side, contact.point)
    } else if contact.shift < 0.0 {
        backward(axis, side, contact.point)
    } else {
        return p;
    };
    add(p, scale(sub(axis.points[towards], p), contact.shift.abs()))
}

/// How far the foot of a radius from `centre` lies from a point of the
/// boundary, as a share of the way to the next point of its loop (negative:
/// to the one before), -1/2 to 1/2.
///
/// The centre is nearer to this point than to its two neighbours, so it
/// lies between the two lines of equal distance to a neighbour. The share
/// is where it lies between them: on the line to the next point the foot
/// is half way to that point, where the next point takes over. On a
/// straight wall this is the true foot.
fn share(axis: &Axis, point: usize, centre: P2) -> f64 {
    if axis.sharp[point] {
        return 0.0;
    }
    let p = axis.points[point];
    let depth = |other: usize| {
        let q = axis.points[other];
        let d = dist(p, q);
        if d > 0.0 {
            (dot(sub(scale(add(p, q), 0.5), centre), sub(q, p)) / d).max(0.0)
        } else {
            0.0
        }
    };
    let (before, after) = (depth(axis.previous[point]), depth(axis.next[point]));
    if before + after > 0.0 {
        0.5 * (before - after) / (before + after)
    } else {
        0.0
    }
}

/// The contacts of every station (see [`Contact`]).
fn contacts(axis: &Axis) -> Vec<[Vec<Contact>; 2]> {
    let mut out = Vec::with_capacity(axis.branches.len());
    for branch in &axis.branches {
        let s = &branch.stations;
        let mut both: [Vec<Contact>; 2] = Default::default();
        for (side, contacts) in both.iter_mut().enumerate() {
            // wall a runs against its loop, wall b with it
            let sign = if side == 0 { -1.0 } else { 1.0 };
            let point = |k: usize| if side == 0 { s[k].a } else { s[k].b };
            contacts.extend((0..s.len()).map(|k| Contact {
                point: point(k),
                shift: sign * share(axis, point(k), s[k].centre),
            }));
            // never backwards while the radius stays on one point; the
            // ends of the branch stay, other branches share them
            for k in 1..s.len().saturating_sub(1) {
                if point(k) == point(k - 1) {
                    contacts[k].shift = contacts[k].shift.max(contacts[k - 1].shift);
                }
            }
            for k in (1..s.len().saturating_sub(1)).rev() {
                if point(k) == point(k + 1) {
                    contacts[k].shift = contacts[k].shift.min(contacts[k + 1].shift);
                }
            }
        }
        out.push(both);
    }
    out
}

/// The length of a wall in cells of the size there, and the sharp corners
/// inside it.
fn cells_along(wall: &[(P2, bool)], size: &dyn Fn(P2) -> f64) -> (f64, usize) {
    let cells = wall
        .windows(2)
        .map(|w| cells_on(w[0].0, w[1].0, size))
        .sum();
    let corners = if wall.len() > 2 {
        wall[1..wall.len() - 1].iter().filter(|p| p.1).count()
    } else {
        0
    };
    (cells, corners)
}

struct Slots {
    parent: Vec<usize>,
    /// Sum and number of the radii (in cells) of the states in a slot.
    wanted: Vec<(f64, f64)>,
    fixed: Vec<bool>,
}

impl Slots {
    fn new_slot(&mut self, wanted: f64, fixed: bool) -> usize {
        self.parent.push(self.parent.len());
        self.wanted.push((wanted, 1.0));
        self.fixed.push(fixed);
        self.parent.len() - 1
    }

    fn root(&self, mut i: usize) -> usize {
        while self.parent[i] != i {
            i = self.parent[i];
        }
        i
    }

    fn join(&mut self, i: usize, j: usize) {
        let (i, j) = (self.root(i), self.root(j));
        if i == j {
            return;
        }
        self.parent[j] = i;
        self.wanted[i].0 += self.wanted[j].0;
        self.wanted[i].1 += self.wanted[j].1;
        self.fixed[i] |= self.fixed[j];
    }
}

impl Layout {
    /// Lay blocks along the centre lines. `size` is the cell size wanted at
    /// a point.
    pub fn of(axis: Axis, size: &dyn Fn(P2) -> f64) -> Self {
        // 1. the kind of every piece between two stations, by its angle
        let mut stretches: Vec<Stretch> = Vec::new();
        for (index, branch) in axis.branches.iter().enumerate() {
            let s = &branch.stations;
            if s.len() < 2 {
                continue;
            }
            let angle = |k: usize| {
                // at a sharp corner the two radii have no length
                if s[k].radius > 0.0 {
                    s[k].angle
                } else if k == 0 {
                    s[1].angle
                } else {
                    s[k - 1].angle
                }
            };
            let kind_of = |k: usize| {
                if 0.5 * (angle(k) + angle(k + 1)) >= ALONG {
                    Kind::Along
                } else {
                    Kind::Across {
                        up: s[k + 1].radius >= s[k].radius,
                    }
                }
            };
            let mut kinds: Vec<Kind> = (0..s.len() - 1).map(kind_of).collect();
            // A radius stays on a sharp corner while its centre moves on.
            // Two cuts on that way would leave a block with a side of no
            // length, so the kind changes once at most there, and not
            // within two points of the corner either.
            for side in 0..2 {
                let point = |k: usize| if side == 0 { s[k].a } else { s[k].b };
                let mut first = 0;
                while first < s.len() {
                    let mut last = first;
                    while last + 1 < s.len() && point(last + 1) == point(first) {
                        last += 1;
                    }
                    if axis.sharp[point(first)] {
                        let (mut low, mut high) = (first, last);
                        while low > 0 && near(&axis, point(first), point(low - 1), 2) {
                            low -= 1;
                        }
                        while high + 1 < s.len() && near(&axis, point(first), point(high + 1), 2) {
                            high += 1;
                        }
                        // the pieces that touch these stations
                        let (from, to) = (low.saturating_sub(1), high.min(kinds.len() - 1));
                        let (before, after) = (kinds[from], kinds[to]);
                        let cut = if low == 0 && high + 1 == s.len() {
                            None
                        } else if low == 0 {
                            Some(from)
                        } else if high + 1 == s.len() {
                            Some(to + 1)
                        } else {
                            Some((first + last).div_ceil(2).clamp(from + 1, to))
                        };
                        if let Some(cut) = cut {
                            for (k, kind) in kinds.iter_mut().enumerate().take(to + 1).skip(from) {
                                *kind = if k < cut { before } else { after };
                            }
                        }
                    }
                    first = last + 1;
                }
            }
            // stems: from a junction where the two radii nearly agree, back
            // to where they stand at right angles
            let before = kinds.clone();
            for (end, tip) in branch.tips.iter().enumerate() {
                let station = if end == 0 { 0 } else { s.len() - 1 };
                if !matches!(tip, Tip::Junction(_)) || angle(station) >= STEM_AT {
                    continue;
                }
                let mut pieces = 0;
                while pieces < kinds.len() {
                    let piece = if end == 0 {
                        pieces
                    } else {
                        kinds.len() - 1 - pieces
                    };
                    let (inner, outer) = if end == 0 {
                        (piece + 1, piece)
                    } else {
                        (piece, piece + 1)
                    };
                    if 0.5 * (angle(inner) + angle(outer)) >= STEM_FROM
                        || s[inner].radius > s[outer].radius
                    {
                        break;
                    }
                    pieces += 1;
                }
                for k in 0..pieces {
                    let piece = if end == 0 { k } else { kinds.len() - 1 - k };
                    kinds[piece] = Kind::Stem { up: end == 1 };
                }
            }
            if kinds.iter().all(|kind| matches!(kind, Kind::Stem { .. })) {
                // a stem needs blocks to start from
                kinds = before;
            }
            let mut from = 0;
            for k in 1..=kinds.len() {
                if k == kinds.len() || kinds[k] != kinds[from] {
                    stretches.push(Stretch {
                        branch: index,
                        from,
                        to: k,
                        kind: kinds[from],
                        levels: [[0; 2]; 2],
                        cells: [0; 2],
                    });
                    from = k;
                }
            }
        }
        let mut layout = Layout {
            contacts: Vec::new(),
            axis,
            stretches,
            given_up: 0,
        };
        layout.tidy(size);
        layout.count(size);
        layout
    }

    /// The contacts of all stations. At the junction of a stem the radii
    /// to its two walls start where the stem starts, for all branches that
    /// meet there.
    fn settle(&mut self) {
        self.contacts = contacts(&self.axis);
        for stretch in &self.stretches {
            let Kind::Stem { up } = stretch.kind else {
                continue;
            };
            let (low, high) = if up {
                (stretch.from, stretch.to)
            } else {
                (stretch.to, stretch.from)
            };
            let Tip::Junction(vertex) = self.axis.branches[stretch.branch].tips[usize::from(up)]
            else {
                continue;
            };
            for side in 0..2 {
                let from = self.contacts[stretch.branch][side][low];
                let at_tip = self.contacts[stretch.branch][side][high].point;
                // along the loop: wall a runs against it
                let forward = if side == 1 { from.shift } else { -from.shift };
                for &other in &self.axis.vertices[vertex].branches {
                    let branch = &self.axis.branches[other];
                    for (end, tip) in branch.tips.iter().enumerate() {
                        if *tip != Tip::Junction(vertex) {
                            continue;
                        }
                        let k = if end == 0 {
                            0
                        } else {
                            branch.stations.len() - 1
                        };
                        for (wall, contacts) in self.contacts[other].iter_mut().enumerate() {
                            if contacts[k].point == at_tip {
                                contacts[k] = Contact {
                                    point: from.point,
                                    shift: if wall == 1 { forward } else { -forward },
                                };
                            }
                        }
                    }
                }
            }
        }
    }

    /// The wall on one side of a branch from station `from` to station
    /// `to`: the points of the boundary between the two contacts, each
    /// with whether it is a sharp corner (which gets a node).
    fn wall(&self, branch: usize, side: usize, from: usize, to: usize) -> Vec<(P2, bool)> {
        let axis = &self.axis;
        let contacts = &self.contacts[branch][side];
        let mut run: Vec<(P2, bool)> = vec![(place(axis, side, contacts[from]), false)];
        let mut push = |p: P2, sharp: bool| match run.last_mut() {
            Some(last) if last.0 == p => last.1 |= sharp,
            _ => run.push((p, sharp)),
        };
        for k in from..to {
            let (c0, c1) = (contacts[k], contacts[k + 1]);
            let mut walked = vec![c0.point];
            let mut at = c0.point;
            while at != c1.point && walked.len() <= axis.points.len() {
                at = onward(axis, side, at);
                walked.push(at);
            }
            let end = (walked.len() - 1) as f64 + c1.shift;
            for (j, &p) in walked.iter().enumerate() {
                let x = j as f64;
                if x > c0.shift && x < end {
                    push(axis.points[p], axis.sharp[p] || axis.pinned[p]);
                }
            }
            push(
                place(axis, side, c1),
                k + 1 < to && c1.shift == 0.0 && (axis.sharp[c1.point] || axis.pinned[c1.point]),
            );
        }
        if let Some(first) = run.first_mut() {
            first.1 = false;
        }
        run
    }

    fn station(&self, stretch: &Stretch, end: usize) -> &Station {
        let k = if end == 0 { stretch.from } else { stretch.to };
        &self.axis.branches[stretch.branch].stations[k]
    }

    /// The radius at an end of a stretch in cells, per side.
    fn wanted(&self, stretch: &Stretch, end: usize, size: &dyn Fn(P2) -> f64) -> [f64; 2] {
        let s = self.station(stretch, end);
        [
            cells_on(self.axis.points[s.a], s.centre, size),
            cells_on(self.axis.points[s.b], s.centre, size),
        ]
    }

    /// Stretches too short to hold a cell are taken into their neighbours.
    fn tidy(&mut self, size: &dyn Fn(P2) -> f64) {
        loop {
            let mut changed = false;
            // an across stretch over which the radius grows by less than
            // half a cell is an along stretch
            for i in 0..self.stretches.len() {
                if let Kind::Across { .. } = self.stretches[i].kind {
                    let (lo, hi) = (
                        self.wanted(&self.stretches[i], 0, size),
                        self.wanted(&self.stretches[i], 1, size),
                    );
                    if (hi[0] - lo[0]).abs() < 0.5 || (hi[1] - lo[1]).abs() < 0.5 {
                        self.stretches[i].kind = Kind::Along;
                        changed = true;
                    }
                }
            }
            // neighbours of one kind are one stretch
            let mut merged: Vec<Stretch> = Vec::new();
            for s in self.stretches.drain(..) {
                match merged.last_mut() {
                    Some(last)
                        if last.branch == s.branch && last.to == s.from && last.kind == s.kind =>
                    {
                        last.to = s.to;
                        changed = true;
                    }
                    _ => merged.push(s),
                }
            }
            self.stretches = merged;
            if !changed {
                break;
            }
        }
    }

    /// Choose the cells on every radius and the cells along every wall.
    fn count(&mut self, size: &dyn Fn(P2) -> f64) {
        loop {
            self.settle();
            let mut slots = Slots {
                parent: Vec::new(),
                wanted: Vec::new(),
                fixed: Vec::new(),
            };
            // the slot of (branch, station, side); a radius at a junction
            // is one slot for the branches on either side of it
            let mut at_station: HashMap<(usize, usize, usize), usize> = HashMap::new();
            let mut at_vertex: HashMap<(usize, usize), usize> = HashMap::new();
            let mut slot_of = vec![[[0usize; 2]; 2]; self.stretches.len()];
            for (i, stretch) in self.stretches.iter().enumerate() {
                let branch = &self.axis.branches[stretch.branch];
                let last = branch.stations.len() - 1;
                for (end, at_end) in slot_of[i].iter_mut().enumerate() {
                    let k = if end == 0 { stretch.from } else { stretch.to };
                    let wanted = self.wanted(stretch, end, size);
                    let tip = if k == 0 {
                        Some(branch.tips[0])
                    } else if k == last {
                        Some(branch.tips[1])
                    } else {
                        None
                    };
                    for side in 0..2 {
                        let contact = self.contacts[stretch.branch][side][k].point;
                        let slot = match tip {
                            Some(Tip::Junction(v) | Tip::Round(v)) => *at_vertex
                                .entry((v, contact))
                                .or_insert_with(|| slots.new_slot(wanted[side], false)),
                            Some(Tip::Corner(_)) => *at_station
                                .entry((stretch.branch, k, side))
                                .or_insert_with(|| slots.new_slot(0.0, true)),
                            // a closed branch ends at its first station
                            Some(Tip::Ring) => *at_station
                                .entry((stretch.branch, 0, side))
                                .or_insert_with(|| slots.new_slot(wanted[side], false)),
                            None => *at_station
                                .entry((stretch.branch, k, side))
                                .or_insert_with(|| slots.new_slot(wanted[side], false)),
                        };
                        at_end[side] = slot;
                    }
                }
            }
            for (i, stretch) in self.stretches.iter().enumerate() {
                if stretch.kind == Kind::Along {
                    for side in 0..2 {
                        slots.join(slot_of[i][0][side], slot_of[i][1][side]);
                    }
                }
            }
            let mut n: Vec<usize> = (0..slots.parent.len())
                .map(|i| {
                    let r = slots.root(i);
                    if slots.fixed[r] {
                        0
                    } else {
                        ((slots.wanted[r].0 / slots.wanted[r].1).round() as usize).max(1)
                    }
                })
                .collect();
            // The cells every wall of every stretch needs: as many as its
            // length asks at the size there, and one more than the sharp
            // corners inside it, each of which takes a node. A wall is
            // never coarser than it asks; where the two walls of a
            // stretch ask differently, the finer one decides.
            let needs: Vec<[usize; 2]> = self
                .stretches
                .iter()
                .map(|s| {
                    [0, 1].map(|side| {
                        let (cells, corners) =
                            cells_along(&self.wall(s.branch, side, s.from, s.to), size);
                        (cells.round() as usize).max(corners + 1)
                    })
                })
                .collect();
            // across a stretch every radius grows by a cell at least, and
            // by the cells that the corners of the other wall ask for
            let mut broken = None;
            for round in 0..=slots.parent.len() {
                let mut changed = false;
                for (i, stretch) in self.stretches.iter().enumerate() {
                    let (Kind::Across { up } | Kind::Stem { up }) = stretch.kind else {
                        continue;
                    };
                    let (lo, hi) = if up { (0, 1) } else { (1, 0) };
                    // along a stem both radii grow by its cells
                    let stem = if matches!(stretch.kind, Kind::Stem { .. }) {
                        (0..2)
                            .map(|side| {
                                n[slots.root(slot_of[i][hi][side])]
                                    .saturating_sub(n[slots.root(slot_of[i][lo][side])])
                            })
                            .max()
                    } else {
                        None
                    };
                    for side in 0..2 {
                        let (low, high) = (
                            slots.root(slot_of[i][lo][side]),
                            slots.root(slot_of[i][hi][side]),
                        );
                        let grows = stem.unwrap_or(0).max(if stem.is_some() {
                            1
                        } else {
                            needs[i][1 - side]
                        });
                        if n[high] < n[low] + grows {
                            if slots.fixed[high] || low == high || round == slots.parent.len() {
                                broken = Some(i);
                            } else {
                                n[high] = n[low] + grows;
                                changed = true;
                            }
                        }
                    }
                }
                if !changed || broken.is_some() {
                    break;
                }
            }
            if let Some(i) = broken {
                // these counts do not fit together: no across blocks here,
                // and no stem
                self.stretches[i].kind = match self.stretches[i].kind {
                    Kind::Stem { up } => Kind::Across { up },
                    _ => Kind::Along,
                };
                self.given_up += 1;
                self.tidy(size);
                continue;
            }
            for (i, stretch) in self.stretches.iter_mut().enumerate() {
                for end in 0..2 {
                    for side in 0..2 {
                        stretch.levels[end][side] = n[slots.root(slot_of[i][end][side])];
                    }
                }
                match stretch.kind {
                    Kind::Along => {
                        let cells = needs[i][0].max(needs[i][1]);
                        stretch.cells = [cells, cells];
                    }
                    Kind::Across { .. } | Kind::Stem { .. } => {
                        stretch.cells = [
                            stretch.levels[0][1].abs_diff(stretch.levels[1][1]),
                            stretch.levels[0][0].abs_diff(stretch.levels[1][0]),
                        ];
                    }
                }
            }
            break;
        }
    }

    /// The number of blocks: two for an along stretch, three for an across
    /// stretch, one where that starts at a sharp corner.
    pub fn blocks(&self) -> usize {
        self.stretches.iter().map(Self::blocks_of).sum()
    }

    /// The number of blocks of one stretch.
    pub fn blocks_of(stretch: &Stretch) -> usize {
        match stretch.kind {
            Kind::Along => 2,
            Kind::Stem { .. } => 0,
            Kind::Across { .. } => {
                if stretch.levels[0] == [0, 0] || stretch.levels[1] == [0, 0] {
                    1
                } else {
                    3
                }
            }
        }
    }

    /// A picture of the blocks: the boundary, the centre lines, and the
    /// edges of the blocks with their counts.
    pub fn svg(&self, width: f64) -> String {
        let axis = &self.axis;
        let mut min = [f64::INFINITY; 2];
        let mut max = [f64::NEG_INFINITY; 2];
        for p in &axis.points {
            for k in 0..2 {
                min[k] = min[k].min(p[k]);
                max[k] = max[k].max(p[k]);
            }
        }
        let s = width / (max[0] - min[0]).max(1e-300);
        let height = (max[1] - min[1]) * s;
        let at = |p: P2| ((p[0] - min[0]) * s, (max[1] - p[1]) * s);
        let mut out = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\" font-family=\"sans-serif\" font-size=\"11\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
        );
        let line = |points: &[P2]| {
            let mut d = String::new();
            for (i, &p) in points.iter().enumerate() {
                let (x, y) = at(p);
                d.push_str(&format!("{}{x:.2},{y:.2}", if i == 0 { "M" } else { "L" }));
            }
            d
        };
        let mut boundary = String::new();
        for i in 0..axis.points.len() {
            boundary.push_str(&line(&[axis.points[i], axis.points[axis.next[i]]]));
        }
        out.push_str(&format!(
            "<path d=\"{boundary}\" fill=\"none\" stroke=\"#212529\" stroke-width=\"1.4\"/>\n"
        ));
        for stretch in &self.stretches {
            let stations = &axis.branches[stretch.branch].stations[stretch.from..=stretch.to];
            let centres: Vec<P2> = stations.iter().map(|s| s.centre).collect();
            let (colour, dash) = match stretch.kind {
                Kind::Along => ("#2f9e44", ""),
                Kind::Across { .. } => ("#e03131", " stroke-dasharray=\"6 3\""),
                Kind::Stem { .. } => ("#f08c00", " stroke-dasharray=\"2 3\""),
            };
            out.push_str(&format!(
                "<path d=\"{}\" fill=\"none\" stroke=\"{colour}\" stroke-width=\"1.6\"{dash}/>\n",
                line(&centres)
            ));
            // the radii at the two ends
            let mut edges = String::new();
            for s in [&stations[0], &stations[stations.len() - 1]] {
                edges.push_str(&line(&[axis.points[s.a], s.centre, axis.points[s.b]]));
            }
            if let Kind::Across { up } = stretch.kind {
                // the edges of the kite: beside each wall at the height of
                // the radius at the narrow end
                let (lo, hi) = if up { (0, 1) } else { (1, 0) };
                for side in 0..2 {
                    let (low, high) = (stretch.levels[lo][side], stretch.levels[hi][side]);
                    let count = stations.len() - 1;
                    let ordered = |k: usize| {
                        if up {
                            &stations[k]
                        } else {
                            &stations[count - k]
                        }
                    };
                    let wall_of = |s: &Station| axis.points[if side == 0 { s.a } else { s.b }];
                    let (narrow, wide) = (ordered(0), ordered(count));
                    let d0 = dist(narrow.centre, wall_of(narrow));
                    let d1 = if high > 0 {
                        dist(wide.centre, wall_of(wide)) * low as f64 / high as f64
                    } else {
                        0.0
                    };
                    let points: Vec<P2> = (0..=count)
                        .map(|k| {
                            let s = ordered(k);
                            let wall = wall_of(s);
                            let r = dist(wall, s.centre);
                            let t = k as f64 / count as f64;
                            let d = (1.0 - t) * d0 + t * d1;
                            if r > 0.0 {
                                add(wall, scale(sub(s.centre, wall), (d / r).min(1.0)))
                            } else {
                                wall
                            }
                        })
                        .collect();
                    edges.push_str(&line(&points));
                }
            }
            out.push_str(&format!(
                "<path d=\"{edges}\" fill=\"none\" stroke=\"#1971c2\" stroke-width=\"0.8\"/>\n"
            ));
            let middle = &stations[stations.len() / 2];
            let (x, y) = at(middle.centre);
            let label = match stretch.kind {
                Kind::Along => format!(
                    "{} × {}+{}",
                    stretch.cells[0], stretch.levels[0][0], stretch.levels[0][1]
                ),
                Kind::Across { .. } => format!("{} × {}", stretch.cells[0], stretch.cells[1]),
                Kind::Stem { .. } => format!("stem {}", stretch.cells[0]),
            };
            out.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" fill=\"{colour}\" stroke=\"white\" stroke-width=\"3\" paint-order=\"stroke\">{label}</text>\n",
                x + 4.0,
                y - 4.0
            ));
        }
        out.push_str("</svg>\n");
        out
    }
}

/// A quad mesh made of the blocks.
#[derive(Clone, Debug, Default)]
pub struct Grid {
    pub nodes: Vec<P2>,
    /// Counter-clockwise quads.
    pub cells: Vec<[usize; 4]>,
    /// The nodes before this one lie on the boundary and stay where they
    /// are; the others are free.
    pub free_from: usize,
    /// The stretch each cell belongs to.
    pub stretch: Vec<usize>,
    /// The blocks the cells were laid in.
    pub blocks: Vec<Block>,
}

/// Which block of its stretch a block is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Part {
    /// Beside the wall on the left of the centre line (a): between that
    /// wall and the centre line of an along stretch, or along that wall
    /// of an across stretch.
    WallA,
    /// The same beside the wall on the right (b).
    WallB,
    /// The block of an across stretch that has the centre line as its
    /// diagonal.
    Kite,
    /// A patch of the cross field: the only block of its stretch
    /// ([`super::patch_grid`]).
    Patch,
}

/// One block of a [`Grid`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Block {
    pub stretch: usize,
    pub part: Part,
    /// Its first cell among the cells of the grid. The cells follow
    /// column by column: the cell in column i and row j is
    /// `first + i * rows + j`.
    pub first: usize,
    /// The nodes on its sides: bottom and top from left to right, then
    /// left and right from bottom to top. A side has one node more than
    /// cells.
    pub sides: [Vec<usize>; 4],
}

impl Block {
    /// Its columns and its rows of cells.
    pub fn counts(&self) -> [usize; 2] {
        [self.sides[0].len() - 1, self.sides[2].len() - 1]
    }
}

/// What names a station for the nodes on it: a junction or rounded end
/// (one for all its branches), or a station of a branch.
type Key = (u8, usize, usize);

/// The stations of a stretch from its narrow end to its wide end (or in
/// the order of the branch), with the boundary beside them.
struct Local {
    centres: Vec<P2>,
    /// Per side and station: where the radius meets the wall.
    feet: [Vec<P2>; 2],
    /// Per side: the wall from the first station to the last, each point
    /// with whether it is a sharp corner.
    walls: [Vec<(P2, bool)>; 2],
    /// The length of the centre line up to each station.
    along: Vec<f64>,
}

/// Where the radii that end at `nodes` of a wall start on the centre line,
/// counted in stations: `feet` are the ends of the radii of the stations
/// on the wall, in its order, and `nodes` lie on the wall in its order
/// too. None when a node or a foot is not found on the wall.
fn stations_of(wall: &[(P2, bool)], feet: &[P2], nodes: &[P2]) -> Option<Vec<f64>> {
    let size = wall
        .windows(2)
        .map(|w| dist(w[0].0, w[1].0))
        .fold(0.0, f64::max);
    let tolerance = 1e-9 * size;
    // how far along the wall a point is, looked for from `from` on
    let place = |p: P2, from: usize, lengths: &[f64]| -> Option<(usize, f64)> {
        (from..wall.len() - 1).find_map(|i| {
            let (a, b) = (wall[i].0, wall[i + 1].0);
            let ab = sub(b, a);
            let l2 = dot(ab, ab);
            let t = if l2 > 0.0 {
                (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            (dist(p, add(a, scale(ab, t))) <= tolerance)
                .then(|| (i, lengths[i] + t * (lengths[i + 1] - lengths[i])))
        })
    };
    let mut lengths = vec![0.0];
    for w in wall.windows(2) {
        lengths.push(lengths[lengths.len() - 1] + dist(w[0].0, w[1].0));
    }
    let mut at_foot = Vec::with_capacity(feet.len());
    let mut from = 0;
    for &foot in feet {
        let (i, s) = place(foot, from, &lengths)?;
        from = i;
        at_foot.push(s);
    }
    let mut out = Vec::with_capacity(nodes.len());
    let mut from = 0;
    let mut k = 0;
    for &node in nodes {
        let (i, s) = place(node, from, &lengths)?;
        from = i;
        // the stations whose radii end before the node, and at it
        while k + 2 < at_foot.len() && at_foot[k + 1] < s {
            k += 1;
        }
        let mut last = k + 1;
        while last + 1 < at_foot.len() && at_foot[last + 1] <= s {
            last += 1;
        }
        let span = at_foot[k + 1] - at_foot[k];
        out.push(if at_foot[k + 1] <= s {
            // every radius from k + 1 to `last` ends at the node
            0.5 * ((k + 1) as f64 + last as f64)
        } else if span > 0.0 {
            k as f64 + ((s - at_foot[k]) / span).clamp(0.0, 1.0)
        } else {
            k as f64
        });
    }
    Some(out)
}

/// Places 0 ..= pieces along a run of pieces with these weights, `count`
/// equal shares of the whole weight apart.
fn spread(weights: &[f64], count: usize) -> Vec<f64> {
    let total: f64 = weights.iter().sum();
    let pieces = weights.len() as f64;
    if !(total.is_finite() && total > 0.0) {
        return (0..=count)
            .map(|i| pieces * i as f64 / count.max(1) as f64)
            .collect();
    }
    let mut out = Vec::with_capacity(count + 1);
    let (mut k, mut before) = (0usize, 0.0);
    for i in 0..=count {
        let target = total * i as f64 / count.max(1) as f64;
        while k + 1 < weights.len() && before + weights[k] < target {
            before += weights[k];
            k += 1;
        }
        let inside = if weights[k] > 0.0 {
            ((target - before) / weights[k]).clamp(0.0, 1.0)
        } else {
            0.0
        };
        out.push(k as f64 + inside);
    }
    if let Some(last) = out.last_mut() {
        *last = pieces;
    }
    out
}

struct Builder<'a> {
    layout: &'a Layout,
    size: &'a dyn Fn(P2) -> f64,
    nodes: Vec<P2>,
    held: Vec<bool>,
    cells: Vec<[usize; 4]>,
    stretch: Vec<usize>,
    blocks: Vec<Block>,
    /// Which block of the current stretch is laid next.
    part: Part,
    centres: HashMap<Key, usize>,
    walls: HashMap<usize, usize>,
    feet: HashMap<(Key, usize), usize>,
    radii: HashMap<(Key, usize), Vec<usize>>,
    current: usize,
}

impl Builder<'_> {
    fn key(&self, branch: usize, k: usize) -> Key {
        let b = &self.layout.axis.branches[branch];
        let tip = if k == 0 {
            Some(b.tips[0])
        } else if k + 1 == b.stations.len() {
            Some(b.tips[1])
        } else {
            None
        };
        match tip {
            Some(Tip::Junction(v) | Tip::Round(v)) => (0, v, 0),
            Some(Tip::Ring) => (1, branch, 0),
            _ => (1, branch, k),
        }
    }

    fn node(&mut self, p: P2, held: bool) -> usize {
        self.nodes.push(p);
        self.held.push(held);
        self.nodes.len() - 1
    }

    /// The node on a point of the boundary.
    fn wall(&mut self, point: usize) -> usize {
        if let Some(&v) = self.walls.get(&point) {
            return v;
        }
        let v = self.node(self.layout.axis.points[point], true);
        self.walls.insert(point, v);
        v
    }

    /// Shares of a line from `from` to `to` that divide it into n cells of
    /// the sizes asked along it.
    fn grades(&self, from: P2, to: P2, n: usize) -> Vec<f64> {
        let profile = profile(from, to, self.size);
        let total = profile[profile.len() - 1].1;
        let mut k = 0;
        (0..=n)
            .map(|i| {
                if i == n || !(total.is_finite() && total > 0.0) {
                    return i as f64 / n.max(1) as f64;
                }
                let target = total * i as f64 / n as f64;
                while k + 2 < profile.len() && profile[k + 1].1 < target {
                    k += 1;
                }
                let ((t0, c0), (t1, c1)) = (profile[k], profile[k + 1]);
                if c1 > c0 {
                    t0 + (t1 - t0) * ((target - c0) / (c1 - c0)).clamp(0.0, 1.0)
                } else {
                    t0
                }
            })
            .collect()
    }

    /// The node where the radius of a station meets a wall. The branches
    /// that meet at a junction share it.
    fn foot(&mut self, branch: usize, station: usize, side: usize) -> usize {
        let contact = self.layout.contacts[branch][side][station];
        if contact.shift == 0.0 {
            return self.wall(contact.point);
        }
        let key = (self.key(branch, station), contact.point);
        if let Some(&v) = self.feet.get(&key) {
            return v;
        }
        let v = self.node(place(&self.layout.axis, side, contact), true);
        self.feet.insert(key, v);
        v
    }

    /// The points that divide a line through points into cells of the
    /// sizes asked along it (the ends left out).
    fn divide(&self, points: &[P2], cells: usize) -> Result<Vec<P2>, Refusal> {
        let weights: Vec<f64> = points
            .windows(2)
            .map(|w| dist(w[0], w[1]) / (self.size)(scale(add(w[0], w[1]), 0.5)).max(1e-300))
            .collect();
        let total: f64 = weights.iter().sum();
        if !(total.is_finite() && total > 0.0) {
            return Err(Refusal::new(
                "a block would have a side of no length",
                points.first().copied(),
            ));
        }
        let places = spread(&weights, cells);
        Ok(places[1..cells.max(1)]
            .iter()
            .map(|&x| {
                let k = (x.floor().max(0.0) as usize).min(points.len() - 2);
                add(
                    points[k],
                    scale(
                        sub(points[k + 1], points[k]),
                        (x - k as f64).clamp(0.0, 1.0),
                    ),
                )
            })
            .collect())
    }

    /// The same along a wall, with a node on every sharp corner inside it.
    fn divide_wall(&self, wall: &[(P2, bool)], cells: usize) -> Result<Vec<P2>, Refusal> {
        let mut bounds = vec![0];
        bounds.extend((1..wall.len().saturating_sub(1)).filter(|&i| wall[i].1));
        bounds.push(wall.len() - 1);
        let parts: Vec<Vec<P2>> = bounds
            .windows(2)
            .map(|w| wall[w[0]..=w[1]].iter().map(|p| p.0).collect())
            .collect();
        let weights: Vec<f64> = parts
            .iter()
            .map(|part| {
                part.windows(2)
                    .map(|w| {
                        dist(w[0], w[1]) / (self.size)(scale(add(w[0], w[1]), 0.5)).max(1e-300)
                    })
                    .sum()
            })
            .collect();
        let total: f64 = weights.iter().sum();
        if cells < parts.len() || weights.iter().any(|w| !(w.is_finite() && *w > 0.0)) {
            return Err(Refusal::new(
                "a block would have a side of no length on the boundary",
                wall.first().map(|p| p.0),
            ));
        }
        // a cell at least between two corners, the rest by length
        let mut counts: Vec<usize> = weights
            .iter()
            .map(|w| ((cells as f64 * w / total).round() as usize).max(1))
            .collect();
        loop {
            let sum: usize = counts.iter().sum();
            let pick = |best: &dyn Fn(usize, usize) -> bool| {
                let mut at: Option<usize> = None;
                for i in 0..counts.len() {
                    if at.is_none_or(|j| best(i, j)) {
                        at = Some(i);
                    }
                }
                at
            };
            if sum < cells {
                // the part whose cells are the longest
                let longest =
                    pick(&|i, j| weights[i] / counts[i] as f64 > weights[j] / counts[j] as f64);
                if let Some(i) = longest {
                    counts[i] += 1;
                }
            } else if sum > cells {
                let shortest = pick(&|i, j| {
                    counts[i] > 1
                        && (counts[j] == 1
                            || weights[i] / (counts[i] as f64) < weights[j] / counts[j] as f64)
                });
                if let Some(i) = shortest {
                    counts[i] -= 1;
                }
            } else {
                break;
            }
        }
        let mut out = Vec::with_capacity(cells.saturating_sub(1));
        for (i, part) in parts.iter().enumerate() {
            out.extend(self.divide(part, counts[i])?);
            if i + 1 < parts.len() {
                out.push(part[part.len() - 1]);
            }
        }
        Ok(out)
    }

    /// The nodes on a radius, from the wall node `contact` to the centre
    /// line.
    fn radius(
        &mut self,
        key: Key,
        contact: usize,
        centre: P2,
        n: usize,
    ) -> Result<Vec<usize>, Refusal> {
        if let Some(line) = self.radii.get(&(key, contact)) {
            if line.len() != n + 1 {
                return Err(Refusal::new(
                    "two blocks ask for different numbers of cells on one radius",
                    Some(centre),
                ));
            }
            return Ok(line.clone());
        }
        let wall = contact;
        let line = if n == 0 {
            self.centres.entry(key).or_insert(wall);
            vec![wall]
        } else {
            let top = match self.centres.get(&key) {
                Some(&v) => v,
                None => {
                    let v = self.node(centre, false);
                    self.centres.insert(key, v);
                    v
                }
            };
            let from = self.nodes[wall];
            let to = self.nodes[top];
            let grades = self.grades(from, to, n);
            let mut line = vec![wall];
            for g in &grades[1..n] {
                let v = self.node(add(from, scale(sub(to, from), *g)), false);
                line.push(v);
            }
            line.push(top);
            line
        };
        self.radii.insert((key, contact), line.clone());
        Ok(line)
    }

    /// New nodes at points between two given end nodes.
    fn line(&mut self, first: usize, points: &[P2], last: usize, held: bool) -> Vec<usize> {
        let mut line = vec![first];
        for &p in points {
            let v = self.node(p, held);
            line.push(v);
        }
        line.push(last);
        line
    }

    /// The cells of a block from the nodes on its four sides: `bottom` and
    /// `top` from left to right, `left` and `right` from bottom to top.
    /// The nodes inside are put by transfinite interpolation.
    fn block(
        &mut self,
        bottom: &[usize],
        top: &[usize],
        left: &[usize],
        right: &[usize],
    ) -> Result<(), Refusal> {
        let (ni, nj) = (bottom.len() - 1, left.len() - 1);
        if top.len() != ni + 1
            || right.len() != nj + 1
            || bottom[0] != left[0]
            || bottom[ni] != right[0]
            || top[0] != left[nj]
            || top[ni] != right[nj]
        {
            return Err(Refusal::new(
                "the sides of a block do not fit together",
                bottom.first().map(|&v| self.nodes[v]),
            ));
        }
        if ni == 0 || nj == 0 {
            return Ok(());
        }
        let p = |b: &Builder, v: usize| b.nodes[v];
        let corners = [
            p(self, bottom[0]),
            p(self, bottom[ni]),
            p(self, top[0]),
            p(self, top[ni]),
        ];
        // where each node of a side lies along it, 0 to 1: the nodes inside
        // follow the grading of the sides (Soni 1985), not their numbers
        let shares = |b: &Builder, side: &[usize]| -> Vec<f64> {
            let mut at = vec![0.0];
            for w in side.windows(2) {
                at.push(at[at.len() - 1] + dist(p(b, w[0]), p(b, w[1])));
            }
            let total = at[at.len() - 1];
            let count = (side.len() - 1) as f64;
            at.iter()
                .enumerate()
                .map(|(i, x)| {
                    if total > 0.0 {
                        x / total
                    } else {
                        i as f64 / count
                    }
                })
                .collect()
        };
        let (sb, st, sl, sr) = (
            shares(self, bottom),
            shares(self, top),
            shares(self, left),
            shares(self, right),
        );
        let mut grid = vec![vec![0usize; nj + 1]; ni + 1];
        for (i, column) in grid.iter_mut().enumerate() {
            column[0] = bottom[i];
            column[nj] = top[i];
        }
        grid[0].copy_from_slice(left);
        grid[ni].copy_from_slice(right);
        for i in 1..ni {
            for j in 1..nj {
                let shrink = 1.0 - (st[i] - sb[i]) * (sr[j] - sl[j]);
                let (u, v) = if shrink.abs() > 1e-12 {
                    (
                        (sb[i] + sl[j] * (st[i] - sb[i])) / shrink,
                        (sl[j] + sb[i] * (sr[j] - sl[j])) / shrink,
                    )
                } else {
                    (i as f64 / ni as f64, j as f64 / nj as f64)
                };
                let (b, t, l, r) = (
                    p(self, bottom[i]),
                    p(self, top[i]),
                    p(self, left[j]),
                    p(self, right[j]),
                );
                let mut q = [0.0; 2];
                for k in 0..2 {
                    q[k] = (1.0 - v) * b[k] + v * t[k] + (1.0 - u) * l[k] + u * r[k]
                        - ((1.0 - u) * (1.0 - v) * corners[0][k]
                            + u * (1.0 - v) * corners[1][k]
                            + (1.0 - u) * v * corners[2][k]
                            + u * v * corners[3][k]);
                }
                grid[i][j] = self.node(q, false);
            }
        }
        let first = self.cells.len();
        let mut area = 0.0;
        for i in 0..ni {
            for j in 0..nj {
                let cell = [
                    grid[i][j],
                    grid[i + 1][j],
                    grid[i + 1][j + 1],
                    grid[i][j + 1],
                ];
                let q = cell.map(|v| self.nodes[v]);
                area += 0.5 * (cross(sub(q[2], q[0]), sub(q[3], q[1])));
                self.cells.push(cell);
                self.stretch.push(self.current);
            }
        }
        if area < 0.0 {
            for cell in &mut self.cells[first..] {
                cell.swap(1, 3);
            }
        }
        self.blocks.push(Block {
            stretch: self.current,
            part: self.part,
            first,
            sides: [bottom.to_vec(), top.to_vec(), left.to_vec(), right.to_vec()],
        });
        Ok(())
    }

    fn local(&self, stretch: &Stretch, reversed: bool) -> Local {
        let layout = self.layout;
        let stations = &layout.axis.branches[stretch.branch].stations[stretch.from..=stretch.to];
        let mut centres: Vec<P2> = stations.iter().map(|s| s.centre).collect();
        let mut feet: [Vec<P2>; 2] = [0, 1].map(|side| {
            (stretch.from..=stretch.to)
                .map(|k| place(&layout.axis, side, layout.contacts[stretch.branch][side][k]))
                .collect()
        });
        let mut walls: [Vec<(P2, bool)>; 2] =
            [0, 1].map(|side| layout.wall(stretch.branch, side, stretch.from, stretch.to));
        if reversed {
            centres.reverse();
            for side in 0..2 {
                feet[side].reverse();
                walls[side].reverse();
            }
        }
        let mut along = vec![0.0];
        for w in centres.windows(2) {
            along.push(along[along.len() - 1] + dist(w[0], w[1]));
        }
        Local {
            centres,
            feet,
            walls,
            along,
        }
    }

    fn stretch(&mut self, index: usize) -> Result<(), Refusal> {
        self.current = index;
        let stretch = self.layout.stretches[index].clone();
        let reversed = matches!(
            stretch.kind,
            Kind::Across { up: false } | Kind::Stem { up: false }
        );
        let local = self.local(&stretch, reversed);
        let pieces = local.centres.len() - 1;
        let (first, last) = if reversed {
            (stretch.to, stretch.from)
        } else {
            (stretch.from, stretch.to)
        };
        let ends = [first, last];
        let keys = [
            self.key(stretch.branch, first),
            self.key(stretch.branch, last),
        ];
        // levels[end][side] in the order of `local`
        let levels = if reversed {
            [stretch.levels[1], stretch.levels[0]]
        } else {
            stretch.levels
        };
        // the radii at the two ends: radius[end][side]
        let mut radius: [[Vec<usize>; 2]; 2] = Default::default();
        let stem = matches!(stretch.kind, Kind::Stem { .. });
        for end in 0..if stem { 1 } else { 2 } {
            let k = if end == 0 { 0 } else { pieces };
            for side in 0..2 {
                let foot = self.foot(stretch.branch, ends[end], side);
                radius[end][side] =
                    self.radius(keys[end], foot, local.centres[k], levels[end][side])?;
            }
        }
        match stretch.kind {
            Kind::Along => {
                let cells = stretch.cells[0];
                let wall_points = [
                    self.divide_wall(&local.walls[0], cells)?,
                    self.divide_wall(&local.walls[1], cells)?,
                ];
                // The nodes of the centre line lie where the radii of the
                // wall nodes on either side end, half way between the
                // two: the lines across the stretch follow its radii.
                let stations = [0, 1].map(|side| {
                    stations_of(&local.walls[side], &local.feet[side], &wall_points[side])
                });
                let centre_points = match stations {
                    [Some(a), Some(b)] => {
                        let mut out = Vec::with_capacity(a.len());
                        let mut before = 0.0f64;
                        let last = pieces as f64;
                        for (j, (sa, sb)) in a.iter().zip(&b).enumerate() {
                            // in order, and room for the nodes that follow
                            let left = (a.len() - j) as f64;
                            let least = before + 1e-3 * (last - before) / (left + 1.0);
                            let most = last - 1e-3 * (last - before) * left / (left + 1.0);
                            let at = (0.5 * (sa + sb)).clamp(least, most.max(least));
                            before = at;
                            let k = (at.floor() as usize).min(pieces - 1);
                            let (from, to) = (local.centres[k], local.centres[k + 1]);
                            out.push(add(from, scale(sub(to, from), at - k as f64)));
                        }
                        out
                    }
                    _ => self.divide(&local.centres, cells)?,
                };
                let top_first = radius[0][0][radius[0][0].len() - 1];
                let top_last = radius[1][0][radius[1][0].len() - 1];
                let top = self.line(top_first, &centre_points, top_last, false);
                for (side, points) in wall_points.iter().enumerate() {
                    let bottom = self.line(radius[0][side][0], points, radius[1][side][0], true);
                    self.part = if side == 0 { Part::WallA } else { Part::WallB };
                    self.block(&bottom, &top, &radius[0][side], &radius[1][side])?;
                }
            }
            Kind::Stem { .. } => {
                // the centre line from the narrow end to the junction, and
                // with the radius at the narrow end the radius of the
                // junction on either side
                let cells = stretch.cells[0];
                if cells == 0 || stretch.cells[1] != cells {
                    return Err(Refusal::new(
                        "the cells along a stem do not fit",
                        Some(local.centres[0]),
                    ));
                }
                let centre = radius[0][0][radius[0][0].len() - 1];
                let top = match self.centres.get(&keys[1]) {
                    Some(&v) => v,
                    None => {
                        let v = self.node(local.centres[pieces], false);
                        self.centres.insert(keys[1], v);
                        v
                    }
                };
                let points = self.divide(&local.centres, cells)?;
                let line = self.line(centre, &points, top, false);
                for side in 0..2 {
                    let foot = radius[0][side][0];
                    let contact = self.layout.contacts[stretch.branch][side][ends[1]];
                    if contact.shift != 0.0 {
                        self.feet.insert((keys[1], contact.point), foot);
                    }
                    let mut whole = radius[0][side].clone();
                    whole.extend(&line[1..]);
                    if self.radii.insert((keys[1], foot), whole).is_some() {
                        return Err(Refusal::new(
                            "two stems share a radius at a junction",
                            Some(local.centres[pieces]),
                        ));
                    }
                }
            }
            Kind::Across { .. } => {
                let centre = radius[0][0][radius[0][0].len() - 1];
                let mut edge: [Vec<usize>; 2] = Default::default();
                for side in 0..2 {
                    let cells = stretch.cells[side];
                    let (low, high) = (levels[0][side], levels[1][side]);
                    if cells == 0 || high < low {
                        return Err(Refusal::new(
                            "an across stretch has no cells along a wall",
                            Some(local.centres[0]),
                        ));
                    }
                    let wall_points = self.divide_wall(&local.walls[side], cells)?;
                    let bottom =
                        self.line(radius[0][side][0], &wall_points, radius[1][side][0], true);
                    if low == 0 {
                        edge[side] = bottom;
                        continue;
                    }
                    // the line beside the wall at the height of the radius
                    // of the narrow end
                    let at_wide = self.nodes[radius[1][side][low]];
                    let wall_wide = self.nodes[radius[1][side][0]];
                    let (d0, d1) = (
                        dist(local.centres[0], local.feet[side][0]),
                        dist(at_wide, wall_wide),
                    );
                    let total = local.along[pieces];
                    let beside: Vec<P2> = (0..=pieces)
                        .map(|k| {
                            let (wall, top) = (local.feet[side][k], local.centres[k]);
                            let r = dist(wall, top);
                            let t = if total > 0.0 {
                                local.along[k] / total
                            } else {
                                k as f64 / pieces as f64
                            };
                            let d = (1.0 - t) * d0 + t * d1;
                            if r > 0.0 {
                                add(wall, scale(sub(top, wall), (d / r).min(1.0)))
                            } else {
                                wall
                            }
                        })
                        .collect();
                    let edge_points = self.divide(&beside, cells)?;
                    edge[side] = self.line(centre, &edge_points, radius[1][side][low], false);
                    self.part = if side == 0 { Part::WallA } else { Part::WallB };
                    self.block(
                        &bottom,
                        &edge[side],
                        &radius[0][side],
                        &radius[1][side][..=low],
                    )?;
                }
                // the kite: from the centre of the narrow end to the
                // centre of the wide end
                let (low_a, low_b) = (levels[0][0], levels[0][1]);
                self.part = Part::Kite;
                self.block(
                    &edge[0],
                    &radius[1][1][low_b..],
                    &edge[1],
                    &radius[1][0][low_a..],
                )?;
            }
        }
        Ok(())
    }
}

/// A place that [`Layout::grid_where_possible`] leaves without blocks.
#[derive(Clone, Debug, PartialEq)]
pub struct Left {
    /// The stretch that has no blocks; none for a place that no stretch
    /// covers.
    pub stretch: Option<usize>,
    pub why: Refusal,
}

impl Layout {
    /// The quad mesh of the blocks, before any smoothing: the nodes on the
    /// boundary and on the radii at the ends of the stretches are shared,
    /// the inside of every block is interpolated from its sides. Refused
    /// as a whole when one stretch cannot be built.
    pub fn grid(&self, size: &dyn Fn(P2) -> f64) -> Result<Grid, Refusal> {
        let (grid, left) = self.grid_where_possible(size);
        match left.into_iter().next() {
            Some(first) => Err(first.why),
            None => Ok(grid),
        }
    }

    /// The stretches that lie against the line of a stem: those with an
    /// end at the junction the stem runs to.
    fn beside_stem(&self, stem: usize) -> Vec<usize> {
        let stretch = &self.stretches[stem];
        let Kind::Stem { up } = stretch.kind else {
            return Vec::new();
        };
        let Tip::Junction(vertex) = self.axis.branches[stretch.branch].tips[usize::from(up)] else {
            return Vec::new();
        };
        let mut out = Vec::new();
        for (index, other) in self.stretches.iter().enumerate() {
            if index == stem {
                continue;
            }
            let branch = &self.axis.branches[other.branch];
            let last = branch.stations.len() - 1;
            let at_junction = (other.from == 0 && branch.tips[0] == Tip::Junction(vertex))
                || (other.to == last && branch.tips[1] == Tip::Junction(vertex));
            if at_junction {
                out.push(index);
            }
        }
        out
    }

    /// The grid of [`Layout::grid`] with every stretch that can be built,
    /// and what is left without blocks: a stretch that cannot be built,
    /// the stretches that lie against a stem that cannot be built, and a
    /// rounded end. The blocks beside such a place end at their own sides;
    /// what lies between them is for another mesher to fill.
    pub fn grid_where_possible(&self, size: &dyn Fn(P2) -> f64) -> (Grid, Vec<Left>) {
        let mut builder = Builder {
            layout: self,
            size,
            nodes: Vec::new(),
            held: Vec::new(),
            cells: Vec::new(),
            stretch: Vec::new(),
            blocks: Vec::new(),
            part: Part::WallA,
            centres: HashMap::new(),
            walls: HashMap::new(),
            feet: HashMap::new(),
            radii: HashMap::new(),
            current: 0,
        };
        let mut left: Vec<Left> = Vec::new();
        for branch in &self.axis.branches {
            if let Some(Tip::Round(v)) = branch.tips.iter().find(|tip| matches!(tip, Tip::Round(_)))
            {
                left.push(Left {
                    stretch: None,
                    why: Refusal::new(
                        "a rounded end of the region has no blocks yet",
                        Some(self.axis.vertices[*v].centre),
                    ),
                });
            }
        }
        let mut skip = vec![false; self.stretches.len()];
        // the stems first: the blocks beside them lie against their lines
        for stems in [true, false] {
            for (index, stretch) in self.stretches.iter().enumerate() {
                if matches!(stretch.kind, Kind::Stem { .. }) != stems || skip[index] {
                    continue;
                }
                let built = builder.cells.len();
                let blocks = builder.blocks.len();
                let Err(why) = builder.stretch(index) else {
                    continue;
                };
                builder.cells.truncate(built);
                builder.stretch.truncate(built);
                builder.blocks.truncate(blocks);
                skip[index] = true;
                let at = why.at;
                left.push(Left {
                    stretch: Some(index),
                    why,
                });
                for other in self.beside_stem(index) {
                    if !std::mem::replace(&mut skip[other], true) {
                        left.push(Left {
                            stretch: Some(other),
                            why: Refusal::new(
                                "the blocks lie against a stem that cannot be built",
                                at,
                            ),
                        });
                    }
                }
            }
        }
        // the nodes on the boundary first
        let mut order: Vec<usize> = (0..builder.nodes.len()).collect();
        order.sort_by_key(|&v| !builder.held[v]);
        let mut new_of = vec![0usize; order.len()];
        for (new, &old) in order.iter().enumerate() {
            new_of[old] = new;
        }
        let mut grid = Grid {
            nodes: order.iter().map(|&v| builder.nodes[v]).collect(),
            cells: builder.cells.iter().map(|c| c.map(|v| new_of[v])).collect(),
            free_from: builder.held.iter().filter(|&&h| h).count(),
            stretch: builder.stretch,
            blocks: builder
                .blocks
                .into_iter()
                .map(|mut block| {
                    for v in block.sides.iter_mut().flatten() {
                        *v = new_of[*v];
                    }
                    block
                })
                .collect(),
        };
        if left.iter().any(|l| l.stretch.is_some()) {
            // the nodes of what was not built
            grid.without(&skip);
        }
        (grid, left)
    }

    /// The area of the region.
    pub fn area(&self) -> f64 {
        let axis = &self.axis;
        0.5 * (0..axis.points.len())
            .map(|i| cross(axis.points[i], axis.points[axis.next[i]]))
            .sum::<f64>()
    }

    /// The fewest inner nodes with another number of cells than four that
    /// any quad mesh of the region has: from the number of its loops and
    /// the cells its sharp corners take.
    pub fn least_irregular(&self) -> usize {
        let axis = &self.axis;
        let mut seen = vec![false; axis.points.len()];
        let mut loops = 0i64;
        let mut corners = 0i64;
        for start in 0..axis.points.len() {
            if seen[start] {
                continue;
            }
            loops += 1;
            let mut at = start;
            while !seen[at] {
                seen[at] = true;
                let turn = axis.turn[at];
                if turn.abs() > 30f64.to_radians() {
                    let inside = std::f64::consts::PI - turn;
                    let cells = (inside / std::f64::consts::FRAC_PI_2)
                        .round()
                        .clamp(1.0, 4.0) as i64;
                    corners += 2 - cells;
                }
                at = axis.next[at];
            }
        }
        (4 * (2 - loops) - corners).unsigned_abs() as usize
    }
}

impl Grid {
    /// Take out the cells of the stretches marked in `out`, and the nodes
    /// that no cell is left at. The order of the nodes stays.
    pub fn without(&mut self, out: &[bool]) {
        let mut cells = Vec::with_capacity(self.cells.len());
        let mut stretch = Vec::with_capacity(self.cells.len());
        let gone = |of: usize| out.get(of).copied().unwrap_or(false);
        // where a cell that stays is among the cells that stay
        let mut cell_of = Vec::with_capacity(self.cells.len());
        for (cell, &of) in self.cells.iter().zip(&self.stretch) {
            cell_of.push(cells.len());
            if !gone(of) {
                cells.push(*cell);
                stretch.push(of);
            }
        }
        self.blocks.retain(|block| !gone(block.stretch));
        let mut used = vec![false; self.nodes.len()];
        for cell in &cells {
            for &v in cell {
                used[v] = true;
            }
        }
        let mut new_of = vec![usize::MAX; self.nodes.len()];
        let mut nodes = Vec::with_capacity(self.nodes.len());
        let mut free_from = 0;
        for (v, &p) in self.nodes.iter().enumerate() {
            if used[v] {
                new_of[v] = nodes.len();
                nodes.push(p);
                if v < self.free_from {
                    free_from += 1;
                }
            }
        }
        for cell in &mut cells {
            *cell = cell.map(|v| new_of[v]);
        }
        for block in &mut self.blocks {
            block.first = cell_of[block.first];
            for v in block.sides.iter_mut().flatten() {
                *v = new_of[*v];
            }
        }
        self.nodes = nodes;
        self.cells = cells;
        self.stretch = stretch;
        self.free_from = free_from;
    }

    /// The area the cells cover.
    pub fn area(&self) -> f64 {
        self.cells
            .iter()
            .map(|c| {
                let q = c.map(|v| self.nodes[v]);
                0.5 * cross(sub(q[2], q[0]), sub(q[3], q[1]))
            })
            .sum()
    }

    /// The least scaled Jacobian of a cell, and the number of cells below
    /// a limit.
    pub fn least(&self, limit: f64) -> (f64, usize) {
        let mut least = f64::INFINITY;
        let mut below = 0;
        for c in &self.cells {
            let q = c.map(|v| self.nodes[v]);
            let sj = super::quality::scaled_jacobian(&q);
            least = least.min(sj);
            if sj < limit {
                below += 1;
            }
        }
        (least, below)
    }

    /// Inner nodes where three, five or another number of cells meet.
    pub fn irregular(&self) -> [usize; 3] {
        let mut cells = vec![0usize; self.nodes.len()];
        for c in &self.cells {
            for &v in c {
                cells[v] += 1;
            }
        }
        let mut out = [0; 3];
        for &n in &cells[self.free_from..] {
            match n {
                4 | 0 => {}
                3 => out[0] += 1,
                5 => out[1] += 1,
                _ => out[2] += 1,
            }
        }
        out
    }

    /// Smooth the free nodes without folding a cell (`relax`).
    pub fn smooth(&mut self, iterations: usize) -> super::relax::Relaxed {
        let cells: Vec<Vec<usize>> = self.cells.iter().map(|c| c.to_vec()).collect();
        super::relax::relax(&mut self.nodes, &cells, self.free_from, iterations)
    }

    /// A picture of the cells.
    pub fn svg(&self, width: f64) -> String {
        let mut min = [f64::INFINITY; 2];
        let mut max = [f64::NEG_INFINITY; 2];
        for p in &self.nodes {
            for k in 0..2 {
                min[k] = min[k].min(p[k]);
                max[k] = max[k].max(p[k]);
            }
        }
        let s = width / (max[0] - min[0]).max(1e-300);
        let height = (max[1] - min[1]) * s;
        let mut out = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
        );
        let palette = [
            "#e7f5ff", "#fff3bf", "#d3f9d8", "#ffe3e3", "#f3d9fa", "#e5dbff",
        ];
        let mut paths: Vec<String> = vec![String::new(); palette.len() + 1];
        for (c, &stretch) in self.cells.iter().zip(&self.stretch) {
            let q = c.map(|v| self.nodes[v]);
            let poor = super::quality::scaled_jacobian(&q) < super::quality::KEPT;
            let path = if poor {
                &mut paths[palette.len()]
            } else {
                &mut paths[stretch % palette.len()]
            };
            for (i, p) in q.iter().enumerate() {
                let (x, y) = ((p[0] - min[0]) * s, (max[1] - p[1]) * s);
                path.push_str(&format!("{}{x:.2},{y:.2}", if i == 0 { "M" } else { "L" }));
            }
            path.push('Z');
        }
        for (i, path) in paths.iter().enumerate() {
            let fill = if i == palette.len() {
                "#fa5252"
            } else {
                palette[i]
            };
            out.push_str(&format!(
                "<path fill=\"{fill}\" stroke=\"#495057\" stroke-width=\"0.35\" stroke-linejoin=\"round\" d=\"{path}\"/>\n"
            ));
        }
        out.push_str("</svg>\n");
        out
    }
}

/// The blocks of what the wall layers of an outline leave, and their
/// grid before smoothing.
pub fn inside(
    outline: &super::Outline,
    options: &super::Options,
) -> Result<(Layout, Result<Grid, Refusal>), Refusal> {
    let (axis, field) = super::centreline::inside_with_field(outline, options)?;
    let layout = Layout::of(axis, &|p| field.at(p));
    let grid = layout.grid(&|p| field.at(p));
    Ok((layout, grid))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keep: the cells on a radius are counted from the sizes all along it.
    /// Next to a wall the size grows by a factor per cell, so one over the
    /// size falls from 2,000 to 1 on this line; a rule on three points (the
    /// first version) counts 1,500 cells instead of 37, and with counts
    /// that far off the kites behind an airfoil fold. The test of the six
    /// outlines shows that only as a poor cell.
    #[test]
    fn the_cells_on_a_graded_radius_are_counted_exactly() {
        let (first, growth, length) = (0.0005, 0.2, 4.5);
        let size = |p: P2| first + growth * p[0];
        let exact = (1.0 + growth * length / first).ln() / growth;
        let cells = cells_on([0.0, 0.0], [length, 0.0], &size);
        assert!(
            (cells / exact - 1.0).abs() < 0.02,
            "{cells} against {exact}"
        );
    }

    /// Keep: on a straight wall the foot of a radius is the true foot of
    /// its centre, between the points of the wall. A foot that steps from
    /// point to point leaves blocks with a side of no length where a short
    /// stretch stays on one point (the vane tails of the channel).
    #[test]
    fn the_foot_of_a_radius_moves_steadily_along_a_straight_wall() {
        let points = vec![
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
            [3.0, 0.0],
            [3.0, 3.0],
            [0.0, 3.0],
        ];
        let n = points.len();
        let axis = Axis {
            next: (0..n).map(|i| (i + 1) % n).collect(),
            previous: (0..n).map(|i| (i + n - 1) % n).collect(),
            turn: vec![0.0; n],
            sharp: vec![false; n],
            pinned: vec![false; n],
            points,
            ..Axis::default()
        };
        assert!((share(&axis, 1, [1.3, 0.5]) - 0.3).abs() < 1e-12);
        assert!((share(&axis, 2, [1.6, 0.5]) + 0.4).abs() < 1e-12);
        assert_eq!(share(&axis, 2, [2.0, 0.5]), 0.0);
    }
}
