//! The centre lines of a region: its medial axis, with the two points of
//! the boundary that every point of it is nearest to (PL-19).
//!
//! The blocks of an all-quad mesh are laid along these lines (Cheny,
//! Corman, Ledoux, Ray and Sokolov, "Planar quad meshing with guarantees",
//! 2026; `research/mesher-2d.md`). This module finds them; the blocks are
//! made elsewhere.
//!
//! Method, as in section 3 of that paper and derived here in its details:
//!
//! 1. The loops round the region are divided into short pieces, and the
//!    points are triangulated (constrained Delaunay, `crate::planar`).
//!    Every triangle inside the region has its corners on the boundary, so
//!    its circumcircle touches the boundary three times and its centre is
//!    a point of the centre lines; two triangles that share an edge give a
//!    piece of a centre line, and the shared edge joins the two boundary
//!    points that piece lies between.
//! 2. Triangles are gathered into groups that stand for one point of the
//!    centre lines: neighbours with one circumcircle (four or more points
//!    on a circle, as on an arc of the boundary), a group at the end of a
//!    line whose points lie on the circle of its neighbour within a
//!    tolerance (a boundary that is nearly an arc), and the lines that run
//!    into a corner too blunt to get a cell of its own.
//! 3. A group with one neighbour is an end (a sharp corner or the centre
//!    of a rounded end), one with two lies on a branch, one with three or
//!    more is a junction. Branches are followed from end to end; every
//!    edge crossed gives a station: the point of the centre line, the two
//!    boundary points beside it, the radius and the angle between the two
//!    radii.
//!
//! The paper moves boundary points to make nearly round ends round; here
//! the points stay and only the grouping uses the tolerance, since the
//! mesh is put on the true boundary afterwards.

use std::collections::HashMap;
use std::f64::consts::PI;

use super::size::inside_polygon;
use super::{P2, Refusal, add, cross, dist, dot, scale, sub};
use crate::planar::{CORNERS, Cdt, NONE, Refused, circumcircle};

/// The medial angle from which the centre line runs along the edges of
/// the quads; below it, along their diagonals (section 4.2 of the paper).
pub const ALONG: f64 = 0.75 * PI;

/// How the centre lines are found.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// A point of a loop where the loop turns by more than this (radians)
    /// is a sharp corner.
    pub corner: f64,
    /// A convex corner that turns by less than this gets no cell of its
    /// own (two cells meet there), so no centre line runs into it.
    pub blunt: f64,
    /// A group at the end of a line is taken into its neighbour when its
    /// points lie on the neighbour's circle within this share of the
    /// spacing there.
    pub round: f64,
    /// Pieces per spacing the loops are divided into.
    pub pieces: f64,
    /// A rounded end whose arc spans less than this angle is no end: the
    /// cells follow the wall round it, and no centre line runs into it.
    pub cap: f64,
    /// A line between two junctions that is shorter than this share of
    /// the spacing there is no line: the two are one junction. A block
    /// along it would be thinner than a cell.
    pub short: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            corner: 20f64.to_radians(),
            blunt: 45f64.to_radians(),
            round: 0.05,
            pieces: 4.0,
            cap: 100f64.to_radians(),
            short: 1.0,
        }
    }
}

/// What a branch ends at.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tip {
    /// A sharp corner of the boundary (the point).
    Corner(usize),
    /// The centre of a rounded end (a vertex with one branch).
    Round(usize),
    /// Where three or more branches meet (a vertex).
    Junction(usize),
    /// The branch is closed: it ends where it starts.
    Ring,
}

/// A point of a centre line and the boundary points beside it: `a` on the
/// left of the direction of the branch, `b` on the right.
#[derive(Clone, Copy, Debug)]
pub struct Station {
    pub centre: P2,
    pub a: usize,
    pub b: usize,
    pub radius: f64,
    /// The angle between the two radii, 0 to π.
    pub angle: f64,
    /// The length of the branch up to here.
    pub along: f64,
}

/// A centre line from one tip to the other.
#[derive(Clone, Debug)]
pub struct Branch {
    pub stations: Vec<Station>,
    pub tips: [Tip; 2],
}

/// A point of the centre lines that is no ordinary point of a branch.
#[derive(Clone, Debug)]
pub struct Vertex {
    pub centre: P2,
    pub radius: f64,
    /// The boundary points its circle touches.
    pub contacts: Vec<usize>,
    /// The branches that end here.
    pub branches: Vec<usize>,
}

/// What the caller knows about the points of the loops, by loop and
/// point; a loop or a point left out has no mark.
#[derive(Clone, Debug, Default)]
pub struct Marks {
    /// The sharp corners. Left empty, a point is a sharp corner where the
    /// loop turns by more than the corner angle; a loop of straight
    /// pieces along a curved wall has no corners, whatever its turns.
    pub sharp: Vec<Vec<bool>>,
    /// The points a mesh must have a node at though they are no corners.
    pub pinned: Vec<Vec<bool>>,
}

/// The centre lines of a region.
#[derive(Clone, Debug, Default)]
pub struct Axis {
    /// The points on the boundary, loop after loop.
    pub points: Vec<P2>,
    /// The next and the previous point of its loop, the region on the left.
    pub next: Vec<usize>,
    pub previous: Vec<usize>,
    /// The turn of the loop at each point (radians, left positive); 0 at a
    /// point put on an edge.
    pub turn: Vec<f64>,
    /// Whether the point is a sharp corner (the loop turns there by more
    /// than the corner angle, or the caller said so): a mesh has a node
    /// there.
    pub sharp: Vec<bool>,
    /// Whether a mesh must have a node at the point though the loop does
    /// not turn there (where two boundaries meet on a smooth wall, at
    /// the first and the last column of a fan of wall layers).
    pub pinned: Vec<bool>,
    pub vertices: Vec<Vertex>,
    pub branches: Vec<Branch>,
}

struct Triangle {
    cdt: usize,
    points: [usize; 3],
    centre: P2,
    radius: f64,
}

/// An edge between two triangles of different groups, seen from one side:
/// the triangle, its edge, and the triangle across.
#[derive(Clone, Copy)]
struct Door {
    triangle: usize,
    edge: usize,
    across: usize,
}

struct Groups {
    parent: Vec<usize>,
    members: Vec<Vec<usize>>,
    circle: Vec<(P2, f64)>,
}

impl Groups {
    fn root(&self, mut i: usize) -> usize {
        while self.parent[i] != i {
            i = self.parent[i];
        }
        i
    }

    /// Take the group of `from` into the group of `into`, which keeps its
    /// circle.
    fn join(&mut self, from: usize, into: usize) {
        let (from, into) = (self.root(from), self.root(into));
        if from == into {
            return;
        }
        let moved = std::mem::take(&mut self.members[from]);
        self.members[into].extend(moved);
        self.parent[from] = into;
    }
}

/// The centre lines of what the wall layers of an outline leave: the
/// region the blocks of the inside are laid in.
pub fn inside(outline: &super::Outline, options: &super::Options) -> Result<Axis, Refusal> {
    inside_with_field(outline, options).map(|(axis, _)| axis)
}

/// [`inside`] with the cell sizes of that region.
pub(crate) fn inside_with_field(
    outline: &super::Outline,
    options: &super::Options,
) -> Result<(Axis, super::size::SizeField), Refusal> {
    let prepared = super::outline::prepare(outline)?;
    let firsts: Vec<Option<f64>> = options.layers.iter().map(|s| s.map(|s| s.first)).collect();
    let fan = super::layers::Fan {
        sector: [10f64.to_radians(), 15f64.to_radians()],
        keep_narrowest: false,
    };
    let (layered, field) = super::rings(&prepared, options, &firsts, 1.0, fan)?;
    let loops: Vec<Vec<P2>> = layered
        .core
        .iter()
        .map(|ring| ring.iter().map(|&v| layered.nodes[v]).collect())
        .collect();
    let axis = Axis::of(&loops, &|p| field.at(p), &Options::default())?;
    Ok((axis, field))
}

fn angle_between(u: P2, v: P2) -> f64 {
    let (lu, lv) = (dot(u, u).sqrt(), dot(v, v).sqrt());
    if lu <= 0.0 || lv <= 0.0 {
        return PI;
    }
    (dot(u, v) / (lu * lv)).clamp(-1.0, 1.0).acos()
}

impl Axis {
    /// The centre lines of the region inside `loops` (the region on the
    /// left of each loop: the outer loop counter-clockwise, holes
    /// clockwise). `spacing` is the size of the cells wanted at a point;
    /// the loops are divided into pieces a fraction of it long.
    pub fn of(
        loops: &[Vec<P2>],
        spacing: &dyn Fn(P2) -> f64,
        options: &Options,
    ) -> Result<Self, Refusal> {
        Self::of_marked(loops, &Marks::default(), spacing, options)
    }

    /// [`Axis::of`] with what the caller knows about the points of the
    /// loops.
    pub fn of_marked(
        loops: &[Vec<P2>],
        marks: &Marks,
        spacing: &dyn Fn(P2) -> f64,
        options: &Options,
    ) -> Result<Self, Refusal> {
        let mark = |of: &[Vec<bool>], ring: usize, point: usize| {
            of.get(ring)
                .and_then(|l| l.get(point))
                .copied()
                .unwrap_or(false)
        };
        let mut axis = Axis::default();
        for (index, ring) in loops.iter().enumerate() {
            let n = ring.len();
            if n < 3 {
                continue;
            }
            let first = axis.points.len();
            for i in 0..n {
                let (before, p, after) = (ring[(i + n - 1) % n], ring[i], ring[(i + 1) % n]);
                let (u, v) = (sub(p, before), sub(after, p));
                axis.points.push(p);
                axis.pinned.push(mark(&marks.pinned, index, i));
                let turn = cross(u, v).atan2(dot(u, v));
                axis.turn.push(turn);
                axis.sharp.push(if marks.sharp.is_empty() {
                    turn.abs() > options.corner
                } else {
                    mark(&marks.sharp, index, i)
                });
                let length = dist(p, after);
                let h = spacing(scale(add(p, after), 0.5)) / options.pieces;
                let parts = if h.is_finite() && h > 0.0 {
                    ((length / h).ceil() as usize).clamp(1, 100_000)
                } else {
                    1
                };
                for k in 1..parts {
                    let s = k as f64 / parts as f64;
                    axis.points.push(add(p, scale(sub(after, p), s)));
                    axis.pinned.push(false);
                    axis.turn.push(0.0);
                    axis.sharp.push(false);
                }
            }
            let last = axis.points.len();
            for i in first..last {
                axis.next.push(if i + 1 == last { first } else { i + 1 });
                axis.previous
                    .push(if i == first { last - 1 } else { i - 1 });
            }
        }
        if axis.points.len() < 3 {
            return Err(Refusal::new(
                "there is no region to find centre lines in",
                None,
            ));
        }
        let (triangles, doors) = axis.triangles(loops)?;
        if triangles.is_empty() {
            return Err(Refusal::new(
                "the region has no inside",
                axis.points.first().copied(),
            ));
        }
        let mut groups = Groups {
            parent: (0..triangles.len()).collect(),
            members: (0..triangles.len()).map(|i| vec![i]).collect(),
            circle: triangles.iter().map(|t| (t.centre, t.radius)).collect(),
        };
        // neighbours with one circle
        for (i, t) in triangles.iter().enumerate() {
            for door in &doors[i] {
                let o = &triangles[door.across];
                if dist(t.centre, o.centre) <= 1e-7 * (t.radius + o.radius) {
                    groups.join(i, door.across);
                }
            }
        }
        axis.absorb(&triangles, &doors, &mut groups, spacing, options);
        axis.trace(&triangles, &doors, &groups);
        Ok(axis)
    }

    /// The triangles inside the region and, for each, the edges it shares
    /// with other triangles.
    fn triangles(&self, loops: &[Vec<P2>]) -> Result<(Vec<Triangle>, Vec<Vec<Door>>), Refusal> {
        let mut min = [f64::INFINITY; 2];
        let mut max = [f64::NEG_INFINITY; 2];
        for p in &self.points {
            for k in 0..2 {
                min[k] = min[k].min(p[k]);
                max[k] = max[k].max(p[k]);
            }
        }
        let mut cdt = Cdt::new(min, max);
        let mut id = Vec::with_capacity(self.points.len());
        for &p in &self.points {
            match cdt.insert(p) {
                Ok(v) => id.push(v),
                Err(Refused::Duplicate(_)) => {
                    return Err(Refusal::new(
                        "two points of the boundary of the inside fall on one place",
                        Some(p),
                    ));
                }
                Err(_) => {
                    return Err(Refusal::new(
                        "a point of the boundary could not be placed",
                        Some(p),
                    ));
                }
            }
        }
        let mut point_of = vec![NONE; cdt.points.len()];
        for (i, &v) in id.iter().enumerate() {
            point_of[v] = i;
        }
        for i in 0..self.points.len() {
            cdt.constrain(id[i], id[self.next[i]]).map_err(|e| {
                Refusal::new(
                    format!("the boundary of the inside could not be kept as edges of the triangles ({e})"),
                    Some(self.points[i]),
                )
            })?;
        }
        cdt.make_delaunay();
        let regions = cdt.label_regions();
        let mut inside = vec![None; regions];
        let mut slot = vec![NONE; cdt.tris.len()];
        let mut triangles = Vec::new();
        for t in 0..cdt.tris.len() {
            let r = cdt.region[t];
            if !cdt.alive[t] || r >= regions || cdt.tris[t].iter().any(|&v| v < CORNERS) {
                continue;
            }
            let [a, b, c] = cdt.tris[t].map(|v| cdt.points[v]);
            let within = *inside[r].get_or_insert_with(|| {
                let centre = scale(add(add(a, b), c), 1.0 / 3.0);
                loops.iter().filter(|p| inside_polygon(p, centre)).count() % 2 == 1
            });
            if !within {
                continue;
            }
            let Some((centre, radius)) = circumcircle(a, b, c) else {
                continue;
            };
            slot[t] = triangles.len();
            triangles.push(Triangle {
                cdt: t,
                points: cdt.tris[t].map(|v| point_of[v]),
                centre,
                radius,
            });
        }
        let mut doors = Vec::with_capacity(triangles.len());
        for t in &triangles {
            let mut list = Vec::new();
            for edge in 0..3 {
                let [u, v] = cdt.edge(t.cdt, edge);
                let n = cdt.neighbour(t.cdt, edge);
                if cdt.is_constrained(u, v) || n == NONE || slot[n] == NONE {
                    continue;
                }
                list.push(Door {
                    triangle: slot[t.cdt],
                    edge,
                    across: slot[n],
                });
            }
            doors.push(list);
        }
        Ok((triangles, doors))
    }

    /// The doors of a group to other groups.
    fn doors_of(group: usize, doors: &[Vec<Door>], groups: &Groups) -> Vec<Door> {
        let mut out = Vec::new();
        for &t in &groups.members[group] {
            for door in &doors[t] {
                if groups.root(door.across) != group {
                    out.push(*door);
                }
            }
        }
        out
    }

    /// Whether a point is a sharp corner of the boundary.
    fn is_corner(&self, point: usize) -> bool {
        self.sharp[point]
    }

    /// Take groups at the end of a line into their neighbour: those whose
    /// points lie on its circle within the tolerance, and the lines that
    /// run into a blunt corner.
    fn absorb(
        &self,
        triangles: &[Triangle],
        doors: &[Vec<Door>],
        groups: &mut Groups,
        spacing: &dyn Fn(P2) -> f64,
        options: &Options,
    ) {
        // nearly round ends, from the tips inwards
        let mut queue: Vec<usize> = (0..triangles.len())
            .filter(|&g| groups.root(g) == g)
            .collect();
        while let Some(g) = queue.pop() {
            if groups.root(g) != g {
                continue;
            }
            let out = Self::doors_of(g, doors, groups);
            let [door] = out[..] else { continue };
            let host = groups.root(door.across);
            let (centre, radius) = groups.circle[host];
            let tolerance = options.round * spacing(centre);
            let t = &triangles[door.triangle];
            let shared = [t.points[(door.edge + 1) % 3], t.points[(door.edge + 2) % 3]];
            let fits = groups.members[g].iter().all(|&m| {
                triangles[m].points.iter().all(|&p| {
                    shared.contains(&p)
                        || (!self.is_corner(p)
                            && (dist(self.points[p], centre) - radius).abs() <= tolerance)
                })
            });
            if fits {
                groups.join(g, host);
                queue.push(host);
            }
        }
        // lines into blunt corners and into short rounded ends, taken into
        // the junction they leave
        loop {
            let mut changed = false;
            for g in 0..triangles.len() {
                if groups.root(g) != g {
                    continue;
                }
                let out = Self::doors_of(g, doors, groups);
                let [door] = out[..] else { continue };
                let t = &triangles[door.triangle];
                let tip = t.points[door.edge];
                let taken = if groups.members[g].len() == 1 && self.is_corner(tip) {
                    self.turn[tip] < options.blunt
                } else {
                    // the angle of the arc between the two ends of the door
                    let (centre, _) = groups.circle[g];
                    let (u, v) = (
                        self.points[t.points[(door.edge + 1) % 3]],
                        self.points[t.points[(door.edge + 2) % 3]],
                    );
                    let chord = angle_between(sub(u, centre), sub(v, centre));
                    let beside = cross(sub(v, u), sub(centre, u))
                        * cross(sub(v, u), sub(self.points[tip], u))
                        > 0.0;
                    let span = if beside { 2.0 * PI - chord } else { chord };
                    span < options.cap
                };
                if !taken {
                    continue;
                }
                // along the line to the first junction
                let mut line = vec![g];
                let mut from = g;
                let mut at = groups.root(door.across);
                let junction = loop {
                    let next: Vec<Door> = Self::doors_of(at, doors, groups)
                        .into_iter()
                        .filter(|d| groups.root(d.across) != from)
                        .collect();
                    match next[..] {
                        [one] => {
                            line.push(at);
                            from = at;
                            at = groups.root(one.across);
                            if line.contains(&at) {
                                break None;
                            }
                        }
                        [] => break None,
                        _ => break Some(at),
                    }
                };
                if let Some(junction) = junction {
                    for member in line {
                        groups.join(member, junction);
                    }
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        // two junctions with a line between them that is too short for a
        // cell are one junction, at the middle of that line
        loop {
            let mut joined = false;
            'groups: for g in 0..triangles.len() {
                if groups.root(g) != g {
                    continue;
                }
                let out = Self::doors_of(g, doors, groups);
                if out.len() < 3 {
                    continue;
                }
                for door in out {
                    let mut line = Vec::new();
                    let mut from = g;
                    let mut at = groups.root(door.across);
                    let mut length = dist(groups.circle[g].0, groups.circle[at].0);
                    let other = loop {
                        let next: Vec<Door> = Self::doors_of(at, doors, groups)
                            .into_iter()
                            .filter(|d| groups.root(d.across) != from)
                            .collect();
                        match next[..] {
                            [one] => {
                                line.push(at);
                                from = at;
                                at = groups.root(one.across);
                                length += dist(groups.circle[from].0, groups.circle[at].0);
                                if at == g || line.contains(&at) {
                                    break None;
                                }
                            }
                            [] => break None,
                            _ => break Some(at),
                        }
                    };
                    let Some(other) = other else { continue };
                    let (a, b) = (groups.circle[g], groups.circle[other]);
                    let middle = scale(add(a.0, b.0), 0.5);
                    if other == g || length >= options.short * spacing(middle) {
                        continue;
                    }
                    for member in line {
                        groups.join(member, g);
                    }
                    groups.join(other, g);
                    groups.circle[g] = (middle, 0.5 * (a.1 + b.1));
                    joined = true;
                    break 'groups;
                }
            }
            if !joined {
                break;
            }
        }
    }

    /// Follow the branches from tip to tip.
    fn trace(&mut self, triangles: &[Triangle], doors: &[Vec<Door>], groups: &Groups) {
        let roots: Vec<usize> = (0..triangles.len())
            .filter(|&g| groups.root(g) == g)
            .collect();
        let out: HashMap<usize, Vec<Door>> = roots
            .iter()
            .map(|&g| (g, Self::doors_of(g, doors, groups)))
            .collect();
        let key = |door: &Door| {
            let t = &triangles[door.triangle];
            let (u, v) = (t.points[(door.edge + 1) % 3], t.points[(door.edge + 2) % 3]);
            (u.min(v), u.max(v))
        };
        // the tip a group is, if it is one
        let mut vertex_of: HashMap<usize, usize> = HashMap::new();
        let mut tips: HashMap<usize, Tip> = HashMap::new();
        for &g in &roots {
            let exits = &out[&g];
            if exits.len() == 2 {
                continue;
            }
            if let [door] = exits[..]
                && groups.members[g].len() == 1
            {
                let tip = triangles[g].points[door.edge];
                if self.is_corner(tip) {
                    tips.insert(g, Tip::Corner(tip));
                    continue;
                }
            }
            let (centre, radius) = groups.circle[g];
            let mut contacts: Vec<usize> = groups.members[g]
                .iter()
                .flat_map(|&m| triangles[m].points)
                .collect();
            contacts.sort_unstable();
            contacts.dedup();
            // round its centre, counter-clockwise
            contacts.sort_by(|&p, &q| {
                let (u, v) = (sub(self.points[p], centre), sub(self.points[q], centre));
                u[1].atan2(u[0]).total_cmp(&v[1].atan2(v[0]))
            });
            vertex_of.insert(g, self.vertices.len());
            tips.insert(
                g,
                if exits.len() == 1 {
                    Tip::Round(self.vertices.len())
                } else {
                    Tip::Junction(self.vertices.len())
                },
            );
            self.vertices.push(Vertex {
                centre,
                radius,
                contacts,
                branches: Vec::new(),
            });
        }
        // A junction may touch the boundary along a run of its edges (a
        // blunt corner taken into it). The branch that ends beside the
        // start of such a run takes the run: its last radius goes to the
        // end of the run, where the next branch starts.
        let mut alias: HashMap<(usize, usize), usize> = HashMap::new();
        for &g in &roots {
            if !matches!(tips.get(&g), Some(Tip::Junction(_))) {
                continue;
            }
            let mut run: HashMap<usize, usize> = HashMap::new();
            for &m in &groups.members[g] {
                for edge in 0..3 {
                    if doors[m].iter().all(|d| d.edge != edge) {
                        let t = &triangles[m];
                        run.insert(t.points[(edge + 1) % 3], t.points[(edge + 2) % 3]);
                    }
                }
            }
            for door in &out[&g] {
                let t = &triangles[door.triangle];
                for p in [t.points[(door.edge + 1) % 3], t.points[(door.edge + 2) % 3]] {
                    let mut q = p;
                    let mut steps = 0;
                    while let Some(&next) = run.get(&q) {
                        q = next;
                        steps += 1;
                        if steps > run.len() {
                            break;
                        }
                    }
                    if q != p {
                        alias.insert((g, p), q);
                    }
                }
            }
        }
        let at_junction = |g: usize, p: usize| alias.get(&(g, p)).copied().unwrap_or(p);
        let mut used: HashMap<(usize, usize), bool> = HashMap::new();
        let mut starts: Vec<(usize, Door)> = Vec::new();
        for &g in &roots {
            if tips.contains_key(&g) {
                starts.extend(out[&g].iter().map(|d| (g, *d)));
            }
        }
        // closed branches have no tip: start them anywhere, after the rest
        for &g in &roots {
            if !tips.contains_key(&g) {
                starts.extend(out[&g].iter().take(1).map(|d| (g, *d)));
            }
        }
        for (start, first) in starts {
            if used.contains_key(&key(&first)) {
                continue;
            }
            let mut stations: Vec<Station> = Vec::new();
            let station = |centre: P2, a: usize, b: usize| Station {
                centre,
                a,
                b,
                radius: dist(centre, self.points[a]),
                angle: angle_between(sub(self.points[a], centre), sub(self.points[b], centre)),
                along: 0.0,
            };
            let sides = |door: &Door| {
                // seen from the triangle, the edge runs from the right to
                // the left of the way through it
                let t = &triangles[door.triangle];
                (t.points[(door.edge + 2) % 3], t.points[(door.edge + 1) % 3])
            };
            let from_tip = tips.get(&start).copied().unwrap_or(Tip::Ring);
            let (a, b) = sides(&first);
            match from_tip {
                Tip::Corner(p) => stations.push(station(self.points[p], p, p)),
                Tip::Junction(_) => stations.push(station(
                    groups.circle[start].0,
                    at_junction(start, a),
                    at_junction(start, b),
                )),
                Tip::Round(_) => stations.push(station(groups.circle[start].0, a, b)),
                Tip::Ring => {}
            }
            let mut at = start;
            let mut door = first;
            let to_tip = loop {
                used.insert(key(&door), true);
                let (a, b) = sides(&door);
                let next = groups.root(door.across);
                let middle = scale(add(groups.circle[at].0, groups.circle[next].0), 0.5);
                // the two ends of the edge are equally far from any point
                // of the line between the two centres
                stations.push(station(middle, a, b));
                if let Some(&tip) = tips.get(&next) {
                    match tip {
                        Tip::Corner(p) => stations.push(station(self.points[p], p, p)),
                        Tip::Junction(_) => stations.push(station(
                            groups.circle[next].0,
                            at_junction(next, a),
                            at_junction(next, b),
                        )),
                        _ => stations.push(station(groups.circle[next].0, a, b)),
                    }
                    break tip;
                }
                let Some(onward) = out[&next].iter().find(|d| key(d) != key(&door)).copied() else {
                    break Tip::Ring;
                };
                at = next;
                if used.contains_key(&key(&onward)) {
                    break Tip::Ring;
                }
                door = onward;
            };
            if from_tip == Tip::Ring
                && let Some(&first) = stations.first()
            {
                // closed: back at the first station
                stations.push(first);
            }
            let mut along = 0.0;
            for i in 1..stations.len() {
                along += dist(stations[i - 1].centre, stations[i].centre);
                stations[i].along = along;
            }
            let index = self.branches.len();
            for tip in [from_tip, to_tip] {
                if let Tip::Round(v) | Tip::Junction(v) = tip {
                    self.vertices[v].branches.push(index);
                }
            }
            self.branches.push(Branch {
                stations,
                tips: [from_tip, to_tip],
            });
        }
        let _ = vertex_of;
    }

    /// A picture: the boundary, the centre lines (green where the quads
    /// run along them, red where they run across), junctions and ends.
    pub fn svg(&self, width: f64) -> String {
        let mut min = [f64::INFINITY; 2];
        let mut max = [f64::NEG_INFINITY; 2];
        for p in &self.points {
            for k in 0..2 {
                min[k] = min[k].min(p[k]);
                max[k] = max[k].max(p[k]);
            }
        }
        let span = (max[0] - min[0]).max(1e-300);
        let s = width / span;
        let height = (max[1] - min[1]) * s;
        let at = |p: P2| ((p[0] - min[0]) * s, (max[1] - p[1]) * s);
        let mut out = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
        );
        let mut path = String::new();
        for i in 0..self.points.len() {
            let (x0, y0) = at(self.points[i]);
            let (x1, y1) = at(self.points[self.next[i]]);
            path.push_str(&format!("M{x0:.2},{y0:.2}L{x1:.2},{y1:.2}"));
        }
        out.push_str(&format!(
            "<path d=\"{path}\" fill=\"none\" stroke=\"#212529\" stroke-width=\"1.2\"/>\n"
        ));
        for branch in &self.branches {
            for pair in branch.stations.windows(2) {
                let (x0, y0) = at(pair[0].centre);
                let (x1, y1) = at(pair[1].centre);
                let colour = if pair[0].angle.min(pair[1].angle) >= ALONG {
                    "#2f9e44"
                } else {
                    "#e03131"
                };
                out.push_str(&format!(
                    "<path d=\"M{x0:.2},{y0:.2}L{x1:.2},{y1:.2}\" stroke=\"{colour}\" stroke-width=\"1.6\"/>\n"
                ));
            }
        }
        for v in &self.vertices {
            let (x, y) = at(v.centre);
            let colour = if v.branches.len() == 1 {
                "#9c36b5"
            } else {
                "#1971c2"
            };
            out.push_str(&format!(
                "<circle cx=\"{x:.2}\" cy=\"{y:.2}\" r=\"3.5\" fill=\"{colour}\"/>\n"
            ));
            let mut rays = String::new();
            for &c in &v.contacts {
                let (x1, y1) = at(self.points[c]);
                rays.push_str(&format!("M{x:.2},{y:.2}L{x1:.2},{y1:.2}"));
            }
            out.push_str(&format!(
                "<path d=\"{rays}\" stroke=\"{colour}\" stroke-width=\"0.5\" stroke-dasharray=\"3 2\"/>\n"
            ));
        }
        for branch in &self.branches {
            for (tip, station) in [
                (branch.tips[0], branch.stations.first()),
                (branch.tips[1], branch.stations.last()),
            ] {
                if let (Tip::Corner(_), Some(station)) = (tip, station) {
                    let (x, y) = at(station.centre);
                    out.push_str(&format!(
                        "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"6\" height=\"6\" fill=\"#1098ad\"/>\n",
                        x - 3.0,
                        y - 3.0
                    ));
                }
            }
        }
        out.push_str("</svg>\n");
        out
    }
}
