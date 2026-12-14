//! Rough blocking of a sweep (BS-22, BS-23, BS-25): a 2D layout of one
//! section, carried along the stations of a sweep and written as a block
//! topology. No grid is built here; the topology goes through
//! [`super::check`], the grid builder and the smoothers like one a template
//! or an engineer wrote.
//!
//! The method is "skeleton, sections, sweep"
//! (`research/automatic-rough-blocking.md`): the stations are level sets of
//! the flow potential ([`crate::fields::sweep::skeleton`]), so two of the
//! three block directions are given, along the flow and around the wall.
//! The third comes from a [`SectionLayout`]: wall vertices on the station's
//! loop, inner vertices and quadrilaterals. This first step has the two
//! layouts of the template catalogue: the O-grid "butterfly" of the pipe
//! template for a round section and one block for a section with four sharp
//! corners. Blocks follow the skeleton as in skeleton-driven hexahedral
//! meshing of tubular shapes (Livesu, Muntoni, Puppo & Scateni 2016, CGF
//! 35(7)) and medial-axis blocking of internal flow domains (Ali, Tucker &
//! Shahpar 2017): one block per layout quadrilateral and segment, a new
//! segment where the path starts or stops to bend, where the section starts
//! or stops to change, at every sharp wall edge across the flow, and so
//! that no segment turns more than 30°, the rule of the elbow template.

use std::collections::{BTreeMap, HashMap};

use mesh_core::block::{
    BlockSpec, BlockTopology, Curve, Distribution, EdgeEnd, EdgeSpec, PatchSpec,
};
use mesh_core::geometry::Vec3;

use crate::fields::sweep::{Ring, Skeleton};

/// The patch names of a carried topology (the engine renames them to the
/// patches of the input).
pub const START: &str = "start";
pub const FINISH: &str = "finish";
pub const WALL: &str = "wall";

/// An inner vertex of a section layout.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Inner {
    /// The wall vertex it sits under.
    pub wall: usize,
    /// Its place on the way from the section's centre (0) to that wall
    /// vertex (1).
    pub fraction: f64,
}

/// A layout of a section: wall vertices on the loop, inner vertices, and
/// quadrilaterals that tile the section.
#[derive(Clone, Debug, PartialEq)]
pub struct SectionLayout {
    /// The name the report and the alternatives use.
    pub name: &'static str,
    /// Wall vertices as loop parameters in [0, 4), increasing: the side
    /// between ring corner m and m + 1 of the skeleton, plus the fraction
    /// of its arc length.
    pub wall: Vec<f64>,
    pub inner: Vec<Inner>,
    /// Quadrilaterals counter-clockwise about the sweep direction; indices
    /// below `wall.len()` are wall vertices, the others inner vertices.
    pub quads: Vec<[usize; 4]>,
}

impl SectionLayout {
    /// The O-grid of the pipe template: a core block and four ring blocks,
    /// the core's corners at `core_fraction` of the way from the centre to
    /// the ring corners.
    pub fn ogrid(core_fraction: f64) -> Self {
        Self {
            name: "ogrid",
            wall: vec![0.0, 1.0, 2.0, 3.0],
            inner: (0..4)
                .map(|m| Inner {
                    wall: m,
                    fraction: core_fraction,
                })
                .collect(),
            quads: vec![
                [4, 5, 6, 7],
                [0, 1, 5, 4],
                [1, 2, 6, 5],
                [2, 3, 7, 6],
                [3, 0, 4, 7],
            ],
        }
    }

    /// One block whose corners are the section's four corners.
    pub fn one_block() -> Self {
        Self {
            name: "h_block",
            wall: vec![0.0, 1.0, 2.0, 3.0],
            inner: Vec::new(),
            quads: vec![[0, 1, 2, 3]],
        }
    }

    fn vertices(&self) -> usize {
        self.wall.len() + self.inner.len()
    }

    /// Why the layout cannot be carried, if it cannot.
    fn problem(&self) -> Option<String> {
        let nv = self.vertices();
        if self.wall.len() < 3 {
            return Some("a section layout needs at least three wall vertices".into());
        }
        if self
            .wall
            .windows(2)
            .any(|w| w[0].is_nan() || w[1].is_nan() || w[1] <= w[0])
            || self.wall[0] < 0.0
            || self.wall[self.wall.len() - 1] >= 4.0
        {
            return Some("the wall vertices must be increasing loop parameters in [0, 4)".into());
        }
        for i in &self.inner {
            if i.wall >= self.wall.len() || !(i.fraction > 0.0 && i.fraction < 1.0) {
                return Some("an inner vertex needs a wall vertex and a fraction in (0, 1)".into());
            }
        }
        if self.quads.is_empty() || self.quads.iter().flatten().any(|&v| v >= nv) {
            return Some("a quadrilateral names a missing vertex".into());
        }
        None
    }
}

/// How a sweep is carried.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CarryOptions {
    /// Cells around the section; the cell size along the wall and along the
    /// sweep is the first section's perimeter over this.
    pub cells_around: usize,
    /// Height of the first cell at the wall; `None`: uniform edges.
    pub first_height: Option<f64>,
    /// Largest growth from the wall cell to the core.
    pub max_growth: f64,
    /// The O-grid's core corners, as a share of the way from the centre.
    pub core_fraction: f64,
    /// The largest turn of the path inside one segment (degrees).
    pub max_turn_deg: f64,
    /// A path counts as bent where it turns more than this per section
    /// diameter (radians): 0.02 is a bend radius of 50 diameters.
    pub bend_rate: f64,
    /// A section counts as changing where its wall moves more than this
    /// share of the diameter per diameter of path.
    pub change_rate: f64,
    /// The longest segment of a changing section, in diameters.
    pub max_change_length: f64,
}

impl Default for CarryOptions {
    fn default() -> Self {
        Self {
            cells_around: 16,
            first_height: None,
            max_growth: 1.25,
            core_fraction: 0.5,
            max_turn_deg: 30.0,
            bend_rate: 0.02,
            change_rate: 0.03,
            max_change_length: 1.0,
        }
    }
}

/// The stations a layout is carried along (the public part of a
/// [`Skeleton`]).
#[derive(Clone, Copy)]
pub struct Stations<'a> {
    pub rings: &'a [Ring],
    pub corner_at: &'a [[f64; 4]],
    pub sharp_at: &'a [bool],
    pub pinned: &'a [bool],
    /// Moves a point of station k's loop onto the wall (and into the
    /// station's plane where it has one): the loops are polygons, so a
    /// point between two of their corners is off a curved wall by the
    /// chord's sag. `None`: the loops are the wall.
    pub on_wall: Option<&'a dyn Fn(usize, Vec3) -> Vec3>,
}

impl<'a> From<&'a Skeleton> for Stations<'a> {
    fn from(s: &'a Skeleton) -> Self {
        Self {
            rings: &s.rings,
            corner_at: &s.corner_at,
            sharp_at: &s.sharp_at,
            pinned: &s.pinned,
            on_wall: None,
        }
    }
}

impl<'a> Stations<'a> {
    /// The stations with their wall projection.
    pub fn with_wall(self, on_wall: &'a dyn Fn(usize, Vec3) -> Vec3) -> Self {
        Self {
            on_wall: Some(on_wall),
            ..self
        }
    }

    fn wall(&self, k: usize, x: Vec3) -> Vec3 {
        match self.on_wall {
            Some(f) => f(k, x),
            None => x,
        }
    }
}

/// A segment of a carried sweep, between two block stations.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Segment {
    /// The stations it runs between.
    pub stations: [usize; 2],
    pub length: f64,
    /// How far the path turns in it (degrees).
    pub turn_deg: f64,
    /// Whether the path is bent and whether the section changes in it.
    pub bent: bool,
    pub changing: bool,
}

/// A layout carried along a sweep.
#[derive(Clone, Debug)]
pub struct SweptBlocks {
    /// Patches [`START`], [`FINISH`] and [`WALL`]; no surfaces.
    pub topology: BlockTopology,
    pub layout: SectionLayout,
    pub segments: Vec<Segment>,
    /// The wall faces (also the faces of the patch [`WALL`]).
    pub wall_faces: Vec<[usize; 4]>,
    /// The diameter of the first section (of the circle of its area).
    pub diameter: f64,
    /// The cell size the counts were taken from.
    pub cell_size: f64,
}

/// The layout of the template catalogue for these stations: one block when
/// every section has four sharp corners, else the O-grid (a transition
/// keeps the O-grid, its ring corners on the sharp corners).
pub fn catalogue(stations: &Stations, core_fraction: f64) -> SectionLayout {
    if !stations.sharp_at.is_empty() && stations.sharp_at.iter().all(|&s| s) {
        SectionLayout::one_block()
    } else {
        SectionLayout::ogrid(core_fraction)
    }
}

/// The alternatives of the catalogue for these stations, the recommended
/// one ([`catalogue`]) first.
pub fn alternatives(stations: &Stations, core_fraction: f64) -> Vec<SectionLayout> {
    let first = catalogue(stations, core_fraction);
    let mut out = vec![first.clone()];
    for l in [
        SectionLayout::one_block(),
        SectionLayout::ogrid(core_fraction),
    ] {
        // one block needs four sharp corners in every section: on a round
        // section its corners would be flat
        let fits = l.name != "h_block" || stations.sharp_at.iter().all(|&s| s);
        if l.name != first.name && fits {
            out.push(l);
        }
    }
    out
}

fn unit(v: Vec3) -> Vec3 {
    let l = v.length();
    if l > 0.0 { v / l } else { v }
}

/// Cumulative arc lengths of a closed loop (n + 1 values).
fn arc(points: &[Vec3]) -> Vec<f64> {
    let n = points.len();
    let mut s = vec![0.0; n + 1];
    for i in 0..n {
        s[i + 1] = s[i] + (points[(i + 1) % n] - points[i]).length();
    }
    s
}

/// The point at arc length `t` of a closed loop.
fn at_arc(points: &[Vec3], s: &[f64], t: f64) -> Vec3 {
    let n = points.len();
    let perimeter = s[n];
    let t = t.rem_euclid(perimeter);
    let i = s.partition_point(|&v| v <= t).clamp(1, n) - 1;
    let len = s[i + 1] - s[i];
    let u = if len > 0.0 { (t - s[i]) / len } else { 0.0 };
    points[i] + (points[(i + 1) % n] - points[i]) * u
}

/// A station's loop with its parameter: u in [0, 4) to a point.
struct Param<'a> {
    points: &'a [Vec3],
    s: Vec<f64>,
    at: [f64; 4],
}

impl<'a> Param<'a> {
    fn new(ring: &'a Ring, at: [f64; 4]) -> Self {
        Self {
            points: &ring.points,
            s: arc(&ring.points),
            at,
        }
    }

    fn length(&self, u: f64) -> f64 {
        let perimeter = self.s[self.points.len()];
        let m = (u.floor() as usize).min(3);
        // the corners are in order around the loop, but the loop's first
        // point may lie between any two of them
        let a = self.at[m];
        let mut b = self.at[(m + 1) % 4];
        while b <= a {
            b += perimeter;
        }
        a + (u - m as f64) * (b - a)
    }

    fn point(&self, u: f64) -> Vec3 {
        at_arc(self.points, &self.s, self.length(u))
    }

    /// The loop's points strictly between the parameters `a` and `b` (b
    /// after a, counter-clockwise), `count` of them at equal arc length.
    fn between(&self, a: f64, b: f64, count: usize) -> Vec<Vec3> {
        let perimeter = self.s[self.points.len()];
        let la = self.length(a);
        let mut lb = self.length(b);
        while lb <= la {
            lb += perimeter;
        }
        (1..=count)
            .map(|j| {
                at_arc(
                    self.points,
                    &self.s,
                    la + (lb - la) * j as f64 / (count + 1) as f64,
                )
            })
            .collect()
    }
}

/// The position of layout vertex `v` at station `k`.
fn vertex(layout: &SectionLayout, st: &Stations, param: &[Param], k: usize, v: usize) -> Vec3 {
    let w = layout.wall.len();
    let on_wall = |u: f64| st.wall(k, param[k].point(u));
    if v < w {
        on_wall(layout.wall[v])
    } else {
        let i = layout.inner[v - w];
        let c = st.rings[k].centroid;
        c + (on_wall(layout.wall[i.wall]) - c) * i.fraction
    }
}

/// Whether the points `through` lie on the chord from `a` to `b`.
fn straight(a: Vec3, through: &[Vec3], b: Vec3) -> bool {
    let chord = b - a;
    let len = chord.length();
    if len <= 0.0 {
        return true;
    }
    let d = chord / len;
    through.iter().all(|&p| {
        let r = p - a;
        (r - d * r.dot(d)).length() <= 1e-9 * len
    })
}

/// The curve of an edge through points on it.
fn curve(a: Vec3, through: Vec<Vec3>, b: Vec3) -> Curve {
    if through.is_empty() || straight(a, &through, b) {
        Curve::Line
    } else {
        Curve::Spline { through }
    }
}

/// The fewest cells that reach `length` from a first cell `first` with a
/// growth of at most `growth`.
fn geometric_cells(first: f64, length: f64, growth: f64) -> usize {
    if !(first > 0.0 && length > first && growth > 1.0) {
        return 1;
    }
    let n = (1.0 + length * (growth - 1.0) / first).ln() / growth.ln();
    (n.ceil() as usize).clamp(1, 400)
}

/// The block stations of a sweep: its ends, every pinned station, where the
/// path starts or stops to bend or the section to change, and so that no
/// segment turns more than the limit or is a changing section longer than
/// the limit.
fn segments(st: &Stations, param: &[Param], diameter: f64, o: &CarryOptions) -> Vec<Segment> {
    let n = st.rings.len();
    let m = n - 1;
    // per interval: its length
    let ds: Vec<f64> = st
        .rings
        .windows(2)
        .map(|w| (w[1].centroid - w[0].centroid).length())
        .collect();
    // The turn of the path, from the centroids: the tangent at a station is
    // the chord over a quarter diameter to each side, which keeps the noise
    // of the level sets out. The normals of the stations are no measure of
    // it: the level sets of the potential start to tilt most of a diameter
    // before a bend, where the path is still straight. A pinned station is
    // a kink of the path (a mitre): no chord runs across it, so the kink
    // is the break between two segments and no turn inside either.
    let spacing = ds.iter().sum::<f64>() / m as f64;
    let window = ((0.25 * diameter / spacing.max(1e-300)).round() as usize).clamp(1, m.max(2) / 2);
    let mut ends = vec![0];
    ends.extend((1..m).filter(|&k| st.pinned[k]));
    ends.push(m);
    let mut turn = vec![0.0; m];
    let mut change = vec![0.0; m];
    let samples: Vec<Vec<Vec3>> = (0..n)
        .map(|k| {
            (0..16)
                .map(|j| param[k].point(j as f64 * 0.25) - st.rings[k].centroid)
                .collect()
        })
        .collect();
    for piece in ends.windows(2) {
        let (lo, hi) = (piece[0], piece[1]);
        let tangent = |k: usize| -> Vec3 {
            let (a, b) = (k.saturating_sub(window).max(lo), (k + window).min(hi));
            unit(st.rings[b].centroid - st.rings[a].centroid)
        };
        for k in lo..hi {
            let t = tangent(k);
            turn[k] = t.dot(tangent(k + 1)).clamp(-1.0, 1.0).acos();
            // the change of the section as seen along the path: a station
            // that is tilted to the path (next to a mitre, before a bend)
            // cuts a longer loop out of the same duct
            let across = |r: Vec3| (r - t * r.dot(t)).length();
            change[k] = (0..16)
                .map(|j| (across(samples[k + 1][j]) - across(samples[k][j])).abs())
                .fold(0.0, f64::max);
        }
    }
    // a median of three keeps one noisy station from breaking a run
    let median = |v: &[f64], k: usize| -> f64 {
        let mut w = [
            v[k.saturating_sub(1)],
            v[k],
            v[if k + 1 < v.len() { k + 1 } else { k }],
        ];
        w.sort_by(f64::total_cmp);
        w[1]
    };
    let per = |k: usize| ds[k].max(1e-300) / diameter;
    let mut state: Vec<(bool, bool)> = (0..m)
        .map(|k| {
            (
                median(&turn, k) / per(k) > o.bend_rate,
                median(&change, k) / diameter / per(k) > o.change_rate,
            )
        })
        .collect();
    // A bend that starts at once shows as a ramp of the chord tangents, as
    // long as their window: the bend starts where the ramp is at half of
    // the rate the path turns with inside the bend.
    let mut k = 0;
    while k < m {
        if !state[k].0 {
            k += 1;
            continue;
        }
        let (a, mut b) = (k, k);
        while b < m && state[b].0 {
            b += 1;
        }
        let mut rates: Vec<f64> = (a..b).map(|i| turn[i] / per(i)).collect();
        rates.sort_by(f64::total_cmp);
        let half = 0.5 * rates[rates.len() / 2];
        let (mut lo, mut hi) = (a, b);
        while lo + 1 < hi && turn[lo] / per(lo) < half {
            state[lo].0 = false;
            lo += 1;
        }
        while hi - 1 > lo && turn[hi - 1] / per(hi - 1) < half {
            state[hi - 1].0 = false;
            hi -= 1;
        }
        // undo the ramps: inside the bend the rate of the first station
        // the window clears, outside none
        if hi - lo > 2 * window {
            let (first, last) = (
                turn[lo + window] / ds[lo + window],
                turn[hi - 1 - window] / ds[hi - 1 - window],
            );
            for i in lo..lo + window {
                turn[i] = first * ds[i];
            }
            for i in hi - window..hi {
                turn[i] = last * ds[i];
            }
            for i in lo.saturating_sub(window)..lo {
                if !state[i].0 {
                    turn[i] = 0.0;
                }
            }
            for i in hi..(hi + window).min(m) {
                if !state[i].0 {
                    turn[i] = 0.0;
                }
            }
        }
        k = b;
    }
    let mut breaks = vec![0];
    for k in 1..m {
        if st.pinned[k] || state[k] != state[k - 1] {
            breaks.push(k);
        }
    }
    breaks.push(m);
    // runs shorter than a quarter diameter join a neighbour, unless pinned
    let length_of = |a: usize, b: usize| ds[a..b].iter().sum::<f64>();
    let mut i = 1;
    while i + 1 < breaks.len() {
        let (a, b, c) = (breaks[i - 1], breaks[i], breaks[i + 1]);
        let short = length_of(a, b).min(length_of(b, c)) < 0.25 * diameter;
        if short && !st.pinned[b] {
            breaks.remove(i);
        } else {
            i += 1;
        }
    }
    let mut out = Vec::new();
    for w in breaks.windows(2) {
        let (a, b) = (w[0], w[1]);
        let total_turn: f64 = turn[a..b].iter().sum();
        let length = length_of(a, b);
        let bent = state[a..b].iter().filter(|s| s.0).count() * 2 > b - a;
        let changing = state[a..b].iter().filter(|s| s.1).count() * 2 > b - a;
        // no piece turns more than the limit, bent or not (a bend wider
        // than the rate that counts as bent still turns)
        // (a tenth over the limit is no reason for one more piece: the
        // ends of a bend are found to a station)
        let mut pieces = ((total_turn.to_degrees() / o.max_turn_deg - 0.1).ceil() as usize).max(1);
        if changing {
            // a quarter over the limit is no reason for one more piece: the
            // ends of a change are found to a station or two
            pieces = pieces.max((length / (o.max_change_length * diameter) - 0.25).ceil() as usize);
        }
        let pieces = pieces.clamp(1, b - a);
        // cut at equal turn where the path bends, else at equal length
        let by_turn = bent || (pieces > 1 && !changing);
        let weight = |k: usize| if by_turn { turn[k] } else { ds[k] };
        let total: f64 = (a..b).map(weight).sum();
        // each cut at the station nearest to its share
        let mut cuts = vec![a];
        let mut acc = 0.0;
        for k in a..b {
            let before = acc;
            acc += weight(k);
            let want = cuts.len() as f64 * total / pieces as f64;
            if cuts.len() < pieces && acc >= want - 1e-12 * total {
                let at = if want - before < acc - want { k } else { k + 1 };
                if at > cuts[cuts.len() - 1] && at < b {
                    cuts.push(at);
                }
            }
        }
        cuts.push(b);
        for c in cuts.windows(2) {
            out.push(Segment {
                stations: [c[0], c[1]],
                length: length_of(c[0], c[1]),
                turn_deg: turn[c[0]..c[1]].iter().sum::<f64>().to_degrees(),
                bent,
                changing,
            });
        }
    }
    out
}

/// Carry `layout` along the stations and write the block topology.
pub fn carry(
    st: &Stations,
    layout: &SectionLayout,
    o: &CarryOptions,
) -> Result<SweptBlocks, String> {
    let n = st.rings.len();
    if n < 2 || st.corner_at.len() != n || st.sharp_at.len() != n || st.pinned.len() != n {
        return Err("a sweep needs at least two stations with their corners".into());
    }
    if let Some(p) = layout.problem() {
        return Err(p);
    }
    if o.cells_around < 4 {
        return Err("cells_around must be at least 4".into());
    }
    if !(o.max_growth > 1.0 && o.max_turn_deg > 0.0 && o.max_change_length > 0.0) {
        return Err("max_growth must exceed 1, max_turn_deg and max_change_length 0".into());
    }
    if let Some(h) = o.first_height
        && !(h > 0.0 && h.is_finite())
    {
        return Err("first_height must be positive".into());
    }
    let param: Vec<Param> = (0..n)
        .map(|k| Param::new(&st.rings[k], st.corner_at[k]))
        .collect();
    let diameter = 2.0 * (st.rings[0].area / std::f64::consts::PI).sqrt();
    let perimeter = param[0].s[st.rings[0].points.len()];
    if !(diameter > 0.0 && perimeter > 0.0) {
        return Err("the first section has no area".into());
    }
    let cell = perimeter / o.cells_around as f64;
    let segs = segments(st, &param, diameter, o);
    let nv = layout.vertices();
    let w = layout.wall.len();
    // block stations and vertices
    let mut block_stations: Vec<usize> = segs.iter().map(|s| s.stations[0]).collect();
    block_stations.push(n - 1);
    let pos = |k: usize, v: usize| vertex(layout, st, &param, k, v);
    let mut vertices = Vec::with_capacity(block_stations.len() * nv);
    for &k in &block_stations {
        for v in 0..nv {
            vertices.push(pos(k, v));
        }
    }
    let id = |s: usize, v: usize| s * nv + v;
    // the layout's edges: how many quadrilaterals use each
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut used: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for q in &layout.quads {
        for i in 0..4 {
            *used.entry(key(q[i], q[(i + 1) % 4])).or_default() += 1;
        }
    }
    if used.values().any(|&c| c > 2) {
        return Err("an edge of the section layout has more than two quadrilaterals".into());
    }
    // a wall edge: used once, between two wall vertices next to each other
    let next = |a: usize| (a + 1) % w;
    let on_wall = |a: usize, b: usize| -> Option<(usize, usize)> {
        if a >= w || b >= w || used.get(&key(a, b)) != Some(&1) {
            return None;
        }
        if next(a) == b {
            Some((a, b))
        } else if next(b) == a {
            Some((b, a))
        } else {
            None
        }
    };
    for (&(a, b), &c) in &used {
        if c == 1 && on_wall(a, b).is_none() {
            return Err(format!(
                "the section layout leaves the edge {a}-{b} open inside the section"
            ));
        }
    }
    // classes of layout edges that carry one count (opposite quad edges)
    let edge_ids: HashMap<(usize, usize), usize> =
        used.keys().enumerate().map(|(i, &k)| (k, i)).collect();
    let mut class: Vec<usize> = (0..edge_ids.len()).collect();
    fn find(c: &mut [usize], mut x: usize) -> usize {
        while c[x] != x {
            c[x] = c[c[x]];
            x = c[x];
        }
        x
    }
    for q in &layout.quads {
        for i in 0..2 {
            let a = edge_ids[&key(q[i], q[i + 1])];
            let b = edge_ids[&key(q[i + 2], q[(i + 3) % 4])];
            let (ra, rb) = (find(&mut class, a), find(&mut class, b));
            class[ra] = rb;
        }
    }
    // the wall end of an edge that leaves the wall: a wall vertex whose
    // other end is inside
    let leaves_wall = |a: usize, b: usize| (a < w) != (b < w);
    // a wall vertex where two walls meet at a sharp corner in every section
    let whole = |u: f64| (u - u.round()).abs() < 1e-12;
    let all_sharp = st.sharp_at.iter().all(|&s| s);
    let sharp_vertex = |v: usize| v < w && all_sharp && whole(layout.wall[v]);
    // the length of every layout edge: the longest over the block
    // stations, so no cell is larger than asked where the section widens
    let edge_len = |a: usize, b: usize| -> f64 {
        block_stations
            .iter()
            .map(|&k| match on_wall(a, b) {
                Some((x, y)) => {
                    let (la, mut lb) = (
                        param[k].length(layout.wall[x]),
                        param[k].length(layout.wall[y]),
                    );
                    let per = param[k].s[st.rings[k].points.len()];
                    while lb <= la {
                        lb += per;
                    }
                    lb - la
                }
                None => (pos(k, a) - pos(k, b)).length(),
            })
            .fold(0.0, f64::max)
    };
    let mut count: HashMap<usize, usize> = HashMap::new();
    for (&(a, b), &e) in &edge_ids {
        let len = edge_len(a, b);
        let mut cells = ((len / cell).round() as usize).max(1);
        if let Some(h) = o.first_height {
            if leaves_wall(a, b) {
                cells = cells.max(geometric_cells(h, len, o.max_growth));
            } else if sharp_vertex(a) && sharp_vertex(b) {
                cells = cells.max(2 * geometric_cells(h, 0.5 * len, o.max_growth));
            }
        }
        let r = find(&mut class, e);
        let c = count.entry(r).or_insert(1);
        *c = (*c).max(cells);
    }
    // A class without a wall edge (the edges from the wall to the core of
    // an O-grid) takes the cell size of the edges that cross it, the mean
    // over its quadrilaterals: the wall's cell size alone would leave one
    // cell between the wall and a core whose cells are half as wide.
    let roots: Vec<usize> = (0..class.len()).map(|e| find(&mut class, e)).collect();
    let root_of = |a: usize, b: usize| roots[edge_ids[&key(a, b)]];
    let mut has_wall: HashMap<usize, bool> = HashMap::new();
    for &(a, b) in edge_ids.keys() {
        *has_wall.entry(root_of(a, b)).or_default() |= on_wall(a, b).is_some();
    }
    let first_count = count.clone();
    for (&r, _) in has_wall.iter().filter(|(_, w)| !**w) {
        let (mut sum, mut n) = (0.0, 0usize);
        for q in &layout.quads {
            for i in 0..4 {
                if root_of(q[i], q[(i + 1) % 4]) != r {
                    continue;
                }
                // the two edges of the quadrilateral that cross this one
                for j in [i + 1, i + 3] {
                    let (a, b) = (q[j % 4], q[(j + 1) % 4]);
                    sum += edge_len(a, b) / first_count[&root_of(a, b)] as f64;
                    n += 1;
                }
            }
        }
        if n == 0 {
            continue;
        }
        let size = (sum / n as f64).min(cell);
        let mut cells = 1usize;
        for &(a, b) in edge_ids.keys() {
            if root_of(a, b) != r {
                continue;
            }
            let len = edge_len(a, b);
            cells = cells.max((len / size).round() as usize);
            if let Some(h) = o.first_height
                && leaves_wall(a, b)
            {
                cells = cells.max(geometric_cells(h, len, o.max_growth));
            }
        }
        count.insert(r, cells);
    }
    let cells_of = |a: usize, b: usize| -> usize { count[&root_of(a, b)] };
    // blocks, patches
    let mut blocks = Vec::new();
    let mut wall_faces = Vec::new();
    for (s, seg) in segs.iter().enumerate() {
        let axial = ((seg.length / cell).round() as usize).max(1);
        for q in &layout.quads {
            blocks.push(BlockSpec {
                vertices: [
                    id(s, q[0]),
                    id(s, q[1]),
                    id(s, q[2]),
                    id(s, q[3]),
                    id(s + 1, q[0]),
                    id(s + 1, q[1]),
                    id(s + 1, q[2]),
                    id(s + 1, q[3]),
                ],
                cells: [cells_of(q[0], q[1]), cells_of(q[1], q[2]), axial],
                domain: "fluid".into(),
            });
            for i in 0..4 {
                if let Some((a, b)) = on_wall(q[i], q[(i + 1) % 4]) {
                    wall_faces.push([id(s, a), id(s, b), id(s + 1, b), id(s + 1, a)]);
                }
            }
        }
    }
    let end_faces = |s: usize| -> Vec<[usize; 4]> {
        layout
            .quads
            .iter()
            .map(|q| [id(s, q[0]), id(s, q[1]), id(s, q[2]), id(s, q[3])])
            .collect()
    };
    // edges: the section's edges at every block station
    let mut edges = Vec::new();
    for (s, &k) in block_stations.iter().enumerate() {
        for &(a, b) in used.keys() {
            let (pa, pb) = (pos(k, a), pos(k, b));
            let (first, second, through) = match on_wall(a, b) {
                Some((x, y)) => {
                    let through = param[k]
                        .between(layout.wall[x], layout.wall[y], 7)
                        .into_iter()
                        .map(|p| st.wall(k, p))
                        .collect();
                    (x, y, through)
                }
                None => (a, b, Vec::new()),
            };
            let (p0, p1) = if first == a { (pa, pb) } else { (pb, pa) };
            let distribution = match o.first_height {
                Some(h) if leaves_wall(a, b) => Distribution::Geometric {
                    spacing: h,
                    at: if first < w {
                        EdgeEnd::Start
                    } else {
                        EdgeEnd::End
                    },
                },
                Some(h) if sharp_vertex(a) && sharp_vertex(b) => {
                    Distribution::Tanh { first: h, last: h }
                }
                _ => Distribution::Uniform,
            };
            let curve = curve(p0, through, p1);
            if curve != Curve::Line || distribution != Distribution::Uniform {
                edges.push(EdgeSpec {
                    vertices: [id(s, first), id(s, second)],
                    curve,
                    distribution,
                });
            }
        }
    }
    // edges along the sweep: through the stations between two block stations
    for (s, seg) in segs.iter().enumerate() {
        let [a, b] = seg.stations;
        let between: Vec<usize> = if b - a <= 8 {
            (a + 1..b).collect()
        } else {
            (1..8).map(|j| a + j * (b - a) / 8).collect()
        };
        for v in 0..nv {
            let through: Vec<Vec3> = between.iter().map(|&k| pos(k, v)).collect();
            let curve = curve(pos(a, v), through, pos(b, v));
            if curve != Curve::Line {
                edges.push(EdgeSpec {
                    vertices: [id(s, v), id(s + 1, v)],
                    curve,
                    distribution: Distribution::Uniform,
                });
            }
        }
    }
    let topology = BlockTopology {
        vertices,
        edges,
        blocks,
        patches: vec![
            PatchSpec {
                name: START.into(),
                faces: end_faces(0),
            },
            PatchSpec {
                name: FINISH.into(),
                faces: end_faces(segs.len()),
            },
            PatchSpec {
                name: WALL.into(),
                faces: wall_faces.clone(),
            },
        ],
        surfaces: Vec::new(),
        junctions: Vec::new(),
        meshes: Vec::new(),
    };
    Ok(SweptBlocks {
        topology,
        layout: layout.clone(),
        segments: segs,
        wall_faces,
        diameter,
        cell_size: cell,
    })
}

/// The direction a ring's points run about its normal, for tests and
/// callers that build stations by hand: +1 counter-clockwise.
pub fn winding(ring: &Ring) -> f64 {
    let n = ring.points.len();
    let mut area = Vec3::ZERO;
    for i in 0..n {
        area =
            area + (ring.points[i] - ring.centroid).cross(ring.points[(i + 1) % n] - ring.centroid);
    }
    unit(area).dot(ring.normal)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::{check, grid};

    fn volume(g: &grid::BlockGrid) -> f64 {
        g.volumes().iter().sum()
    }

    fn min_jacobian(g: &grid::BlockGrid) -> f64 {
        g.quality()
            .iter()
            .map(|q| q.min_jacobian)
            .fold(f64::INFINITY, f64::min)
    }

    /// Stations of a duct along a path: `section(k)` gives the loop of
    /// station k in its plane (x to the right, y up, counter-clockwise),
    /// `frame(k)` its centre, normal and x axis.
    fn stations(
        n: usize,
        section: impl Fn(usize) -> Vec<(f64, f64)>,
        frame: impl Fn(usize) -> (Vec3, Vec3, Vec3),
        corners: impl Fn(usize) -> [usize; 4],
        sharp: bool,
    ) -> (Vec<Ring>, Vec<[f64; 4]>, Vec<bool>, Vec<bool>) {
        let mut rings = Vec::new();
        let mut at = Vec::new();
        for k in 0..n {
            let (c, normal, x) = frame(k);
            let y = normal.cross(x);
            let points: Vec<Vec3> = section(k).iter().map(|&(u, v)| c + x * u + y * v).collect();
            let s = arc(&points);
            let cs = corners(k);
            let m = points.len();
            let mut area = 0.0;
            for i in 0..m {
                area += 0.5 * (points[i] - c).cross(points[(i + 1) % m] - c).dot(normal);
            }
            at.push(cs.map(|i| s[i]));
            rings.push(Ring {
                level: k as f64 / (n - 1) as f64,
                points,
                normal,
                centroid: c,
                area,
                flatness: 0.0,
                corners: if sharp { cs.to_vec() } else { Vec::new() },
                planar: k == 0 || k == n - 1,
            });
        }
        (rings, at, vec![sharp; n], vec![false; n])
    }

    fn circle(r: f64, sides: usize) -> Vec<(f64, f64)> {
        (0..sides)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / sides as f64;
                (r * a.cos(), r * a.sin())
            })
            .collect()
    }

    fn straight_frame(dx: f64) -> impl Fn(usize) -> (Vec3, Vec3, Vec3) {
        move |k| {
            (
                Vec3::new(dx * k as f64, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
        }
    }

    // Invariant: the loop parameter runs from ring corner to ring corner
    // wherever the loop's first point lies. With the first point between
    // corners 3 and 0 a parameter on the last side must still land on that
    // side; adding a whole perimeter to corner 0 there (the bug this test
    // came with) puts u = 3.5 a quarter of the way along the wrong side.
    // The layouts of the catalogue have wall vertices at whole parameters
    // only, so no carried topology shows it.
    #[test]
    fn loop_parameter_holds_when_the_loop_starts_between_two_corners() {
        // a unit square from the middle of its bottom side, counter-clockwise
        let points = vec![
            Vec3::new(0.0, 0.5, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 1.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, 0.0),
        ];
        let ring = Ring {
            level: 0.0,
            points,
            normal: Vec3::new(1.0, 0.0, 0.0),
            centroid: Vec3::new(0.0, 0.5, 0.5),
            area: 1.0,
            flatness: 0.0,
            corners: vec![4, 1, 2, 3],
            planar: true,
        };
        // corner 0 is the loop's last point (arc length 3.5), then 0.5, 1.5, 2.5
        let p = Param::new(&ring, [3.5, 0.5, 1.5, 2.5]);
        let close = |a: Vec3, b: Vec3| (a - b).length() < 1e-12;
        assert!(close(p.point(0.0), Vec3::new(0.0, 0.0, 0.0)));
        assert!(close(p.point(0.5), Vec3::new(0.0, 0.5, 0.0)));
        assert!(close(p.point(1.5), Vec3::new(0.0, 1.0, 0.5)));
        assert!(close(p.point(3.0), Vec3::new(0.0, 0.0, 1.0)));
        assert!(close(p.point(3.5), Vec3::new(0.0, 0.0, 0.5)));
        let between = p.between(3.0, 0.0, 1);
        assert!(close(between[0], Vec3::new(0.0, 0.0, 0.5)));
    }

    // Invariant: a straight round pipe is the five blocks of the pipe
    // template, whatever its length, with every wall edge curved and the
    // counts of the template. A change that adds stations along a straight
    // constant section (more blocks to look at for nothing) breaks it; no
    // other test counts the blocks of a carried pipe.
    #[test]
    fn straight_pipe_is_the_pipe_template() {
        let (rings, at, sharp, pinned) = stations(
            41,
            |_| circle(0.5, 64),
            straight_frame(0.1),
            |_| [8, 24, 40, 56],
            false,
        );
        let st = Stations {
            rings: &rings,
            corner_at: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
        };
        assert!(winding(&rings[0]) > 0.99);
        let layout = catalogue(&st, 0.5);
        assert_eq!(layout.name, "ogrid");
        let o = CarryOptions {
            first_height: Some(0.005),
            ..CarryOptions::default()
        };
        let b = carry(&st, &layout, &o).unwrap();
        assert_eq!(b.segments.len(), 1);
        assert_eq!(b.topology.blocks.len(), 5);
        assert_eq!(b.wall_faces.len(), 4);
        let c = check(&b.topology).unwrap();
        assert_eq!(c.boundary_faces[WALL], 4);
        assert_eq!(c.boundary_faces[START], 5);
        // 16 cells around: 4 per side; 20 along (4 / (π / 16))
        assert_eq!(b.topology.blocks[0].cells, [4, 4, 20]);
        // the template's vertices: ring corners at 45° + 90° m
        let v = b.topology.vertices[0];
        let d = 0.5 * std::f64::consts::FRAC_1_SQRT_2;
        assert!((v - Vec3::new(0.0, d, d)).length() < 1e-12, "{v:?}");
        // the grid of the topology is valid; its 16 wall nodes around lie
        // on the loop, so it fills the prism of the inscribed 16-gon
        let g = grid::build(&b.topology).unwrap();
        let exact = 0.5 * 16.0 * 0.25 * (std::f64::consts::TAU / 16.0).sin() * 4.0;
        assert!((volume(&g) - exact).abs() < 1e-4 * exact, "{}", volume(&g));
        assert!(min_jacobian(&g) > 0.0);
    }

    // Invariant: a bend is cut into segments that turn at most 30° each,
    // with the breaks where the bend starts and ends, like the elbow
    // template (two legs and three segments for 90°). A change to the
    // station selection that lets a block run from a leg into the bend, or
    // turn 45°, breaks it; the engine tests only see the resulting quality.
    #[test]
    fn bend_breaks_where_it_starts_and_every_thirty_degrees() {
        // legs of 2 along +x and +y, bend radius 1.5 about (2, 1.5, 0)
        let (leg, bend, r) = (20usize, 24usize, 1.5);
        let n = 2 * leg + bend + 1;
        let frame = move |k: usize| {
            let z = Vec3::new(0.0, 0.0, 1.0);
            if k <= leg {
                let x = 2.0 * k as f64 / leg as f64;
                (Vec3::new(x, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), z)
            } else if k <= leg + bend {
                let a = std::f64::consts::FRAC_PI_2 * (k - leg) as f64 / bend as f64;
                (
                    Vec3::new(2.0 + r * a.sin(), r - r * a.cos(), 0.0),
                    Vec3::new(a.cos(), a.sin(), 0.0),
                    z,
                )
            } else {
                let y = r + 2.0 * (k - leg - bend) as f64 / leg as f64;
                (Vec3::new(2.0 + r, y, 0.0), Vec3::new(0.0, 1.0, 0.0), z)
            }
        };
        let (rings, at, sharp, pinned) =
            stations(n, |_| circle(0.5, 64), frame, |_| [8, 24, 40, 56], false);
        let st = Stations {
            rings: &rings,
            corner_at: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
        };
        let b = carry(&st, &catalogue(&st, 0.5), &CarryOptions::default()).unwrap();
        let ends: Vec<[usize; 2]> = b.segments.iter().map(|s| s.stations).collect();
        assert_eq!(ends, [[0, 20], [20, 28], [28, 36], [36, 44], [44, 64]]);
        assert!(!b.segments[0].bent && b.segments[1].bent && !b.segments[4].bent);
        assert!((b.segments[2].turn_deg - 30.0).abs() < 1e-9);
        assert_eq!(b.topology.blocks.len(), 25);
        check(&b.topology).unwrap();
        let g = grid::build(&b.topology).unwrap();
        assert!(min_jacobian(&g) > 0.0);
    }

    // Invariant: a rectangular duct is one block per segment with its
    // corners on the section's corners and cells clustered to all four
    // walls, and the O-grid is offered as the alternative. A catalogue
    // that puts an O-grid into a rectangle by default (corners cut at 45°)
    // breaks it; the pipe tests never see a section with corners.
    #[test]
    fn rectangular_duct_is_one_block_with_the_ogrid_as_alternative() {
        let rect = |_: usize| {
            let (a, b, m) = (1.0, 0.5, 8usize);
            let mut p = Vec::new();
            for i in 0..m {
                p.push((-a + 2.0 * a * i as f64 / m as f64, -b));
            }
            for i in 0..m {
                p.push((a, -b + 2.0 * b * i as f64 / m as f64));
            }
            for i in 0..m {
                p.push((a - 2.0 * a * i as f64 / m as f64, b));
            }
            for i in 0..m {
                p.push((-a, b - 2.0 * b * i as f64 / m as f64));
            }
            p
        };
        let (rings, at, sharp, pinned) =
            stations(11, rect, straight_frame(0.3), |_| [0, 8, 16, 24], true);
        let st = Stations {
            rings: &rings,
            corner_at: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
        };
        let names: Vec<&str> = alternatives(&st, 0.5).iter().map(|l| l.name).collect();
        assert_eq!(names, ["h_block", "ogrid"]);
        let o = CarryOptions {
            first_height: Some(0.01),
            ..CarryOptions::default()
        };
        let b = carry(&st, &catalogue(&st, 0.5), &o).unwrap();
        assert_eq!(b.topology.blocks.len(), 1);
        assert!(b.topology.edges.iter().all(|e| e.curve == Curve::Line
            && e.distribution
                == Distribution::Tanh {
                    first: 0.01,
                    last: 0.01
                }));
        assert_eq!(b.topology.edges.len(), 8);
        check(&b.topology).unwrap();
        let g = grid::build(&b.topology).unwrap();
        assert!((volume(&g) - 2.0 * 1.0 * 3.0).abs() < 1e-9);
        // the alternative is a valid topology too
        let alt = carry(&st, &SectionLayout::ogrid(0.5), &o).unwrap();
        assert_eq!(alt.topology.blocks.len(), 5);
        check(&alt.topology).unwrap();
    }

    // Invariant: a layout that does not tile the section is refused before
    // any topology is written. Without the check an open inner edge
    // becomes a boundary face in no patch, which block.check reports far
    // from its cause.
    #[test]
    fn open_layouts_are_refused() {
        let (rings, at, sharp, pinned) = stations(
            3,
            |_| circle(0.5, 32),
            straight_frame(1.0),
            |_| [4, 12, 20, 28],
            false,
        );
        let st = Stations {
            rings: &rings,
            corner_at: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
        };
        let mut l = SectionLayout::ogrid(0.5);
        l.quads.remove(0);
        let e = carry(&st, &l, &CarryOptions::default()).unwrap_err();
        assert!(e.contains("open inside the section"), "{e}");
    }
}
