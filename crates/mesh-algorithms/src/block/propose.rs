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

use super::cross_field::{self as field, NodeKind, Outline};
use crate::fields::sweep::{Ring, Skeleton};
use crate::planar::P2;

/// The patch names of a carried topology (the engine renames them to the
/// patches of the input).
pub const START: &str = "start";
pub const FINISH: &str = "finish";
pub const WALL: &str = "wall";

/// An inner vertex of a section layout: where it sits in every section of
/// the sweep.
#[derive(Clone, Debug, PartialEq)]
pub enum Inner {
    /// Under the wall vertex `wall`, at `fraction` of the way from the
    /// section's centre (0) to that vertex (1).
    Under { wall: usize, fraction: f64 },
    /// A weighted mean of the loop's points at the layout's `samples`,
    /// the weights summing to one: the mean value coordinates of the
    /// vertex in the section the layout was made on ([`mean_value`]). A
    /// section that is the same shape moved, turned, scaled or sheared
    /// gets the vertex at the same place in it; one that changes gets it
    /// moved smoothly along.
    Mean(Vec<f64>),
    /// Off the wall vertex `wall`, into the section along the bisector of
    /// the wall's inward normals there, `depth` times the square root of
    /// the section's area from the wall (more at a corner, so that it is
    /// that far from both sides): a vertex of a ring along the wall.
    Off { wall: usize, depth: f64 },
}

/// An edge of a section layout through the section that is a curved line
/// (a line of the cross field that bends with a curved wall, or the inner
/// side of a ring along the wall).
#[derive(Clone, Debug, PartialEq)]
pub struct CurvedEdge {
    /// The edge's two vertices.
    pub vertices: [usize; 2],
    /// The line from the first vertex to the second.
    pub through: Through,
}

/// Where a curved edge of a section layout runs in a section.
#[derive(Clone, Debug, PartialEq)]
pub enum Through {
    /// Through points, each by its weights over the layout's `samples`, as
    /// an [`Inner::Mean`] vertex.
    Mean(Vec<Vec<f64>>),
    /// Along the wall between the loop parameters `from` and `to` (`to`
    /// after `from` counter-clockwise, at most one side on; past the last
    /// anchor it counts on), `depth` times the square root of the
    /// section's area inside it: the inner side of a ring block, which
    /// keeps its distance from the wall in every section, also where the
    /// wall is a fillet that the layout was made without.
    Off { from: f64, to: f64, depth: f64 },
}

/// A layout of a section: wall vertices on the loop, inner vertices, and
/// quadrilaterals that tile the section.
#[derive(Clone, Debug, PartialEq)]
pub struct SectionLayout {
    /// The name the report and the alternatives use.
    pub name: &'static str,
    /// Wall vertices as loop parameters, increasing from 0 to below the
    /// number of anchors of a station: the side between anchor m and
    /// m + 1 of the skeleton (its four ring corners, or its sharp corners),
    /// plus the fraction of its arc length.
    pub wall: Vec<f64>,
    pub inner: Vec<Inner>,
    /// Quadrilaterals counter-clockwise about the sweep direction; indices
    /// below `wall.len()` are wall vertices, the others inner vertices.
    pub quads: Vec<[usize; 4]>,
    /// The loop parameters the weights of [`Inner::Mean`] vertices and of
    /// the curved edges refer to, in order round the loop; empty when the
    /// layout has none.
    pub samples: Vec<f64>,
    /// The edges through the section that are curved lines; every other
    /// edge off the wall is the straight line between its vertices.
    pub curves: Vec<CurvedEdge>,
    /// The vertices of a ring along the wall ([`CROSS_FIELD_RING`]), each
    /// with the wall vertex it is the copy of: the inner side of a ring
    /// block takes the cell spacing of its side on the wall, so that the
    /// lines across the thin ring stand on the wall. Empty without a ring.
    pub copies: Vec<(usize, usize)>,
}

/// The name of the layout from a cross field ([`cross_field`]).
pub const CROSS_FIELD: &str = "cross_field";
/// The name of the cross-field layout inside a ring along the wall.
pub const CROSS_FIELD_RING: &str = "cross_field_ring";

impl SectionLayout {
    /// The O-grid of the pipe template: a core block and four ring blocks,
    /// the core's corners at `core_fraction` of the way from the centre to
    /// the ring corners.
    pub fn ogrid(core_fraction: f64) -> Self {
        Self {
            name: "ogrid",
            wall: vec![0.0, 1.0, 2.0, 3.0],
            inner: (0..4)
                .map(|m| Inner::Under {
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
            samples: Vec::new(),
            curves: Vec::new(),
            copies: Vec::new(),
        }
    }

    /// One block whose corners are the section's four corners.
    pub fn one_block() -> Self {
        Self {
            name: "h_block",
            wall: vec![0.0, 1.0, 2.0, 3.0],
            inner: Vec::new(),
            quads: vec![[0, 1, 2, 3]],
            samples: Vec::new(),
            curves: Vec::new(),
            copies: Vec::new(),
        }
    }

    fn vertices(&self) -> usize {
        self.wall.len() + self.inner.len()
    }

    /// Why the layout cannot be carried along stations with this many
    /// anchors, if it cannot.
    fn problem(&self, anchors: usize) -> Option<String> {
        let nv = self.vertices();
        let top = anchors as f64;
        if self.wall.len() < 3 {
            return Some("a section layout needs at least three wall vertices".into());
        }
        if self
            .wall
            .windows(2)
            .any(|w| w[0].is_nan() || w[1].is_nan() || w[1] <= w[0])
            || self.wall[0] < 0.0
            || self.wall[self.wall.len() - 1] >= top
        {
            return Some(format!(
                "the wall vertices must be increasing loop parameters in [0, {anchors})"
            ));
        }
        if self.samples.iter().any(|u| !(*u >= 0.0 && *u < top)) {
            return Some(format!(
                "the sample points must be loop parameters in [0, {anchors})"
            ));
        }
        for i in &self.inner {
            match i {
                Inner::Under { wall, fraction } => {
                    if *wall >= self.wall.len() || !(*fraction > 0.0 && *fraction < 1.0) {
                        return Some(
                            "an inner vertex needs a wall vertex and a fraction in (0, 1)".into(),
                        );
                    }
                }
                Inner::Mean(weights) => {
                    let sum: f64 = weights.iter().sum();
                    if weights.len() != self.samples.len()
                        || weights.len() < 3
                        || (sum - 1.0).abs() > 1e-9
                    {
                        return Some(
                            "an inner vertex needs one weight per sample point, summing to one"
                                .into(),
                        );
                    }
                }
                Inner::Off { wall, depth } => {
                    if *wall >= self.wall.len() || !(*depth > 0.0 && depth.is_finite()) {
                        return Some(
                            "a vertex off the wall needs a wall vertex and a depth above zero"
                                .into(),
                        );
                    }
                }
            }
        }
        if self.quads.is_empty() || self.quads.iter().flatten().any(|&v| v >= nv) {
            return Some("a quadrilateral names a missing vertex".into());
        }
        for c in &self.curves {
            let [a, b] = c.vertices;
            if a >= nv || b >= nv || a == b {
                return Some("a curved edge names a missing vertex".into());
            }
            match &c.through {
                Through::Mean(points) => {
                    if points.is_empty()
                        || points.iter().any(|weights| {
                            weights.len() != self.samples.len()
                                || weights.len() < 3
                                || (weights.iter().sum::<f64>() - 1.0).abs() > 1e-9
                        })
                    {
                        return Some(
                            "a point of a curved edge needs one weight per sample point, summing to one"
                                .into(),
                        );
                    }
                }
                Through::Off { from, to, depth } => {
                    if !(*from >= 0.0
                        && *from < top
                        && *to > *from
                        && *to <= *from + 1.0
                        && *depth > 0.0
                        && depth.is_finite())
                    {
                        return Some(format!(
                            "a curved edge along the wall needs loop parameters in [0, {anchors}), at most one side apart, and a depth above zero"
                        ));
                    }
                }
            }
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
    /// The cells along a segment from its longest block edge (the outer
    /// side of a turn about an axis), not from the length of its path:
    /// no cell along it is then longer than the cell size.
    pub along_longest: bool,
    /// At least this many cells along the whole sweep, shared out over
    /// its segments by their length (0: none asked). A stretch of
    /// revolution cut off a part takes as many round its axis as the pipe
    /// beyond its cut has round its wall, so the two sides of the cut have
    /// as many cell edges round it.
    pub min_cells_along: usize,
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
            along_longest: false,
            min_cells_along: 0,
        }
    }
}

/// The stations a layout is carried along (the public part of a
/// [`Skeleton`]).
#[derive(Clone, Copy)]
pub struct Stations<'a> {
    pub rings: &'a [Ring],
    /// The anchors of each station's loop as arc lengths, increasing from
    /// anchor 0, as many at every station ([`Skeleton::anchors`]).
    pub anchors: &'a [Vec<f64>],
    /// Whether each station's anchors are sharp corners of its section.
    pub sharp_at: &'a [bool],
    pub pinned: &'a [bool],
    /// Moves a point of station k's loop onto the wall (and into the
    /// station's plane where it has one): the loops are polygons, so a
    /// point between two of their corners is off a curved wall by the
    /// chord's sag. `None`: the loops are the wall.
    pub on_wall: Option<&'a dyn Fn(usize, Vec3) -> Vec3>,
    /// The sweep closes on itself ([`Skeleton::closed`]): the last station
    /// is the first once more, and the blocks of the last segment end on
    /// the vertices the first segment starts from.
    pub closed: bool,
    /// The stations turn about an axis that the section touches (a sector
    /// of a part of revolution, [`super::sector`]): the side of each loop
    /// from anchor m to anchor m + 1 lies on the axis, the same points at
    /// every station. That side is no wall, and the blocks on it are split
    /// so that none collapses onto the axis.
    pub axis: Option<usize>,
    /// The anchors that are rounded corners whatever the wall does at
    /// their point, each with its quarter turns (+1 convex, −1
    /// re-entrant): the corners the section's field needs
    /// ([`field_corners`]). The other anchors are told sharp from rounded
    /// by the first section's loop.
    pub rounded: &'a [(usize, i32)],
}

impl<'a> From<&'a Skeleton> for Stations<'a> {
    fn from(s: &'a Skeleton) -> Self {
        Self {
            rings: &s.rings,
            anchors: &s.anchors,
            sharp_at: &s.sharp_at,
            pinned: &s.pinned,
            on_wall: None,
            closed: s.closed,
            axis: None,
            rounded: &[],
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
    /// Patches [`START`], [`FINISH`] and [`WALL`] ([`WALL`] alone for a
    /// sweep that closes on itself); no surfaces.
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
/// keeps the O-grid, its ring corners on the sharp corners). `None` when
/// the sections have another number of sharp corners than four or none:
/// the catalogue has no entry for them.
pub fn catalogue(stations: &Stations, core_fraction: f64) -> Option<SectionLayout> {
    if stations.anchors.first().map(Vec::len) != Some(4) {
        return None;
    }
    Some(
        if !stations.sharp_at.is_empty() && stations.sharp_at.iter().all(|&s| s) {
            SectionLayout::one_block()
        } else {
            SectionLayout::ogrid(core_fraction)
        },
    )
}

/// The alternatives of the catalogue for these stations, the recommended
/// one ([`catalogue`]) first; none when the catalogue has no entry.
pub fn alternatives(stations: &Stations, core_fraction: f64) -> Vec<SectionLayout> {
    let Some(first) = catalogue(stations, core_fraction) else {
        return Vec::new();
    };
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

/// The mean value coordinates of `x` in a polygon (Floater, "Mean value
/// coordinates", Comput. Aided Geom. Design 20, 2003; for any simple
/// polygon, convex or not: Hormann & Floater, "Mean value coordinates for
/// arbitrary planar polygons", ACM Trans. Graph. 25(4), 2006): one weight
/// per corner, summing to one, with `x` their weighted mean of the
/// corners. They move smoothly with `x` and with the corners, and the same
/// weights give the same place in any affine image of the polygon. `None`
/// for fewer than three corners or a polygon without a size.
pub fn mean_value(polygon: &[P2], x: P2) -> Option<Vec<f64>> {
    let n = polygon.len();
    if n < 3 {
        return None;
    }
    let to: Vec<P2> = polygon.iter().map(|p| [p[0] - x[0], p[1] - x[1]]).collect();
    let far: Vec<f64> = to.iter().map(|v| v[0].hypot(v[1])).collect();
    let size = far.iter().copied().fold(0.0, f64::max);
    if !(size > 0.0 && size.is_finite()) {
        return None;
    }
    let one = |i: usize, share: f64| {
        let mut w = vec![0.0; n];
        w[i] = 1.0 - share;
        w[(i + 1) % n] += share;
        Some(w)
    };
    // the tangent of half the angle at x from corner i to the next one
    let mut half = vec![0.0; n];
    for i in 0..n {
        let j = (i + 1) % n;
        if far[i] <= 1e-12 * size {
            // on a corner
            return one(i, 0.0);
        }
        let cross = to[i][0] * to[j][1] - to[i][1] * to[j][0];
        let dot = to[i][0] * to[j][0] + to[i][1] * to[j][1];
        if cross.abs() <= 1e-12 * far[i] * far[j] {
            if dot < 0.0 {
                // on the side from corner i to the next one
                return one(i, far[i] / (far[i] + far[j]));
            }
        } else {
            half[i] = (far[i] * far[j] - dot) / cross;
        }
    }
    let mut w: Vec<f64> = (0..n)
        .map(|i| (half[(i + n - 1) % n] + half[i]) / far[i])
        .collect();
    let sum: f64 = w.iter().sum();
    if !(sum.is_finite() && sum.abs() > 0.0) {
        return None;
    }
    for v in &mut w {
        *v /= sum;
    }
    Some(w)
}

/// The layout a boundary-aligned cross field gives the section of these
/// stations (BS-25, [`super::cross_field`]), ready to be carried: made on
/// the first station's section, its wall vertices as loop parameters
/// between the anchors, its inner vertices (singular points, crossings) by
/// their mean value coordinates in the loop, so that they keep their place
/// in every section of the sweep.
///
/// An anchor on a rounding (told by the turn of the loop beside its point,
/// or given in [`Stations::rounded`]) is a corner of the field on the wall
/// as it is, with its quarter turn: the field of the section without it
/// leaves a singular point beside the rounding, and the lines from there
/// run past the corners in slivers.
///
/// Refused when the sections change between sharp corners and none (a
/// square that rounds off): the field of one end is not that of the other.
pub fn cross_field(st: &Stations, o: &field::Options) -> Result<SectionLayout, String> {
    field_layout(st, o, false)
}

/// The cross-field layout inside a ring of blocks along the wall
/// ([`CROSS_FIELD_RING`]): every wall edge of [`cross_field`] gets a block
/// between the wall and a copy of the edge moved in by the ring's
/// thickness, and the layout's blocks keep to the inside of the ring. A
/// corner of the layout that sits on a rounded corner of the wall leaves
/// the wall so, and the cells along the wall stand square on it. No ring
/// runs along the side on the axis. Refused like [`cross_field`].
pub fn cross_field_ring(st: &Stations, o: &field::Options) -> Result<SectionLayout, String> {
    field_layout(st, o, true)
}

/// The name of the layout a sweep takes from the face it joins
/// ([`joined`]).
pub const JOINED: &str = "joined";

/// The layout of a face that a sweep joins at its first station, or at its
/// last (`at_end`): the quadrilaterals `quads` of `points`, such as the
/// faces of a revolved stretch on the cut beyond which the sweep goes on.
/// The vertices on the face's outer loop become wall vertices at their
/// loop parameters at that station, the others inner vertices by their
/// mean value coordinates in its loop: carried, the layout puts every
/// vertex at its point of the face there, so the blocks on the two sides
/// of the face share their corners and are one grid once welded (the
/// conformal join, BS-24; the face's own edges are kept then). Further
/// along, the vertices move with the sections as those of a cross-field
/// layout do. Also gives, for every vertex of the layout, the point of the
/// face it is.
///
/// Refused when the face is no disc of quadrilaterals with one outer loop,
/// when that loop is not the station's loop (a vertex further from it than
/// `tol`) or does not run round it in order, when a vertex lies off the
/// station's plane by more than `tol` or outside its loop, and when the
/// quadrilaterals fold in that plane.
pub fn joined(
    st: &Stations,
    at_end: bool,
    points: &[Vec3],
    quads: &[[usize; 4]],
    tol: f64,
) -> Result<(SectionLayout, Vec<usize>), String> {
    let n = st.rings.len();
    if n < 2 || st.anchors.len() != n {
        return Err("a sweep needs at least two stations with their corners".into());
    }
    let k = if at_end { n - 1 } else { 0 };
    let ring = &st.rings[k];
    let count = st.anchors[k].len();
    if count == 0 || ring.points.len() < 3 {
        return Err("the station the face is joined at has no loop with anchors".into());
    }
    if quads.is_empty() {
        return Err("the face has no quadrilaterals".into());
    }
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut used: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for q in quads {
        if q.iter().any(|&v| v >= points.len()) || (0..4).any(|i| q[i] == q[(i + 1) % 4]) {
            return Err("a quadrilateral of the face names a missing vertex, or one twice".into());
        }
        for i in 0..4 {
            *used.entry(key(q[i], q[(i + 1) % 4])).or_default() += 1;
        }
    }
    // the outer loop: the edges of one quadrilateral alone, one loop
    // through all of them
    let mut beside: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (&(a, b), _) in used.iter().filter(|e| *e.1 == 1) {
        beside.entry(a).or_default().push(b);
        beside.entry(b).or_default().push(a);
    }
    let not_one_loop = || "the outer edges of the face are not one loop".to_string();
    if beside.len() < 3 || beside.values().any(|b| b.len() != 2) {
        return Err(not_one_loop());
    }
    let first = *beside.keys().next().ok_or_else(not_one_loop)?;
    let mut walk = vec![first];
    let mut came = first;
    let mut at = beside[&first][0];
    while at != first {
        walk.push(at);
        let b = &beside[&at];
        let next = if b[0] == came { b[1] } else { b[0] };
        came = at;
        at = next;
        if walk.len() > beside.len() {
            return Err(not_one_loop());
        }
    }
    if walk.len() != beside.len() {
        return Err(not_one_loop());
    }
    // the station's plane and its loop parameter
    let param = Param::new(ring, &st.anchors[k]);
    let (normal, centre) = (ring.normal, ring.centroid);
    let in_plane = |p: Vec3| {
        let r = p - centre;
        r - normal * r.dot(normal)
    };
    let e1 = ring
        .points
        .iter()
        .map(|&p| in_plane(p))
        .find(|r| r.length() > 0.0)
        .map(unit)
        .ok_or("the station the face is joined at has no area")?;
    let e2 = normal.cross(e1);
    let flat = |p: Vec3| -> P2 {
        let r = p - centre;
        [r.dot(e1), r.dot(e2)]
    };
    for (i, &p) in points.iter().enumerate() {
        let off = (p - centre).dot(normal).abs();
        if off > tol && used.keys().any(|&(a, b)| a == i || b == i) {
            return Err(format!(
                "a vertex of the face is {off:.3e} off the plane of the station, more than {tol:.3e}"
            ));
        }
    }
    // each vertex of the outer loop at its nearest point of the station's
    // loop, as a loop parameter
    let m = ring.points.len();
    let s = &param.s;
    let mut wall: Vec<(f64, usize)> = Vec::with_capacity(walk.len());
    for &v in &walk {
        let x = points[v];
        let (mut best, mut arc_at) = (f64::INFINITY, 0.0);
        for i in 0..m {
            let (a, b) = (ring.points[i], ring.points[(i + 1) % m]);
            let d = b - a;
            let l2 = d.dot(d);
            let t = if l2 > 0.0 {
                ((x - a).dot(d) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let dist = (a + d * t - x).length();
            if dist < best {
                best = dist;
                arc_at = s[i] + t * (s[i + 1] - s[i]);
            }
        }
        if best > tol {
            return Err(format!(
                "the outer loop of the face is {best:.3e} off the loop of the station, more than {tol:.3e}"
            ));
        }
        wall.push((param.parameter(arc_at), v));
    }
    // round the loop in its order (counter-clockwise about the normal):
    // the walk one way or the other from the lowest parameter
    let lowest = (0..wall.len())
        .min_by(|&a, &b| wall[a].0.total_cmp(&wall[b].0))
        .ok_or_else(not_one_loop)?;
    let len = wall.len();
    let rising = |step: usize| {
        (1..len).all(|j| {
            let a = wall[(lowest + (j - 1) * step) % len].0;
            let b = wall[(lowest + j * step) % len].0;
            b > a
        })
    };
    let order: Vec<(f64, usize)> = if rising(1) {
        (0..len).map(|j| wall[(lowest + j) % len]).collect()
    } else if rising(len - 1) {
        (0..len)
            .map(|j| wall[(lowest + j * (len - 1)) % len])
            .collect()
    } else {
        return Err(
            "the outer loop of the face does not run round the station's loop in order".into(),
        );
    };
    // the layout's vertices: the wall ones in the order of the loop, then
    // the inner ones by their point
    let mut number: BTreeMap<usize, usize> = BTreeMap::new();
    let mut of: Vec<usize> = Vec::new();
    for &(_, v) in &order {
        number.insert(v, of.len());
        of.push(v);
    }
    let inside_points: Vec<usize> = used
        .keys()
        .flat_map(|&(a, b)| [a, b])
        .filter(|v| !number.contains_key(v))
        .collect::<std::collections::BTreeSet<usize>>()
        .into_iter()
        .collect();
    for &v in &inside_points {
        number.insert(v, of.len());
        of.push(v);
    }
    // the sample points of the mean value coordinates, as in a cross-field
    // layout
    let per_side = (128 / count).max(8);
    let samples: Vec<f64> = (0..count)
        .flat_map(|a| (0..per_side).map(move |i| a as f64 + i as f64 / per_side as f64))
        .collect();
    let polygon: Vec<P2> = samples.iter().map(|&u| flat(param.point(u))).collect();
    let place = |p: Vec3| -> Result<Vec<f64>, String> {
        let x = flat(p);
        if !inside(&polygon, x) {
            return Err("a vertex of the face inside lies outside the loop of the station".into());
        }
        mean_value(&polygon, x)
            .ok_or_else(|| "a vertex of the face has no place in the loop".into())
    };
    let inner = inside_points
        .iter()
        .map(|&v| place(points[v]).map(Inner::Mean))
        .collect::<Result<Vec<_>, String>>()?;
    // the quadrilaterals counter-clockwise about the station's normal: all
    // turn the same way, or the face folds
    let area = |q: &[usize; 4]| -> f64 {
        let p = q.map(|v| flat(points[v]));
        0.5 * (0..4)
            .map(|i| {
                let (a, b) = (p[i], p[(i + 1) % 4]);
                a[0] * b[1] - a[1] * b[0]
            })
            .sum::<f64>()
    };
    let areas: Vec<f64> = quads.iter().map(area).collect();
    let up = areas.iter().all(|&a| a > 0.0);
    if !(up || areas.iter().all(|&a| a < 0.0)) {
        return Err("the quadrilaterals of the face fold in the station's plane".into());
    }
    let layout_quads: Vec<[usize; 4]> = quads
        .iter()
        .map(|q| {
            let q = q.map(|v| number[&v]);
            if up { q } else { [q[0], q[3], q[2], q[1]] }
        })
        .collect();
    let layout = SectionLayout {
        name: JOINED,
        wall: order.iter().map(|w| w.0).collect(),
        inner,
        quads: layout_quads,
        samples,
        curves: Vec::new(),
        copies: Vec::new(),
    };
    if let Some(p) = layout.problem(count) {
        return Err(p);
    }
    Ok((layout, of))
}

/// Whether `x` lies inside the closed polygon (crossings of a ray).
fn inside(polygon: &[P2], x: P2) -> bool {
    let n = polygon.len();
    let mut odd = false;
    for i in 0..n {
        let (a, b) = (polygon[i], polygon[(i + 1) % n]);
        if (a[1] > x[1]) != (b[1] > x[1]) {
            let t = (x[1] - a[1]) / (b[1] - a[1]);
            if x[0] < a[0] + t * (b[0] - a[0]) {
                odd = !odd;
            }
        }
    }
    odd
}

/// Whether the first section of these stations has a rounded corner among
/// its anchors: one where the wall goes on smoothly through the layout's
/// corner ([`cross_field`]).
pub fn rounded(st: &Stations) -> bool {
    let Some(ring) = st.rings.first() else {
        return false;
    };
    if st.sharp_at.first() != Some(&true) || ring.corners.is_empty() {
        return false;
    }
    rounded_anchors(st).contains(&true)
}

/// Which anchors of the stations are rounded corners of the first section
/// (by its turn or given, [`cross_field`]); all false where that cannot be
/// told.
fn rounded_anchors(st: &Stations) -> Vec<bool> {
    let count = st.anchors.first().map_or(0, Vec::len);
    let none = vec![false; count];
    let Some(ring) = st.rings.first() else {
        return none;
    };
    if st.sharp_at.first() != Some(&true) || ring.corners.is_empty() {
        return none;
    }
    let mut sorted = ring.corners.clone();
    sorted.sort_unstable();
    sorted.dedup();
    let kinds = first_kinds(st, &plane_loop(ring), &sorted);
    if kinds.len() == count {
        kinds.iter().map(Option::is_some).collect()
    } else {
        none
    }
}

/// What each corner of the first section is (its corners sorted, without
/// doubles): sharp (`None`) or rounded with its quarter turns, as its loop
/// tells ([`corner_kinds`]) and as the stations give ([`Stations::rounded`]).
fn first_kinds(st: &Stations, real: &[P2], sorted: &[usize]) -> Vec<Option<i32>> {
    let mut kinds = corner_kinds(real, sorted);
    let corners = st.rings.first().map_or(&[][..], |r| &r.corners[..]);
    for &(anchor, quarters) in st.rounded {
        if let Some(i) = corners
            .get(anchor)
            .and_then(|c| sorted.binary_search(c).ok())
        {
            kinds[i] = Some(quarters);
        }
    }
    kinds
}

/// A singular point of a section's field closer to the wall than this many
/// mesh sizes of the field is a corner of the wall ([`field_corners`]).
/// The field cannot tell such a point from one on the wall (a line of the
/// field ends at a singular point two mesh sizes away), and the blocks
/// between it and the wall would be slivers.
pub const NEAR_WALL: f64 = 2.0;

/// The most rounds in which [`field_corners`] adds corners to a section.
const MOST_ROUNDS: usize = 8;

/// The rounded corners the field of a section needs beyond the corners of
/// its ring: points of its loop with their quarter turns (+1 convex, −1
/// re-entrant), sorted.
///
/// The cross field of a section puts a singular point beside every
/// rounding of the wall that is not a corner of the section. Beside a
/// tight rounding that point is as good as on the wall: the layout would
/// get a block thinner than the field resolves between the point and the
/// wall, and lines that run along the wall a hair off it. Such a point is
/// moved onto the wall (the singular points of a layout may move and merge
/// where that makes the layout simpler: Lyon, Campen & Kobbelt 2021): the
/// point of the loop nearest to it becomes a rounded corner, and the field
/// is laid again, until no singular point is closer to the wall than
/// [`NEAR_WALL`] mesh sizes. A point whose place on the wall is within
/// that reach of a corner stays.
pub fn field_corners(ring: &Ring, o: &field::Options) -> Vec<(usize, i32)> {
    let real = plane_loop(ring);
    let n = real.len();
    let mut base = ring.corners.clone();
    base.sort_unstable();
    base.dedup();
    let mut extra: Vec<(usize, i32)> = Vec::new();
    if n < 4 || base.iter().any(|&c| c >= n) {
        return extra;
    }
    let apart = |a: P2, b: P2| (a[0] - b[0]).hypot(a[1] - b[1]);
    for _ in 0..MOST_ROUNDS {
        let mut sorted = base.clone();
        sorted.extend(extra.iter().map(|e| e.0));
        sorted.sort_unstable();
        let mut kinds = corner_kinds(&real, &sorted);
        for &(c, quarters) in &extra {
            if let Ok(i) = sorted.binary_search(&c) {
                kinds[i] = Some(quarters);
            }
        }
        let (sharp, rounded) = split(&sorted, &kinds);
        let Ok(f) = field::Field::with_rounded(&real, &sharp, &rounded, o) else {
            break;
        };
        let reach = NEAR_WALL * f.mesh_size();
        // every singular point with its distance from the wall and the
        // point of the loop nearest to its place on the wall, where that
        // is clear of the corners
        let mut found: Vec<(f64, usize, i32)> = f
            .singular
            .iter()
            .filter_map(|s| {
                let (foot, distance) = f.nearest_wall(s.at);
                let v = (0..n)
                    .min_by(|&a, &b| apart(real[a], foot).total_cmp(&apart(real[b], foot)))?;
                sorted
                    .iter()
                    .all(|&c| apart(real[c], real[v]) > reach)
                    .then_some((distance, v, s.index.signum()))
            })
            .collect();
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        let add: Vec<(usize, i32)> = found
            .iter()
            .filter(|x| x.0 < reach)
            .map(|x| (x.1, x.2))
            .collect();
        let before = extra.len();
        for (v, quarters) in add {
            if extra.iter().all(|e| apart(real[e.0], real[v]) > reach) {
                extra.push((v, quarters));
            }
        }
        if extra.len() == before {
            break;
        }
    }
    extra.sort_unstable();
    extra
}

/// The sharp corners and the rounded ones with their quarter turns.
fn split(sorted: &[usize], kinds: &[Option<i32>]) -> (Vec<usize>, Vec<(usize, i32)>) {
    let sharp = sorted
        .iter()
        .zip(kinds)
        .filter(|(_, k)| k.is_none())
        .map(|(&c, _)| c)
        .collect();
    let rounded = sorted
        .iter()
        .zip(kinds)
        .filter_map(|(&c, k)| k.map(|q| (c, q)))
        .collect();
    (sharp, rounded)
}

/// A station's loop in its plane: 2D points about its centroid.
fn plane_loop(ring: &Ring) -> Vec<P2> {
    let (n, c) = (ring.normal, ring.centroid);
    let in_plane = |p: Vec3| {
        let r = p - c;
        r - n * r.dot(n)
    };
    let Some(e1) = ring
        .points
        .iter()
        .map(|&p| in_plane(p))
        .find(|r| r.length() > 0.0)
        .map(unit)
    else {
        return Vec::new();
    };
    let e2 = n.cross(e1);
    ring.points
        .iter()
        .map(|&p| {
            let r = p - c;
            [r.dot(e1), r.dot(e2)]
        })
        .collect()
}

/// The layout of the section's cross field, with a ring along the wall when
/// `ring` is set.
fn field_layout(st: &Stations, o: &field::Options, ring_on: bool) -> Result<SectionLayout, String> {
    let (Some(ring), Some(anchors)) = (st.rings.first(), st.anchors.first()) else {
        return Err("a sweep needs at least two stations with their corners".into());
    };
    let sharp = st.sharp_at.first() == Some(&true);
    if st.sharp_at.iter().any(|&s| s != sharp) {
        return Err(
            "the section changes between sharp corners and none along the sweep; a cross-field layout holds for one kind of section"
                .into(),
        );
    }
    let count = anchors.len();
    if count == 0 {
        return Err("a sweep needs the same anchors on the loop of every station".into());
    }
    // the section in its plane, counter-clockwise about the normal
    let (n, c) = (ring.normal, ring.centroid);
    let in_plane = |p: Vec3| {
        let r = p - c;
        r - n * r.dot(n)
    };
    let Some(e1) = ring
        .points
        .iter()
        .map(|&p| in_plane(p))
        .find(|r| r.length() > 0.0)
        .map(unit)
    else {
        return Err("the first section has no area".into());
    };
    let e2 = n.cross(e1);
    let flat = |p: Vec3| -> P2 {
        let r = p - c;
        [r.dot(e1), r.dot(e2)]
    };
    let real: Vec<P2> = ring.points.iter().map(|&p| flat(p)).collect();
    let corners: &[usize] = if sharp { &ring.corners } else { &[] };
    // a rounded corner is a corner of the field on the wall as it is: the
    // field of the section without it would put a singular point beside
    // the rounding
    let mut sorted = corners.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    let kinds = first_kinds(st, &real, &sorted);
    let (sharp_corners, round_corners) = split(&sorted, &kinds);
    let corners = sorted;
    let layout = field::Field::with_rounded(&real, &sharp_corners, &round_corners, o)?.layout()?;
    let outline = Outline::with_rounded(&real, &sharp_corners, &round_corners, o.wall_points)?;
    let perimeter = outline.perimeter();
    // the anchors as arc lengths of the outline, increasing from anchor 0:
    // each at the corner of the outline it stands for, sharp or rounded
    let s3 = arc(&ring.points);
    let sharp_arcs: Vec<(P2, f64)> = (0..outline.points.len())
        .filter(|&i| outline.sharp[i])
        .map(|i| (outline.points[i], outline.arc[i]))
        .collect();
    let mut at: Vec<f64> = anchors
        .iter()
        .map(|&a| {
            let x = flat(at_arc(&ring.points, &s3, a));
            match sharp_arcs
                .iter()
                .map(|&(p, s)| ((p[0] - x[0]).hypot(p[1] - x[1]), s))
                .min_by(|a, b| a.0.total_cmp(&b.0))
            {
                Some((_, s)) if !corners.is_empty() => s,
                _ => outline.nearest(x).0,
            }
        })
        .collect();
    for m in 1..count {
        while at[m] <= at[m - 1] {
            at[m] += perimeter;
        }
    }
    if at[count - 1] - at[0] >= perimeter {
        return Err("the anchors of the first section are out of order".into());
    }
    let side = |m: usize| -> (f64, f64) {
        let next = if m + 1 < count {
            at[m + 1]
        } else {
            at[0] + perimeter
        };
        (at[m], next)
    };
    // an arc length as a loop parameter, and back
    let parameter = |s: f64| -> f64 {
        let s = at[0] + (s - at[0]).rem_euclid(perimeter);
        let m = at.partition_point(|&a| a <= s).clamp(1, count) - 1;
        let (a, b) = side(m);
        let u = m as f64 + (s - a) / (b - a);
        // a vertex on an anchor has a whole parameter
        let whole = u.round();
        if (u - whole).abs() * (b - a) < 1e-9 * perimeter {
            if whole >= count as f64 { 0.0 } else { whole }
        } else {
            u
        }
    };
    let arc_of = |u: f64| -> f64 {
        let m = (u.floor() as usize).min(count - 1);
        let (a, b) = side(m);
        a + (u - m as f64) * (b - a)
    };
    // where each node of the layout goes in every section: on the wall at
    // a loop parameter, inside by mean value coordinates, or off a wall
    // vertex by the ring's thickness
    #[derive(Clone, Copy)]
    enum Place {
        Wall(f64),
        Mean(P2),
        Off(usize, P2),
    }
    let mut places: Vec<Place> = layout
        .nodes
        .iter()
        .map(|node| match node.kind {
            NodeKind::Wall { .. } => Place::Wall(parameter(outline.nearest(node.at).0)),
            NodeKind::Singular(_) | NodeKind::Crossing => Place::Mean(node.at),
        })
        .collect();
    let mut quads: Vec<[usize; 4]> = layout.quads.clone();
    // the lines through the section, with their points
    let mut lines: Vec<([usize; 2], Vec<P2>)> = layout
        .lines
        .iter()
        .filter(|l| !l.on_wall)
        .map(|l| (l.nodes, l.points.clone()))
        .collect();
    let mut depth = 0.0;
    // the ring's copies of the wall nodes (none without a ring)
    let mut copies: Vec<usize> = Vec::new();
    // the ring's inner sides: the two copies and the wall nodes they are of
    let mut inner_sides: Vec<[usize; 4]> = Vec::new();
    if ring_on {
        let param_of = |x: P2| parameter(outline.nearest(x).0);
        // the wall edges a ring runs along: not on the side on the axis
        let ring_edges: Vec<[usize; 2]> = layout
            .lines
            .iter()
            .filter(|l| l.on_wall)
            .filter(|l| {
                let mid = l.points[l.points.len() / 2];
                !on_axis(st, count, param_of(mid))
            })
            .map(|l| l.nodes)
            .collect();
        if ring_edges.is_empty() {
            return Err("the section has no wall for a ring".into());
        }
        let mut on_ring = vec![false; places.len()];
        for e in &ring_edges {
            on_ring[e[0]] = true;
            on_ring[e[1]] = true;
        }
        // the thickness: a share of the distance from a ring node to the
        // nearest other node of the layout
        let nearest = (0..places.len())
            .filter(|&i| on_ring[i])
            .map(|i| {
                let a = layout.nodes[i].at;
                layout
                    .nodes
                    .iter()
                    .enumerate()
                    .filter(|&(j, _)| j != i)
                    .map(|(_, n)| (n.at[0] - a[0]).hypot(n.at[1] - a[1]))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(f64::INFINITY, f64::min);
        let t = RING_SHARE * nearest;
        if !(t.is_finite() && t > 0.0) {
            return Err("the layout has no room for a ring along the wall".into());
        }
        // the inward mitre at a point of the outline: the bisector of the
        // wall's inward normals before and after it, lengthened so that it
        // stands the thickness off both
        let delta = 0.01 * perimeter;
        let mitre = |x: P2| -> P2 {
            let s = outline.nearest(x).0;
            let (a, b) = (outline.at_arc(s - delta), outline.at_arc(s + delta));
            let unit2 = |v: P2| {
                let l = v[0].hypot(v[1]);
                if l > 0.0 {
                    [v[0] / l, v[1] / l]
                } else {
                    [0.0, 0.0]
                }
            };
            let (d_in, d_out) = (
                unit2([x[0] - a[0], x[1] - a[1]]),
                unit2([b[0] - x[0], b[1] - x[1]]),
            );
            // the outline runs counter-clockwise: inside is to the left
            let (n_in, n_out) = ([-d_in[1], d_in[0]], [-d_out[1], d_out[0]]);
            let m = unit2([n_in[0] + n_out[0], n_in[1] + n_out[1]]);
            let cos = (m[0] * n_in[0] + m[1] * n_in[1]).max(0.3);
            [m[0] / cos, m[1] / cos]
        };
        // the copies
        let copy = &mut copies;
        copy.resize(places.len(), usize::MAX);
        for i in 0..places.len() {
            if !on_ring[i] {
                continue;
            }
            let x = layout.nodes[i].at;
            let u = match places[i] {
                Place::Wall(u) => u,
                _ => return Err("a node of the wall is not on the wall".into()),
            };
            let place = if on_axis(st, count, u) {
                // an end of the side on the axis: the copy slides along the
                // axis to where the ring's inner side meets it
                let m = st.axis.unwrap_or(0);
                let (from, to) = side(m);
                let axis_dir = {
                    let (a, b) = (outline.at_arc(from), outline.at_arc(to));
                    let l = (b[0] - a[0]).hypot(b[1] - a[1]);
                    [(b[0] - a[0]) / l, (b[1] - a[1]) / l]
                };
                let start = (u - m as f64).abs() < 1e-9;
                let sign = if start { 1.0 } else { -1.0 };
                let along = [axis_dir[0] * sign, axis_dir[1] * sign];
                // the wall leaves this end away from the axis
                let s0 = outline.nearest(x).0;
                let w = if start {
                    outline.at_arc(s0 - delta)
                } else {
                    outline.at_arc(s0 + delta)
                };
                let d = {
                    let v = [w[0] - x[0], w[1] - x[1]];
                    let l = v[0].hypot(v[1]);
                    [v[0] / l, v[1] / l]
                };
                let sin = (along[0] * d[1] - along[1] * d[0]).abs().max(0.3);
                let y = [x[0] + along[0] * t / sin, x[1] + along[1] * t / sin];
                Place::Wall(param_of(y))
            } else {
                let m = mitre(x);
                Place::Off(i, [x[0] + m[0] * t, x[1] + m[1] * t])
            };
            copy[i] = places.len();
            places.push(place);
        }
        // the ring's blocks, each the way round of the block it lines
        let mut ring_quads = Vec::with_capacity(ring_edges.len());
        for &[a, b] in &ring_edges {
            let forward = quads
                .iter()
                .any(|q| (0..4).any(|i| q[i] == a && q[(i + 1) % 4] == b));
            let (a, b) = if forward { (a, b) } else { (b, a) };
            ring_quads.push([a, b, copy[b], copy[a]]);
        }
        // the layout's blocks keep to the inside of the ring
        for q in quads.iter_mut() {
            for v in q.iter_mut() {
                if copy[*v] != usize::MAX {
                    *v = copy[*v];
                }
            }
        }
        quads.extend(ring_quads);
        // where a node of the layout is in the plane of the section
        let position = |i: usize| -> P2 {
            match places[i] {
                Place::Mean(x) | Place::Off(_, x) => x,
                Place::Wall(u) => outline.at_arc(arc_of(u)),
            }
        };
        // lines that ended on the wall end at the copy: their points
        // within the ring go
        for (nodes, points) in lines.iter_mut() {
            for (end, node) in nodes.iter_mut().enumerate() {
                let v = *node;
                if copy[v] == usize::MAX {
                    continue;
                }
                let w = layout.nodes[v].at;
                let reach = 1.5 * t;
                let keep: Vec<P2> = points
                    .iter()
                    .copied()
                    .filter(|p| (p[0] - w[0]).hypot(p[1] - w[1]) > reach)
                    .collect();
                let c = copy[v];
                let cx = position(c);
                let mut new = keep;
                if end == 0 {
                    new.insert(0, cx);
                } else {
                    new.push(cx);
                }
                *points = new;
                *node = c;
            }
        }
        // the inner side of the ring: the wall edge moved in, in every
        // section by that section's own wall (`Through::Off`). A line of
        // this layout would be that of the section with its fillets made
        // sharp: beside a fillet the ring would be as thick as the fillet
        // is far from its sharp corner.
        for l in layout.lines.iter().filter(|l| l.on_wall) {
            let [a, b] = l.nodes;
            if ring_edges.iter().any(|e| *e == [a, b] || *e == [b, a])
                && copy[a] != usize::MAX
                && copy[b] != usize::MAX
            {
                inner_sides.push([copy[a], copy[b], a, b]);
            }
        }
        depth = t / signed_area_abs_sqrt(&outline.points);
    }
    // wall vertices in the order of the loop, then the inner ones
    let mut wall: Vec<(f64, usize)> = Vec::new();
    let mut inside: Vec<usize> = Vec::new();
    for (i, place) in places.iter().enumerate() {
        match place {
            Place::Wall(u) => wall.push((*u, i)),
            Place::Mean(_) | Place::Off(..) => inside.push(i),
        }
    }
    wall.sort_by(|a, b| a.0.total_cmp(&b.0));
    if wall.windows(2).any(|w| w[1].0 <= w[0].0) {
        return Err("two wall vertices of the cross-field layout fall together".into());
    }
    let mut number = vec![0usize; places.len()];
    for (new, &(_, old)) in wall.iter().enumerate() {
        number[old] = new;
    }
    for (new, &old) in inside.iter().enumerate() {
        number[old] = wall.len() + new;
    }
    // the sample points of the mean value coordinates: the same loop
    // parameters at every station
    let per_side = (128 / count).max(8);
    let samples: Vec<f64> = (0..count)
        .flat_map(|m| (0..per_side).map(move |i| m as f64 + i as f64 / per_side as f64))
        .collect();
    let polygon: Vec<P2> = samples.iter().map(|&u| outline.at_arc(arc_of(u))).collect();
    let mut inner = Vec::with_capacity(inside.len());
    for &i in &inside {
        match places[i] {
            Place::Mean(x) => {
                let weights = mean_value(&polygon, x)
                    .filter(|_| outline.inside(x))
                    .ok_or("an inner vertex of the cross-field layout is not inside the section")?;
                inner.push(Inner::Mean(weights));
            }
            Place::Off(parent, x) => {
                if !outline.inside(x) {
                    return Err("the ring along the wall leaves the section".into());
                }
                inner.push(Inner::Off {
                    wall: number[parent],
                    depth,
                });
            }
            Place::Wall(_) => return Err("a wall vertex was taken for an inner one".into()),
        }
    }
    // The lines of the field through the section that bend (beside a
    // curved wall they run along it): points on them, kept like the inner
    // vertices. A block edge that cut such a line short by its chord would
    // leave the block thicker in its middle than at its ends, and the cells
    // on the wall there thicker than the wall spacing asked for.
    let mut curves: Vec<CurvedEdge> = Vec::new();
    for (nodes, p) in &lines {
        let vertices = nodes.map(|v| number[v]);
        if vertices[0] == vertices[1]
            || curves
                .iter()
                .any(|c| c.vertices == vertices || c.vertices == [vertices[1], vertices[0]])
        {
            continue;
        }
        let mut s = vec![0.0; p.len()];
        for i in 1..p.len() {
            s[i] = s[i - 1] + (p[i][0] - p[i - 1][0]).hypot(p[i][1] - p[i - 1][1]);
        }
        let (Some(&a), Some(&b), Some(&length)) = (p.first(), p.last(), s.last()) else {
            continue;
        };
        let chord = (b[0] - a[0]).hypot(b[1] - a[1]);
        if !(chord > 0.0 && length > 0.0) {
            continue;
        }
        let bow = p
            .iter()
            .map(|q| ((q[0] - a[0]) * (b[1] - a[1]) - (q[1] - a[1]) * (b[0] - a[0])).abs() / chord)
            .fold(0.0, f64::max);
        if bow <= CURVED * chord {
            continue;
        }
        let mut through = Vec::with_capacity(CURVE_POINTS);
        for j in 1..=CURVE_POINTS {
            let t = length * j as f64 / (CURVE_POINTS + 1) as f64;
            let i = s.partition_point(|&v| v <= t).clamp(1, p.len() - 1) - 1;
            let span = s[i + 1] - s[i];
            let u = if span > 0.0 { (t - s[i]) / span } else { 0.0 };
            let x = [
                p[i][0] + (p[i + 1][0] - p[i][0]) * u,
                p[i][1] + (p[i + 1][1] - p[i][1]) * u,
            ];
            let weights = mean_value(&polygon, x)
                .ok_or("a line of the cross-field layout has a point without a place")?;
            through.push(weights);
        }
        curves.push(CurvedEdge {
            vertices,
            through: Through::Mean(through),
        });
    }
    for &[ca, cb, a, b] in &inner_sides {
        // the wall line runs counter-clockwise from a to b
        let (Place::Wall(from), Place::Wall(to)) = (places[a], places[b]) else {
            return Err("a node of the wall is not on the wall".into());
        };
        let to = if to <= from { to + count as f64 } else { to };
        curves.push(CurvedEdge {
            vertices: [number[ca], number[cb]],
            through: Through::Off { from, to, depth },
        });
    }
    Ok(SectionLayout {
        name: if ring_on {
            CROSS_FIELD_RING
        } else {
            CROSS_FIELD
        },
        wall: wall.iter().map(|w| w.0).collect(),
        inner,
        quads: quads.iter().map(|q| q.map(|v| number[v])).collect(),
        samples,
        curves,
        copies: copies
            .iter()
            .enumerate()
            .filter(|&(_, &c)| c != usize::MAX)
            .map(|(v, &c)| (number[c], number[v]))
            .collect(),
    })
}

/// The square root of a loop's area: the size the ring's thickness is a
/// share of.
fn signed_area_abs_sqrt(points: &[P2]) -> f64 {
    let n = points.len();
    let area: f64 = 0.5
        * (0..n)
            .map(|i| {
                let (a, b) = (points[i], points[(i + 1) % n]);
                a[0] * b[1] - a[1] * b[0]
            })
            .sum::<f64>();
    area.abs().sqrt().max(f64::MIN_POSITIVE)
}

/// The ring along the wall is this share of the distance from a wall
/// vertex of the layout to its nearest other vertex.
const RING_SHARE: f64 = 0.3;

/// What each corner of the loop (sorted, deduplicated) is: `None` a sharp
/// corner, where the wall turns at the point, `Some` a rounded one, whose
/// turn is spread over a stretch of the loop (a fillet), with the quarter
/// turns it stands for (+1 a convex rounding, −1 a re-entrant one). A
/// corner that turns over [`WINDOW`] of the loop either side (at most half
/// way to the next corners) by more than [`ROUNDED_DEG`] beyond its turn
/// at the point is rounded.
fn corner_kinds(points: &[P2], corners: &[usize]) -> Vec<Option<i32>> {
    let n0 = points.len();
    let m = corners.len();
    if m == 0 || n0 < 4 || corners.iter().any(|&c| c >= n0) {
        return vec![None; m];
    }
    // The loop without its tiny pieces (a slice through two facets of a
    // curved wall leaves a piece of a ten-thousandth beside each facet
    // edge, in any direction): the corners stay.
    let perimeter0: f64 = (0..n0)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n0]);
            (b[0] - a[0]).hypot(b[1] - a[1])
        })
        .sum();
    let tiny = TINY_PIECE * perimeter0;
    let mut keep: Vec<usize> = Vec::with_capacity(n0);
    for i in 0..n0 {
        let far =
            |j: usize| (points[i][0] - points[j][0]).hypot(points[i][1] - points[j][1]) >= tiny;
        let after_last = keep.last().is_none_or(|&j| far(j));
        let before_first = i + 1 < n0 || keep.first().is_none_or(|&j| far(j));
        // a point a tiny piece before a corner goes as one after it
        let off_corners = corners.iter().all(|&c| far(c));
        if corners.contains(&i) || (after_last && before_first && off_corners) {
            keep.push(i);
        }
    }
    let n = keep.len();
    if n < 4 {
        return vec![None; m];
    }
    let at = |i: isize| points[keep[i.rem_euclid(n as isize) as usize]];
    let length = |i: isize| {
        let (a, b) = (at(i), at(i + 1));
        (b[0] - a[0]).hypot(b[1] - a[1])
    };
    let perimeter: f64 = (0..n as isize).map(length).sum();
    // the turn of the loop at point i, to the left positive
    let turn = |i: isize| {
        let (a, b, c) = (at(i - 1), at(i), at(i + 1));
        let (u, v) = ([b[0] - a[0], b[1] - a[1]], [c[0] - b[0], c[1] - b[1]]);
        (u[0] * v[1] - u[1] * v[0])
            .atan2(u[0] * v[0] + u[1] * v[1])
            .to_degrees()
    };
    let area: f64 = (0..n as isize)
        .map(|i| at(i)[0] * at(i + 1)[1] - at(i)[1] * at(i + 1)[0])
        .sum();
    let way = if area < 0.0 { -1.0 } else { 1.0 };
    let gap = |from: isize, to: isize| -> f64 {
        let mut d = 0.0;
        let mut i = from;
        while i.rem_euclid(n as isize) != to.rem_euclid(n as isize) {
            d += length(i);
            i += 1;
        }
        d
    };
    let place = |c: usize| keep.binary_search(&c).map_or(0, |i| i as isize);
    (0..m)
        .map(|k| {
            let c = place(corners[k]);
            let (prev, next) = (place(corners[(k + m - 1) % m]), place(corners[(k + 1) % m]));
            let window = WINDOW * perimeter;
            let (reach_back, reach_ahead) = if m > 1 {
                (
                    (0.5 * gap(prev, c)).min(window),
                    (0.5 * gap(c, next)).min(window),
                )
            } else {
                (window, window)
            };
            let (mut lo, mut done) = (c, 0.0);
            while done + length(lo - 1) <= reach_back {
                done += length(lo - 1);
                lo -= 1;
            }
            let (mut hi, mut done) = (c, 0.0);
            while done + length(hi) <= reach_ahead {
                done += length(hi);
                hi += 1;
            }
            if lo >= c || hi <= c {
                return None;
            }
            // the turn over the window: the turns at its points, summed (a
            // half round turns by half a turn, either way round by the
            // directions of its ends alone)
            let wide: f64 = (lo + 1..hi).map(turn).sum();
            let here = turn(c);
            if wide.abs() - here.abs() <= ROUNDED_DEG {
                None
            } else if wide * way > 0.0 {
                Some(1)
            } else {
                Some(-1)
            }
        })
        .collect()
}

/// A corner whose turn over [`WINDOW`] of the loop either side exceeds its
/// turn at the point by more than this (degrees) is rounded.
const ROUNDED_DEG: f64 = 20.0;
/// A rounded corner is told from a sharp one within this share of the
/// loop either side.
const WINDOW: f64 = 0.05;
/// Pieces of the loop shorter than this share of it are left out when its
/// corners are told sharp from rounded.
const TINY_PIECE: f64 = 1e-3;

/// A line of a cross-field layout counts as curved when it leaves the chord
/// of its ends by more than this share of the chord.
const CURVED: f64 = 1e-3;
/// The points kept on a curved line, as on a wall edge.
const CURVE_POINTS: usize = 7;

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

/// A station's loop with its parameter: u in [0, anchors) to a point.
struct Param<'a> {
    points: &'a [Vec3],
    s: Vec<f64>,
    at: &'a [f64],
}

impl<'a> Param<'a> {
    fn new(ring: &'a Ring, at: &'a [f64]) -> Self {
        Self {
            points: &ring.points,
            s: arc(&ring.points),
            at,
        }
    }

    fn length(&self, u: f64) -> f64 {
        let perimeter = self.s[self.points.len()];
        let count = self.at.len();
        let m = (u.floor() as usize).min(count - 1);
        // the anchors are in order around the loop, but the loop's first
        // point may lie between any two of them (one anchor alone: once
        // round the loop from it)
        let a = self.at[m];
        let mut b = self.at[(m + 1) % count];
        while b <= a {
            b += perimeter;
        }
        a + (u - m as f64) * (b - a)
    }

    fn point(&self, u: f64) -> Vec3 {
        at_arc(self.points, &self.s, self.length(u))
    }

    /// The loop parameter at arc length `t` from the loop's first point
    /// (the inverse of [`Param::length`]), whole on an anchor.
    fn parameter(&self, t: f64) -> f64 {
        let perimeter = self.s[self.points.len()];
        let count = self.at.len();
        // the anchors' arc lengths rising from anchor 0, once round
        let mut at: Vec<f64> = Vec::with_capacity(count + 1);
        for &a in self.at {
            let mut a = a;
            if let Some(&last) = at.last() {
                while a <= last {
                    a += perimeter;
                }
            }
            at.push(a);
        }
        at.push(at[0] + perimeter);
        let t = at[0] + (t - at[0]).rem_euclid(perimeter);
        let m = at.partition_point(|&a| a <= t).clamp(1, count) - 1;
        let side = at[m + 1] - at[m];
        let u = m as f64 + (t - at[m]) / side;
        let whole = u.round();
        if (u - whole).abs() * side < 1e-9 * perimeter {
            if whole >= count as f64 { 0.0 } else { whole }
        } else {
            u
        }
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

/// Whether the loop parameter `u` lies on the side of the loop that is on
/// the axis ([`Stations::axis`]), its two anchors included.
fn on_axis(st: &Stations, anchors: usize, u: f64) -> bool {
    match st.axis {
        Some(m) => {
            let (a, b) = (m as f64, (m + 1) as f64);
            (u >= a && u <= b) || (m + 1 == anchors && u == 0.0)
        }
        None => false,
    }
}

/// The position of layout vertex `v` at station `k`.
fn vertex(layout: &SectionLayout, st: &Stations, param: &[Param], k: usize, v: usize) -> Vec3 {
    let w = layout.wall.len();
    // the side on the axis is the axis: no wall to move its points onto
    let anchors = param[k].at.len();
    let on_wall = |u: f64| {
        let p = param[k].point(u);
        if on_axis(st, anchors, u) {
            p
        } else {
            st.wall(k, p)
        }
    };
    if v < w {
        return on_wall(layout.wall[v]);
    }
    match &layout.inner[v - w] {
        Inner::Under { wall, fraction } => {
            let c = st.rings[k].centroid;
            c + (on_wall(layout.wall[*wall]) - c) * *fraction
        }
        Inner::Mean(weights) => mean(layout, &param[k], weights),
        Inner::Off { wall, depth } => {
            let u = layout.wall[*wall];
            on_wall(u)
                + inward(st, &param[k], k, u, anchors) * (*depth * st.rings[k].area.abs().sqrt())
        }
    }
}

/// The inward mitre at loop parameter `u` of station `k`: the bisector of
/// the wall's inward normals just before and after `u`, as long as it must
/// be to stand one unit off both.
fn inward(st: &Stations, param: &Param, k: usize, u: f64, anchors: usize) -> Vec3 {
    let ring = &st.rings[k];
    let n = anchors as f64;
    let delta = 0.02;
    let (a, x, b) = (
        param.point((u - delta).rem_euclid(n)),
        param.point(u),
        param.point((u + delta).rem_euclid(n)),
    );
    // which way round the loop runs about the station's normal
    let c = ring.centroid;
    let m = ring.points.len();
    let turn: f64 = (0..m)
        .map(|i| {
            (ring.points[i] - c)
                .cross(ring.points[(i + 1) % m] - c)
                .dot(ring.normal)
        })
        .sum();
    let sign = if turn >= 0.0 { 1.0 } else { -1.0 };
    let (d_in, d_out) = (unit(x - a), unit(b - x));
    let (n_in, n_out) = (
        ring.normal.cross(d_in) * sign,
        ring.normal.cross(d_out) * sign,
    );
    let mid = unit(n_in + n_out);
    let cos = mid.dot(n_in).max(0.3);
    mid * (1.0 / cos)
}

/// The weighted mean of a station's loop points at the layout's samples.
fn mean(layout: &SectionLayout, param: &Param, weights: &[f64]) -> Vec3 {
    weights
        .iter()
        .zip(&layout.samples)
        .fold(Vec3::ZERO, |sum, (&weight, &u)| {
            sum + param.point(u) * weight
        })
}

/// The points of the layout edge from vertex `a` to vertex `b` at station
/// `k`, when it is a curved line: in that order.
fn curved(
    layout: &SectionLayout,
    st: &Stations,
    param: &[Param],
    k: usize,
    a: usize,
    b: usize,
) -> Option<Vec<Vec3>> {
    let c = layout
        .curves
        .iter()
        .find(|c| c.vertices == [a, b] || c.vertices == [b, a])?;
    let mut points: Vec<Vec3> = match &c.through {
        Through::Mean(through) => through
            .iter()
            .map(|weights| mean(layout, &param[k], weights))
            .collect(),
        Through::Off { from, to, depth } => {
            let ends = c.vertices.map(|v| vertex(layout, st, param, k, v));
            off_wall(st, &param[k], k, [*from, *to], *depth, ends)
        }
    };
    if c.vertices != [a, b] {
        points.reverse();
    }
    Some(points)
}

/// Points of a ring's inner side at station `k`: the wall between the loop
/// parameters `span` moved into the section along its own inward normal by
/// `depth` times the square root of the section's area, between the ring's
/// two vertices `ends`.
///
/// The normal is that of the wall between the two parameters alone, so the
/// line keeps its distance from this piece of the wall up to its ends. Past
/// a corner that closes (a mitre before the wall's end) and inside a fillet
/// tighter than the ring is thick the moved wall runs back on itself; a
/// point that does not lead on from the last one towards the end vertex,
/// along the wall, is left out.
fn off_wall(
    st: &Stations,
    param: &Param,
    k: usize,
    span: [f64; 2],
    depth: f64,
    ends: [Vec3; 2],
) -> Vec<Vec3> {
    let ring = &st.rings[k];
    let n = param.at.len() as f64;
    let thickness = depth * ring.area.abs().sqrt();
    let [from, to] = span;
    // which way round the loop runs about the station's normal
    let c = ring.centroid;
    let m = ring.points.len();
    let turn: f64 = (0..m)
        .map(|i| {
            (ring.points[i] - c)
                .cross(ring.points[(i + 1) % m] - c)
                .dot(ring.normal)
        })
        .sum();
    let sign = if turn >= 0.0 { 1.0 } else { -1.0 };
    let at = |u: f64| param.point(u.rem_euclid(n));
    let delta = 0.02f64.min(0.25 * (to - from));
    let margin = OFF_MARGIN * thickness;
    let mut points = Vec::with_capacity(OFF_POINTS);
    let mut last = ends[0];
    for j in 1..=OFF_POINTS {
        let u = from + (to - from) * j as f64 / (OFF_POINTS + 1) as f64;
        let along = unit(at((u + delta).min(to)) - at((u - delta).max(from)));
        let normal = ring.normal.cross(along) * sign;
        let x = at(u);
        let x = if on_axis(st, param.at.len(), u.rem_euclid(n)) {
            x
        } else {
            st.wall(k, x)
        };
        let p = x + normal * thickness;
        if (p - last).dot(along) > margin && (ends[1] - p).dot(along) > margin {
            points.push(p);
            last = p;
        }
    }
    points
}

/// Points of a ring's inner side between its two vertices, before those
/// that run back are left out.
const OFF_POINTS: usize = 15;
/// A point of a ring's inner side leads on by at least this share of the
/// ring's thickness.
const OFF_MARGIN: f64 = 0.1;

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

/// The share of a side that leaves the axis the kite at the axis takes, and
/// the cells of the rest of the side: the first `turn` of the side's `out`
/// cells (the kite has `turn` cells across the turn, so as many along the
/// side), and never more than `most` of the side.
fn kite_share(out: usize, turn: usize, most: f64) -> (f64, usize) {
    let share = turn as f64 / out.max(1) as f64;
    if share < most {
        (share, out - turn)
    } else {
        (most, ((out as f64 * (1.0 - most)).round() as usize).max(1))
    }
}

/// The last of `cells` cells that grow by one ratio from `first` and fill
/// `length` (the ratio is below one when they have to shrink to fit).
fn last_cell(first: f64, length: f64, cells: usize) -> f64 {
    if cells <= 1 || !(first > 0.0 && length > 0.0) {
        return length;
    }
    let total = |r: f64| {
        if (r - 1.0).abs() < 1e-12 {
            first * cells as f64
        } else {
            first * (r.powi(cells as i32) - 1.0) / (r - 1.0)
        }
    };
    let (mut lo, mut hi) = (1e-3f64, 1e3f64);
    for _ in 0..200 {
        let mid = (lo * hi).sqrt();
        if total(mid) < length {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    first * (lo * hi).sqrt().powi(cells as i32 - 1)
}

/// The fewest cells that reach `length` from a first cell `first` with a
/// growth of at most `growth`.
pub(super) fn geometric_cells(first: f64, length: f64, growth: f64) -> usize {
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
    // sixteen points round the loop, the same loop parameters at every
    // station
    let round = st.anchors[0].len() as f64;
    let samples: Vec<Vec<Vec3>> = (0..n)
        .map(|k| {
            (0..16)
                .map(|j| param[k].point(j as f64 * round / 16.0) - st.rings[k].centroid)
                .collect()
        })
        .collect();
    // Round a closed sweep the path goes on behind its last station and
    // before its first (station m is station 0), so a chord there runs
    // across the place where the loop was cut open, up to the nearest
    // pinned station on the other side.
    let centre = |i: isize| -> Vec3 {
        let i = if st.closed {
            i.rem_euclid(m as isize)
        } else {
            i.clamp(0, m as isize)
        };
        st.rings[i as usize].centroid
    };
    let (first_pin, last_pin) = (ends[1] as isize, ends[ends.len() - 2] as isize);
    for piece in ends.windows(2) {
        let (lo, hi) = (piece[0], piece[1]);
        let (reach_lo, reach_hi) = if st.closed {
            (
                if lo == 0 {
                    last_pin - m as isize
                } else {
                    lo as isize
                },
                if hi == m {
                    first_pin + m as isize
                } else {
                    hi as isize
                },
            )
        } else {
            (lo as isize, hi as isize)
        };
        let tangent = |k: usize| -> Vec3 {
            let (k, window) = (k as isize, window as isize);
            unit(centre((k + window).min(reach_hi)) - centre((k - window).max(reach_lo)))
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

/// The point at `t` (a share of the arc length) of a path from its first
/// point to its last, with the path's points strictly before it and
/// strictly after it.
fn split_path(path: &[Vec3], t: f64) -> (Vec3, Vec<Vec3>, Vec<Vec3>) {
    let s = {
        let mut s = vec![0.0; path.len()];
        for i in 1..path.len() {
            s[i] = s[i - 1] + (path[i] - path[i - 1]).length();
        }
        s
    };
    let total = s.last().copied().unwrap_or(0.0);
    let at_len = t * total;
    let i = s
        .partition_point(|&v| v <= at_len)
        .clamp(1, path.len().max(2) - 1)
        - 1;
    let span = s.get(i + 1).copied().unwrap_or(total) - s[i];
    let u = if span > 0.0 {
        (at_len - s[i]) / span
    } else {
        0.0
    };
    let at = match path.get(i + 1) {
        Some(&next) => path[i] + (next - path[i]) * u,
        None => path[i],
    };
    let tiny = 1e-9 * total;
    let before = (1..path.len().saturating_sub(1))
        .filter(|&j| s[j] < at_len - tiny)
        .map(|j| path[j])
        .collect();
    let after = (1..path.len().saturating_sub(1))
        .filter(|&j| s[j] > at_len + tiny)
        .map(|j| path[j])
        .collect();
    (at, before, after)
}

/// A block from its two faces (its k axis from `low` to `high`), the faces
/// swapped when that is not right-handed.
fn oriented(points: &[Vec3], low: [usize; 4], high: [usize; 4], cells: [usize; 3]) -> BlockSpec {
    let p = |v: usize| points[v];
    let [a, b, c, d] = low.map(p);
    let [e, f, g, h] = high.map(p);
    let di = (b - a) + (c - d) + (f - e) + (g - h);
    let dj = (d - a) + (c - b) + (h - e) + (g - f);
    let dk = (e - a) + (f - b) + (g - c) + (h - d);
    let (low, high) = if di.cross(dj).dot(dk) >= 0.0 {
        (low, high)
    } else {
        (high, low)
    };
    BlockSpec {
        vertices: [
            low[0], low[1], low[2], low[3], high[0], high[1], high[2], high[3],
        ],
        cells,
        domain: "fluid".into(),
    }
}

/// Carry `layout` along the stations and write the block topology.
pub fn carry(
    st: &Stations,
    layout: &SectionLayout,
    o: &CarryOptions,
) -> Result<SweptBlocks, String> {
    let n = st.rings.len();
    if n < 2 || st.anchors.len() != n || st.sharp_at.len() != n || st.pinned.len() != n {
        return Err("a sweep needs at least two stations with their corners".into());
    }
    let anchors = st.anchors[0].len();
    if anchors == 0 || st.anchors.iter().any(|a| a.len() != anchors) {
        return Err("a sweep needs the same anchors on the loop of every station".into());
    }
    if let Some(p) = layout.problem(anchors) {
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
        .map(|k| Param::new(&st.rings[k], &st.anchors[k]))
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
    // Block stations and vertices. A sweep that closes on itself has no
    // block station at its end: the blocks of its last segment end on the
    // vertices of the first station.
    let mut block_stations: Vec<usize> = segs.iter().map(|s| s.stations[0]).collect();
    if st.closed {
        if segs.len() < 3 {
            return Err(format!(
                "a sweep that closes on itself needs at least three segments, and this one has {}",
                segs.len()
            ));
        }
    } else {
        block_stations.push(n - 1);
    }
    let turns = block_stations.len();
    let pos = |k: usize, v: usize| {
        let k = if st.closed && k == n - 1 { 0 } else { k };
        vertex(layout, st, &param, k, v)
    };
    // the layout's vertices on the side on the axis: the same points at
    // every station, one block vertex each
    let axis_vertex = |v: usize| v < w && on_axis(st, anchors, layout.wall[v]);
    let mut index: Vec<Vec<usize>> = Vec::with_capacity(turns);
    let mut vertices = Vec::with_capacity(block_stations.len() * nv);
    for (s, &k) in block_stations.iter().enumerate() {
        let row = (0..nv)
            .map(|v| {
                if s > 0 && axis_vertex(v) {
                    index[0][v]
                } else {
                    vertices.push(pos(k, v));
                    vertices.len() - 1
                }
            })
            .collect();
        index.push(row);
    }
    let id = |s: usize, v: usize| index[s % turns][v];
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
    // a wall vertex where two walls meet at a sharp corner in every section
    // (a rounded corner has no wall across it)
    let whole = |u: f64| (u - u.round()).abs() < 1e-12;
    let all_sharp = st.sharp_at.iter().all(|&s| s);
    let rounded = rounded_anchors(st);
    let sharp_vertex = |v: usize| {
        v < w
            && all_sharp
            && whole(layout.wall[v])
            && !(layout.copies.is_empty()
                && rounded
                    .get((layout.wall[v].round() as usize) % anchors)
                    .copied()
                    .unwrap_or(false))
    };
    // a vertex on the wall: every vertex of the loop but those inside the
    // side on the axis (its two ends are where a wall meets the axis)
    let wall_vertex = |v: usize| v < w && !(axis_vertex(v) && !whole(layout.wall[v]));
    // an edge of the section on the axis
    let axis_edge =
        |a: usize, b: usize| on_wall(a, b).is_some() && axis_vertex(a) && axis_vertex(b);
    // whether the other side at the anchor of wall vertex `v`, the one an
    // edge along `side` does not run along, is a wall (not the axis)
    let other_is_wall = |v: usize, side: usize| -> bool {
        match st.axis {
            None => true,
            Some(m) => {
                let a = (layout.wall[v].round() as usize) % anchors;
                let other = if a == side {
                    (a + anchors - 1) % anchors
                } else {
                    a
                };
                other != m
            }
        }
    };
    // The ends of an edge that have a wall across them, where the wall
    // spacing goes when one is asked for: an end on the wall of an edge
    // that runs into the section, and an end in a sharp corner of an edge
    // that runs along the wall (the corner's other wall is across it; the
    // axis is no wall).
    let wall_ends_of = |a: usize, b: usize| -> [bool; 2] {
        if let Some((x, y)) = on_wall(a, b) {
            let side = (layout.wall[x].floor() as usize).min(anchors - 1);
            let ends = [
                sharp_vertex(x) && other_is_wall(x, side),
                sharp_vertex(y) && other_is_wall(y, side),
            ];
            if x == a { ends } else { [ends[1], ends[0]] }
        } else if sharp_vertex(a) && sharp_vertex(b) {
            [true, true]
        } else {
            [wall_vertex(a), wall_vertex(b)]
        }
    };
    // The inner side of a ring block has the ends of its side on the wall.
    // A line that leaves the ring at the copy of a sharp corner (two leave
    // where the wall turns away from the section; neither is the line to
    // the corner itself nor an inner side of the ring) starts there with
    // the wall spacing: the ring's inner sides end with it at that copy,
    // and cells of the plain size beside them would be many times larger.
    let copy_of = |v: usize| layout.copies.iter().find(|c| c.0 == v).map(|c| c.1);
    let corner_copy = |v: usize, other: usize| {
        copy_of(v).is_some_and(|x| {
            x != other
                && sharp_vertex(x)
                && (0..2).all(|i| {
                    let a = (layout.wall[x].round() as usize) % anchors;
                    st.axis != Some((a + anchors - i) % anchors)
                })
        })
    };
    // the length of every layout edge, the shortest and the longest over
    // the block stations
    let edge_lens = |a: usize, b: usize| -> (f64, f64) {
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
                None => {
                    let mut path = vec![pos(k, a)];
                    path.extend(curved(layout, st, &param, k, a, b).unwrap_or_default());
                    path.push(pos(k, b));
                    path.windows(2).map(|w| (w[1] - w[0]).length()).sum()
                }
            })
            .fold((f64::INFINITY, 0.0), |(least, most), l: f64| {
                (least.min(l), most.max(l))
            })
    };
    // the longest: no cell is larger than asked where the section widens
    let edge_len = |a: usize, b: usize| edge_lens(a, b).1;
    // The ring along the wall, when the layout has one: an edge across it
    // runs from a wall vertex to its copy. Where the wall has a corner (or
    // meets the axis) that edge stands on a mitre and is longer than the
    // ring is thick; elsewhere it is normal to the wall.
    let across = |a: usize, b: usize| copy_of(a) == Some(b) || copy_of(b) == Some(a);
    let on_mitre = |a: usize, b: usize| {
        let v = if copy_of(a) == Some(b) { b } else { a };
        let anchor = (layout.wall[v].round() as usize) % anchors;
        whole(layout.wall[v]) && !rounded.get(anchor).copied().unwrap_or(false)
    };
    let ring_thickness = edge_ids
        .keys()
        .filter(|&&(a, b)| across(a, b))
        .map(|&(a, b)| edge_len(a, b))
        .fold(None, |least: Option<f64>, l| {
            Some(least.map_or(l, |m| m.min(l)))
        });
    // The cells across the ring. An edge on a mitre is longer than the
    // ring is thick and would take more cells than the lines between two
    // mitres have room for: those are normal to the wall, take the first
    // cell of the mitres as it is, and with too many cells shrink away
    // from the wall (0.05, 0.03, 0.01 in a ring 0.09 thick, beside cells
    // of 0.2). So a mitre takes no more cells than fill the ring's
    // thickness without shrinking.
    let ring_cells = match (o.first_height, ring_thickness) {
        (Some(h), Some(t)) => {
            let fit = geometric_cells(h, t, o.max_growth).max((t / h).floor() as usize);
            edge_ids
                .keys()
                .filter(|&&(a, b)| across(a, b))
                .map(|&(a, b)| {
                    let cells = geometric_cells(h, edge_len(a, b), o.max_growth);
                    if on_mitre(a, b) {
                        cells.min(fit)
                    } else {
                        cells
                    }
                })
                .max()
        }
        _ => None,
    };
    // the ring's last cell, at its inner side, on a line normal to the wall
    // (whose first cell is no longer than its even one, see `fitting`)
    let ring_last = match (o.first_height, ring_thickness, ring_cells) {
        (Some(h), Some(t), Some(cells)) => Some(last_cell(h.min(t / cells as f64), t, cells)),
        _ => None,
    };
    // The cell length asked at each end of an edge (none: no clustering
    // there). A line that leaves the ring into the section starts with the
    // ring's last cell, so the cells grow on from the ring instead of
    // jumping to the plain size.
    let spacings = |a: usize, b: usize| -> [Option<f64>; 2] {
        let Some(h) = o.first_height else {
            return [None, None];
        };
        match (copy_of(a), copy_of(b)) {
            (Some(x), Some(y)) if on_wall(x, y).is_some() => {
                wall_ends_of(x, y).map(|e| e.then_some(h))
            }
            _ => {
                let ends = wall_ends_of(a, b);
                let end = |v: usize, other: usize, wall: bool| {
                    if wall || corner_copy(v, other) {
                        Some(h)
                    } else if copy_of(v).is_some() && !across(a, b) {
                        ring_last
                    } else {
                        None
                    }
                };
                [end(a, b, ends[0]), end(b, a, ends[1])]
            }
        }
    };
    // the fewest cells of an edge with those cell lengths at its ends
    let layer_cells = |a: usize, b: usize| -> usize {
        if across(a, b) {
            return ring_cells.unwrap_or(1);
        }
        let len = edge_len(a, b);
        match spacings(a, b) {
            [Some(p), Some(q)] => {
                geometric_cells(p, 0.5 * len, o.max_growth)
                    + geometric_cells(q, 0.5 * len, o.max_growth)
            }
            [None, None] => 1,
            [Some(p), None] | [None, Some(p)] => geometric_cells(p, len, o.max_growth),
        }
    };
    let mut count: HashMap<usize, usize> = HashMap::new();
    for (&(a, b), &e) in &edge_ids {
        let len = edge_len(a, b);
        let mut cells = ((len / cell).round() as usize).max(1);
        cells = cells.max(layer_cells(a, b));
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
            cells = cells.max(layer_cells(a, b));
        }
        count.insert(r, cells);
    }
    let cells_of = |a: usize, b: usize| -> usize { count[&root_of(a, b)] };
    // the cells along each segment; about an axis every segment has as
    // many, which the blocks split at the axis need (their two sides
    // across the turn are one class)
    let mut axial: Vec<usize> = segs
        .iter()
        .map(|seg| {
            let length = if o.along_longest {
                // the longest path of a vertex of the layout through the
                // stations of the segment
                let [a, b] = seg.stations;
                (0..nv)
                    .map(|v| {
                        (a..b)
                            .map(|k| (pos(k + 1, v) - pos(k, v)).length())
                            .sum::<f64>()
                    })
                    .fold(seg.length, f64::max)
            } else {
                seg.length
            };
            ((length / cell).round() as usize).max(1)
        })
        .collect();
    let total: f64 = segs.iter().map(|seg| seg.length).sum();
    if o.min_cells_along > 0 && total > 0.0 {
        for (c, seg) in axial.iter_mut().zip(&segs) {
            let least = (o.min_cells_along as f64 * seg.length / total - 1e-9).ceil() as usize;
            *c = (*c).max(least);
        }
    }
    if st.axis.is_some() {
        let most = axial.iter().copied().max().unwrap_or(1);
        axial.iter_mut().for_each(|c| *c = most);
    }
    // An end cell is never longer than the even cell of its edge, at the
    // station where the edge is shortest. An edge that shares its count
    // with a longer one has more cells than its own length asks for, and a
    // law with larger cells at its ends than between them would be the
    // wall spacing turned round. The edge keeps its law (now even), so the
    // grid lines beside it still take their end cells from it.
    let fitting = |a: usize, b: usize| -> [Option<f64>; 2] {
        let even = edge_lens(a, b).0 / cells_of(a, b) as f64;
        spacings(a, b).map(|s| s.map(|s| s.min(even)))
    };
    let law = |ends: [Option<f64>; 2]| match ends {
        [Some(first), Some(last)] => Distribution::Tanh { first, last },
        [Some(spacing), None] => Distribution::Geometric {
            spacing,
            at: EdgeEnd::Start,
        },
        [None, Some(spacing)] => Distribution::Geometric {
            spacing,
            at: EdgeEnd::End,
        },
        [None, None] => Distribution::Uniform,
    };
    // the quadrilaterals on the axis, each with its edge on it first
    let mut on_axis_quads: Vec<[usize; 4]> = Vec::new();
    for q in &layout.quads {
        let at = (0..4).find(|&i| axis_edge(q[i], q[(i + 1) % 4]));
        match at {
            Some(i) => {
                let q = [q[i], q[(i + 1) % 4], q[(i + 2) % 4], q[(i + 3) % 4]];
                if axis_vertex(q[2]) || axis_vertex(q[3]) {
                    return Err("a block of the section has more than one side on the axis".into());
                }
                on_axis_quads.push(q);
            }
            None if q.iter().any(|&v| axis_vertex(v)) => {
                return Err(
                    "a block of the section touches the axis in a corner alone; it would collapse there"
                        .into(),
                );
            }
            None => {}
        }
    }
    if st.axis.is_some() && (segs.len() < 2 || !segs.len().is_multiple_of(2)) {
        return Err(format!(
            "the blocks at the axis need the turn in pairs of segments, and it has {}",
            segs.len()
        ));
    }
    let is_axis_quad = |q: &[usize; 4]| q.iter().filter(|&&v| axis_vertex(v)).count() >= 2;
    // blocks, patches
    let mut blocks = Vec::new();
    let mut wall_faces = Vec::new();
    for (s, &along) in axial.iter().enumerate() {
        for q in layout.quads.iter().filter(|q| !is_axis_quad(q)) {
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
                cells: [cells_of(q[0], q[1]), cells_of(q[1], q[2]), along],
                domain: "fluid".into(),
            });
        }
        for q in &layout.quads {
            for i in 0..4 {
                if let Some((a, b)) = on_wall(q[i], q[(i + 1) % 4])
                    && !axis_vertex(a)
                    && !axis_vertex(b)
                {
                    wall_faces.push([id(s, a), id(s, b), id(s + 1, b), id(s + 1, a)]);
                }
            }
        }
    }
    let end_faces = |s: usize| -> Vec<[usize; 4]> {
        layout
            .quads
            .iter()
            .filter(|q| !is_axis_quad(q))
            .map(|q| [id(s, q[0]), id(s, q[1]), id(s, q[2]), id(s, q[3])])
            .collect()
    };
    let (mut start_faces, mut finish_faces) = (end_faces(0), end_faces(segs.len()));
    // edges: the section's edges at every block station (an edge on the
    // axis once: it is the same at every station; one from the axis into
    // the section is split with the blocks at the axis)
    let mut edges = Vec::new();
    for (s, &k) in block_stations.iter().enumerate() {
        for &(a, b) in used.keys() {
            if (axis_vertex(a) || axis_vertex(b)) && !(axis_edge(a, b) && s == 0) {
                continue;
            }
            let (pa, pb) = (pos(k, a), pos(k, b));
            let (first, second, through) = match on_wall(a, b) {
                Some((x, y)) => {
                    let through = if axis_edge(x, y) {
                        Vec::new()
                    } else {
                        param[k]
                            .between(layout.wall[x], layout.wall[y], 7)
                            .into_iter()
                            .map(|p| st.wall(k, p))
                            .collect()
                    };
                    (x, y, through)
                }
                None => (
                    a,
                    b,
                    curved(layout, st, &param, k, a, b).unwrap_or_default(),
                ),
            };
            let (p0, p1) = if first == a { (pa, pb) } else { (pb, pa) };
            let distribution = law(fitting(first, second));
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
        for v in (0..nv).filter(|&v| !axis_vertex(v)) {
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
    // The blocks at the axis. A quadrilateral with a side on the axis
    // turned about it is a wedge, whose side on the axis would collapse.
    // Over each pair of segments it is split as a triangle is split from
    // its centre (the triangle split of the template catalogue): a kite at
    // the axis, its corners on the two sides of the quadrilateral that
    // leave the axis (at the stations that end the pair; further out in
    // the middle so that the kite has right angles there), and two blocks
    // between the kite and the rest. The kite takes the first cells of
    // those sides, as many as it has across the turn, so its cells are as
    // long as the ones the sides would have had (never more than
    // `core_fraction` of a side): a kite of two wide cells beside a side
    // of twenty would put wide cells next to narrow ones, and where thin
    // cell layers cross it (a wall spacing carried over from another
    // wall) its wide wedge-shaped cells are skewed.
    if st.axis.is_some() && !on_axis_quads.is_empty() {
        // the points of a side that leaves the axis at block station s,
        // from its vertex on the axis out
        let side_path = |s: usize, o: usize, b: usize| -> Vec<Vec3> {
            let k = block_stations[s];
            let mut path = vec![pos(k, o)];
            match on_wall(o, b) {
                Some((x, y)) => {
                    let mut between: Vec<Vec3> = param[k]
                        .between(layout.wall[x], layout.wall[y], 15)
                        .into_iter()
                        .map(|p| st.wall(k, p))
                        .collect();
                    if x != o {
                        between.reverse();
                    }
                    path.extend(between);
                }
                None => path.extend(curved(layout, st, &param, k, o, b).unwrap_or_default()),
            }
            path.push(pos(k, b));
            path
        };
        let mut extra: HashMap<(usize, usize, usize), usize> = HashMap::new();
        let mut done: std::collections::HashSet<(usize, usize)> = Default::default();
        let mut wall_pie = Vec::new();
        for q in &on_axis_quads {
            let [oa, ob, bb, ba] = *q;
            let n_out = cells_of(oa, ba);
            let k_cells = cells_of(oa, ob);
            let along_law = law(fitting(oa, ob));
            let (f, n_radial) = kite_share(n_out, axial[0], o.core_fraction);
            for p in 0..segs.len() / 2 {
                let ss = [2 * p, 2 * p + 1, 2 * p + 2];
                // the turn of the pair, and how far out the kite's middle
                // corner goes for right angles at its other two
                let (n0, n2) = (
                    st.rings[block_stations[ss[0] % turns]].normal,
                    st.rings[block_stations[ss[2] % turns]].normal,
                );
                let beta = n0.dot(n2).clamp(-1.0, 1.0).acos();
                let g = f / (0.5 * beta).cos();
                if !(g > 0.0 && g < 0.95) {
                    return Err(format!(
                        "a pair of segments at the axis turns {:.0}°, too far for the blocks at the axis",
                        beta.to_degrees()
                    ));
                }
                let n_turn = axial[ss[0]];
                // the corner of the kite on the side (o, b) at block station
                // s, made once and shared with the quadrilateral beside
                let mut corner = |s: usize,
                                  o: usize,
                                  b: usize,
                                  t: f64,
                                  vertices: &mut Vec<Vec3>,
                                  edges: &mut Vec<EdgeSpec>|
                 -> usize {
                    let s = s % turns;
                    if let Some(&v) = extra.get(&(o.min(b), o.max(b), s)) {
                        return v;
                    }
                    let path = side_path(s, o, b);
                    let (at, inside, outside) = split_path(&path, t);
                    // a point of the path between two of its points lies
                    // on a chord, under a curved wall (a dome at the axis)
                    let at = if on_wall(o, b).is_some() {
                        st.wall(block_stations[s], at)
                    } else {
                        at
                    };
                    let v = vertices.len();
                    vertices.push(at);
                    extra.insert((o.min(b), o.max(b), s), v);
                    // the side's two pieces: the one in the kite (none at
                    // the middle station: it runs inside the kite) and the
                    // one out to the rest of the section, which starts
                    // with cells as long as the kite's when it ends with
                    // the wall spacing
                    let ends = spacings(o, b);
                    let length: f64 = path.windows(2).map(|w| (w[1] - w[0]).length()).sum();
                    let kite_cell = f * length / n_turn as f64;
                    let outer_law = match ends[1] {
                        Some(h) if n_radial >= 3 && kite_cell + h < 0.9 * (1.0 - t) * length => {
                            Distribution::Tanh {
                                first: kite_cell,
                                last: h,
                            }
                        }
                        _ => law([None, ends[1]]),
                    };
                    let outer = curve(at, outside, pos(block_stations[s], b));
                    if outer != Curve::Line || outer_law != Distribution::Uniform {
                        edges.push(EdgeSpec {
                            vertices: [v, id(s, b)],
                            curve: outer,
                            distribution: outer_law,
                        });
                    }
                    if s.is_multiple_of(2) {
                        let inner = curve(pos(block_stations[s], o), inside, at);
                        if inner != Curve::Line {
                            edges.push(EdgeSpec {
                                vertices: [id(s, o), v],
                                curve: inner,
                                distribution: Distribution::Uniform,
                            });
                        }
                    }
                    v
                };
                let m0 = [
                    corner(ss[0], oa, ba, f, &mut vertices, &mut edges),
                    corner(ss[0], ob, bb, f, &mut vertices, &mut edges),
                ];
                let c1 = [
                    corner(ss[1], oa, ba, g, &mut vertices, &mut edges),
                    corner(ss[1], ob, bb, g, &mut vertices, &mut edges),
                ];
                let m2 = [
                    corner(ss[2], oa, ba, f, &mut vertices, &mut edges),
                    corner(ss[2], ob, bb, f, &mut vertices, &mut edges),
                ];
                let (o_ids, b0, b1, b2) = (
                    [id(0, oa), id(0, ob)],
                    [id(ss[0], ba), id(ss[0], bb)],
                    [id(ss[1], ba), id(ss[1], bb)],
                    [id(ss[2], ba), id(ss[2], bb)],
                );
                // the edges from one side of the quadrilateral to the
                // other take the law of its side on the axis
                for pair in [m0, c1, m2] {
                    if along_law != Distribution::Uniform && done.insert((pair[0], pair[1])) {
                        edges.push(EdgeSpec {
                            vertices: pair,
                            curve: Curve::Line,
                            distribution: along_law.clone(),
                        });
                    }
                }
                let pieces = [
                    (
                        [o_ids[0], m0[0], c1[0], m2[0]],
                        [o_ids[1], m0[1], c1[1], m2[1]],
                        [n_turn, n_turn],
                    ),
                    (
                        [m0[0], b0[0], b1[0], c1[0]],
                        [m0[1], b0[1], b1[1], c1[1]],
                        [n_radial, n_turn],
                    ),
                    (
                        [c1[0], b1[0], b2[0], m2[0]],
                        [c1[1], b1[1], b2[1], m2[1]],
                        [n_radial, n_turn],
                    ),
                ];
                for (low, high, [ci, cj]) in pieces {
                    blocks.push(oriented(&vertices, low, high, [ci, cj, k_cells]));
                }
                // faces on the wall and at the ends of the turn
                if on_wall(oa, ba).is_some() {
                    for (low, _, _) in pieces {
                        wall_pie.push(low);
                    }
                }
                if on_wall(ob, bb).is_some() {
                    for (_, high, _) in pieces {
                        wall_pie.push(high);
                    }
                }
                if !st.closed && ss[0] == 0 {
                    start_faces.push([o_ids[0], m0[0], m0[1], o_ids[1]]);
                    start_faces.push([m0[0], b0[0], b0[1], m0[1]]);
                }
                if !st.closed && ss[2] == segs.len() {
                    finish_faces.push([o_ids[0], m2[0], m2[1], o_ids[1]]);
                    finish_faces.push([m2[0], b2[0], b2[1], m2[1]]);
                }
            }
        }
        wall_faces.extend(wall_pie);
    }
    let mut patches = Vec::new();
    if !st.closed {
        patches.push(PatchSpec {
            name: START.into(),
            faces: start_faces,
        });
        patches.push(PatchSpec {
            name: FINISH.into(),
            faces: finish_faces,
        });
    }
    patches.push(PatchSpec {
        name: WALL.into(),
        faces: wall_faces.clone(),
    });
    let topology = BlockTopology {
        vertices,
        edges,
        blocks,
        patches,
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
    ) -> (Vec<Ring>, Vec<Vec<f64>>, Vec<bool>, Vec<bool>) {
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
            at.push(cs.map(|i| s[i]).to_vec());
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

    /// Stations whose anchors are the sharp corners `corners` of every
    /// section (any number of them).
    fn cornered_stations(
        n: usize,
        section: impl Fn(usize) -> Vec<(f64, f64)>,
        frame: impl Fn(usize) -> (Vec3, Vec3, Vec3),
        corners: &[usize],
    ) -> (Vec<Ring>, Vec<Vec<f64>>, Vec<bool>, Vec<bool>) {
        let mut rings = Vec::new();
        let mut at = Vec::new();
        for k in 0..n {
            let (c, normal, x) = frame(k);
            let y = normal.cross(x);
            let points: Vec<Vec3> = section(k).iter().map(|&(u, v)| c + x * u + y * v).collect();
            let s = arc(&points);
            let m = points.len();
            let mut area = 0.0;
            for i in 0..m {
                area += 0.5 * (points[i] - c).cross(points[(i + 1) % m] - c).dot(normal);
            }
            at.push(corners.iter().map(|&i| s[i]).collect());
            rings.push(Ring {
                level: k as f64 / (n - 1) as f64,
                points,
                normal,
                centroid: c,
                area,
                flatness: 0.0,
                corners: corners.to_vec(),
                planar: k == 0 || k == n - 1,
            });
        }
        (rings, at, vec![true; n], vec![false; n])
    }

    /// A half disc of radius `r` about its centroid: the flat side from
    /// (-r, 0) to (r, 0) in 16 pieces, then the arc in 48; its two sharp
    /// corners are points 0 and 16.
    fn half_disc(r: f64) -> Vec<(f64, f64)> {
        let drop = 4.0 * r / (3.0 * std::f64::consts::PI);
        let mut points: Vec<(f64, f64)> = (0..16)
            .map(|i| (-r + 2.0 * r * i as f64 / 16.0, -drop))
            .collect();
        points.extend((0..48).map(|i| {
            let a = std::f64::consts::PI * i as f64 / 48.0;
            (r * a.cos(), r * a.sin() - drop)
        }));
        points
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
        let p = Param::new(&ring, &[3.5, 0.5, 1.5, 2.5]);
        let close = |a: Vec3, b: Vec3| (a - b).length() < 1e-12;
        assert!(close(p.point(0.0), Vec3::new(0.0, 0.0, 0.0)));
        assert!(close(p.point(0.5), Vec3::new(0.0, 0.5, 0.0)));
        assert!(close(p.point(1.5), Vec3::new(0.0, 1.0, 0.5)));
        assert!(close(p.point(3.0), Vec3::new(0.0, 0.0, 1.0)));
        assert!(close(p.point(3.5), Vec3::new(0.0, 0.0, 0.5)));
        let between = p.between(3.0, 0.0, 1);
        assert!(close(between[0], Vec3::new(0.0, 0.0, 0.5)));
    }

    /// The cut face of a stretch blocked round its axis, at x on a pipe of
    /// radius 0.5 along x: four kites about the axis (centre, the points at
    /// 0.25 on 0°, 90°, ... and the corners at (±0.25, ±0.25)) and a ring
    /// of eight blocks out to the wall points at every 45°; the points (y,
    /// z) and quadrilaterals as the stretch's topology has them, turned
    /// clockwise about +x when `clockwise`.
    fn kites_and_ring(x: f64, clockwise: bool) -> (Vec<Vec3>, Vec<[usize; 4]>) {
        let polar = |r: f64, deg: f64| {
            let a = deg.to_radians();
            Vec3::new(x, r * a.cos(), r * a.sin())
        };
        // 0 centre, 1..9 the wall from 0°, 9..13 the mid points from 0°,
        // 13..17 the core corners from 45°
        let mut points = vec![Vec3::new(x, 0.0, 0.0)];
        points.extend((0..8).map(|i| polar(0.5, 45.0 * i as f64)));
        points.extend((0..4).map(|i| polar(0.25, 90.0 * i as f64)));
        points
            .extend((0..4).map(|i| polar(0.25 * std::f64::consts::SQRT_2, 45.0 + 90.0 * i as f64)));
        let mut quads = Vec::new();
        for i in 0..4 {
            let (mid, corner, next_mid) = (9 + i, 13 + i, 9 + (i + 1) % 4);
            let (w0, w1, w2) = (1 + 2 * i, 2 + 2 * i, 1 + (2 * i + 2) % 8);
            quads.push([0, mid, corner, next_mid]);
            quads.push([mid, w0, w1, corner]);
            quads.push([corner, w1, w2, next_mid]);
        }
        if clockwise {
            for q in &mut quads {
                *q = [q[0], q[3], q[2], q[1]];
            }
        }
        (points, quads)
    }

    // Invariant (BS-24): a sweep that joins a face at its first or last
    // station takes the face as its section layout, and the layout carried
    // puts every vertex at its point of the face there: the blocks of the
    // two sides share their corners (the conformal join at the cut of a
    // revolved stretch). A face whose rim is not the station's loop, that
    // lies off its plane, whose quadrilaterals fold or that has a vertex
    // outside the loop is refused. Breaking change: a wall vertex put at
    // the wrong loop parameter (the inverse of the anchors' arc lengths
    // taken from the wrong anchor), inner vertices placed by anything but
    // their own mean value coordinates, the quadrilaterals of a face that
    // runs the other way round left clockwise (left-handed blocks), or one
    // of the refusals left out, or the outer loop taken in the order of its
    // walk when that runs against the station's loop. The engine test sees
    // the joined grid as a whole; this one checks the face's points one by
    // one, at both ends.
    #[test]
    fn a_sweep_takes_the_face_it_joins_as_its_layout() {
        let (rings, at, sharp, pinned) = stations(
            41,
            |_| circle(0.5, 64),
            straight_frame(0.1),
            // anchors at 45° + 90° m, the loop starting between two of them
            |_| [8, 24, 40, 56],
            false,
        );
        let st = Stations {
            rings: &rings,
            anchors: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
            closed: false,
            axis: None,
            rounded: &[],
        };
        // the third face numbers its rim the other way round, so that the
        // walk round its outer edges runs against the station's loop
        for (at_end, x, clockwise, against) in [
            (false, 0.0, false, false),
            (true, 4.0, true, false),
            (false, 0.0, false, true),
        ] {
            let (mut points, mut quads) = kites_and_ring(x, clockwise);
            if against {
                let to = |v: usize| if (2..=8).contains(&v) { 10 - v } else { v };
                let old = points.clone();
                for (v, &p) in old.iter().enumerate() {
                    points[to(v)] = p;
                }
                for q in &mut quads {
                    *q = q.map(to);
                }
            }
            let (layout, of) = joined(&st, at_end, &points, &quads, 1e-6).unwrap();
            assert_eq!(layout.name, JOINED);
            assert_eq!(layout.wall.len(), 8);
            assert_eq!(layout.inner.len(), 9);
            assert_eq!(layout.quads.len(), 12);
            let b = carry(&st, &layout, &CarryOptions::default()).unwrap();
            assert_eq!(b.topology.blocks.len(), 12 * b.segments.len());
            let nv = layout.wall.len() + layout.inner.len();
            let base = if at_end { b.segments.len() * nv } else { 0 };
            for (v, &p) in of.iter().enumerate() {
                let got = b.topology.vertices[base + v];
                assert!(
                    (got - points[p]).length() < 1e-12,
                    "{v}: {got:?} {:?}",
                    points[p]
                );
            }
            let c = check(&b.topology).unwrap();
            assert_eq!(c.boundary_faces[START], 12);
            let g = grid::build(&b.topology).unwrap();
            assert!(min_jacobian(&g) > 0.0);
        }
        // refused: a face off the station's plane, a rim inside the loop, a
        // fold
        let (points, quads) = kites_and_ring(0.0, false);
        let off: Vec<Vec3> = points
            .iter()
            .map(|&p| p + Vec3::new(0.01, 0.0, 0.0))
            .collect();
        let e = joined(&st, false, &off, &quads, 1e-6).unwrap_err();
        assert!(e.contains("off the plane"), "{e}");
        let small: Vec<Vec3> = points.iter().map(|&p| p * 0.9).collect();
        let e = joined(&st, false, &small, &quads, 1e-6).unwrap_err();
        assert!(e.contains("off the loop"), "{e}");
        let mut folded = points.clone();
        folded.swap(9, 13);
        let e = joined(&st, false, &folded, &quads, 1e-6).unwrap_err();
        assert!(e.contains("fold"), "{e}");
        // a corner of the core pushed out through the wall, its rim still
        // on the loop
        let mut out = points.clone();
        out[13] = Vec3::new(0.0, 0.45, 0.45);
        let e = joined(&st, false, &out, &quads, 1e-6).unwrap_err();
        assert!(e.contains("outside the loop"), "{e}");
        // the ring alone (two loops), two kites that meet in a corner
        // alone, three quadrilaterals on one edge (a corner with one outer
        // edge, where the walk round the outer edges would stop), a
        // quadrilateral that names a missing vertex or one twice
        let pick = |q: &[usize]| q.iter().map(|&i| quads[i]).collect::<Vec<_>>();
        for (faces, why) in [
            (pick(&[1, 2, 4, 5, 7, 8, 10, 11]), "not one loop"),
            (pick(&[0, 6]), "not one loop"),
            (
                vec![[1, 0, 4, 2], [1, 2, 5, 3], [1, 2, 6, 3]],
                "not one loop",
            ),
            (vec![[0, 9, 13, 99]], "missing vertex"),
            (vec![[0, 9, 9, 10]], "missing vertex"),
        ] {
            let e = joined(&st, false, &points, &faces, 1e-6).unwrap_err();
            assert!(e.contains(why), "{e}");
        }
    }

    // Invariant: the loop parameter of an arc length is the inverse of the
    // arc length of a parameter, wherever the loop's first point lies
    // between the anchors, and an arc length a rounding short of anchor 0
    // (once round the loop) is anchor 0, not a parameter equal to the
    // number of anchors, which no layout takes. Breaking change: the
    // anchors not raised by the perimeter where the loop starts between
    // two of them, or the rounding left out. The joined layout's test
    // has its wall vertices on whole parameters, but none a rounding short.
    #[test]
    fn the_loop_parameter_of_an_arc_length_inverts_its_arc_length() {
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
        let p = Param::new(&ring, &[3.5, 0.5, 1.5, 2.5]);
        for u in [0.0, 0.25, 1.0, 1.75, 2.5, 3.0, 3.9] {
            let back = p.parameter(p.length(u));
            assert!((back - u).abs() < 1e-12, "{u}: {back}");
        }
        assert_eq!(p.parameter(3.5 - 1e-13), 0.0);
        assert_eq!(p.parameter(0.5), 1.0);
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
            anchors: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
            closed: false,
            axis: None,
            rounded: &[],
        };
        assert!(winding(&rings[0]) > 0.99);
        let layout = catalogue(&st, 0.5).unwrap();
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
            anchors: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
            closed: false,
            axis: None,
            rounded: &[],
        };
        let b = carry(&st, &catalogue(&st, 0.5).unwrap(), &CarryOptions::default()).unwrap();
        let ends: Vec<[usize; 2]> = b.segments.iter().map(|s| s.stations).collect();
        assert_eq!(ends, [[0, 20], [20, 28], [28, 36], [36, 44], [44, 64]]);
        assert!(!b.segments[0].bent && b.segments[1].bent && !b.segments[4].bent);
        assert!((b.segments[2].turn_deg - 30.0).abs() < 1e-9);
        assert_eq!(b.topology.blocks.len(), 25);
        check(&b.topology).unwrap();
        let g = grid::build(&b.topology).unwrap();
        assert!(min_jacobian(&g) > 0.0);
    }

    // Invariant: a sweep that closes on itself (a ring) has no ends: the
    // blocks of its last segment end on the vertices of its first station,
    // every face across the tube is shared by two blocks, the wall is the
    // only boundary and the grid fills the ring. A carry that kept a block
    // station at the end (two sets of vertices in one place: a slit
    // across the tube) or its start and finish patches breaks it; no open
    // sweep of the other tests can.
    #[test]
    fn a_closed_sweep_ends_on_its_first_station() {
        // a torus of radius 3 about z, tube of diameter 1: station 96 is
        // station 0 once more
        let n = 97;
        let frame = move |k: usize| {
            let a = std::f64::consts::TAU * k as f64 / (n - 1) as f64;
            (
                Vec3::new(3.0 * a.cos(), 3.0 * a.sin(), 0.0),
                Vec3::new(-a.sin(), a.cos(), 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
        };
        let (rings, at, sharp, pinned) =
            stations(n, |_| circle(0.5, 64), frame, |_| [8, 24, 40, 56], false);
        let st = Stations {
            rings: &rings,
            anchors: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
            closed: true,
            axis: None,
            rounded: &[],
        };
        assert!(winding(&rings[0]) > 0.99);
        let layout = catalogue(&st, 0.5).unwrap();
        let b = carry(&st, &layout, &CarryOptions::default()).unwrap();
        // twelve segments of 30°, five blocks and eight vertices each
        assert_eq!(b.segments.len(), 12);
        // (also the two beside the place the loop was cut open at: the
        // turn of the path is measured across it)
        let ends: Vec<[usize; 2]> = b.segments.iter().map(|s| s.stations).collect();
        assert!(ends.iter().all(|e| e[1] - e[0] == 8), "{ends:?}");
        assert!(b.segments.iter().all(|s| (s.turn_deg - 30.0).abs() < 1e-9));
        assert_eq!(b.topology.blocks.len(), 60);
        assert_eq!(b.topology.vertices.len(), 96);
        let c = check(&b.topology).unwrap();
        let names: Vec<&String> = c.boundary_faces.keys().collect();
        assert_eq!(names, [WALL]);
        assert_eq!(c.boundary_faces[WALL], 48);
        // the grid: the 16-sided section round the ring
        let g = grid::build(&b.topology).unwrap();
        let exact =
            0.5 * 16.0 * 0.25 * (std::f64::consts::TAU / 16.0).sin() * std::f64::consts::TAU * 3.0;
        assert!((volume(&g) - exact).abs() < 0.01 * exact, "{}", volume(&g));
        assert!(min_jacobian(&g) > 0.0);
        // the same stations as an open sweep keep their two ends
        let open = Stations {
            closed: false,
            axis: None,
            rounded: &[],
            ..st
        };
        let o = carry(&open, &layout, &CarryOptions::default()).unwrap();
        assert_eq!(o.topology.vertices.len(), 104);
        let c = check(&o.topology).unwrap();
        assert_eq!((c.boundary_faces[START], c.boundary_faces[FINISH]), (5, 5));
        // a sweep of two segments cannot close: its blocks would share
        // both of their end faces
        let few: Vec<Ring> = (0..3).map(|k| rings[k * 4].clone()).collect();
        let short = Stations {
            rings: &few,
            anchors: &at[..3],
            sharp_at: &sharp[..3],
            pinned: &pinned[..3],
            on_wall: None,
            closed: true,
            axis: None,
            rounded: &[],
        };
        let e = carry(&short, &layout, &CarryOptions::default()).unwrap_err();
        assert!(e.contains("at least three segments"), "{e}");
    }

    // Invariant: the stations of a closed tube that was cut open close on
    // themselves: the last station is the first once more, loop and
    // anchors, every station faces the way the tube runs, and the blocks
    // carried along them have the wall as their only boundary. Stations
    // whose last loop was taken at the far side of the cut on its own (the
    // same curve with another first point and its own best plane) or was
    // turned over (its direction taken from the way back to the start,
    // which is no way at all round a loop) break it; the torus stations
    // of the test above are built by hand and never see the cut.
    #[test]
    fn a_ring_cut_open_is_carried_as_blocks_that_close() {
        use crate::fields::loop_cut::{self, Section, cut_loop};
        use crate::fields::sweep::{SweepOptions, skeleton};
        use crate::fields::{Fem, Role, neighbours, potential};
        use crate::remesh::ClosestSet;
        use crate::sizing::surface::Primitive;

        // a ring of square section, side 1, radius 3
        let mesh = loop_cut::ring(48, 4, |_| 3.0, |_| 1.0, |_| 0.0);
        let fem = Fem::new(&mesh).unwrap();
        let cut = cut_loop(&mesh, &fem, Section::Harmonic).unwrap();
        let fem = Fem::new(&cut.mesh).unwrap();
        let (p, _) = potential(&cut.mesh, &fem).unwrap();
        let adjacent = neighbours(&cut.mesh.tets);
        let wall = ClosestSet::new(
            cut.mesh
                .faces
                .iter()
                .filter(|(_, r)| *r == Role::Wall)
                .map(|(f, _)| Primitive::Triangle(f.map(|v| cut.mesh.points[v])))
                .collect(),
        );
        let stations = |closed_loop: bool| {
            skeleton(
                &cut.mesh,
                &p,
                &vec![true; cut.mesh.tets.len()],
                &adjacent,
                &wall,
                SweepOptions {
                    cells_around: 16,
                    first_height: f64::NAN,
                    closed_loop,
                    ..SweepOptions::default()
                },
            )
            .unwrap()
        };
        let sk = stations(true);
        assert!(sk.closed);
        let last = sk.rings.len() - 1;
        assert_eq!(sk.rings[last].points, sk.rings[0].points);
        assert_eq!(sk.anchors[last], sk.anchors[0]);
        assert!(sk.sharp_at.iter().all(|&s| s));
        assert_eq!(sk.loop_turn_deg, 0.0);
        // every station faces the next one
        for k in 0..last {
            let way = sk.rings[k + 1].centroid - sk.rings[k].centroid;
            assert!(sk.rings[k].normal.dot(way) > 0.0, "station {k}");
            assert!(sk.rings[k + 1].normal.dot(way) > 0.0, "station {}", k + 1);
        }
        let st = Stations::from(&sk);
        let b = carry(&st, &SectionLayout::one_block(), &CarryOptions::default()).unwrap();
        assert_eq!(b.topology.blocks.len(), b.segments.len());
        assert_eq!(b.topology.vertices.len(), 4 * b.segments.len());
        let c = check(&b.topology).unwrap();
        let names: Vec<&String> = c.boundary_faces.keys().collect();
        assert_eq!(names, [WALL]);
        let g = grid::build(&b.topology).unwrap();
        let exact = loop_cut::volume(&mesh);
        assert!((volume(&g) - exact).abs() < 0.02 * exact, "{}", volume(&g));
        assert!(min_jacobian(&g) > 0.0);
        // without the option the same mesh is an open tube whose two ends
        // lie in one place
        let open = stations(false);
        assert!(!open.closed);
        let o = carry(
            &Stations::from(&open),
            &SectionLayout::one_block(),
            &CarryOptions::default(),
        )
        .unwrap();
        assert_eq!(check(&o.topology).unwrap().boundary_faces[START], 1);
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
            anchors: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
            closed: false,
            axis: None,
            rounded: &[],
        };
        let names: Vec<&str> = alternatives(&st, 0.5).iter().map(|l| l.name).collect();
        assert_eq!(names, ["h_block", "ogrid"]);
        let o = CarryOptions {
            first_height: Some(0.01),
            ..CarryOptions::default()
        };
        let b = carry(&st, &catalogue(&st, 0.5).unwrap(), &o).unwrap();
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
            anchors: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
            closed: false,
            axis: None,
            rounded: &[],
        };
        let mut l = SectionLayout::ogrid(0.5);
        l.quads.remove(0);
        let e = carry(&st, &l, &CarryOptions::default()).unwrap_err();
        assert!(e.contains("open inside the section"), "{e}");
        // a curved edge whose points have no weights over the samples
        let mut l = SectionLayout::ogrid(0.5);
        l.curves.push(CurvedEdge {
            vertices: [4, 5],
            through: Through::Mean(vec![vec![1.0]]),
        });
        let e = carry(&st, &l, &CarryOptions::default()).unwrap_err();
        assert!(e.contains("curved edge"), "{e}");
    }

    // Invariant: mean value coordinates give the point back as the mean of
    // the polygon's corners, sum to one, and hold for a polygon that is not
    // convex and for any affine image of it. `Inner::Mean` vertices rest on
    // exactly this: weights that did not sum to one would move a vertex
    // when the duct is moved away from the origin, and the convex-only
    // formula (no signed angles) would put the singular points of an
    // L-shaped section outside it. No other test looks at the weights.
    #[test]
    fn mean_value_coordinates_hold_in_any_image_of_a_polygon() {
        // an L-shape, counter-clockwise
        let l: Vec<P2> = vec![
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [1.0, 1.0],
            [1.0, 2.0],
            [0.0, 2.0],
        ];
        let mean = |w: &[f64], p: &[P2]| -> P2 {
            w.iter()
                .zip(p)
                .fold([0.0, 0.0], |s, (w, p)| [s[0] + w * p[0], s[1] + w * p[1]])
        };
        // a shear, a stretch, a turn and a move
        let image = |p: P2| -> P2 {
            [
                300.0 + 0.8 * p[0] - 0.6 * p[1] + 0.5 * p[1],
                -70.0 + 0.6 * p[0] + 0.8 * p[1] * 3.0,
            ]
        };
        let far: Vec<P2> = l.iter().map(|&p| image(p)).collect();
        for x in [[0.5, 0.5], [1.5, 0.5], [0.5, 1.7], [0.95, 0.95], [1.9, 0.1]] {
            let w = mean_value(&l, x).unwrap();
            assert!((w.iter().sum::<f64>() - 1.0).abs() < 1e-12);
            let back = mean(&w, &l);
            assert!((back[0] - x[0]).hypot(back[1] - x[1]) < 1e-12, "{x:?}");
            let (there, want) = (mean(&w, &far), image(x));
            assert!(
                (there[0] - want[0]).hypot(there[1] - want[1]) < 1e-10,
                "{x:?}"
            );
        }
        // on a side: that side's two corners alone; on a corner: the corner
        let w = mean_value(&l, [0.5, 0.0]).unwrap();
        assert_eq!(w, vec![0.75, 0.25, 0.0, 0.0, 0.0, 0.0]);
        let w = mean_value(&l, [1.0, 1.0]).unwrap();
        assert_eq!(w, vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0]);
        assert!(mean_value(&l[..2], [0.5, 0.5]).is_none());
    }

    // Invariant: a duct whose section has two sharp corners (a half round),
    // for which the catalogue has no layout, is carried with the layout of
    // its cross field: four blocks per segment around two singular points,
    // a topology that passes the check and grids without a fold. A carrier
    // that still wants four anchors, or a conversion that numbers the wall
    // vertices out of order, breaks it; the tests of the cross field see
    // the layout in its plane only, never carried.
    #[test]
    fn half_round_duct_is_carried_with_the_layout_of_its_cross_field() {
        let (rings, at, sharp, pinned) =
            cornered_stations(31, |_| half_disc(0.5), straight_frame(0.1), &[0, 16]);
        let st = Stations {
            rings: &rings,
            anchors: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
            closed: false,
            axis: None,
            rounded: &[],
        };
        assert!(catalogue(&st, 0.5).is_none());
        assert!(alternatives(&st, 0.5).is_empty());
        let layout = cross_field(&st, &field::Options::default()).unwrap();
        assert_eq!(layout.name, CROSS_FIELD);
        assert_eq!((layout.quads.len(), layout.inner.len()), (4, 2));
        // the two sharp corners are wall vertices at whole parameters
        assert_eq!(layout.wall.iter().filter(|u| u.fract() == 0.0).count(), 2);
        let b = carry(&st, &layout, &CarryOptions::default()).unwrap();
        assert_eq!(b.segments.len(), 1);
        assert_eq!(b.topology.blocks.len(), 4);
        let c = check(&b.topology).unwrap();
        assert_eq!(c.boundary_faces[START], 4);
        assert_eq!(c.boundary_faces[WALL], layout.wall.len());
        let g = grid::build(&b.topology).unwrap();
        assert!(min_jacobian(&g) > 0.0);
        // 16 cells around: the grid fills the prism of a polygon inscribed
        // in the half disc, about ten chords on its arc
        let exact = 0.5 * std::f64::consts::PI * 0.25 * 3.0;
        assert!((volume(&g) - exact).abs() < 0.03 * exact, "{}", volume(&g));
        assert!(volume(&g) < exact);
        // the singular points keep their place along the straight duct
        let nv = layout.wall.len() + layout.inner.len();
        for v in layout.wall.len()..nv {
            let (a, z) = (b.topology.vertices[v], b.topology.vertices[nv + v]);
            assert!((z - a - Vec3::new(3.0, 0.0, 0.0)).length() < 1e-9);
            // inside the half disc, off its wall
            let r = (a.y.powi(2) + (a.z + 4.0 * 0.5 / (3.0 * std::f64::consts::PI)).powi(2)).sqrt();
            assert!(r < 0.45, "{a:?}");
        }
    }

    // Invariant: the inner vertices of a cross-field layout sit at the same
    // place of every section, also where the duct bends and its section
    // shrinks: at the image of their place in the first section. Vertices
    // placed by distances in space (not by weights of the loop) would
    // leave a section that turns or shrinks; the straight duct above
    // cannot show it.
    #[test]
    fn cross_field_vertices_follow_a_bend_and_a_shrinking_section() {
        // a quarter turn of radius 2 in the x-y plane, the section shrinking
        // from 0.5 to 0.35
        let n = 49;
        let frame = move |k: usize| {
            let a = std::f64::consts::FRAC_PI_2 * k as f64 / (n - 1) as f64;
            (
                Vec3::new(2.0 * a.sin(), 2.0 - 2.0 * a.cos(), 0.0),
                Vec3::new(a.cos(), a.sin(), 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
        };
        let radius = move |k: usize| 0.5 - 0.15 * k as f64 / (n - 1) as f64;
        let (rings, at, sharp, pinned) =
            cornered_stations(n, |k| half_disc(radius(k)), frame, &[0, 16]);
        let st = Stations {
            rings: &rings,
            anchors: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
            closed: false,
            axis: None,
            rounded: &[],
        };
        let layout = cross_field(&st, &field::Options::default()).unwrap();
        let b = carry(&st, &layout, &CarryOptions::default()).unwrap();
        // 90° in pieces of at most 30°
        assert!(b.segments.len() >= 3, "{}", b.segments.len());
        check(&b.topology).unwrap();
        let g = grid::build(&b.topology).unwrap();
        assert!(min_jacobian(&g) > 0.0);
        // a place in the section, in the frame of station k
        let place = |k: usize, p: Vec3| -> (f64, f64) {
            let (c, normal, x) = frame(k);
            let r = p - c;
            (r.dot(x) / radius(k), r.dot(normal.cross(x)) / radius(k))
        };
        let nv = layout.wall.len() + layout.inner.len();
        for (s, seg) in b.segments.iter().enumerate() {
            for v in layout.wall.len()..nv {
                let first = place(0, b.topology.vertices[v]);
                let here = place(seg.stations[0], b.topology.vertices[s * nv + v]);
                assert!(
                    (first.0 - here.0).hypot(first.1 - here.1) < 1e-9,
                    "{first:?} {here:?}"
                );
            }
        }
    }

    // Invariant: a duct that rounds off from four sharp corners gets no
    // cross-field layout, with the reason: the field of the square end has
    // no singular point and that of the round end four, so no one layout
    // is the field's at both. Carrying the first section's layout through
    // anyway would call a one-block layout "from the cross field" on a
    // round section. No engine test builds such stations by hand.
    #[test]
    fn a_section_that_rounds_off_gets_no_cross_field_layout() {
        let square = |_: usize| {
            let mut p = Vec::new();
            for (a, b) in [
                ((-0.5, -0.5), (0.5, -0.5)),
                ((0.5, -0.5), (0.5, 0.5)),
                ((0.5, 0.5), (-0.5, 0.5)),
                ((-0.5, 0.5), (-0.5, -0.5)),
            ] {
                for i in 0..8 {
                    let t = i as f64 / 8.0;
                    p.push((a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
                }
            }
            p
        };
        let (rings, at, sharp, pinned) =
            cornered_stations(11, square, straight_frame(0.2), &[0, 8, 16, 24]);
        let st = Stations {
            rings: &rings,
            anchors: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
            closed: false,
            axis: None,
            rounded: &[],
        };
        // all sharp: the field's layout is the one block of the catalogue
        let layout = cross_field(&st, &field::Options::default()).unwrap();
        assert_eq!((layout.quads.len(), layout.inner.len()), (1, 0));
        assert_eq!(layout.wall, vec![0.0, 1.0, 2.0, 3.0]);
        // the last stations count as round
        let mixed: Vec<bool> = (0..sharp.len()).map(|k| k < 6).collect();
        let st = Stations {
            sharp_at: &mixed,
            ..st
        };
        let e = cross_field(&st, &field::Options::default()).unwrap_err();
        assert!(e.contains("one kind of section"), "{e}");
    }

    // Invariant: with a wall spacing asked for, every wall face of the
    // blocks has it, also for a layout whose edges meet the wall in the
    // ways the templates' edges never do: along the wall from one sharp
    // corner to a vertex that is none (the corner's other wall is across
    // that edge), and from wall to wall through the section (the two lines
    // from the re-entrant corner of an L). The rule of the templates alone
    // (the spacing where an edge runs from the wall to an inner vertex, or
    // between two sharp corners) leaves the cells beside the corners of a
    // half round and along the lines of an L ten times too thick; the
    // template tests cannot show it.
    //
    // The spacing is set on the block edges. Between them the first cell
    // follows the thickness of the block: flat walls keep it, and under the
    // arc of the half round, where the block is 2.3 times as thick in its
    // middle as at its ends, the cells are up to twice as tall. The bound
    // of 2.1 holds because the line between the two singular points is
    // carried as the curved line it is; cut short by its chord, the block
    // is thicker still and the cells 2.6 times as tall.
    #[test]
    fn wall_spacing_reaches_every_wall_of_a_cross_field_layout() {
        let l_shape = || {
            let corners = [
                (0.0, 0.0),
                (1.0, 0.0),
                (1.0, 0.5),
                (0.5, 0.5),
                (0.5, 1.0),
                (0.0, 1.0),
            ];
            let mut p = Vec::new();
            for i in 0..6 {
                let (a, b): ((f64, f64), (f64, f64)) = (corners[i], corners[(i + 1) % 6]);
                let pieces = ((b.0 - a.0).hypot(b.1 - a.1) * 16.0).round() as usize;
                for k in 0..pieces {
                    let t = k as f64 / pieces as f64;
                    // about the centroid of the L
                    p.push((
                        a.0 + (b.0 - a.0) * t - 5.0 / 12.0,
                        a.1 + (b.1 - a.1) * t - 5.0 / 12.0,
                    ));
                }
            }
            p
        };
        let first = 0.005;
        for (name, section, corners, curved, bound) in [
            ("half round", half_disc(0.5), vec![0, 16], 3, 2.1),
            ("L", l_shape(), vec![0, 16, 24, 32, 40, 48], 0, 1.5),
        ] {
            let (rings, at, sharp, pinned) =
                cornered_stations(21, |_| section.clone(), straight_frame(0.1), &corners);
            let st = Stations {
                rings: &rings,
                anchors: &at,
                sharp_at: &sharp,
                pinned: &pinned,
                on_wall: None,
                closed: false,
                axis: None,
                rounded: &[],
            };
            let layout = cross_field(&st, &field::Options::default()).unwrap();
            assert_eq!(layout.curves.len(), curved, "{name}");
            let o = CarryOptions {
                first_height: Some(first),
                ..CarryOptions::default()
            };
            let b = carry(&st, &layout, &o).unwrap();
            check(&b.topology).unwrap();
            // every wall face of the first section's blocks: the two edges
            // that leave the wall at its ends have the spacing at the wall
            let spaced = |on: usize, off: usize| {
                b.topology
                    .edges
                    .iter()
                    .any(|e| match e.distribution.clone() {
                        Distribution::Tanh { first: a, last: z } => {
                            (e.vertices == [on, off] || e.vertices == [off, on])
                                && a == first
                                && z == first
                        }
                        Distribution::Geometric { spacing, at } => {
                            spacing == first
                                && match at {
                                    EdgeEnd::Start => e.vertices == [on, off],
                                    EdgeEnd::End => e.vertices == [off, on],
                                }
                        }
                        Distribution::Uniform
                        | Distribution::Growth { .. }
                        | Distribution::Tabulated { .. } => false,
                    })
            };
            let w = layout.wall.len();
            let mut wall_faces = 0;
            for q in &layout.quads {
                for i in 0..4 {
                    let (before, a, z, after) =
                        (q[(i + 3) % 4], q[i], q[(i + 1) % 4], q[(i + 2) % 4]);
                    if a < w && z == (a + 1) % w {
                        wall_faces += 1;
                        assert!(
                            spaced(a, before) && spaced(z, after),
                            "{name}: the wall face {a}-{z} of {q:?} has no wall spacing across it"
                        );
                    }
                }
            }
            assert_eq!(wall_faces, w, "{name}");
            // and the cells on the wall are that thin, from the wall face to
            // the face across
            let g = grid::build(&b.topology).unwrap();
            assert!(min_jacobian(&g) > 0.0, "{name}");
            let wall = b
                .topology
                .patches
                .iter()
                .position(|p| p.name == WALL)
                .unwrap();
            let centre = |ids: &[usize]| {
                ids.iter().fold(Vec3::ZERO, |s, &i| s + g.points[i]) / ids.len() as f64
            };
            let (mut thinnest, mut tallest, mut cells) = (f64::INFINITY, 0.0f64, 0);
            for (quad, patch, cell) in &g.boundary {
                if *patch != wall {
                    continue;
                }
                let across: Vec<usize> = g.hexes[*cell]
                    .iter()
                    .copied()
                    .filter(|v| !quad.contains(v))
                    .collect();
                let tall = (centre(&across) - centre(quad)).length();
                thinnest = thinnest.min(tall);
                tallest = tallest.max(tall);
                cells += 1;
            }
            assert!(cells > 100, "{name}: {cells} wall cells");
            assert!(
                thinnest > 0.9 * first && tallest < bound * first,
                "{name}: the wall cells are {thinnest} to {tallest} tall, the wall spacing is {first}"
            );
        }
    }

    /// A square of side 1 about the origin whose corner (0.5, 0.5) is
    /// rounded with radius 0.2 in eight facets; its corners are points 0,
    /// 10, 22 (the middle of the fillet) and 34.
    fn rounded_square() -> Vec<(f64, f64)> {
        let line = |p: &mut Vec<(f64, f64)>, a: (f64, f64), b: (f64, f64), n: usize| {
            p.extend((0..n).map(|i| {
                let t = i as f64 / n as f64;
                (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t)
            }));
        };
        let mut p = Vec::new();
        line(&mut p, (-0.5, -0.5), (0.5, -0.5), 10);
        line(&mut p, (0.5, -0.5), (0.5, 0.3), 8);
        p.extend((0..8).map(|i| {
            let a = std::f64::consts::FRAC_PI_2 * i as f64 / 8.0;
            (0.3 + 0.2 * a.cos(), 0.3 + 0.2 * a.sin())
        }));
        line(&mut p, (0.3, 0.5), (-0.5, 0.5), 8);
        line(&mut p, (-0.5, 0.5), (-0.5, -0.5), 10);
        p
    }

    // Invariant: a corner whose turn is spread over a stretch of the loop
    // (a fillet) is told rounded, with the way it turns (+1 convex, −1
    // re-entrant, whichever way round the loop runs), and a corner where
    // the wall turns at the point is told sharp, whatever tiny piece a
    // slice left beside it. The field takes the quarter turn of a rounded
    // corner as given and that of a sharp one from its angle: a fillet
    // told sharp gets none (a singular point beside it, no layout), and a
    // sharp corner told rounded loses its wall spacing along the wall and
    // gets a ring it does not need (the sharp bowl's proposal did while the
    // turn of a corner was counted once at each end of the tiny piece
    // beside it). A half round turns by half a turn, either way round by
    // the directions of its ends alone: its turn is summed along it. The
    // sector and engine tests see the kinds only through the blocks.
    #[test]
    fn a_corner_is_told_rounded_by_the_turn_beside_its_point() {
        let p: Vec<P2> = rounded_square().iter().map(|&(x, y)| [x, y]).collect();
        let corners = [0, 10, 22, 34];
        assert_eq!(corner_kinds(&p, &corners), [None, None, Some(1), None]);
        // the other way round
        let n = p.len();
        let back: Vec<P2> = p.iter().rev().copied().collect();
        let mut mirrored: Vec<usize> = corners.iter().map(|&c| n - 1 - c).collect();
        mirrored.sort_unstable();
        assert_eq!(corner_kinds(&back, &mirrored), [None, Some(1), None, None]);
        // a square with sharp corners, and a piece of a ten-thousandth of
        // its loop beside one of them, as a slice leaves it
        let mut square: Vec<P2> = (0..40)
            .map(|i| {
                let (side, t) = (i / 10, (i % 10) as f64 / 10.0);
                match side {
                    0 => [-0.5 + t, -0.5],
                    1 => [0.5, -0.5 + t],
                    2 => [0.5 - t, 0.5],
                    _ => [-0.5, 0.5 - t],
                }
            })
            .collect();
        assert_eq!(corner_kinds(&square, &[0, 10, 20, 30]), [None; 4]);
        square.insert(11, [0.4997, -0.4998]);
        square.insert(10, [0.4998, -0.5003]);
        assert_eq!(corner_kinds(&square, &[0, 11, 22, 32]), [None; 4]);
        // an L whose inner corner is a fillet of radius 0.3: re-entrant
        let mut ell: Vec<P2> = vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.65, 1.0]];
        ell.extend((0..=12).map(|i| {
            let a = -std::f64::consts::FRAC_PI_2 * (1.0 + i as f64 / 12.0);
            [1.3 + 0.3 * a.cos(), 1.3 + 0.3 * a.sin()]
        }));
        ell.extend([[1.0, 1.65], [1.0, 2.0], [0.0, 2.0], [0.0, 1.0]]);
        assert_eq!(
            corner_kinds(&ell, &[0, 2, 3, 11, 19, 20]),
            [None, None, None, Some(-1), None, None]
        );
        // a slot's half-round end, a corner at each quarter of it
        let mut slot: Vec<P2> = (0..8)
            .map(|i| [-1.0 + 2.0 * i as f64 / 8.0, -0.2])
            .collect();
        slot.extend((0..=16).map(|i| {
            let a = std::f64::consts::PI * (i as f64 / 16.0 - 0.5);
            [1.0 + 0.2 * a.cos(), 0.2 * a.sin()]
        }));
        slot.extend((1..=8).map(|i| [1.0 - 2.0 * i as f64 / 8.0, 0.2]));
        assert_eq!(
            corner_kinds(&slot, &[0, 12, 20, 32]),
            [None, Some(1), Some(1), None]
        );
    }

    /// A ring in the plane z = 0 with the given loop and corners.
    fn flat_ring(loop2: &[(f64, f64)], corners: &[usize]) -> Ring {
        let points: Vec<Vec3> = loop2.iter().map(|&(x, y)| Vec3::new(x, y, 0.0)).collect();
        let n = points.len();
        let centroid = points.iter().fold(Vec3::ZERO, |s, &p| s + p) / n as f64;
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let area = (0..n)
            .map(|i| {
                0.5 * (points[i] - centroid)
                    .cross(points[(i + 1) % n] - centroid)
                    .dot(normal)
            })
            .sum();
        Ring {
            level: 0.0,
            points,
            normal,
            centroid,
            area,
            flatness: 0.0,
            corners: corners.to_vec(),
            planar: true,
        }
    }

    // Invariant: a singular point the section's field puts closer to the
    // wall than it resolves (NEAR_WALL mesh sizes) becomes a rounded
    // corner at the point of the loop beside it, with its sign, and the
    // field of the section with that corner has no singular point left
    // near the wall; a singular point well inside stays, and so does the
    // section whose corners already explain its field. Here: a square
    // with one small fillet and no corner on it (the field puts a
    // three-block point on the fillet: one corner, on the fillet), the
    // same square with that corner given (nothing to add), and a half
    // disc, whose two singular points sit a tenth of its width inside
    // (they stay: its layout of four patches is the good one). A search
    // that left the point by the fillet gives no layout or blocks a hair
    // thick along the wall; one that also took the half disc's points
    // would lay a half disc out as one block. The sector tests see it
    // through the stations of a bowl.
    #[test]
    fn a_singular_point_at_the_wall_becomes_a_corner_of_the_section() {
        let o = field::Options::default();
        let square = rounded_square();
        let found = field_corners(&flat_ring(&square, &[0, 10, 34]), &o);
        assert_eq!(found.len(), 1, "{found:?}");
        let (at, quarters) = found[0];
        assert_eq!(quarters, 1);
        // on the fillet: points 18 to 26
        assert!((18..=26).contains(&at), "{found:?}");
        assert!(field_corners(&flat_ring(&square, &[0, 10, 22, 34]), &o).is_empty());
        assert!(field_corners(&flat_ring(&half_disc(0.5), &[0, 16]), &o).is_empty());
    }

    // Invariant: with a wall spacing asked, a block edge along the wall
    // gets it at a sharp corner (the other wall is across the edge there)
    // and not at a rounded corner, where the wall goes on smoothly: there the layout's block corner sits on the rounding and
    // the cells along the wall would only shrink towards it (the rounded
    // bowl's trial grid reached a scaled Jacobian of 0.03 so, 0.31 without).
    // Inside a ring along the wall the inner side of every ring block takes
    // the law of its wall side, so the lines across the ring stand on the
    // wall. The sector test sees the ring round an axis, not the law at a
    // rounded corner of a sweep.
    #[test]
    fn a_rounded_corner_gets_no_wall_spacing_along_the_wall() {
        let (rings, at, sharp, pinned) = cornered_stations(
            11,
            |_| rounded_square(),
            straight_frame(0.1),
            &[0, 10, 22, 34],
        );
        let st = Stations {
            rings: &rings,
            anchors: &at,
            sharp_at: &sharp,
            pinned: &pinned,
            on_wall: None,
            closed: false,
            axis: None,
            rounded: &[],
        };
        assert!(rounded(&st));
        assert_eq!(rounded_anchors(&st), [false, false, true, false]);
        let o = CarryOptions {
            first_height: Some(0.01),
            ..CarryOptions::default()
        };
        let law = |b: &SweptBlocks, x: usize, y: usize| {
            b.topology
                .edges
                .iter()
                .find(|e| e.vertices == [x, y])
                .map(|e| e.distribution.clone())
                .unwrap_or(Distribution::Uniform)
        };
        let layout = cross_field(&st, &field::Options::default()).unwrap();
        assert_eq!(layout.wall, [0.0, 1.0, 2.0, 3.0]);
        let b = carry(&st, &layout, &o).unwrap();
        check(&b.topology).unwrap();
        let start = Distribution::Geometric {
            spacing: 0.01,
            at: EdgeEnd::Start,
        };
        let end = Distribution::Geometric {
            spacing: 0.01,
            at: EdgeEnd::End,
        };
        assert_eq!(law(&b, 1, 2), start);
        assert_eq!(law(&b, 2, 3), end);
        assert!(matches!(law(&b, 0, 1), Distribution::Tanh { .. }));
        // the ring: its inner side as its wall side
        let ring = cross_field_ring(&st, &field::Options::default()).unwrap();
        assert_eq!(ring.quads.len(), 1 + 4);
        assert_eq!(ring.copies.len(), 4);
        let b = carry(&st, &ring, &o).unwrap();
        check(&b.topology).unwrap();
        for m in 0..4 {
            let copy = |v: usize| ring.copies.iter().find(|c| c.1 == v).map(|c| c.0).unwrap();
            let (x, y) = (m, (m + 1) % 4);
            let (cx, cy) = (copy(x), copy(y));
            let inner = b
                .topology
                .edges
                .iter()
                .find(|e| e.vertices == [cx, cy] || e.vertices == [cy, cx])
                .map(|e| (e.vertices[0] == cx, e.distribution.clone()))
                .unwrap();
            let wall = law(&b, x, y);
            assert_ne!(wall, Distribution::Uniform);
            assert_eq!(
                if inner.0 { inner.1 } else { flip(inner.1) },
                wall,
                "side {m}"
            );
        }
        let g = grid::build(&b.topology).unwrap();
        assert!(min_jacobian(&g) > 0.0);
    }

    fn flip(d: Distribution) -> Distribution {
        match d {
            Distribution::Geometric { spacing, at } => Distribution::Geometric {
                spacing,
                at: match at {
                    EdgeEnd::Start => EdgeEnd::End,
                    EdgeEnd::End => EdgeEnd::Start,
                },
            },
            Distribution::Tanh { first, last } => Distribution::Tanh {
                first: last,
                last: first,
            },
            d => d,
        }
    }
}
