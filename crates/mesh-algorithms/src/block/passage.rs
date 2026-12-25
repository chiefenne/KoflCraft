//! Blade passages blocked as a stack from hub to shroud (BS-24: stacks and
//! bodies in a passage; BS-26: one sector whose cut faces match): one
//! passage of a vaned wheel, between a hub and a shroud that turn about one
//! axis and two cut faces, planes through that axis or curved faces that
//! follow a swept-back vane, with one vane that runs from the hub to the
//! shroud.
//!
//! **Method**, as turbomachinery meshers block a passage:
//!
//! 1. *Stations.* The meridional curves of hub and shroud (position `a`
//!    along the axis, radius `r`; inlet to outlet), each read by its share
//!    `u` of its length, give the station of span share `t` as the curve
//!    `(1 − t)·hub(u) + t·shroud(u)` turned about the axis: a blade-to-blade
//!    surface between hub and shroud (the S1 surface of Wu 1952, here a
//!    surface of revolution).
//! 2. *Plane.* On a station the meridional length `m′ = ∫ dm / r` and the
//!    angle `θ` about the axis are conformal coordinates: `ds² = dm² + r²
//!    dθ² = r² (dm′² + dθ²)`, so an angle in the plane is the angle on the
//!    surface. Cut faces that are planes through the axis are the lines
//!    `θ = 0` and `θ = pitch`; a curved first cut face is read at every
//!    station as the vane is, the level line of `t` on its triangles: a
//!    cut line `θ = c(m′)`, held at its ends' angle beyond them, and the
//!    second is `c(m′) + pitch`. The turn from one to the other is a
//!    shift by the pitch.
//! 3. *Vane section.* Every point of the vane gets its station `(u, t)` by
//!    Newton's method; the vane's section at `t` is the level line of `t`
//!    on its triangles, one closed loop.
//! 4. *Layout.* A ring one block thick round the section (six blocks: the
//!    leading edge, the two corners of the nose where the wall has turned
//!    by 45° from the nose's direction, and the same three at the trailing
//!    edge), and ten H blocks from the ring to the inlet, the outlet and
//!    the two cut lines: the standard blocking of a blade passage (C- and
//!    H-grids stacked from hub to tip, Chen and Schwab 1988), with the ring
//!    of the multi-element template of this crate (its thickness 5 % of the
//!    chord, at most 30 % of a gap). The nose's direction is the wall's
//!    mean normal over two ring thicknesses either side of the leading
//!    edge. A corner beside the nose lies on the section between two of
//!    its points, where the wall's turn from that direction reaches 45°
//!    by the turn at the two points, and the ring's corner lies out from
//!    it along that direction turned by 45°, so both keep their place
//!    from station to station whatever points a faceted nose offers (a
//!    corner at the nearest point steps from station to station, and the
//!    span edges at the nose cross). The wall's normal at a point is
//!    square to the circle through it and its two neighbours; points
//!    closer together than a fifth of the longer piece beside them, as a
//!    level line has beside a row of the vane's vertices, share one.
//!    Between its corners the ring's normals fan evenly round the nose
//!    and the tail and turn with the corners along the two sides.
//!    The lines from the ring leave it along the nose's direction (or
//!    square to it) and bend, as cubic curves, to run along the passage
//!    into the inlet and across it into the cut lines, so a staggered,
//!    cambered vane gets the layout of a vane in line with the passage
//!    turned with its nose and tail. The lines from the ring to the cut
//!    lines reach both cut lines at the same `m′`, so the two cut sides
//!    carry the same block corners, one the other shifted by the pitch;
//!    between curved cut lines they arrive round the axis all the same,
//!    so the cells there lean by the vane's sweep.
//! 5. *Stack.* Every station has the same blocks; the blocks run from the
//!    hub station to the shroud station, and their edges along the span are
//!    splines through the stations between. The blocks are wound all
//!    together: in a station's plane every H block turns one way round
//!    and every ring block the other, so whether the span runs with that
//!    turn is one answer for the passage (a thin ring block bent round
//!    the axis with a swept vane misleads a test by its own corners).
//! 6. *Cells.* Even cells of one size, the vane's perimeter at the middle
//!    station over a count; along the vane's sides, the ring's outer sides
//!    and the cut lines beside them the cells start at both ends from the
//!    cell across the ring grown once, so the cells round the ring do not
//!    jump in size where the short nose and tail meet the long sides.
//!    The span takes at least as many cells as the passage has from cut
//!    face to cut face past the vane (the two gaps and twice the ring): a
//!    passage lower than its vane is long would get two or three cells
//!    between hub and shroud from that size.
//! 7. *Wall layers* (BS-06), with a first height asked. The ring's edges
//!    grow from it at the vane by the growth, with as many cells as the
//!    longest needs; the ten lines that leave the ring's outer side start
//!    from the ring's last cell at their corner grown once more and grow
//!    to the even size (the edges on the inlet, the outlet and the cut
//!    lines stay even, so the four corner blocks fan); the edges from hub
//!    to shroud grow from the first height at both ends. A first height
//!    no smaller than the ring's even cell leaves the ring even.
//!
//! The hub and the shroud may curve (a radial wheel, whose flow turns
//! from along the axis to outward): the stations and `m′` follow their
//! meridional curves. The vane's rims, its open edges, need not lie on
//! those curves exactly: on a faceted hub that curves along the passage
//! they are off by the facets' chord error, and the sections at the hub
//! and the shroud are read just inside them.
//!
//! Limits: a curved cut face runs from the inlet to the outlet without
//! turning back along the passage, and the cells at it lean by about the
//! vane's sweep (a made-up vane swept back by 55° is flagged by the
//! gate); the inlet lies off the axis, as `m′` has no end there; the vane
//! reaches from the hub to the shroud and has one section at every
//! station; the
//! nose and the tail are where the wall turns by 45° either side of the
//! point farthest up and down the passage. A vane staggered so far that
//! its nose comes near a cut line (a made-up vane of camber 50° and more)
//! leaves the lines to the inlet too little room to bend in. With wall layers
//! the first cells on the vane are thin at a sharp tail, and where the
//! smoother has to square cells that lean with a sweep it turns them: the
//! made-up vane swept back by 45° is flagged with layers.

use mesh_core::block::{BlockSpec, BlockTopology, Curve, Distribution, EdgeSpec, PatchSpec};
use mesh_core::geometry::Vec3;

use super::distribution::fractions;
use super::propose::geometric_cells;

/// A point of the plane of a station: (`m′`, `θ`), or (`a`, `r`) in the
/// meridional plane.
pub type P2 = [f64; 2];

/// The patch of the hub, the shroud and the vane.
pub const WALL: &str = "wall";
pub const INLET: &str = "inlet";
pub const OUTLET: &str = "outlet";
/// The cut face at the angle 0 and the one at the pitch.
pub const CUT_FIRST: &str = "cut_first";
pub const CUT_SECOND: &str = "cut_second";
/// The name of the layout in a proposal.
pub const LAYOUT: &str = "ring_h";

/// Thickness of the ring round the vane over its chord, and the largest
/// share of the gap to a cut line, the inlet or the outlet it takes (as the
/// multi-element template).
const RING: f64 = 0.05;
const RING_GAP_SHARE: f64 = 0.3;
/// The nose and tail corners: where the wall has turned this far from the
/// leading or the trailing edge (radians).
const CORNER_TURN: f64 = std::f64::consts::FRAC_PI_4;
/// Points of a vane's section closer than this share of its mean spacing
/// are one.
const SECTION_MERGE: f64 = 1e-3;
/// How far from the hub and the shroud the vane's rims may lie, as a
/// share of the span: the facets of a curved hub leave them off the
/// meridional curve by their chord error.
const RIM_REACH: f64 = 0.02;
/// Points of a section closer together than this share of the longer of
/// the pieces either side of them count as one point for the wall's
/// normal.
const CLOSE: f64 = 0.2;
/// A layout is staggered at an end where its lines from the ring to the
/// cut lines would lean by more than this from the lines square to the
/// cut lines (radians).
const STAGGER_LEAN: f64 = 20.0 * std::f64::consts::PI / 180.0;
/// And where the line from the ring's corner to the end of its cut line
/// leans by no more than this.
const STRIP_LEAN: f64 = 30.0 * std::f64::consts::PI / 180.0;
/// A corner of the ring within this share of a piece of the section from
/// one of its two points is that point.
const CORNER_SNAP: f64 = 1e-3;
/// Samples of a station's meridional curve for `m′`.
const MERIDIAN_SAMPLES: usize = 400;
/// Points of a straight line of the plane on its curve in space.
const LINE_POINTS: usize = 8;
/// Points of a line of the plane that bends from the ring to the inlet,
/// the outlet or a cut line.
const BENT_POINTS: usize = 16;

/// One passage as the stack reads it.
pub struct Passage<'a> {
    /// A point on the axis and the axis' unit direction.
    pub origin: Vec3,
    pub axis: Vec3,
    /// The unit vector square to the axis along the first cut face: the
    /// angle 0. Angles run counter-clockwise about `axis`.
    pub start: Vec3,
    /// The turn from the first cut face to the second through the passage
    /// (radians).
    pub pitch: f64,
    /// The meridional curves (`a`, `r`) of hub and shroud, inlet to outlet.
    pub hub: &'a [P2],
    pub shroud: &'a [P2],
    /// The vane's wall.
    pub vane_points: &'a [Vec3],
    pub vane_triangles: &'a [[usize; 3]],
    /// The first cut face, for a passage cut along curved faces that
    /// follow a swept vane (the second cut face is the first turned by
    /// the pitch). Empty, or a plane through the axis along `start`: the
    /// cut faces are the planes at the angles 0 and `pitch`.
    pub cut_points: &'a [Vec3],
    pub cut_triangles: &'a [[usize; 3]],
}

#[derive(Clone, Copy, Debug)]
pub struct StackOptions {
    /// The cell size, away from the vane: its perimeter at the middle
    /// station over this.
    pub cells_around: usize,
    /// Largest growth from one cell to the next where the cells are not
    /// even.
    pub max_growth: f64,
    /// Stations from hub to shroud, both included.
    pub stations: usize,
    /// The height of the first cell on the vane, the hub and the shroud:
    /// wall layers that grow from it by `max_growth`. None: even cells
    /// across the ring and along the span.
    pub first_height: Option<f64>,
}

impl Default for StackOptions {
    fn default() -> Self {
        Self {
            cells_around: 16,
            max_growth: 1.25,
            stations: 9,
            first_height: None,
        }
    }
}

/// The layout of one station in its plane.
#[derive(Clone, Debug)]
pub struct Plane {
    /// The span share of the station.
    pub t: f64,
    /// The vertices of the layout (see the constants `LE` to `T_B`).
    pub vertices: Vec<P2>,
    /// The edges: their two vertices and their points from the first to
    /// the second, both included.
    pub edges: Vec<([usize; 2], Vec<P2>)>,
    /// The blocks by their four vertices.
    pub quads: Vec<[usize; 4]>,
    /// The vane's section, counter-clockwise.
    pub section: Vec<P2>,
    /// The ring's thickness, the inlet's and the outlet's `m′`, the pitch.
    pub ring: f64,
    pub inlet: f64,
    pub outlet: f64,
    pub pitch: f64,
    /// Where the layout is staggered.
    pub stagger: Stagger,
}

/// A passage blocked as a stack.
#[derive(Clone, Debug)]
pub struct Stacked {
    /// Patches [`WALL`], [`INLET`], [`OUTLET`], [`CUT_FIRST`] and
    /// [`CUT_SECOND`]; no surfaces.
    pub topology: BlockTopology,
    /// The faces of the [`WALL`] patch on the hub, on the shroud and on
    /// the vane: the caller lays them on its surfaces.
    pub hub_faces: Vec<[usize; 4]>,
    pub shroud_faces: Vec<[usize; 4]>,
    pub vane_faces: Vec<[usize; 4]>,
    /// The layouts of the hub station, the middle one and the shroud's.
    pub planes: [Plane; 3],
    pub cell_size: f64,
    /// Cells along the span, round the vane and across the ring.
    pub span_cells: usize,
    pub around_cells: usize,
    pub ring_cells: usize,
    /// Cells of the even size from cut face to cut face past the vane:
    /// the fewest the span takes.
    pub across_cells: usize,
    /// Where the layout is staggered.
    pub stagger: Stagger,
}

// the vertices of a station's layout: the vane's six, counter-clockwise
// from the leading edge, the same six on the ring, the inlet's and the
// outlet's corners and points, the feet of the lines on the cut lines
const LE: usize = 0;
const LOW: usize = 1;
const TEL: usize = 2;
const TE: usize = 3;
const TEU: usize = 4;
const UP: usize = 5;
const O: usize = 6;
const IB: usize = 12;
const IT: usize = 13;
const EB: usize = 14;
const ET: usize = 15;
const I_LO: usize = 16;
const I_MID: usize = 17;
const I_UP: usize = 18;
const E_LO: usize = 19;
const E_MID: usize = 20;
const E_UP: usize = 21;
const B_F: usize = 22;
const B_B: usize = 23;
const T_F: usize = 24;
const T_B: usize = 25;
const VERTICES: usize = 26;
// one vertex more on the vane and one on the ring where the layout is
// staggered at the front (`XF`) or at the back (`XB`)
const XF: usize = 26;
const O_XF: usize = 27;
const XB: usize = 28;
const O_XB: usize = 29;
/// The places a vertex of a layout can have; a layout uses 26 or 27 of
/// them.
const SLOTS: usize = 30;

/// A side of the vane in a station's plane: the one that looks at the
/// first cut line or the one that looks at the second.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Flank {
    First,
    Second,
}

/// Where a layout is staggered (step 4a of the method): at the front, at
/// the back, and on which side of the vane the block from the vane to the
/// end of the cut line lies.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Stagger {
    pub front: Option<Flank>,
    pub back: Option<Flank>,
}

/// The sharp ends of the vane (step 4b of the method): there the ring
/// ends at the edge on either side, its two lines leave the edge square
/// to the sides, and the two blocks up (down) the passage have the edge
/// as their corner, the line between them starting at it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Sharp {
    pub nose: bool,
    pub tail: bool,
}

/// The ring's vertex out from a vertex of the vane.
fn outer_of(v: usize) -> usize {
    match v {
        XF => O_XF,
        XB => O_XB,
        v => O + v,
    }
}

/// The classes of edges that carry one cell count each.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Class {
    Nose,
    Side,
    Tail,
    In,
    Out,
    GapLow,
    GapUp,
    Ring,
    /// The vane's side at a staggered front (back) between the corner of
    /// the nose (tail) and the vertex the line to the cut line leaves.
    Front,
    Back,
}

/// The place of [`Class::Ring`] in [`CLASSES`].
const RING_CLASS: usize = 7;

const CLASSES: [Class; 10] = [
    Class::Nose,
    Class::Side,
    Class::Tail,
    Class::In,
    Class::Out,
    Class::GapLow,
    Class::GapUp,
    Class::Ring,
    Class::Front,
    Class::Back,
];

/// How an edge's points are made.
#[derive(Clone, Copy, Debug)]
enum Shape {
    /// The vane's section from one of its vertices to the next.
    Vane(usize, usize),
    /// The ring's outer side out from the same two.
    Outer(usize, usize),
    Straight,
}

/// The blocks, edges and vertices of a layout, the same at every station.
#[derive(Clone, Debug)]
struct Layout {
    stagger: Stagger,
    sharp: Sharp,
    /// The ring's places counter-clockwise from the leading edge: each a
    /// vertex of the vane (at a sharp end the three places round the edge
    /// stand on the edge's one vertex) and the ring's vertex out from it.
    ring: Vec<usize>,
    /// The vane's wall, piece by piece: the two vertices of each.
    wall: Vec<[usize; 2]>,
    /// The edge across the ring at each place (at a sharp edge the one of
    /// the corner before it).
    across: Vec<usize>,
    /// How many of the blocks, the first ones, are the ring's.
    ring_blocks: usize,
    /// The edges: vertices, class, shape.
    edges: Vec<([usize; 2], Class, Shape)>,
    /// The blocks, counter-clockwise in the plane but for the ring's,
    /// which come first, one per vertex of the vane.
    quads: Vec<[usize; 4]>,
    /// The vertices along the inlet and along the outlet, from the first
    /// cut line to the second.
    inlet: Vec<usize>,
    outlet: Vec<usize>,
    /// The places in use, rising.
    used: Vec<usize>,
}

impl Layout {
    fn new(stagger: Stagger, sharp: Sharp) -> Self {
        let first = |end: Option<Flank>| end == Some(Flank::First);
        let second = |end: Option<Flank>| end == Some(Flank::Second);
        let (front, back) = (stagger.front, stagger.back);
        let mut ring = vec![LE, LOW];
        if first(front) {
            ring.push(XF);
        }
        if first(back) {
            ring.push(XB);
        }
        ring.extend([TEL, TE, TEU]);
        if second(back) {
            ring.push(XB);
        }
        if second(front) {
            ring.push(XF);
        }
        ring.push(UP);
        // the vertices the four lines to the cut lines leave the vane's
        // sides from
        let gap = [
            if first(front) { XF } else { LOW },
            if first(back) { XB } else { TEL },
            if second(back) { XB } else { TEU },
            if second(front) { XF } else { UP },
        ];
        // the vane's vertex a place of the ring stands on: at a sharp end
        // the edge itself for the corners beside it too
        let wall_of = |v: usize| match v {
            LOW | UP if sharp.nose => LE,
            TEL | TEU if sharp.tail => TE,
            v => v,
        };
        let edge_of_sharp = |v: usize| (v == LE && sharp.nose) || (v == TE && sharp.tail);
        let kite = std::env::var("KOFL_KITE").is_ok(); // SCRATCH-SWITCH
        let mut edges = Vec::new();
        let mut wall = Vec::new();
        let mut across = vec![usize::MAX; ring.len()];
        for (k, &a) in ring.iter().enumerate() {
            let b = ring[(k + 1) % ring.len()];
            let class = match (a, b) {
                (LE, _) | (_, LE) => Class::Nose,
                (TE, _) | (_, TE) => Class::Tail,
                (LOW, XF) | (XF, UP) => Class::Front,
                (XB, TEL) | (TEU, XB) => Class::Back,
                _ => Class::Side,
            };
            // (the ring ends at a sharp edge)
            if wall_of(a) != wall_of(b) {
                edges.push(([wall_of(a), wall_of(b)], class, Shape::Vane(a, b)));
                wall.push([wall_of(a), wall_of(b)]);
                edges.push(([outer_of(a), outer_of(b)], class, Shape::Outer(a, b)));
            } else if kite {
                edges.push(([outer_of(a), outer_of(b)], class, Shape::Outer(a, b)));
            }
            // one line across the ring from each side at a sharp edge
            if !edge_of_sharp(a) {
                across[k] = edges.len();
                edges.push(([wall_of(a), outer_of(a)], Class::Ring, Shape::Straight));
            }
        }
        // (a sharp edge's place: the line of the corner before it)
        for k in 0..ring.len() {
            if across[k] == usize::MAX {
                across[k] = across[(k + ring.len() - 1) % ring.len()];
            }
        }
        let mut straight = vec![
            (IB, B_F, Class::In),
            (B_F, B_B, Class::Side),
            (B_B, EB, Class::Out),
            (IT, T_F, Class::In),
            (T_F, T_B, Class::Side),
            (T_B, ET, Class::Out),
        ];
        // the inlet and the outlet, from the first cut line to the second:
        // at a staggered end the line from the corner of the nose (tail)
        // on the block's side ends at the cut line's end
        let (i_lo, i_up, e_lo, e_up) = (
            if first(front) { IB } else { I_LO },
            if second(front) { IT } else { I_UP },
            if first(back) { EB } else { E_LO },
            if second(back) { ET } else { E_UP },
        );
        // the end of the line from the leading (trailing) edge, at an end
        // that is not sharp
        let (i_mid, e_mid) = (Some(I_MID), Some(E_MID));
        let along_end = |from: usize, lo: usize, mid: Option<usize>, up: usize, to: usize| {
            let mut all = vec![from, lo];
            all.extend(mid);
            all.extend([up, to]);
            all.dedup();
            all
        };
        let inlet = along_end(IB, i_lo, i_mid, i_up, IT);
        let outlet = along_end(EB, e_lo, e_mid, e_up, ET);
        for (ends, lo, up, class) in [(&inlet, i_lo, i_up, Class::Nose), (&outlet, e_lo, e_up, Class::Tail)] {
            for w in ends.windows(2) {
                let c = if w[1] == lo && w[0] != lo {
                    Class::GapLow
                } else if w[0] == up && w[1] != up {
                    Class::GapUp
                } else {
                    class
                };
                straight.push((w[0], w[1], c));
            }
        }
        let along = |staggered: bool, gap: Class, passage: Class| if staggered { gap } else { passage };
        // where the line up (down) the passage from the leading (trailing)
        // edge starts: at the ring's outer side, or at a sharp edge itself
        let (nose, tail) = (
            if sharp.nose && !kite { LE } else { O + LE },
            if sharp.tail && !kite { TE } else { O + TE },
        );
        straight.extend([
            (i_lo, O + LOW, along(first(front), Class::GapLow, Class::In)),
            (I_MID, nose, Class::In),
            (i_up, O + UP, along(second(front), Class::GapUp, Class::In)),
            (B_F, outer_of(gap[0]), Class::GapLow),
            (T_F, outer_of(gap[3]), Class::GapUp),
            (B_B, outer_of(gap[1]), Class::GapLow),
            (T_B, outer_of(gap[2]), Class::GapUp),
            (O + TEL, e_lo, along(first(back), Class::GapLow, Class::Out)),
            (tail, E_MID, Class::Out),
            (O + TEU, e_up, along(second(back), Class::GapUp, Class::Out)),
        ]);
        for (a, b, c) in straight {
            edges.push(([a, b], c, Shape::Straight));
        }
        // the ring's blocks: one per stretch of the wall
        let mut quads: Vec<[usize; 4]> = Vec::new();
        for (k, &a) in ring.iter().enumerate() {
            let b = ring[(k + 1) % ring.len()];
            if wall_of(a) != wall_of(b) {
                quads.push([wall_of(a), wall_of(b), outer_of(b), outer_of(a)]);
            } else if kite && edge_of_sharp(a) {
                let before = ring[(k + ring.len() - 1) % ring.len()];
                quads.push([a, outer_of(b), outer_of(a), outer_of(before)]);
            }
        }
        let ring_blocks = quads.len();
        let g = gap.map(outer_of);
        // the fourth corner of each corner block: the end of the corner's
        // line on the inlet (outlet), or at a staggered end the ring's
        // corner itself, with the vane's side between it and the line to
        // the cut line as the block's fourth side
        let corner = |staggered: bool, ring: usize, end: usize| if staggered { ring } else { end };
        quads.extend([
            [IB, B_F, g[0], corner(first(front), O + LOW, I_LO)],
            [i_lo, O + LOW, nose, I_MID],
            [I_MID, nose, O + UP, i_up],
            [corner(second(front), O + UP, I_UP), g[3], T_F, IT],
            [B_F, B_B, g[1], g[0]],
            [g[3], g[2], T_B, T_F],
            [B_B, EB, corner(first(back), O + TEL, E_LO), g[1]],
            [O + TEL, e_lo, E_MID, tail],
            [tail, E_MID, e_up, O + TEU],
            [g[2], corner(second(back), O + TEU, E_UP), ET, T_B],
        ]);
        let mut used: Vec<usize> = quads.iter().flatten().copied().collect();
        used.sort_unstable();
        used.dedup();
        Self {
            stagger,
            sharp,
            ring,
            wall,
            across,
            ring_blocks,
            edges,
            quads,
            inlet,
            outlet,
            used,
        }
    }
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn dist(a: P2, b: P2) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn lerp(a: P2, b: P2, s: f64) -> P2 {
    [a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])]
}

/// A polyline read by its share of length.
struct Polyline {
    points: Vec<P2>,
    /// The share of length at each point, 0 to 1.
    share: Vec<f64>,
}

impl Polyline {
    fn new(points: &[P2]) -> Result<Self, String> {
        let mut p: Vec<P2> = Vec::with_capacity(points.len());
        for &q in points {
            if !(q[0].is_finite() && q[1].is_finite()) {
                return Err("a meridional curve has a point that is not finite".into());
            }
            if p.last().is_none_or(|&l| dist(l, q) > 0.0) {
                p.push(q);
            }
        }
        if p.len() < 2 {
            return Err("a meridional curve needs two distinct points".into());
        }
        let mut s = vec![0.0];
        for w in p.windows(2) {
            let l = s[s.len() - 1] + dist(w[0], w[1]);
            s.push(l);
        }
        let total = s[s.len() - 1];
        for x in &mut s {
            *x /= total;
        }
        Ok(Self {
            points: p,
            share: s,
        })
    }

    /// The segment that holds `u` (the first or the last one beyond the
    /// ends) and the place in it.
    fn segment(&self, u: f64) -> (usize, f64) {
        let n = self.points.len();
        let k = match self.share.partition_point(|&s| s <= u) {
            0 => 0,
            i => (i - 1).min(n - 2),
        };
        let (s0, s1) = (self.share[k], self.share[k + 1]);
        (k, (u - s0) / (s1 - s0))
    }

    fn at(&self, u: f64) -> P2 {
        let (k, s) = self.segment(u);
        lerp(self.points[k], self.points[k + 1], s)
    }

    /// The derivative by `u` (on the segment that holds `u`).
    fn slope(&self, u: f64) -> P2 {
        let (k, _) = self.segment(u);
        let d = sub(self.points[k + 1], self.points[k]);
        let ds = self.share[k + 1] - self.share[k];
        [d[0] / ds, d[1] / ds]
    }
}

/// The channel between hub and shroud in the meridional plane.
struct Channel {
    hub: Polyline,
    shroud: Polyline,
}

impl Channel {
    fn at(&self, u: f64, t: f64) -> P2 {
        lerp(self.hub.at(u), self.shroud.at(u), t)
    }

    /// The station (`u`, `t`) of the meridional point `q`; `None` when
    /// Newton's method does not land on it.
    fn locate(&self, q: P2, scale: f64) -> Option<(f64, f64)> {
        // the start: the nearest of the middle curve's samples
        let mut u = (0..=64)
            .map(|i| i as f64 / 64.0)
            .min_by(|&a, &b| dist(self.at(a, 0.5), q).total_cmp(&dist(self.at(b, 0.5), q)))?;
        let mut t = 0.5;
        for _ in 0..60 {
            let f = sub(self.at(u, t), q);
            if f[0].hypot(f[1]) <= 1e-13 * scale {
                return Some((u, t));
            }
            let (h, s) = (self.hub.slope(u), self.shroud.slope(u));
            let du = [(1.0 - t) * h[0] + t * s[0], (1.0 - t) * h[1] + t * s[1]];
            let dt = sub(self.shroud.at(u), self.hub.at(u));
            let det = du[0] * dt[1] - du[1] * dt[0];
            if det.abs() <= f64::EPSILON * scale * scale {
                return None;
            }
            let step_u = (f[0] * dt[1] - f[1] * dt[0]) / det;
            let step_t = (du[0] * f[1] - du[1] * f[0]) / det;
            u = (u - step_u).clamp(-0.5, 1.5);
            t = (t - step_t).clamp(-0.5, 1.5);
        }
        let f = sub(self.at(u, t), q);
        (f[0].hypot(f[1]) <= 1e-9 * scale).then_some((u, t))
    }
}

/// One station: its meridional curve and `m′` along it.
struct Station {
    t: f64,
    u: Vec<f64>,
    m: Vec<f64>,
}

impl Station {
    fn new(ch: &Channel, t: f64) -> Result<Self, String> {
        let u: Vec<f64> = (0..=MERIDIAN_SAMPLES)
            .map(|i| i as f64 / MERIDIAN_SAMPLES as f64)
            .collect();
        let mut m = vec![0.0];
        for w in u.windows(2) {
            let (a, b) = (ch.at(w[0], t), ch.at(w[1], t));
            let r = 0.5 * (a[1] + b[1]);
            if r.is_nan() || r <= 0.0 {
                return Err("the passage reaches the axis between hub and shroud".into());
            }
            let l = m[m.len() - 1] + dist(a, b) / r;
            m.push(l);
        }
        Ok(Self { t, u, m })
    }

    fn length(&self) -> f64 {
        self.m[self.m.len() - 1]
    }

    fn m_of(&self, u: f64) -> f64 {
        let n = self.u.len();
        let k = match self.u.partition_point(|&x| x <= u) {
            0 => 0,
            i => (i - 1).min(n - 2),
        };
        let s = (u - self.u[k]) / (self.u[k + 1] - self.u[k]);
        self.m[k] + s * (self.m[k + 1] - self.m[k])
    }

    fn u_of(&self, m: f64) -> f64 {
        let n = self.m.len();
        let k = match self.m.partition_point(|&x| x <= m) {
            0 => 0,
            i => (i - 1).min(n - 2),
        };
        let s = (m - self.m[k]) / (self.m[k + 1] - self.m[k]);
        self.u[k] + s * (self.u[k + 1] - self.u[k])
    }
}

/// The axis frame of the passage.
struct Frame {
    origin: Vec3,
    axis: Vec3,
    e1: Vec3,
    e2: Vec3,
}

impl Frame {
    fn point(&self, q: P2, theta: f64) -> Vec3 {
        self.origin + self.axis * q[0] + (self.e1 * theta.cos() + self.e2 * theta.sin()) * q[1]
    }

    /// (`a`, `r`) and `θ` of a point.
    fn coords(&self, p: Vec3) -> (P2, f64) {
        let d = p - self.origin;
        let a = d.dot(self.axis);
        let (x, y) = (d.dot(self.e1), d.dot(self.e2));
        ([a, x.hypot(y)], y.atan2(x))
    }
}

/// The vane's section at span share `t`: the level line of the vertices'
/// shares `ts` on the triangles, as points (`u`, `θ`); one closed loop.
fn section(
    triangles: &[[usize; 3]],
    ts: &[f64],
    us: &[f64],
    thetas: &[f64],
    t: f64,
) -> Result<Vec<P2>, String> {
    use std::collections::HashMap;
    let above = |v: usize| ts[v] > t;
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut point: HashMap<(usize, usize), P2> = HashMap::new();
    let mut links: HashMap<(usize, usize), Vec<(usize, usize)>> = HashMap::new();
    for tri in triangles {
        let crossing: Vec<(usize, usize)> = (0..3)
            .map(|i| (tri[i], tri[(i + 1) % 3]))
            .filter(|&(a, b)| above(a) != above(b))
            .map(|(a, b)| key(a, b))
            .collect();
        if crossing.len() != 2 {
            continue;
        }
        for &(a, b) in &crossing {
            point.entry((a, b)).or_insert_with(|| {
                let s = (t - ts[a]) / (ts[b] - ts[a]);
                [
                    us[a] + s * (us[b] - us[a]),
                    thetas[a] + s * (thetas[b] - thetas[a]),
                ]
            });
        }
        links.entry(crossing[0]).or_default().push(crossing[1]);
        links.entry(crossing[1]).or_default().push(crossing[0]);
    }
    if links.values().any(|l| l.len() != 2) {
        return Err(format!(
            "the vane's section at span share {t:.3} is no closed loop: the vane has an open edge there"
        ));
    }
    let Some(&first) = links.keys().min() else {
        return Err(format!("the vane has no section at span share {t:.3}"));
    };
    let mut loop_ = vec![first];
    let mut prev = first;
    let mut here = links[&first][0];
    while here != first {
        loop_.push(here);
        let next = if links[&here][0] == prev {
            links[&here][1]
        } else {
            links[&here][0]
        };
        prev = here;
        here = next;
        if loop_.len() > links.len() {
            break;
        }
    }
    if loop_.len() != links.len() {
        return Err(format!(
            "the vane's section at span share {t:.3} is {} pieces: the stack needs one vane from hub to shroud",
            if loop_.len() < links.len() {
                "more than one loop"
            } else {
                "a broken loop"
            }
        ));
    }
    // a level through a vertex crosses all its edges at that vertex, and a
    // level just beside a row of vertices crosses the edges from each
    // vertex next to it: one point for them, those closer than a small
    // share of the loop's mean spacing
    let raw: Vec<P2> = loop_.iter().map(|k| point[k]).collect();
    let length: f64 = (0..raw.len())
        .map(|i| dist(raw[i], raw[(i + 1) % raw.len()]))
        .sum();
    let near = SECTION_MERGE * length / raw.len().max(1) as f64;
    let mut out: Vec<P2> = Vec::with_capacity(raw.len());
    for &q in &raw {
        if out.last().is_none_or(|&l| dist(l, q) > near) {
            out.push(q);
        }
    }
    while out.len() > 1 && dist(out[0], out[out.len() - 1]) <= near {
        out.pop();
    }
    Ok(out)
}

/// The first cut line of a station of a passage cut along a curved face:
/// `θ` at `m′`, `m′` rising; beyond its ends it keeps their angle. The
/// second cut line is this one shifted by the pitch.
#[derive(Clone, Debug)]
struct CutLine {
    m: Vec<f64>,
    theta: Vec<f64>,
}

impl CutLine {
    fn at(&self, m: f64) -> f64 {
        let n = self.m.len();
        if m <= self.m[0] {
            return self.theta[0];
        }
        if m >= self.m[n - 1] {
            return self.theta[n - 1];
        }
        let k = self.m.partition_point(|&x| x <= m).clamp(1, n - 1) - 1;
        let s = (m - self.m[k]) / (self.m[k + 1] - self.m[k]);
        self.theta[k] + s * (self.theta[k + 1] - self.theta[k])
    }

    /// The line from `m′ = a` to `b`, shifted by `shift` across the
    /// passage: [`BENT_POINTS`] even pieces.
    fn between(&self, a: f64, b: f64, shift: f64) -> Vec<P2> {
        (0..=BENT_POINTS)
            .map(|i| {
                let m = a + (b - a) * i as f64 / BENT_POINTS as f64;
                [m, self.at(m) + shift]
            })
            .collect()
    }

    /// The point of the line shifted by `shift` nearest to `q`.
    fn nearest(&self, q: P2, shift: f64) -> P2 {
        let at = |k: usize| [self.m[k], self.theta[k] + shift];
        (0..self.m.len() - 1)
            .map(|k| {
                let (a, b) = (at(k), at(k + 1));
                let (d, w) = (sub(b, a), sub(q, a));
                let l2 = d[0] * d[0] + d[1] * d[1];
                let s = if l2 > 0.0 {
                    ((w[0] * d[0] + w[1] * d[1]) / l2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                lerp(a, b, s)
            })
            .min_by(|a, b| dist(q, *a).total_cmp(&dist(q, *b)))
            .unwrap_or(q)
    }

    /// The least distance of `q` from the line shifted by `shift`.
    fn distance(&self, q: P2, shift: f64) -> f64 {
        dist(q, self.nearest(q, shift))
    }
}

/// The foot of `q` on a cut line: the point of the first cut line
/// (`second` false) or of the second nearest to it, between the inlet and
/// the outlet; the cut lines `θ = 0` and `θ = pitch` without `cut`.
fn foot(q: P2, second: bool, cut: Option<&CutLine>, pitch: f64, inlet: f64, outlet: f64) -> P2 {
    let shift = if second { pitch } else { 0.0 };
    let m = match cut {
        Some(l) => l.nearest(q, shift)[0],
        None => q[0],
    }
    .clamp(inlet, outlet);
    [m, cut.map_or(0.0, |l| l.at(m)) + shift]
}

/// The angles `raw` of the points of a surface made continuous over its
/// triangles: each differs from its neighbour's by less than half a turn,
/// so a surface that winds past the angle ±180° has no jump there.
fn unwrapped(raw: &[f64], triangles: &[[usize; 3]]) -> Vec<f64> {
    let mut next: Vec<Vec<usize>> = vec![Vec::new(); raw.len()];
    for t in triangles {
        for i in 0..3 {
            next[t[i]].push(t[(i + 1) % 3]);
            next[t[(i + 1) % 3]].push(t[i]);
        }
    }
    let mut out = raw.to_vec();
    let mut seen = vec![false; raw.len()];
    for start in 0..raw.len() {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut queue = std::collections::VecDeque::from([start]);
        while let Some(v) = queue.pop_front() {
            for &w in &next[v] {
                if !seen[w] {
                    seen[w] = true;
                    let step = (raw[w] - raw[v] + std::f64::consts::PI)
                        .rem_euclid(std::f64::consts::TAU)
                        - std::f64::consts::PI;
                    out[w] = out[v] + step;
                    queue.push_back(w);
                }
            }
        }
    }
    out
}

/// The first cut face's line at span share `t`: the level line of the
/// vertices' shares `ts` on its triangles, as points (`u`, `θ`) from the
/// inlet to the outlet; one open line.
fn cut_line(
    triangles: &[[usize; 3]],
    ts: &[f64],
    us: &[f64],
    thetas: &[f64],
    t: f64,
) -> Result<Vec<P2>, String> {
    use std::collections::HashMap;
    let above = |v: usize| ts[v] > t;
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut point: HashMap<(usize, usize), P2> = HashMap::new();
    let mut links: HashMap<(usize, usize), Vec<(usize, usize)>> = HashMap::new();
    for tri in triangles {
        let crossing: Vec<(usize, usize)> = (0..3)
            .map(|i| (tri[i], tri[(i + 1) % 3]))
            .filter(|&(a, b)| above(a) != above(b))
            .map(|(a, b)| key(a, b))
            .collect();
        if crossing.len() != 2 {
            continue;
        }
        for &(a, b) in &crossing {
            point.entry((a, b)).or_insert_with(|| {
                let s = (t - ts[a]) / (ts[b] - ts[a]);
                [
                    us[a] + s * (us[b] - us[a]),
                    thetas[a] + s * (thetas[b] - thetas[a]),
                ]
            });
        }
        links.entry(crossing[0]).or_default().push(crossing[1]);
        links.entry(crossing[1]).or_default().push(crossing[0]);
    }
    let mut ends: Vec<(usize, usize)> = links
        .iter()
        .filter(|(_, l)| l.len() == 1)
        .map(|(k, _)| *k)
        .collect();
    ends.sort_by(|a, b| point[a][0].total_cmp(&point[b][0]).then(a.cmp(b)));
    if ends.len() != 2 || links.values().any(|l| l.len() > 2) {
        return Err(format!(
            "the first cut face has no single line from the inlet to the outlet at span share {t:.3}: the stack needs a cut face that runs whole from the hub to the shroud"
        ));
    }
    let mut line = vec![point[&ends[0]]];
    let (mut prev, mut here) = (ends[0], links[&ends[0]][0]);
    while line.len() <= links.len() {
        line.push(point[&here]);
        let Some(&next) = links[&here].iter().find(|&&k| k != prev) else {
            break;
        };
        (prev, here) = (here, next);
    }
    if line.len() != links.len() {
        return Err(format!(
            "the first cut face's line at span share {t:.3} is more than one piece"
        ));
    }
    Ok(line)
}

fn signed_area(p: &[P2]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % n]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum::<f64>()
}

/// The layout of one station in its plane: `section` is the vane's
/// section in (`m′`, `θ`), the inlet at `m′ = inlet`, the outlet at
/// `outlet`, the cut lines at `θ = 0` and `θ = pitch`, or along `cut` and
/// along it shifted by the pitch.
#[cfg(test)]
fn plane(
    t: f64,
    section: Vec<P2>,
    inlet: f64,
    outlet: f64,
    pitch: f64,
    cut: Option<&CutLine>,
) -> Result<Plane, String> {
    plane_of(
        t,
        section,
        inlet,
        outlet,
        pitch,
        cut,
        &Layout::new(Stagger::default(), Sharp::default()),
    )
}

/// The layout `layout` of one station in its plane.
fn plane_of(
    t: f64,
    section: Vec<P2>,
    inlet: f64,
    outlet: f64,
    pitch: f64,
    cut: Option<&CutLine>,
    layout: &Layout,
) -> Result<Plane, String> {
    // the first cut line's angle at m′
    let c = |m: f64| cut.map_or(0.0, |l| l.at(m));
    let mut s = section;
    if s.len() < 8 {
        return Err(format!(
            "the vane's section at span share {t:.3} has fewer than 8 points"
        ));
    }
    if signed_area(&s) < 0.0 {
        s.reverse();
    }
    let n = s.len();
    // the trailing edge: farthest down the passage; the leading edge:
    // farthest from it
    let te0 = (0..n)
        .max_by(|&a, &b| s[a][0].total_cmp(&s[b][0]))
        .unwrap_or(0);
    let le0 = (0..n)
        .max_by(|&a, &b| dist(s[a], s[te0]).total_cmp(&dist(s[b], s[te0])))
        .unwrap_or(0);
    s.rotate_left(le0);
    let te = (te0 + n - le0) % n;
    // the ring: 5 % of the chord, at most 30 % of the gaps round the vane
    let chord = dist(s[0], s[te]);
    let (lo, hi) = s
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
            let across = p[1] - c(p[0]);
            (lo.min(across), hi.max(across))
        });
    // the room to the cut lines: across the passage between planes, and
    // the least distance where the cut lines run askew with a swept vane
    // (the room square to them is less than the room round the axis)
    let room = match cut {
        Some(l) if lo > 0.0 && hi < pitch => s
            .iter()
            .map(|&q| l.distance(q, 0.0).min(l.distance(q, pitch)))
            .fold(f64::INFINITY, f64::min),
        _ => lo.min(pitch - hi),
    };
    let gap = room.min(s[0][0] - inlet).min(outlet - s[te][0]);
    if gap.is_nan() || gap <= 0.0 {
        return Err(format!(
            "the vane's section at span share {t:.3} reaches a cut face, the inlet or the outlet"
        ));
    }
    let mut ring = (RING * chord).min(RING_GAP_SHARE * gap);
    // the nose's direction: the wall's mean normal over twice the ring's
    // thickness either side of the leading edge, square to the chord
    // between the two ends of that stretch; steadier than the normal at
    // one point of a faceted section, read between rows of the vane's
    // points, and the same as that normal where the nose is round and
    // even. The tail's the same.
    let arcs = |s: &[P2]| -> Vec<f64> {
        let mut along = vec![0.0; s.len() + 1];
        for i in 0..s.len() {
            along[i + 1] = along[i] + dist(s[i], s[(i + 1) % s.len()]);
        }
        along
    };
    let along = arcs(&s);
    let perimeter = along[n];
    let at_arc = |x: f64| -> P2 {
        let x = x.rem_euclid(perimeter);
        let i = along.partition_point(|&a| a <= x).clamp(1, n) - 1;
        let piece = along[i + 1] - along[i];
        let f = if piece > 0.0 {
            (x - along[i]) / piece
        } else {
            0.0
        };
        lerp(s[i], s[(i + 1) % n], f)
    };
    let mean_normal = |i: usize, reach: f64| -> P2 {
        let d = sub(at_arc(along[i] + reach), at_arc(along[i] - reach));
        let l = d[0].hypot(d[1]);
        [d[1] / l, -d[0] / l]
    };
    let (n_le, n_te) = (mean_normal(0, 2.0 * ring), mean_normal(te, 2.0 * ring));
    // the wall's normal at each point of the section: square to the
    // circle through the point and its neighbours either side, which is
    // the wall's direction at the point however unevenly the three lie
    // (the line from one neighbour to the other is its direction half way
    // between them, off the point where one is nearer). Points much
    // closer together than their neighbours (a level beside a row of the
    // vane's points crosses the edges from each next to it) count as one
    // point, half way between them, and take one normal: the short piece
    // between them says little about the wall's direction, and two
    // normals a whole piece apart fold the ring's outer side between
    // them where the wall bends.
    let walls = |s: &[P2], along: &[f64]| -> Vec<P2> {
        let n = s.len();
        let piece = |j: usize| along[j % n + 1] - along[j % n];
        let close = |j: usize| piece(j) < CLOSE * piece(j + n - 1).max(piece(j + 1));
        (0..n)
            .map(|i| {
                let (mut first, mut last) = (i, i);
                while close(first + n - 1) && (first + n - 1) % n != i {
                    first = (first + n - 1) % n;
                }
                while close(last) && (last + 1) % n != first {
                    last = (last + 1) % n;
                }
                let here = lerp(s[first], s[last], 0.5);
                let (a, b) = (
                    sub(here, s[(first + n - 1) % n]),
                    sub(s[(last + 1) % n], here),
                );
                let (la, lb) = (a[0].hypot(a[1]), b[0].hypot(b[1]));
                let d = [
                    a[0] / la * lb + b[0] / lb * la,
                    a[1] / la * lb + b[1] / lb * la,
                ];
                let l = d[0].hypot(d[1]);
                [d[1] / l, -d[0] / l]
            })
            .collect()
    };
    // the ring leaves the leading (trailing) edge along the nose's (tail's)
    // direction, and the corners beside it lie where the wall has turned
    // by 45° from that direction: a nose leaning to one side of its edge,
    // as where a cambered vane's thickness is laid on across the passage,
    // gets its corners as far round on either side. A corner lies between
    // two points of the section, as far along the piece as the wall's
    // turn at its two ends says: at the nearer of the two it would step
    // along the wall from one station to the next with the section's
    // points, and take the edges along the span with it.
    let rotate = |d: P2, by: f64| -> P2 {
        let (sin, cos) = by.sin_cos();
        [cos * d[0] - sin * d[1], sin * d[0] + cos * d[1]]
    };
    // (at a sharp end the ring's lines leave the edge square to its
    // direction: four blocks share the angle round the edge)
    let kite = std::env::var("KOFL_KITE").is_ok(); // SCRATCH-SWITCH
    let turn_at = |sharp: bool| if sharp { if kite { std::f64::consts::FRAC_PI_3 } else { SHARP_TURN } } else { CORNER_TURN };
    let (nose_turn, tail_turn) = (turn_at(layout.sharp.nose), turn_at(layout.sharp.tail));
    let (s, idx) = {
        let mut normals = walls(&s, &along);
        normals[0] = n_le;
        normals[te] = n_te;
        let turn_of = |i: usize, from: usize| {
            let (a, b) = (normals[i % n], normals[from]);
            (a[0] * b[0] + a[1] * b[1]).clamp(-1.0, 1.0).acos()
        };
        // the share of the way from point `a` to point `b` at which the
        // wall has turned by 45° from `from`
        let share = |a: usize, b: usize, from: usize| {
            let (ta, tb) = (turn_of(a, from), turn_of(b, from));
            if tb - ta > 1e-12 {
                ((CORNER_TURN - ta) / (tb - ta)).clamp(0.0, 1.0)
            } else {
                1.0
            }
        };
        // each corner by the piece it lies on (from that point to the
        // next) and its share of the piece
        let low = (1..te)
            .find(|&i| turn_of(i, 0) >= CORNER_TURN)
            .map(|i| (i - 1, share(i - 1, i, 0)));
        let tel = (1..te)
            .rev()
            .find(|&i| turn_of(i, te) >= CORNER_TURN)
            .map(|i| (i, 1.0 - share(i + 1, i, te)));
        let teu = (te + 1..n)
            .find(|&i| turn_of(i, te) >= CORNER_TURN)
            .map(|i| (i - 1, share(i - 1, i, te)));
        let up = (te + 1..n)
            .rev()
            .find(|&i| turn_of(i, 0) >= CORNER_TURN)
            .map(|i| (i, 1.0 - share(i + 1, i, 0)));
        let at = |c: (usize, f64)| along[c.0] + c.1 * (along[c.0 + 1] - along[c.0]);
        let corners = match (low, tel, teu, up) {
            (Some(a), Some(b), Some(c), Some(d)) if at(a) < at(b) && at(c) < at(d) => [a, b, c, d],
            _ => {
                return Err(format!(
                    "the vane's section at span share {t:.3} has no nose and tail where its wall turns by 45° on either side"
                ));
            }
        };
        // the section with its corners among its points: a corner at
        // either end of its piece is that point, but never the leading
        // or the trailing edge
        let mut corners = corners;
        for c in &mut corners {
            let next = (c.0 + 1) % n;
            let edge = |e: usize| e == 0 || e == te;
            if c.1 > 1.0 - CORNER_SNAP && !edge(next) {
                *c = (next, 0.0);
            } else if c.1 < CORNER_SNAP && !edge(c.0) {
                c.1 = 0.0;
            } else {
                c.1 = c.1.clamp(CORNER_SNAP, 1.0 - CORNER_SNAP);
            }
        }
        // a sharp end's corners lie at its edge
        if layout.sharp.nose {
            (corners[0], corners[3]) = ((0, 0.0), (n - 1, 1.0));
        }
        if layout.sharp.tail {
            (corners[1], corners[2]) = ((te - 1, 1.0), (te, 0.0));
        }
        // A staggered end's vertex on the side of the vane that reaches
        // past the other side's foot: where that side lies square across
        // from the foot the other side's corner has on its own cut line,
        // so the two lines to the cut lines end at the same m′ and both
        // stand square on them.
        let wall = |c: (usize, f64)| lerp(s[c.0], s[(c.0 + 1) % n], c.1);
        let out = |c: (usize, f64), toward: P2| {
            let q = wall(c);
            [q[0] + ring * toward[0], q[1] + ring * toward[1]]
        };
        // the place along the wall, between the corners `from` and `to`
        // of one side, whose foot on that side's cut line has the m′
        // `target`; searched from the end `near_to` lies at
        let set_off = |from: (usize, f64), to: (usize, f64), second: bool, target: f64, near_to: bool| {
            let (a, b) = (at(from), at(to));
            let m_at = |x: f64| foot(at_arc(x), second, cut, pitch, inlet, outlet)[0] - target;
            let mut xs = vec![a];
            xs.extend((0..n).map(|i| along[i]).filter(|&x| x > a && x < b));
            xs.push(b);
            let mut pieces: Vec<(f64, f64)> = xs.windows(2).map(|w| (w[0], w[1])).collect();
            if near_to {
                pieces.reverse();
            }
            let (mut lo, mut hi) = pieces
                .into_iter()
                .find(|&(lo, hi)| m_at(lo) * m_at(hi) <= 0.0)?;
            for _ in 0..50 {
                let mid = 0.5 * (lo + hi);
                if m_at(lo) * m_at(mid) <= 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            let x = 0.5 * (lo + hi);
            // no nearer to either corner than the ring is thick
            (x - a >= ring && b - x >= ring).then_some(x)
        };
        let diagonal = |d: P2, by: f64| rotate(d, by);
        let no_room = |end: &str| {
            format!(
                "the vane's section at span share {t:.3} has no place for the staggered layout's vertex at the {end}"
            )
        };
        let mut extra: Vec<(usize, f64)> = Vec::new();
        if let Some(side) = layout.stagger.front {
            let x = match side {
                Flank::First => {
                    let target = foot(out(corners[3], diagonal(n_le, -nose_turn)), true, cut, pitch, inlet, outlet)[0];
                    set_off(corners[0], corners[1], false, target, false)
                }
                Flank::Second => {
                    let target = foot(out(corners[0], diagonal(n_le, nose_turn)), false, cut, pitch, inlet, outlet)[0];
                    set_off(corners[2], corners[3], true, target, true)
                }
            };
            extra.push((XF, x.ok_or_else(|| no_room("front"))?));
        }
        if let Some(side) = layout.stagger.back {
            let x = match side {
                Flank::First => {
                    let target = foot(out(corners[2], diagonal(n_te, tail_turn)), true, cut, pitch, inlet, outlet)[0];
                    set_off(corners[0], corners[1], false, target, true)
                }
                Flank::Second => {
                    let target = foot(out(corners[1], diagonal(n_te, -tail_turn)), false, cut, pitch, inlet, outlet)[0];
                    set_off(corners[2], corners[3], true, target, false)
                }
            };
            extra.push((XB, x.ok_or_else(|| no_room("back"))?));
        }
        // two on one side: the front's before the back's along the side
        if let [(_, f), (_, b)] = extra[..]
            && layout.stagger.front == layout.stagger.back
        {
            let ordered = match layout.stagger.front {
                Some(Flank::Second) => b + ring <= f,
                _ => f + ring <= b,
            };
            if !ordered {
                return Err(no_room("front and the back"));
            }
        }
        // every vertex by its piece of the section and its share of it
        // (a sharp end's corners are its edge, once more each)
        let at_edge = |slot: usize| match slot {
            LOW | UP => layout.sharp.nose,
            _ => layout.sharp.tail,
        };
        let mut inserts: Vec<(usize, (usize, f64))> = [LOW, TEL, TEU, UP]
            .into_iter()
            .zip(corners)
            .filter(|(slot, _)| !at_edge(*slot))
            .collect();
        for (slot, x) in extra {
            let i = along.partition_point(|&a| a <= x).clamp(1, n) - 1;
            let f = (x - along[i]) / (along[i + 1] - along[i]);
            inserts.push((slot, (i, f.clamp(CORNER_SNAP, 1.0 - CORNER_SNAP))));
        }
        inserts.sort_by(|a, b| a.1.0.cmp(&b.1.0).then(a.1.1.total_cmp(&b.1.1)));
        let mut with: Vec<P2> = Vec::with_capacity(n + 6);
        let mut idx = [0; SLOTS];
        for j in 0..n {
            if j == te {
                if layout.sharp.tail {
                    idx[TEL] = with.len();
                    with.push(s[j]);
                }
                idx[TE] = with.len();
                if layout.sharp.tail {
                    with.push(s[j]);
                    idx[TEU] = with.len();
                }
            }
            with.push(s[j]);
            if j == 0 && layout.sharp.nose {
                idx[LOW] = with.len();
                with.push(s[j]);
            }
            for &(slot, (piece, f)) in &inserts {
                if piece != j {
                    continue;
                }
                if f == 0.0 {
                    idx[slot] = with.len() - 1;
                } else {
                    idx[slot] = with.len();
                    with.push(lerp(s[j], s[(j + 1) % n], f));
                }
            }
        }
        if layout.sharp.nose {
            idx[UP] = with.len();
            with.push(s[0]);
        }
        (with, idx)
    };
    let n = s.len();
    let along = arcs(&s);
    // The ring is set off along the wall's normals. Between the leading
    // (trailing) edge and the corners beside it, it fans out evenly from
    // the nose's (tail's) direction to the corner's, 45° on: out along
    // the nose's direction turned that far at the corner, and not along
    // the wall's normal there, which on a sharp, faceted nose swings by a
    // facet's turn from one station to the next. Along the two sides the
    // normals turn with the corners at their ends, by as much of each
    // corner's turn as the point lies near it along the wall: a normal
    // turned at the corner alone leaves the outer side folded over to the
    // next point where that one is close by.
    let wanted = [
        n_le,
        rotate(n_le, nose_turn),
        rotate(n_te, -tail_turn),
        n_te,
        rotate(n_te, tail_turn),
        rotate(n_le, -nose_turn),
    ];
    let mut normals = walls(&s, &along);
    // at a sharp end each side's normal at the edge is that side's own:
    // square to the line from the edge to the side's point the ring's
    // thickness along it
    let on_side = |x: f64| -> P2 {
        let x = x.clamp(0.0, along[n]);
        let i = along.partition_point(|&a| a <= x).clamp(1, n) - 1;
        let piece = along[i + 1] - along[i];
        let f = if piece > 0.0 { (x - along[i]) / piece } else { 0.0 };
        lerp(s[i], s[(i + 1) % n], f)
    };
    let own = |slot: usize, onward: bool| -> P2 {
        let x = along[idx[slot]];
        let d = if onward {
            sub(on_side(x + ring), s[idx[slot]])
        } else {
            sub(s[idx[slot]], on_side(x - ring))
        };
        let l = d[0].hypot(d[1]);
        [d[1] / l, -d[0] / l]
    };
    // (and so are the normals that far along the side: the wall's own
    // turn into the edge, a small round or a facet or two, would turn the
    // ring's outer side past its corner there)
    let mut own_side = |slot: usize, onward: bool| {
        let d = own(slot, onward);
        let (a, b) = if onward {
            (idx[slot], idx[slot + 1])
        } else {
            (idx[slot - 1], idx[slot])
        };
        for i in a..=b {
            if (along[i] - along[idx[slot]]).abs() < ring {
                normals[i] = d;
            }
        }
    };
    if layout.sharp.nose {
        own_side(LOW, true);
        own_side(UP, false);
    }
    if layout.sharp.tail {
        own_side(TEL, false);
        own_side(TEU, true);
    }
    let turn_to = |a: P2, b: P2| (a[0] * b[1] - a[1] * b[0]).atan2(a[0] * b[0] + a[1] * b[1]);
    let turns: Vec<f64> = (0..6)
        .map(|k| turn_to(normals[idx[k]], wanted[k]))
        .collect();
    for k in 0..6 {
        let (a, b) = (idx[k], if k == 5 { n } else { idx[k + 1] });
        let length = along[b] - along[a];
        let side = k == LOW || k == TEU;
        for i in a + 1..b {
            let f = (along[i] - along[a]) / length;
            normals[i] = if side {
                rotate(normals[i], (1.0 - f) * turns[k] + f * turns[k + 1])
            } else {
                rotate(wanted[k], f * if k == LE || k == UP { nose_turn } else { tail_turn })
            };
        }
        normals[a] = wanted[k];
    }
    // the ring's outer side may not fold where the wall is concave
    let offset = |d: f64| -> Vec<P2> {
        (0..n)
            .map(|i| [s[i][0] + d * normals[i][0], s[i][1] + d * normals[i][1]])
            .collect()
    };
    let folds = |o: &[P2]| {
        (0..n).any(|i| {
            let (a, b) = (sub(s[(i + 1) % n], s[i]), sub(o[(i + 1) % n], o[i]));
            // (not where a sharp end's edge stands for its corners too)
            a != [0.0, 0.0] && a[0] * b[0] + a[1] * b[1] <= 0.0
        })
    };
    let mut outer = offset(ring);
    let mut halved = 0;
    while folds(&outer) {
        halved += 1;
        if halved > 6 {
            return Err(format!(
                "the ring round the vane's section at span share {t:.3} folds where its wall is concave"
            ));
        }
        ring *= 0.5;
        outer = offset(ring);
    }
    let mut v = vec![[0.0; 2]; SLOTS];
    for &k in &layout.ring {
        v[k] = s[idx[k]];
        v[outer_of(k)] = outer[idx[k]];
    }
    v[IB] = [inlet, c(inlet)];
    v[IT] = [inlet, c(inlet) + pitch];
    v[EB] = [outlet, c(outlet)];
    v[ET] = [outlet, c(outlet) + pitch];
    // the lines from the ring to the inlet, the outlet and the cut lines
    // leave it as they would round a vane in line with the passage, turned
    // with the nose (or the tail): along the wall's normal at the leading
    // (trailing) edge, and square to it from the corners beside it; then
    // they bend to run along the passage into the inlet (outlet) and
    // across it into the cut lines. The three lines to the inlet end at
    // the leading edge's θ, the outer two as far from the middle one as
    // their corners lie across the nose's direction, so they keep their
    // order however the vane is staggered. (Ends moved further, with the
    // nose, leave the gap to one cut line thin at the inlet, its cells
    // much smaller than those across the pair: part 10 of the design note.)
    // Between curved cut lines the leading edge's θ is its place across
    // the passage: as far from the first cut line at the inlet as at the
    // leading edge.
    let turn = |d: P2, quarter: f64| -> P2 { [-quarter * d[1], quarter * d[0]] };
    let ends = |mid: usize, sides: [usize; 2], across: P2, end: f64| -> [f64; 3] {
        let b = sides.map(|k| {
            let d = sub(v[O + k], v[mid]);
            d[0] * across[0] + d[1] * across[1]
        });
        let at = v[mid][1] - c(v[mid][0]) + c(end);
        [at + b[0], at, at + b[1]]
    };
    // (the middle line starts at a sharp edge itself)
    let (nose, tail) = (
        if layout.sharp.nose && !kite { LE } else { O + LE },
        if layout.sharp.tail && !kite { TE } else { O + TE },
    );
    let at_inlet = ends(nose, [LOW, UP], turn(n_le, -1.0), inlet);
    let at_outlet = ends(tail, [TEL, TEU], turn(n_te, 1.0), outlet);
    v[I_LO] = [inlet, at_inlet[0]];
    v[I_MID] = [inlet, at_inlet[1]];
    v[I_UP] = [inlet, at_inlet[2]];
    v[E_LO] = [outlet, at_outlet[0]];
    v[E_MID] = [outlet, at_outlet[1]];
    v[E_UP] = [outlet, at_outlet[2]];
    // the lines to the cut lines reach both at the same m′: half way
    // between their two corners, or at a staggered end where the corner
    // of the side that ends first along its cut line has its foot
    let foot_of = |corner: usize, second: bool| foot(v[corner], second, cut, pitch, inlet, outlet)[0];
    let front = match layout.stagger.front {
        None => 0.5 * (v[O + LOW][0] + v[O + UP][0]),
        Some(Flank::First) => foot_of(O + UP, true),
        Some(Flank::Second) => foot_of(O + LOW, false),
    };
    let back = match layout.stagger.back {
        None => 0.5 * (v[O + TEL][0] + v[O + TEU][0]),
        Some(Flank::First) => foot_of(O + TEU, true),
        Some(Flank::Second) => foot_of(O + TEL, false),
    };
    v[B_F] = [front, c(front)];
    v[T_F] = [front, c(front) + pitch];
    v[B_B] = [back, c(back)];
    v[T_B] = [back, c(back) + pitch];
    // each line: from its corner, the direction it leaves in, its end and
    // the direction it arrives in
    let (up_passage, down_passage, down_cut, up_cut) =
        ([-1.0, 0.0], [1.0, 0.0], [0.0, -1.0], [0.0, 1.0]);
    // At a staggered end the lines to the cut lines are straight, as is
    // the line from the ring's corner to the cut line's end: each stands
    // square on its cut line as it is.
    let (front_bent, back_bent) = (layout.stagger.front.is_none(), layout.stagger.back.is_none());
    let lines: Vec<(usize, P2, usize, P2)> = [
        (true, (O + LOW, n_le, I_LO, up_passage)),
        (true, (nose, n_le, I_MID, up_passage)),
        (true, (O + UP, n_le, I_UP, up_passage)),
        (front_bent, (O + LOW, turn(n_le, 1.0), B_F, down_cut)),
        (front_bent, (O + UP, turn(n_le, -1.0), T_F, up_cut)),
        (true, (O + TEL, n_te, E_LO, down_passage)),
        (true, (tail, n_te, E_MID, down_passage)),
        (true, (O + TEU, n_te, E_UP, down_passage)),
        (back_bent, (O + TEL, turn(n_te, -1.0), B_B, down_cut)),
        (back_bent, (O + TEU, turn(n_te, 1.0), T_B, up_cut)),
    ]
    .into_iter()
    .filter_map(|(bent, line)| bent.then_some(line))
    .collect();
    let bent = |from: usize, leave: P2, to: usize, arrive: P2| -> Vec<P2> {
        let (a, b) = (v[from], v[to]);
        let chord = sub(b, a);
        let length = chord[0].hypot(chord[1]);
        let off = |d: P2| (d[0] * chord[1] - d[1] * chord[0]).abs() / length;
        // in line with the passage: a straight line, as before
        if length == 0.0 || (off(leave) < 1e-9 && off(arrive) < 1e-9) {
            return vec![a, b];
        }
        let h = length / 3.0;
        let (c1, c2) = (
            [a[0] + h * leave[0], a[1] + h * leave[1]],
            [b[0] - h * arrive[0], b[1] - h * arrive[1]],
        );
        (0..=BENT_POINTS)
            .map(|i| {
                let t = i as f64 / BENT_POINTS as f64;
                let w = [
                    (1.0 - t).powi(3),
                    3.0 * t * (1.0 - t).powi(2),
                    3.0 * t * t * (1.0 - t),
                    t.powi(3),
                ];
                [
                    w[0] * a[0] + w[1] * c1[0] + w[2] * c2[0] + w[3] * b[0],
                    w[0] * a[1] + w[1] * c1[1] + w[2] * c2[1] + w[3] * b[1],
                ]
            })
            .collect()
    };
    let rising = |along: &[usize]| along.windows(2).all(|w| v[w[0]][1] < v[w[1]][1]);
    let order_ok = inlet < front
        && front < back
        && back < outlet
        && rising(&layout.inlet)
        && rising(&layout.outlet);
    if !order_ok {
        return Err(format!(
            "the blocks round the vane's section at span share {t:.3} do not fit between the inlet, the outlet and the cut faces"
        ));
    }
    let between = |pts: &[P2], from: usize, to: usize| -> Vec<P2> {
        // on round the section, past its first point where `to` lies
        // before `from`
        let (a, b) = (idx[from], idx[to]);
        let mut out: Vec<P2> = Vec::new();
        if b > a {
            out.extend_from_slice(&pts[a..=b]);
        } else {
            out.extend_from_slice(&pts[a..]);
            out.extend_from_slice(&pts[..=b]);
        }
        out
    };
    let edges: Vec<([usize; 2], Vec<P2>)> = layout
        .edges
        .iter()
        .map(|&(e, _, shape)| {
            let pts = match shape {
                // (a side and the ring's outer side beside a sharp edge:
                // without the points of the wall's own turn into the
                // edge, a small round or a facet or two, less than the
                // ring is thick: the side would leave the edge along them
                // and not along itself)
                Shape::Vane(a, b) | Shape::Outer(a, b) if idx[b] > idx[a] => {
                    let pts = if matches!(shape, Shape::Vane(..)) { &s } else { &outer };
                    let corner = |slot: usize| match slot {
                        LOW | UP => layout.sharp.nose,
                        TEL | TEU => layout.sharp.tail,
                        _ => false,
                    };
                    let near = |slot: usize, i: usize| {
                        corner(slot) && (along[i] - along[idx[slot]]).abs() < 0.5 * ring
                    };
                    (idx[a]..=idx[b])
                        .filter(|&i| i == idx[a] || i == idx[b] || !(near(a, i) || near(b, i)))
                        .map(|i| pts[i])
                        .collect()
                }
                Shape::Vane(a, b) => between(&s, a, b),
                Shape::Outer(a, b) => between(&outer, a, b),
                Shape::Straight => {
                    // the pieces of the two cut lines follow a curved cut
                    let on = |side: [usize; 4]| side.contains(&e[0]) && side.contains(&e[1]);
                    let along = match cut {
                        Some(l) if on([IB, B_F, B_B, EB]) => Some((l, 0.0)),
                        Some(l) if on([IT, T_F, T_B, ET]) => Some((l, pitch)),
                        _ => None,
                    };
                    match lines.iter().find(|l| [l.0, l.2] == e || [l.2, l.0] == e) {
                        Some(&(from, leave, to, arrive)) => {
                            let mut pts = bent(from, leave, to, arrive);
                            if e[0] != from {
                                pts.reverse();
                            }
                            pts
                        }
                        None => match along {
                            Some((l, shift)) => l.between(v[e[0]][0], v[e[1]][0], shift),
                            None => vec![v[e[0]], v[e[1]]],
                        },
                    }
                }
            };
            (e, pts)
        })
        .collect();
    let p = Plane {
        t,
        vertices: v,
        edges,
        quads: layout.quads.clone(),
        section: s,
        ring,
        inlet,
        outlet,
        pitch,
        stagger: layout.stagger,
    };
    // every block turns one way round its sides (the ring's the other way)
    for (q, quad) in p.quads.iter().enumerate() {
        let mut outline: Vec<P2> = Vec::new();
        for c in 0..4 {
            let (a, b) = (quad[c], quad[(c + 1) % 4]);
            let pts = p
                .edges
                .iter()
                .find_map(|(e, pts)| {
                    if *e == [a, b] {
                        Some(pts.clone())
                    } else if *e == [b, a] {
                        Some(pts.iter().rev().copied().collect())
                    } else {
                        None
                    }
                })
                .ok_or("the layout misses an edge of a block")?;
            outline.extend_from_slice(&pts[..pts.len() - 1]);
        }
        let area = signed_area(&outline);
        if !(if q < layout.ring_blocks { area < 0.0 } else { area > 0.0 }) {
            return Err(format!(
                "block {q} of the layout at span share {t:.3} turns the wrong way round"
            ));
        }
    }
    Ok(p)
}

/// The widest corner a block of the ring may have at the edge of a blunt
/// end: 135°, as wide as the corners the ring has where its lines leave
/// the wall 45° on.
const SHARP_CORNER: f64 = 0.75 * std::f64::consts::PI;

/// How far either side of a sharp end's direction the ring's lines leave
/// its edge: 90°, so the four blocks at the edge share the angle round it
/// evenly.
const SHARP_TURN: f64 = std::f64::consts::FRAC_PI_2;

/// Whether the station's layout `p` has a sharp end at the vertex `edge`
/// between the corners `sides` (step 4b of the method): the two blocks of
/// the ring that meet at the edge share the angle outside the vane there,
/// half each, and where the wall turns nearly all at once that is more
/// than [`SHARP_CORNER`].
fn sharp_end(p: &Plane, edge: usize, sides: [usize; 2]) -> bool {
    let v = &p.vertices;
    let (a, b) = (sub(v[sides[0]], v[edge]), sub(v[sides[1]], v[edge]));
    let (la, lb) = (a[0].hypot(a[1]), b[0].hypot(b[1]));
    if la == 0.0 || lb == 0.0 {
        return true;
    }
    let inside = ((a[0] * b[0] + a[1] * b[1]) / (la * lb)).clamp(-1.0, 1.0).acos();
    0.5 * (std::f64::consts::TAU - inside) > SHARP_CORNER
}

/// Where the station's layout `p`, not staggered, would rather be
/// staggered (step 4a of the method): at an end where a line from the
/// ring to a cut line leans by more than [`STAGGER_LEAN`] from the line
/// square to it, and where the corner of the side that reaches further
/// along its cut line sees that line's end within [`STRIP_LEAN`] of
/// square. The side named is that one.
fn wish(p: &Plane, cut: Option<&CutLine>) -> Stagger {
    let v = &p.vertices;
    let angle = |from: P2, a: P2, b: P2| {
        let (a, b) = (sub(a, from), sub(b, from));
        let (la, lb) = (a[0].hypot(a[1]), b[0].hypot(b[1]));
        if la == 0.0 || lb == 0.0 {
            return 0.0;
        }
        ((a[0] * b[0] + a[1] * b[1]) / (la * lb)).clamp(-1.0, 1.0).acos()
    };
    // corners of the first and the second side, their feet as laid out,
    // the ends of their cut lines; which way along the passage is on
    let end = |corners: [usize; 2], feet: [usize; 2], ends: [usize; 2], on: f64| -> Option<Flank> {
        let square = [false, true].map(|second| foot(v[corners[second as usize]], second, cut, p.pitch, p.inlet, p.outlet));
        let lean = (0..2)
            .map(|k| angle(v[corners[k]], v[feet[k]], square[k]))
            .fold(0.0, f64::max);
        if lean <= STAGGER_LEAN {
            return None;
        }
        let k = usize::from(on * (square[1][0] - square[0][0]) > 0.0);
        (angle(v[corners[k]], v[ends[k]], square[k]) <= STRIP_LEAN)
            .then_some([Flank::First, Flank::Second][k])
    };
    Stagger {
        front: end([O + LOW, O + UP], [B_F, T_F], [IB, IT], -1.0),
        back: end([O + TEL, O + TEU], [B_B, T_B], [EB, ET], 1.0),
    }
}

/// The law of an edge of `n` cells that grow by `growth` from a first cell
/// at its start, at its end or at both, up to cells of `largest`. Even
/// cells where an end has no room for `n` cells of its first cell: the
/// growth law would shrink the cells away from the wall there, and it
/// refuses a first cell longer than the edge.
fn grown(
    firsts: [Option<f64>; 2],
    n: usize,
    length: f64,
    growth: f64,
    largest: Option<f64>,
) -> Distribution {
    let room = |f: &f64| f * (n as f64) < length;
    if firsts == [None, None] || !firsts.iter().flatten().all(room) {
        return Distribution::Uniform;
    }
    Distribution::Growth {
        first: firsts[0],
        first_ratio: growth,
        last: firsts[1],
        last_ratio: growth,
        largest,
    }
}

/// The cells of an edge of length `length` with cells of `size`, at least
/// one; with a first cell at an end (`firsts`: at its start, at its end)
/// grown by `growth` from there as many as reach `size`.
fn cells(length: f64, size: f64, firsts: [Option<f64>; 2], growth: f64) -> usize {
    let even = ((length / size).round() as usize).max(1);
    // grown cells from each such end until a cell reaches the size
    let (mut grown, mut covered) = (0, 0.0);
    for f in firsts
        .into_iter()
        .flatten()
        .filter(|&f| f > 0.0 && f < size)
    {
        let (mut n, mut h) = (0, f);
        while h < size && n < 200 {
            covered += h;
            h *= growth;
            n += 1;
        }
        grown += n;
    }
    if grown == 0 {
        return even;
    }
    let rest = (length - covered).max(0.0);
    (grown + (rest / size).ceil() as usize).max(even)
}

/// Block the passage as a stack from hub to shroud.
pub fn stack(p: &Passage, o: &StackOptions) -> Result<Stacked, String> {
    if o.stations < 2 {
        return Err("the stack needs at least two stations".into());
    }
    if !(p.pitch > 0.0 && p.pitch < std::f64::consts::PI) {
        return Err("the pitch of the passage must lie between 0 and 180°".into());
    }
    if let Some(h) = o.first_height
        && !(h > 0.0 && h.is_finite())
    {
        return Err("first_height must be positive".into());
    }
    let axis = p.axis / p.axis.length();
    let e1 = p.start - axis * p.start.dot(axis);
    let e1 = e1 / e1.length();
    let frame = Frame {
        origin: p.origin,
        axis,
        e1,
        e2: axis.cross(e1),
    };
    let ch = Channel {
        hub: Polyline::new(p.hub)?,
        shroud: Polyline::new(p.shroud)?,
    };
    // the size of the passage, for tolerances
    let scale = p
        .hub
        .iter()
        .chain(p.shroud)
        .fold(0.0f64, |s, q| s.max(q[0].abs()).max(q[1].abs()))
        .max(f64::MIN_POSITIVE);
    // the first cut face where it is no plane through the axis: every
    // point of it on its station, its angles made continuous
    let mut cut_face = None;
    if !p.cut_triangles.is_empty() {
        let (mut ts, mut us, mut raw) = (Vec::new(), Vec::new(), Vec::new());
        for &x in p.cut_points {
            let (q, theta) = frame.coords(x);
            let (u, t) = ch.locate(q, scale).ok_or(
                "a point of the first cut face lies off the channel between hub and shroud (the meridional curves do not reach it)",
            )?;
            ts.push(t);
            us.push(u);
            raw.push(theta);
        }
        if raw.iter().any(|a| a.abs() > 1e-9) {
            cut_face = Some((ts, us, unwrapped(&raw, p.cut_triangles)));
        }
    }
    // every vane point on its station
    let (mut ts, mut us, mut thetas) = (Vec::new(), Vec::new(), Vec::new());
    for &x in p.vane_points {
        let (q, theta) = frame.coords(x);
        let (u, t) = ch.locate(q, scale).ok_or(
            "a point of the vane lies off the channel between hub and shroud (the meridional curves do not reach it)",
        )?;
        ts.push(t);
        us.push(u);
        // angles from the first cut face, across the passage
        thetas.push(match cut_face {
            None => theta.rem_euclid(std::f64::consts::TAU),
            Some(_) => theta,
        });
    }
    // between curved cut faces the vane may wind past half a turn from
    // where the first cut face starts: its angles continuous, and each
    // section moved by whole turns to lie between the cut lines below
    if cut_face.is_some() {
        thetas = unwrapped(&thetas, p.vane_triangles);
    }
    // the vane's two rims, where it stands on the hub and on the shroud:
    // its open edges. On a faceted hub that curves along the passage they
    // lie a little off the meridional curve, either side of it.
    let mut used: std::collections::HashMap<(usize, usize), usize> = Default::default();
    for tri in p.vane_triangles {
        for i in 0..3 {
            let (a, b) = (tri[i], tri[(i + 1) % 3]);
            *used.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    // the span shares of the hub rim's and the shroud rim's points
    let none = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut low, mut high) = (none, none);
    for (&(a, b), _) in used.iter().filter(|(_, n)| **n == 1) {
        for t in [ts[a], ts[b]] {
            let rim = if t < 0.5 { &mut low } else { &mut high };
            *rim = (rim.0.min(t), rim.1.max(t));
        }
    }
    let on = |rim: (f64, f64), at: f64| {
        rim.0 <= rim.1 && rim.0 >= at - RIM_REACH && rim.1 <= at + RIM_REACH
    };
    if !(on(low, 0.0) && on(high, 1.0)) {
        let say = |rim: (f64, f64)| match rim.0 <= rim.1 {
            true => format!("from {:.3} to {:.3}", rim.0, rim.1),
            false => "nowhere (the vane is closed there)".to_string(),
        };
        return Err(format!(
            "the vane ends at the span shares {} and {}: the stack needs a vane that stands on the hub (0) and on the shroud (1)",
            say(low),
            say(high)
        ));
    }
    // the sections at the hub and the shroud: just inside both rims
    let reach = 1e-6;
    let (tmin, tmax) = (low.1, high.0);
    let k_last = o.stations - 1;
    let shares: Vec<f64> = (0..o.stations).map(|k| k as f64 / k_last as f64).collect();
    let mut stations = Vec::with_capacity(o.stations);
    let mut read: Vec<(Vec<P2>, Option<CutLine>)> = Vec::with_capacity(o.stations);
    for &t in &shares {
        let st = Station::new(&ch, t)?;
        // the section just inside the vane's span at the hub and the shroud
        let level = t.clamp(tmin + reach, tmax - reach);
        let sec = section(p.vane_triangles, &ts, &us, &thetas, level)?;
        let mut sec: Vec<P2> = sec.iter().map(|q| [st.m_of(q[0]), q[1]]).collect();
        // the first cut line of the station: the cut face's line just
        // inside the hub and the shroud, as the vane's sections are read
        let cut = match &cut_face {
            None => None,
            Some((cts, cus, cthetas)) => {
                let line = cut_line(
                    p.cut_triangles,
                    cts,
                    cus,
                    cthetas,
                    t.clamp(reach, 1.0 - reach),
                )?;
                let mut l = CutLine {
                    m: Vec::with_capacity(line.len()),
                    theta: Vec::with_capacity(line.len()),
                };
                let near = SECTION_MERGE * st.length() / line.len().max(1) as f64;
                for q in line {
                    let m = st.m_of(q[0]);
                    match l.m.last() {
                        Some(&last) if m < last - near => {
                            return Err(format!(
                                "the first cut face turns back along the passage at span share {t:.3}: the stack needs a cut face that runs from the inlet to the outlet once"
                            ));
                        }
                        Some(&last) if m <= last + near => {}
                        _ => {
                            l.m.push(m);
                            l.theta.push(q[1]);
                        }
                    }
                }
                if l.m.len() < 2 {
                    return Err(format!(
                        "the first cut face has no line along the passage at span share {t:.3}"
                    ));
                }
                // the section by whole turns between the two cut lines
                let mean =
                    sec.iter().map(|q| q[1] - l.at(q[0])).sum::<f64>() / sec.len().max(1) as f64;
                let turns = ((mean - 0.5 * p.pitch) / std::f64::consts::TAU).round();
                for q in &mut sec {
                    q[1] -= turns * std::f64::consts::TAU;
                }
                Some(l)
            }
        };
        read.push((sec, cut));
        stations.push(st);
    }
    let planes_of = |layout: &Layout| -> Result<Vec<Plane>, String> {
        (0..o.stations)
            .map(|k| {
                let (sec, cut) = &read[k];
                plane_of(
                    shares[k],
                    sec.clone(),
                    0.0,
                    stations[k].length(),
                    p.pitch,
                    cut.as_ref(),
                    layout,
                )
            })
            .collect()
    };
    // The layout: as for a vane in line with the passage, and staggered
    // at an end where every station would rather have it so, on the same
    // side, and takes it.
    let mut layout = Layout::new(Stagger::default(), Sharp::default());
    let mut planes = planes_of(&layout)?;
    // an end that is sharp at any station takes one block of the ring
    let sharp = Sharp {
        nose: planes.iter().any(|p| sharp_end(p, LE, [UP, LOW])),
        tail: planes.iter().any(|p| sharp_end(p, TE, [TEL, TEU])),
    };
    // SCRATCH-SWITCH
    let sharp = if std::env::var("KOFL_NO_SHARP").is_ok() { Sharp::default() } else { sharp };
    if sharp != Sharp::default() {
        let one_block = Layout::new(Stagger::default(), sharp);
        match planes_of(&one_block) {
            Ok(as_sharp) => (layout, planes) = (one_block, as_sharp),
            Err(e) => eprintln!("SCRATCH sharp refused: {e}"),
        }
    }
    let wishes: Vec<Stagger> = (0..o.stations)
        .map(|k| wish(&planes[k], read[k].1.as_ref()))
        .collect();
    let agreed = |end: fn(&Stagger) -> Option<Flank>| {
        let first = end(&wishes[0]);
        first.filter(|_| wishes.iter().all(|w| end(w) == first))
    };
    let stagger = Stagger {
        front: agreed(|w| w.front),
        back: agreed(|w| w.back),
    };
    // SCRATCH-SWITCH
    let stagger = if std::env::var("KOFL_NO_STAGGER").is_ok() { Stagger::default() } else { stagger };
    if stagger != Stagger::default() {
        let staggered = Layout::new(stagger, layout.sharp);
        if let Ok(as_wished) = planes_of(&staggered) {
            (layout, planes) = (staggered, as_wished);
        }
    }
    let layout = layout;
    let planes = planes;
    let to3 = |k: usize, q: P2| -> Vec3 {
        let st = &stations[k];
        frame.point(ch.at(st.u_of(q[0]), st.t), q[1])
    };
    // the points of an edge of a plane in space: a straight line by
    // LINE_POINTS points
    let path = |k: usize, pts: &[P2]| -> Vec<Vec3> {
        if pts.len() == 2 {
            (0..=LINE_POINTS)
                .map(|i| to3(k, lerp(pts[0], pts[1], i as f64 / LINE_POINTS as f64)))
                .collect()
        } else {
            pts.iter().map(|&q| to3(k, q)).collect()
        }
    };
    let polyline_length =
        |pts: &[Vec3]| -> f64 { pts.windows(2).map(|w| (w[1] - w[0]).length()).sum() };
    // the cell size: the vane's perimeter at the middle station
    let mid = k_last / 2;
    let around: f64 = {
        let sec = &planes[mid].section;
        let mut pts: Vec<Vec3> = sec.iter().map(|&q| to3(mid, q)).collect();
        pts.push(pts[0]);
        polyline_length(&pts)
    };
    let size = around / o.cells_around.max(4) as f64;
    // counts per class from the longest edge of the class at hub and
    // shroud
    let list = &layout.edges;
    let index = |c: Class| CLASSES.iter().position(|x| *x == c).unwrap_or(0);
    let mut longest = [0.0f64; CLASSES.len()];
    for (e, (_, class, _)) in list.iter().enumerate() {
        for k in [0, k_last] {
            let l = polyline_length(&path(k, &planes[k].edges[e].1));
            longest[index(*class)] = longest[index(*class)].max(l);
        }
    }
    let mut count: Vec<usize> = longest
        .iter()
        .map(|&l| cells(l, size, [None, None], o.max_growth))
        .collect();
    // at a sharp end the block at the edge has the ring's lines on two
    // sides, and across from them the ring's outer side round the end and
    // the piece of the inlet (outlet) behind it: the ring takes as many
    // cells as that piece
    for (sharp, class) in [(layout.sharp.nose, Class::Nose), (layout.sharp.tail, Class::Tail)] {
        if sharp {
            count[RING_CLASS] = count[RING_CLASS].max(count[index(class)]);
        }
    }
    // the cell across the ring at hub and shroud: the sides start from it
    // grown once
    let even_ring = count[RING_CLASS];
    let outer_cell = |k: usize| -> f64 {
        list.iter()
            .enumerate()
            .filter(|(_, (_, class, _))| *class == Class::Ring)
            .map(|(e, _)| polyline_length(&path(k, &planes[k].edges[e].1)) / even_ring as f64)
            .fold(f64::INFINITY, f64::min)
    };
    let beyond = [
        outer_cell(0) * o.max_growth,
        outer_cell(k_last) * o.max_growth,
    ];
    let least = |v: [f64; 2]| Some(v[0].min(v[1])).filter(|f| f.is_finite() && *f > 0.0);
    // the vane's sides, its ring's outer sides and the cut lines beside
    // them start from it at both ends: even cells along a side next to the
    // short nose and tail jump in size where they meet
    let side = index(Class::Side);
    count[side] = cells(longest[side], size, [least(beyond); 2], o.max_growth);
    // as does a side's stretch beside the nose (tail) at a staggered end
    for class in [Class::Front, Class::Back] {
        let c = index(class);
        if longest[c] > 0.0 {
            count[c] = cells(longest[c], size, [least(beyond); 2], o.max_growth);
        }
    }
    // the cells of the even size from cut face to cut face past the vane
    let across_cells = count[index(Class::GapLow)] + count[index(Class::GapUp)] + 2 * even_ring;
    // Wall layers on the vane: the ring's cells grow from the first height
    // at the vane, as many as its longest line across takes; a first
    // height no smaller than the ring's even cell leaves the ring even.
    let ends_k = [0, k_last];
    let length_of = |side_index: usize, e: usize| {
        polyline_length(&path(
            ends_k[side_index],
            &planes[ends_k[side_index]].edges[e].1,
        ))
    };
    let ring_edges: Vec<usize> = (0..list.len())
        .filter(|&e| list[e].1 == Class::Ring)
        .collect();
    let ring_lengths: Vec<f64> = (0..2)
        .flat_map(|s| ring_edges.iter().map(move |&e| (s, e)))
        .map(|(s, e)| length_of(s, e))
        .collect();
    let thinnest = ring_lengths.iter().copied().fold(f64::INFINITY, f64::min);
    let vane_first = o.first_height.filter(|&h| h < thinnest / even_ring as f64);
    if let Some(h) = vane_first {
        count[RING_CLASS] = ring_lengths
            .iter()
            .map(|&l| geometric_cells(h, l, o.max_growth))
            .fold(even_ring, usize::max);
    }
    let ring_cells = count[RING_CLASS];
    // the block at a sharp edge has the ring's lines on two sides and the
    // ring's outer side round the end across from them
    if layout.sharp.nose {
        count[index(Class::Nose)] = ring_cells;
    }
    if layout.sharp.tail {
        count[index(Class::Tail)] = ring_cells;
    }
    let ring_law = |length: f64| grown([vane_first, None], ring_cells, length, o.max_growth, None);
    // the ring's last cell at each of its outer corners (hub, shroud):
    // the lines that leave the ring there start from it grown once more
    let ring_last = |side_index: usize, corner: usize| -> Option<f64> {
        vane_first?;
        let e = layout.across[corner];
        let length = length_of(side_index, e);
        let s = fractions(&ring_law(length), ring_cells, length).ok()?;
        Some((1.0 - s[ring_cells - 1]) * length * o.max_growth)
    };
    // the end of an edge on the ring's outer side: which, and its corner
    let ring_end = |ends: [usize; 2], shape: Shape| -> Option<(usize, usize)> {
        if !matches!(shape, Shape::Straight) {
            return None;
        }
        // the place in the ring of the vertex of the vane `v` lies out from
        // (or the place before a sharp edge, for the line from the edge)
        let kite = std::env::var("KOFL_KITE").is_ok(); // SCRATCH-SWITCH
        let edge = |v: usize| !kite && ((v == LE && layout.sharp.nose) || (v == TE && layout.sharp.tail));
        let on = |v: usize| {
            layout
                .ring
                .iter()
                .position(|&r| if edge(v) { r == v } else { outer_of(r) == v })
        };
        let beyond = |v: usize| on(v).is_none() && !layout.ring.contains(&v);
        match (on(ends[0]), on(ends[1])) {
            (Some(corner), None) if beyond(ends[1]) => Some((0, corner)),
            (None, Some(corner)) if beyond(ends[0]) => Some((1, corner)),
            _ => None,
        }
    };
    // the cell an edge starts from at the ring
    let leaving = |side_index: usize, e: usize| -> Option<(usize, f64)> {
        let (ends, _, shape) = list[e];
        let (end, corner) = ring_end(ends, shape)?;
        Some((end, ring_last(side_index, corner)?))
    };
    for (e, (_, class, _)) in list.iter().enumerate() {
        for s in 0..2 {
            if let Some((_, first)) = leaving(s, e) {
                let c = &mut count[index(*class)];
                *c = (*c).max(cells(
                    length_of(s, e),
                    size,
                    [Some(first), None],
                    o.max_growth,
                ));
            }
        }
    }
    // One count for the classes that lie across a block from each other:
    // at a staggered end the vane's side beside the tail lies across
    // from the piece of the cut line behind the foot, and the line from
    // the ring's corner to that cut line's end across from the line
    // behind the tail.
    let class_at = |a: usize, b: usize| -> usize {
        list.iter()
            .find(|(e, ..)| *e == [a, b] || *e == [b, a])
            .and_then(|(_, c, _)| CLASSES.iter().position(|x| x == c))
            .unwrap_or(0)
    };
    let mut group: Vec<usize> = (0..CLASSES.len()).collect();
    for q in &layout.quads {
        for (a, b) in [
            (class_at(q[0], q[1]), class_at(q[3], q[2])),
            (class_at(q[0], q[3]), class_at(q[1], q[2])),
        ] {
            let (from, to) = (group[a].max(group[b]), group[a].min(group[b]));
            for g in &mut group {
                if *g == from {
                    *g = to;
                }
            }
        }
    }
    for c in 0..CLASSES.len() {
        count[c] = (0..CLASSES.len())
            .filter(|&d| group[d] == group[c])
            .map(|d| count[d])
            .fold(count[c], usize::max);
    }
    let count = count;
    let class_of = |a: usize, b: usize| -> usize {
        list.iter()
            .find(|(e, ..)| *e == [a, b] || *e == [b, a])
            .and_then(|(_, c, _)| CLASSES.iter().position(|x| x == c))
            .unwrap_or(0)
    };
    // the span: the longest line from hub to shroud, with at least as
    // many cells as the passage has from cut face to cut face (its even
    // size comes from the vane's perimeter, and a passage lower than its
    // vane is long would get two or three cells between hub and shroud)
    let span_paths: Vec<Vec<Vec3>> = layout
        .used
        .iter()
        .map(|&v| {
            (0..o.stations)
                .map(|k| to3(k, planes[k].vertices[v]))
                .collect()
        })
        .collect();
    let span_longest = span_paths
        .iter()
        .map(|pts| polyline_length(pts))
        .fold(0.0, f64::max);
    let span_cells = cells(span_longest, size, [o.first_height; 2], o.max_growth).max(across_cells);
    // the topology: the hub station's vertices, then the shroud's
    let mut topo = BlockTopology::default();
    for k in [0, k_last] {
        for &v in &layout.used {
            topo.vertices.push(to3(k, planes[k].vertices[v]));
        }
    }
    // the vertex of a place of the layout at the hub; the shroud's is
    // `shroud` on
    let shroud = layout.used.len();
    let mut place = [0; SLOTS];
    for (i, &v) in layout.used.iter().enumerate() {
        place[v] = i;
    }
    let distinct = |pts: Vec<Vec3>, a: Vec3, b: Vec3| -> Vec<Vec3> {
        let tol = 1e-9 * scale;
        let mut out: Vec<Vec3> = Vec::new();
        for q in pts {
            if (q - a).length() > tol
                && (q - b).length() > tol
                && out.last().is_none_or(|l| (q - *l).length() > tol)
            {
                out.push(q);
            }
        }
        out
    };
    for (side_index, k) in [(0, 0), (1, k_last)] {
        for (e, (ends, class, _)) in list.iter().enumerate() {
            let pts = path(k, &planes[k].edges[e].1);
            let (a, b) = (
                side_index * shroud + place[ends[0]],
                side_index * shroud + place[ends[1]],
            );
            // the piece of a cut line across a block from a side's
            // stretch beside the nose (tail) at a staggered end
            let across = |staggered: bool, pieces: [[usize; 2]; 2]| staggered && pieces.contains(ends);
            let beside = across(layout.stagger.front.is_some(), [[IB, B_F], [IT, T_F]])
                || across(layout.stagger.back.is_some(), [[B_B, EB], [T_B, ET]]);
            let through = distinct(
                pts[1..pts.len() - 1].to_vec(),
                topo.vertices[a],
                topo.vertices[b],
            );
            let distribution = match class {
                // along the vane, its ring and the cut lines beside them
                Class::Side | Class::Front | Class::Back | Class::In | Class::Out
                    if beside || !matches!(class, Class::In | Class::Out) =>
                {
                    let at = beyond[side_index];
                    if at * (count[index(*class)] as f64) < polyline_length(&pts) {
                        Distribution::Tanh {
                            first: at,
                            last: at,
                        }
                    } else {
                        Distribution::Uniform
                    }
                }
                // across the ring: layers from the vane
                Class::Ring => ring_law(polyline_length(&pts)),
                // from the ring's outer side: on from its last cell
                _ => match leaving(side_index, e) {
                    Some((end, first)) => {
                        let at = |here: usize| (end == here).then_some(first);
                        grown(
                            [at(0), at(1)],
                            count[index(*class)],
                            polyline_length(&pts),
                            o.max_growth,
                            Some(size),
                        )
                    }
                    None => Distribution::Uniform,
                },
            };
            topo.edges.push(EdgeSpec {
                vertices: [a, b],
                curve: if through.is_empty() {
                    Curve::Line
                } else {
                    Curve::Spline { through }
                },
                distribution,
            });
        }
    }
    for (v, pts) in span_paths.iter().enumerate() {
        let (a, b) = (v, shroud + v);
        let through = distinct(
            pts[1..pts.len() - 1].to_vec(),
            topo.vertices[a],
            topo.vertices[b],
        );
        topo.edges.push(EdgeSpec {
            vertices: [a, b],
            curve: if through.is_empty() {
                Curve::Line
            } else {
                Curve::Spline { through }
            },
            // layers from the hub and from the shroud
            distribution: grown(
                [o.first_height; 2],
                span_cells,
                polyline_length(pts),
                o.max_growth,
                Some(size),
            ),
        });
    }
    // the blocks, right-handed: the plane's order turned over where the
    // span runs against it. In its plane every block turns one way round
    // its sides and the ring's the other way (the layout has checked
    // that along their curved sides), so the span runs against all of
    // them or none: by all the blocks together, and not each by its four
    // corners, which turn the other way for the ring's thin block along a
    // swept vane's side, bent round the axis with it.
    let hub_planes = &planes[0];
    let with_span = hub_planes
        .quads
        .iter()
        .enumerate()
        .map(|(q, quad)| {
            let pv = |i: usize| topo.vertices[place[quad[i]]];
            let up: Vec3 = (0..4).fold(Vec3::ZERO, |s, i| {
                s + topo.vertices[shroud + place[quad[i]]] - pv(i)
            });
            let turn = (pv(2) - pv(0)).cross(pv(3) - pv(1));
            turn.dot(up) * if q < layout.ring_blocks { -1.0 } else { 1.0 }
        })
        .sum::<f64>()
        > 0.0;
    for (q, quad) in hub_planes.quads.iter().enumerate() {
        let q = if with_span == (q >= layout.ring_blocks) {
            *quad
        } else {
            [quad[0], quad[3], quad[2], quad[1]]
        };
        let at = q.map(|v| place[v]);
        topo.blocks.push(BlockSpec {
            vertices: [
                at[0],
                at[1],
                at[2],
                at[3],
                shroud + at[0],
                shroud + at[1],
                shroud + at[2],
                shroud + at[3],
            ],
            cells: [
                count[class_of(q[0], q[1])],
                count[class_of(q[0], q[3])],
                span_cells,
            ],
            domain: "fluid".into(),
        });
    }
    // the patches
    let side_face = |a: usize, b: usize| {
        let (a, b) = (place[a], place[b]);
        [a, b, shroud + b, shroud + a]
    };
    let hub_faces: Vec<[usize; 4]> = hub_planes
        .quads
        .iter()
        .map(|q| q.map(|v| place[v]))
        .collect();
    let shroud_faces: Vec<[usize; 4]> = hub_faces.iter().map(|q| q.map(|v| shroud + v)).collect();
    let vane_faces: Vec<[usize; 4]> = layout.wall.iter().map(|w| side_face(w[0], w[1])).collect();
    let wall: Vec<[usize; 4]> = hub_faces
        .iter()
        .chain(&shroud_faces)
        .chain(&vane_faces)
        .copied()
        .collect();
    let faces = |along: &[usize]| -> Vec<[usize; 4]> {
        along.windows(2).map(|w| side_face(w[0], w[1])).collect()
    };
    topo.patches = vec![
        PatchSpec {
            name: WALL.into(),
            faces: wall,
        },
        PatchSpec {
            name: INLET.into(),
            faces: faces(&layout.inlet),
        },
        PatchSpec {
            name: OUTLET.into(),
            faces: faces(&layout.outlet),
        },
        PatchSpec {
            name: CUT_FIRST.into(),
            faces: faces(&[IB, B_F, B_B, EB]),
        },
        PatchSpec {
            name: CUT_SECOND.into(),
            faces: faces(&[IT, T_F, T_B, ET]),
        },
    ];
    // SCRATCH-DEBUG-BEGIN
    if let Ok(path) = std::env::var("KOFL_DEBUG_PLANES") {
        let mut out = String::from("[");
        for (i, pl) in planes.iter().enumerate() {
            if i > 0 { out.push(','); }
            let pts = |v: &[P2]| v.iter().map(|q| format!("[{},{}]", q[0], q[1])).collect::<Vec<_>>().join(",");
            out.push_str(&format!("{{\"t\":{},\"ring\":{},\"inlet\":{},\"outlet\":{},\"pitch\":{},\"vertices\":[{}],\"section\":[{}],\"edges\":[{}],\"quads\":[{}],\"v3\":[{}]}}",
                pl.t, pl.ring, pl.inlet, pl.outlet, pl.pitch, pts(&pl.vertices), pts(&pl.section),
                pl.edges.iter().map(|(e, p)| format!("{{\"v\":[{},{}],\"p\":[{}]}}", e[0], e[1], pts(p))).collect::<Vec<_>>().join(","),
                pl.quads.iter().map(|q| format!("[{},{},{},{}]", q[0], q[1], q[2], q[3])).collect::<Vec<_>>().join(","),
                pl.vertices.iter().map(|&q| { let x = to3(i, q); format!("[{},{},{}]", x.x, x.y, x.z) }).collect::<Vec<_>>().join(",")));
        }
        out.push(']');
        let _ = std::fs::write(path, out);
    }
    // SCRATCH-DEBUG-END
    let around_cells = layout.wall.iter().map(|w| count[class_of(w[0], w[1])]).sum();
    let three = [
        planes[0].clone(),
        planes[mid].clone(),
        planes[k_last].clone(),
    ];
    Ok(Stacked {
        topology: topo,
        hub_faces,
        shroud_faces,
        vane_faces,
        planes: three,
        cell_size: size,
        span_cells,
        around_cells,
        ring_cells,
        across_cells,
        stagger: layout.stagger,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    // Invariant: a loop read from its counter-clockwise start gets its six
    // ring vertices in order round it, the nose corners where its wall has
    // turned by 45° from the leading edge. A circle of 64 points about
    // (1, 0.5) in a passage from 0 to 2 with a pitch of 1 has them at 180°,
    // 225°, 315°, 0°, 45° and 135°, and the layout's 16 blocks turn one way
    // each. Breaks if the corners are searched from the wrong end or the
    // ring is laid inwards; the stack's tests see the vane only.
    #[test]
    fn a_round_section_gets_its_corners_every_45_degrees() {
        let c: Vec<P2> = (0..64)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / 64.0;
                [1.0 + 0.2 * a.cos(), 0.5 + 0.2 * a.sin()]
            })
            .collect();
        let p = plane(0.5, c, 0.0, 2.0, 1.0, None).unwrap();
        let angle = |v: usize| {
            let q = p.vertices[v];
            (q[1] - 0.5)
                .atan2(q[0] - 1.0)
                .to_degrees()
                .rem_euclid(360.0)
        };
        for (v, deg) in [
            (LE, 180.0),
            (LOW, 225.0),
            (TEL, 315.0),
            (TE, 0.0),
            (TEU, 45.0),
            (UP, 135.0),
        ] {
            let d = (angle(v) - deg).abs();
            assert!(d.min(360.0 - d) < 1e-6, "{v}: {}", angle(v));
        }
        // the ring outwards
        let r = dist(p.vertices[O + LE], [1.0, 0.5]);
        assert!((r - 0.2 - p.ring).abs() < 1e-9, "{r}");
        assert_eq!(p.quads.len(), 16);
        // the lines to the cut lines at the same m′ on both
        assert_eq!(p.vertices[B_F][0], p.vertices[T_F][0]);
        assert_eq!(p.vertices[B_B][0], p.vertices[T_B][0]);
    }

    /// The vane of the made-up test passage: hub radius 1, shroud 2, the
    /// axis z, a radial vane of elliptic section (0.6 by 0.06 rad about
    /// 22.5°) from z −0.6 to 0.6, its points spread by the turn of their
    /// normal at the mid radius.
    fn test_vane() -> (Vec<Vec3>, Vec<[usize; 3]>) {
        let (a, b) = (0.6, 1.5 * 0.06);
        vane(64, |phi| (b * phi.sin()).atan2(a * phi.cos()))
    }

    /// A radial vane of elliptic section (chord 1.2 along the axis, half
    /// thickness 0.06 rad) from radius 1 to 2 in ten steps, its section
    /// `around` points at the parameters `at(2π i / around)`.
    fn vane(around: usize, at: impl Fn(f64) -> f64) -> (Vec<Vec3>, Vec<[usize; 3]>) {
        bent_vane(around, at, |_| 0.0)
    }

    /// The vane of [`vane`] bent across the passage by `bend(z)` (rad).
    fn bent_vane(
        around: usize,
        at: impl Fn(f64) -> f64,
        bend: impl Fn(f64) -> f64,
    ) -> (Vec<Vec3>, Vec<[usize; 3]>) {
        let steps = 10;
        let mut points = Vec::new();
        for m in 0..=steps {
            let r = 1.0 + m as f64 / steps as f64;
            for i in 0..around {
                let psi = at(std::f64::consts::TAU * i as f64 / around as f64);
                let z = 0.6 * psi.cos();
                let theta = std::f64::consts::FRAC_PI_8 + bend(z) + 0.06 * psi.sin();
                points.push(Vec3::new(r * theta.cos(), r * theta.sin(), z));
            }
        }
        let mut triangles = Vec::new();
        for m in 0..steps {
            for i in 0..around {
                let (p, q) = (m * around + i, m * around + (i + 1) % around);
                triangles.push([p, q, q + around]);
                triangles.push([p, q + around, p + around]);
            }
        }
        (points, triangles)
    }

    fn test_stack() -> Stacked {
        let (points, triangles) = test_vane();
        stack_of(&points, &triangles)
    }

    fn stack_of(points: &[Vec3], triangles: &[[usize; 3]]) -> Stacked {
        stack_between(points, triangles, &[], &[])
    }

    /// The stack of a vane in the test passage, cut along planes or along
    /// the first cut face given by its points and triangles.
    fn stack_between(
        points: &[Vec3],
        triangles: &[[usize; 3]],
        cut_points: &[Vec3],
        cut_triangles: &[[usize; 3]],
    ) -> Stacked {
        stack_with(
            points,
            triangles,
            cut_points,
            cut_triangles,
            &StackOptions::default(),
        )
    }

    fn stack_with(
        points: &[Vec3],
        triangles: &[[usize; 3]],
        cut_points: &[Vec3],
        cut_triangles: &[[usize; 3]],
        options: &StackOptions,
    ) -> Stacked {
        let passage = Passage {
            origin: Vec3::ZERO,
            axis: Vec3::new(0.0, 0.0, 1.0),
            start: Vec3::new(1.0, 0.0, 0.0),
            pitch: std::f64::consts::FRAC_PI_4,
            hub: &[[-2.0, 1.0], [2.0, 1.0]],
            shroud: &[[-2.0, 2.0], [2.0, 2.0]],
            vane_points: points,
            vane_triangles: triangles,
            cut_points,
            cut_triangles,
        };
        let mut s = stack(&passage, options).unwrap();
        // the hub and the shroud are cylinders: their faces on them
        for (name, radius, faces) in [
            ("hub", 1.0, s.hub_faces.clone()),
            ("shroud", 2.0, s.shroud_faces.clone()),
        ] {
            s.topology.surfaces.push(mesh_core::block::SurfaceSpec {
                name: name.into(),
                surface: mesh_core::block::Surface::Cylinder {
                    point: Vec3::ZERO,
                    axis: Vec3::new(0.0, 0.0, 1.0),
                    radius,
                },
                faces,
            });
        }
        s
    }

    // Invariant: the test passage stacks into 16 blocks whose grid has no
    // folded cell, and every grid node of the first cut face, turned by the
    // pitch about the axis, is a node of the second cut face (a periodic
    // pair that matches node for node). Breaks if the lines to the cut
    // lines leave the ring at different m′, if the two cut sides get
    // different cell counts, or if a block is wound inside out; no other
    // test builds a stack.
    #[test]
    fn the_test_passage_stacks_into_blocks_whose_cut_faces_match_when_turned() {
        let s = test_stack();
        assert_eq!(s.topology.blocks.len(), 16);
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0);
        let worst = cut_faces_apart(&s, &g);
        assert!(worst < 1e-9, "{worst}");
    }

    /// The farthest a grid node of the first cut face, turned by the pitch
    /// about the axis, lies from the nearest node of the second.
    fn cut_faces_apart(s: &Stacked, g: &crate::block::grid::BlockGrid) -> f64 {
        let patch = |name: &str| {
            s.topology
                .patches
                .iter()
                .position(|p| p.name == name)
                .unwrap()
        };
        let nodes = |p: usize| {
            let mut n: Vec<usize> = g
                .boundary
                .iter()
                .filter(|b| b.1 == p)
                .flat_map(|b| b.0)
                .collect();
            n.sort_unstable();
            n.dedup();
            n
        };
        let (first, second) = (nodes(patch(CUT_FIRST)), nodes(patch(CUT_SECOND)));
        assert_eq!(first.len(), second.len());
        let (c, sn) = (
            std::f64::consts::FRAC_PI_4.cos(),
            std::f64::consts::FRAC_PI_4.sin(),
        );
        first
            .iter()
            .map(|&i| {
                let x = g.points[i];
                let y = Vec3::new(c * x.x - sn * x.y, sn * x.x + c * x.y, x.z);
                second
                    .iter()
                    .map(|&j| (g.points[j] - y).length())
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0f64, f64::max)
    }

    /// A lens (chord 1.2 from `m′` 0.4 to 1.6, half thickness 0.09) bent
    /// to a bow by `bow` at mid chord, `around` points round it; with
    /// `pairs` a second point 1 % of the way on from each.
    fn bow(around: usize, bow: f64, pairs: bool) -> Vec<P2> {
        let at = |i: usize| {
            let a = std::f64::consts::TAU * i as f64 / around as f64;
            let x = 0.6 * a.cos();
            [
                1.0 + x,
                0.5 + 0.09 * a.sin() + bow * (1.0 - (x / 0.6).powi(2)),
            ]
        };
        (0..around)
            .flat_map(|i| {
                let (p, q) = (at(i), at((i + 1) % around));
                let mut out = vec![p];
                if pairs {
                    out.push(lerp(p, q, 0.01));
                }
                out
            })
            .collect()
    }

    // Invariant: a ring corner lies where the wall has turned by 45°, also
    // between two points of the section: a circle of 60 points, 6° apart,
    // has its corners 45° from the leading and the trailing edge, half
    // way from one point to the next and inside the circle there. Breaks
    // if a corner is the nearer of the two points (3° off: the corners
    // of a swept vane then step along the wall with the section's points
    // from station to station, and the blocks at its nose fold); the
    // circle of 64 points has a point at each corner.
    #[test]
    fn a_ring_corner_lies_between_two_points_where_the_wall_has_turned_45_degrees() {
        let c: Vec<P2> = (0..60)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / 60.0;
                [1.0 + 0.2 * a.cos(), 0.5 + 0.2 * a.sin()]
            })
            .collect();
        let p = plane(0.5, c, 0.0, 2.0, 1.0, None).unwrap();
        for (v, deg) in [(LOW, 225.0), (TEL, 315.0), (TEU, 45.0), (UP, 135.0)] {
            let q = sub(p.vertices[v], [1.0, 0.5]);
            let angle = q[1].atan2(q[0]).to_degrees().rem_euclid(360.0);
            assert!((angle - deg).abs() < 1e-6, "{v}: {angle}");
            // on the line between the two points 3° either side
            let radius = q[0].hypot(q[1]);
            let on_line = 0.2 * 3.0f64.to_radians().cos();
            assert!((radius - on_line).abs() < 1e-9, "{v}: {radius}");
            // and the ring out from it at 45° to the nose or the tail
            let o = sub(p.vertices[O + v], p.vertices[v]);
            let out = o[1].atan2(o[0]).to_degrees().rem_euclid(360.0);
            assert!((out - deg).abs() < 1e-6, "{v}: {out}");
        }
    }

    // Invariant: two points of a section much closer together than their
    // neighbours do not fold the ring: a bowed lens with a second point
    // 1 % on from each of its 48 keeps the ring's whole thickness (5 % of
    // the chord) and the corners of the lens without them (to a hundredth
    // of the ring). Breaks if each point takes its normal from its own two
    // neighbours (the ring halves six times and the layout is refused on
    // the bow's hollow side) or if the corners turn alone, the points next
    // to them not with them; the other sections have even points.
    #[test]
    fn points_close_together_on_a_bent_wall_do_not_fold_the_ring() {
        let (even, paired) = (
            plane(0.5, bow(48, 0.1, false), 0.0, 2.0, 1.0, None).unwrap(),
            plane(0.5, bow(48, 0.1, true), 0.0, 2.0, 1.0, None).unwrap(),
        );
        let chord = dist(even.vertices[LE], even.vertices[TE]);
        assert!((even.ring - RING * chord).abs() < 1e-12, "{}", even.ring);
        assert!(
            (paired.ring - even.ring).abs() < 1e-3 * even.ring,
            "{}",
            paired.ring
        );
        for v in 0..12 {
            let d = dist(even.vertices[v], paired.vertices[v]);
            assert!(d < 0.01 * even.ring, "vertex {v}: {d}");
        }
    }

    /// The vane of [`bent_vane`] swept round the axis by `sweep` rad per
    /// unit of z, and the first cut face of a passage cut along it: the
    /// screw surface half a pitch before the vane, from z −2 to 2 and
    /// from the hub to the shroud.
    type Mesh = (Vec<Vec3>, Vec<[usize; 3]>);
    fn swept(sweep: f64) -> (Mesh, Mesh) {
        let (a, b) = (0.6, 1.5 * 0.06);
        let vane = bent_vane(
            64,
            |phi| (b * phi.sin()).atan2(a * phi.cos()),
            |z| sweep * z,
        );
        let (rows, columns) = (2, 80);
        let mut points = Vec::new();
        for m in 0..=rows {
            let r = 1.0 + m as f64 / rows as f64;
            for j in 0..=columns {
                let z = -2.0 + 4.0 * j as f64 / columns as f64;
                let theta = sweep * z;
                points.push(Vec3::new(r * theta.cos(), r * theta.sin(), z));
            }
        }
        let mut triangles = Vec::new();
        for m in 0..rows {
            for j in 0..columns {
                let p = m * (columns + 1) + j;
                let q = p + columns + 1;
                triangles.push([p, p + 1, q + 1]);
                triangles.push([p, q + 1, q]);
            }
        }
        (vane, (points, triangles))
    }

    // Invariant: a passage cut along curved faces that follow its swept
    // vane stacks into 16 blocks without a folded cell, and its two cut
    // faces still match node for node when turned by the pitch: the cut
    // lines of each station are read from the first cut face, and the
    // lines to them reach both at the same m′. A vane swept by 0.5 rad
    // per unit of z (27° from the axis at the hub, 45° at the shroud)
    // wraps 34° over its chord, across cut planes 45° apart. Breaks if the
    // cut lines stay at θ = 0 and the pitch (the vane then crosses them:
    // no layout) or if the two cut lines are read apart from each other
    // (nodes off by the gap between them); the other tests cut along
    // planes.
    #[test]
    fn a_swept_vane_between_curved_cut_faces_is_stacked_along_them() {
        let ((points, triangles), (cut_points, cut_triangles)) = swept(0.5);
        let s = stack_between(&points, &triangles, &cut_points, &cut_triangles);
        assert_eq!(s.topology.blocks.len(), 16);
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0, "{q:?}");
        let worst = cut_faces_apart(&s, &g);
        assert!(worst < 1e-9, "{worst}");
        // the first cut line of the hub's station follows the face: at
        // the outlet (z 2, m′ 4 at radius 1) it has turned by 1 rad more
        // than at the passage's middle
        let hub = &s.planes[0];
        let turned = hub.vertices[EB][1] - hub.vertices[IB][1];
        assert!((turned - 2.0).abs() < 1e-6, "{turned}");
    }

    // Invariant: a swept passage is stacked alike wherever it lies round
    // the axis: turned about it by 0.1 rad and seven eighths of a turn
    // more, one after the other, the layout of the hub's station keeps
    // its m′ and turns with the part (to 1e-9, by whole turns). Breaks if
    // the section's angles are not moved by whole turns to lie between
    // the two cut lines: a cut face is unwound along its facets and a
    // section from its first point, so where the part lies across ±180°
    // the two are a turn apart (no layout at three of the eight places).
    // The other tests have the passage at the angle 0.
    #[test]
    fn a_swept_passage_is_stacked_alike_wherever_it_lies_round_the_axis() {
        use std::f64::consts::{FRAC_PI_4, PI, TAU};
        let ((points, triangles), (cut_points, cut_triangles)) = swept(0.5);
        let home = stack_between(&points, &triangles, &cut_points, &cut_triangles);
        for k in 0..8 {
            let by = 0.1 + k as f64 * FRAC_PI_4;
            let (c, sn) = (by.cos(), by.sin());
            let turn = |p: &Vec3| Vec3::new(c * p.x - sn * p.y, sn * p.x + c * p.y, p.z);
            let points: Vec<Vec3> = points.iter().map(turn).collect();
            let cut_points: Vec<Vec3> = cut_points.iter().map(turn).collect();
            let s = stack_between(&points, &triangles, &cut_points, &cut_triangles);
            for v in 0..VERTICES {
                let (a, b) = (home.planes[0].vertices[v], s.planes[0].vertices[v]);
                assert!((b[0] - a[0]).abs() < 1e-9, "{k}, vertex {v}: {a:?} {b:?}");
                let off = (b[1] - a[1] - by + PI).rem_euclid(TAU) - PI;
                assert!(off.abs() < 1e-9, "{k}, vertex {v}: {a:?} {b:?}");
            }
        }
    }

    // Invariant: beside a cut line that runs askew the ring keeps to 30 %
    // of the room square to the line, not of the room round the axis: a
    // lens along the passage whose tail lies 0.14 rad from a cut line at
    // 45° has 0.10 of room there, and a ring of 0.030. Breaks if the room
    // is measured round the axis alone (a ring of 0.043, which leaves the
    // blocks between the ring and the cut line of a swept vane a third of
    // the room instead of two thirds); between planes the two rooms are
    // the same, and the swept test vane is far from its cut lines.
    #[test]
    fn the_ring_keeps_to_the_room_square_to_a_cut_line_that_runs_askew() {
        let lens = bow(48, 0.0, false);
        // θ = m′ − 1.25: 0.15 below the lens's tail (m′ 1.6, θ 0.5)
        let line = CutLine {
            m: vec![0.0, 2.0],
            theta: vec![-1.25, 0.75],
        };
        let square = lens
            .iter()
            .map(|q| (q[1] - (q[0] - 1.25)) / std::f64::consts::SQRT_2)
            .fold(f64::INFINITY, f64::min);
        let p = plane(0.5, lens, 0.0, 2.0, 3.0, Some(&line)).unwrap();
        assert!((square - 0.1014).abs() < 1e-4, "{square}");
        assert!(
            (p.ring - RING_GAP_SHARE * square).abs() < 1e-12,
            "{}",
            p.ring
        );
    }

    // Invariant: the cells of the test passage lean by less than 35° at
    // inner faces and at wall faces, no cell is 3 times its neighbour and
    // the scaled Jacobian stays above 0.7; its nose and tail are short
    // (one cell), its sides long. Breaks if the cells along the sides are
    // even (growth 3.7 where they meet the nose); the cut-face test sees
    // the nodes, not the cells.
    #[test]
    fn the_test_passage_has_fair_cells_with_its_sides_graded_from_the_ring() {
        let s = test_stack();
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert!(q.max_deg < 35.0, "{q:?}");
        assert!(q.max_boundary_deg < 35.0, "{q:?}");
        assert!(q.max_growth < 3.0, "{q:?}");
        assert!(q.min_scaled_jacobian > 0.7, "{q:?}");
    }

    // Invariant: the span takes at least as many cells as the passage has
    // from cut face to cut face past the vane (the two gaps and twice the
    // ring, at the even size): the test passage, 1 high, with cells of
    // 0.155 from its vane's perimeter, has 12 there and 12 from hub to
    // shroud. Breaks if the span is counted from the cell size alone: it
    // then has 6, and the radial test passage 3. No other test holds the
    // span's count.
    #[test]
    fn the_span_has_as_many_cells_as_the_passage_from_cut_face_to_cut_face() {
        let s = test_stack();
        assert_eq!((s.across_cells, s.span_cells), (12, 12));
        assert!(s.topology.blocks.iter().all(|b| b.cells[2] == s.span_cells));
    }

    /// The heights of the grid's cells on a wall, normal to it, sorted:
    /// those on the vane (`vane`) or those on the hub and the shroud.
    fn wall_heights(s: &Stacked, g: &crate::block::grid::BlockGrid, vane: bool) -> Vec<f64> {
        let wall = s
            .topology
            .patches
            .iter()
            .position(|p| p.name == WALL)
            .unwrap();
        let centre =
            |ids: &[usize]| ids.iter().fold(Vec3::ZERO, |c, &i| c + g.points[i]) / ids.len() as f64;
        let mut heights: Vec<f64> = g
            .boundary
            .iter()
            .filter(|b| b.1 == wall)
            .filter_map(|(quad, _, cell)| {
                let [a, b, c, d] = quad.map(|v| g.points[v]);
                let normal = (c - a).cross(d - b);
                let normal = normal / normal.length();
                // the hub's and the shroud's faces look along the radius
                let m = centre(quad);
                let radial = Vec3::new(m.x, m.y, 0.0);
                let on_vane = (normal.dot(radial) / radial.length()).abs() < 0.5;
                let across: Vec<usize> = g.hexes[*cell]
                    .iter()
                    .copied()
                    .filter(|v| !quad.contains(v))
                    .collect();
                (on_vane == vane).then(|| (centre(&across) - m).dot(normal).abs())
            })
            .collect();
        heights.sort_by(f64::total_cmp);
        heights
    }

    // Invariant (BS-06 in a blade passage): with a first height asked, the
    // cells on the vane, on the hub and on the shroud are that high and
    // grow from there by the growth: across the ring from the vane, along
    // the span from both ends, and the lines that leave the ring start
    // from its last cell grown once more, so the cells do not jump where
    // the layers end. The cut faces still match when turned. On the test
    // passage (ring 0.06 thick, span 1, even cells 0.155) a first height
    // of 0.01 gives 5 cells across the ring and 26 along the span. Breaks
    // if the ring's edges or the span's keep even cells (the wall cells
    // are then 0.06 and 0.08 high), or if the lines from the ring start
    // even (the cell beyond the ring is then 5 times its last one). No
    // other test asks a passage for a first height.
    #[test]
    fn a_first_height_gives_wall_layers_on_the_vane_the_hub_and_the_shroud() {
        let (points, triangles) = test_vane();
        let (h, growth) = (0.01, 1.25);
        let s = stack_with(
            &points,
            &triangles,
            &[],
            &[],
            &StackOptions {
                first_height: Some(h),
                max_growth: growth,
                ..StackOptions::default()
            },
        );
        assert_eq!((s.ring_cells, s.span_cells), (5, 26));
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0);
        assert!(q.min_scaled_jacobian > 0.6, "{q:?}");
        for vane in [true, false] {
            let heights = wall_heights(&s, &g, vane);
            let (least, median, most) = (
                heights[0],
                heights[heights.len() / 2],
                heights[heights.len() - 1],
            );
            // on this grid, before the smoother, the lines across the ring
            // lean toward its 45° corners: the height normal to the wall
            // is a little under the first cell there
            assert!(
                median > 0.9 * h && most < 1.05 * h,
                "{vane} {median} {most}"
            );
            assert!(least > 0.8 * h, "{vane} {least}");
        }
        // the block edges: every one across the ring starts with the first
        // height at the vane, and the one that leaves the ring at its end
        // goes on from its last cell
        let spacing = |a: usize, b: usize| {
            let e = g
                .edges
                .iter()
                .find(|e| e.vertices == [a, b] || e.vertices == [b, a])
                .unwrap();
            if e.vertices == [a, b] {
                (e.first_spacing, e.last_spacing)
            } else {
                (e.last_spacing, e.first_spacing)
            }
        };
        for side in [0, VERTICES] {
            for (corner, beyond) in [
                (LE, I_MID),
                (LOW, I_LO),
                (LOW, B_F),
                (TEL, B_B),
                (TEL, E_LO),
                (TE, E_MID),
                (TEU, E_UP),
                (TEU, T_B),
                (UP, T_F),
                (UP, I_UP),
            ] {
                let (first, last) = spacing(side + corner, side + O + corner);
                assert!((first / h - 1.0).abs() < 1e-6, "{corner} {first}");
                let (next, _) = spacing(side + O + corner, side + beyond);
                assert!(
                    next > last && next < 1.01 * growth * last,
                    "{corner} {beyond}: {last} then {next}"
                );
            }
        }
        for v in 0..VERTICES {
            let (first, last) = spacing(v, VERTICES + v);
            assert!((first / h - 1.0).abs() < 1e-6 && (last / h - 1.0).abs() < 1e-6);
        }
        let worst = cut_faces_apart(&s, &g);
        assert!(worst < 1e-9, "{worst}");
    }

    // Invariant: a first height no smaller than the ring's even cell
    // leaves the ring one even cell thick (the hub and the shroud still
    // get their layers), and one that is not positive is refused. Breaks
    // if the ring takes a first cell longer than itself (the growth law
    // has no cells for it and the grid is refused). No other test asks
    // for a first height the ring cannot hold.
    #[test]
    fn a_first_height_as_thick_as_the_ring_leaves_the_ring_even() {
        let (points, triangles) = test_vane();
        let with = |h: f64| StackOptions {
            first_height: Some(h),
            ..StackOptions::default()
        };
        let s = stack_with(&points, &triangles, &[], &[], &with(0.06));
        assert_eq!(s.ring_cells, 1);
        let g = crate::block::grid::build(&s.topology).unwrap();
        let heights = wall_heights(&s, &g, false);
        let median = heights[heights.len() / 2];
        assert!((median / 0.06 - 1.0).abs() < 0.05, "{median}");
        let passage = Passage {
            origin: Vec3::ZERO,
            axis: Vec3::new(0.0, 0.0, 1.0),
            start: Vec3::new(1.0, 0.0, 0.0),
            pitch: std::f64::consts::FRAC_PI_4,
            hub: &[[-2.0, 1.0], [2.0, 1.0]],
            shroud: &[[-2.0, 2.0], [2.0, 2.0]],
            vane_points: &points,
            vane_triangles: &triangles,
            cut_points: &[],
            cut_triangles: &[],
        };
        for h in [0.0, -0.01, f64::NAN] {
            assert!(stack(&passage, &with(h)).is_err(), "{h}");
        }
        // taller than the passage is high: even cells from hub to shroud
        let s = stack_with(&points, &triangles, &[], &[], &with(5.0));
        assert_eq!((s.ring_cells, s.span_cells), (1, s.across_cells));
        assert!(crate::block::grid::build(&s.topology).is_ok());
        let mut span = s
            .topology
            .edges
            .iter()
            .filter(|e| e.vertices[1] == e.vertices[0] + VERTICES);
        assert!(span.all(|e| e.distribution == Distribution::Uniform));
    }

    // Invariant: the cells of an edge grow from a first cell only where
    // the edge has room for that cell once per cell; else they are even.
    // Breaks if the growth law is asked all the same: it shrinks the cells
    // away from the wall, and it refuses an edge shorter than its first
    // cell. The edges across the ring and the ones leaving it have room on
    // every test part (with this rule taken out there no other test fails).
    #[test]
    fn an_edge_with_no_room_for_its_first_cell_keeps_even_cells() {
        let law = |firsts, n| grown(firsts, n, 1.0, 1.25, Some(0.5));
        let d = law([Some(0.01), None], 10);
        assert_eq!(
            d,
            Distribution::Growth {
                first: Some(0.01),
                first_ratio: 1.25,
                last: None,
                last_ratio: 1.25,
                largest: Some(0.5),
            }
        );
        let s = fractions(&d, 10, 1.0).unwrap();
        assert!((s[1] - 0.01).abs() < 1e-9, "{}", s[1]);
        for firsts in [
            [Some(0.1), None],
            [None, Some(0.1)],
            [Some(0.01), Some(0.1)],
            [Some(2.0), None],
            [None, None],
        ] {
            assert_eq!(law(firsts, 10), Distribution::Uniform, "{firsts:?}");
        }
    }

    // Invariant: a vane faceted coarsely at its nose and tail (48 points
    // even in its parameter, the wall turning 66° at the nose point) keeps
    // its six corners apart at the hub and the shroud, where the section is
    // read just beside a row of the vane's vertices and the level crosses
    // two edges from each vertex 1e-7 apart. Breaks if those two points
    // stay two: the nose corner then lands on the next point, a block edge
    // of length 1e-7 and a hub face with two corners on one point. The
    // other tests use a vane spaced by the turn of its wall, whose nose
    // turns less from point to point.
    #[test]
    fn a_coarse_vane_keeps_the_corners_of_its_section_apart_at_hub_and_shroud() {
        let (points, triangles) = vane(48, |phi| phi);
        let s = stack_of(&points, &triangles);
        for plane in &s.planes {
            let chord = dist(plane.vertices[LE], plane.vertices[TE]);
            for a in 0..6 {
                for b in a + 1..6 {
                    let d = dist(plane.vertices[a], plane.vertices[b]);
                    assert!(d > 1e-3 * chord, "t {}: corners {a} {b} {d:e}", plane.t);
                }
            }
        }
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0);
    }

    // Invariant (BS-32, plan step 3): a cambered, staggered vane (the
    // test vane bent along the camber line of the cambered test part,
    // camber 40° at the mid radius, its nose 29° off the axis at the hub
    // and 48° at the shroud; 48 points round) is stacked into the 16
    // blocks of a vane in line with the passage, turned with its nose and
    // tail: the TFI grid folds no corner and its worst scaled Jacobian is
    // above 0.3, and at every station the corners of the nose lie as far
    // round on either side of the leading edge (arcs within a factor of
    // two). Its thickness is laid on across the passage, so its leading
    // edge (farthest from the trailing edge) is the corner of a nose that
    // leans to one side. Breaks if the corners turn from the normal at
    // the leading edge alone (one nose block then four times the other at
    // the hub, the grid folds), if the lines from the ring run straight
    // to the inlet (their ends cross at the shroud and the layout is
    // refused) or if the lines to the inlet end at the θ of their corners
    // (the same). The other tests have vanes in line with the passage.
    #[test]
    fn a_cambered_staggered_vane_is_stacked_as_one_in_line_turned_with_its_nose() {
        let k = 40f64.to_radians().tan() / 1.5;
        let (points, triangles) = bent_vane(
            48,
            |phi| phi,
            |z| {
                let x = z + 0.6;
                k * (x - x * x / 2.4) - k * 0.3
            },
        );
        let s = stack_of(&points, &triangles);
        for plane in &s.planes {
            let n = plane.section.len();
            let at = |v: usize| {
                plane
                    .section
                    .iter()
                    .position(|&q| q == plane.vertices[v])
                    .unwrap()
            };
            let arc = |from: usize, to: usize| -> f64 {
                (from..to)
                    .map(|i| dist(plane.section[i % n], plane.section[(i + 1) % n]))
                    .sum()
            };
            assert_eq!(at(LE), 0);
            let (low, up) = (arc(0, at(LOW)), arc(at(UP), n));
            assert!(low.max(up) < 2.0 * low.min(up), "t {}: {low} {up}", plane.t);
        }
        let g = crate::block::grid::build(&s.topology).unwrap();
        let (q, _) = crate::block::quality3d::measure(&g);
        assert_eq!(q.folded_corners, 0, "{q:?}");
        assert!(q.min_scaled_jacobian > 0.3, "{q:?}");
    }

    /// A meridian that runs along the axis for `a` from the radius `r0`,
    /// turns outward on a quarter circle of radius `rho` and runs outward
    /// for `b`: (`a`, `r`) at the share `u` of its length (as the radial
    /// wheel test part).
    fn axial_to_radial(r0: f64, a: f64, rho: f64, b: f64, u: f64) -> P2 {
        let quarter = std::f64::consts::FRAC_PI_2 * rho;
        let l = u * (a + quarter + b);
        if l <= a {
            [l, r0]
        } else if l <= a + quarter {
            let phi = (l - a) / rho;
            [a + rho * phi.sin(), r0 + rho * (1.0 - phi.cos())]
        } else {
            [a + rho, r0 + rho + (l - a - quarter)]
        }
    }

    // Invariant (BS-32): a vane between a hub and a shroud that curve
    // from along the axis to outward (a radial wheel), read as an
    // engineer's file has it, is stacked into the 16 blocks: the
    // meridional curves are polylines of 56 pieces, and the vane's rims
    // lie on the true curves, off the polylines by the chord error of
    // their pieces (up to a thousandth of the span in the bends, nothing
    // on the straight runs). The sections at the hub and at the shroud
    // are read just inside the rims, the vane's open edges. Breaks if
    // they are read just inside
    // the lowest and the highest point of the vane instead (the level
    // then crosses the few edges at that point only: "no closed loop",
    // the state before this test), or if a rim off its curve by a chord
    // error counts as a vane that stops short. The other stacks have
    // straight meridians, which their rims lie on exactly.
    #[test]
    fn a_vane_on_a_curved_faceted_hub_is_stacked_from_its_rims() {
        use std::f64::consts::{FRAC_PI_4, FRAC_PI_8, TAU};
        let hub = |u: f64| axial_to_radial(1.0, 1.0, 2.0, 1.5, u);
        let shroud = |u: f64| axial_to_radial(2.0, 1.0, 1.5, 1.0, u);
        let (steps, around) = (10, 96);
        let mut points = Vec::new();
        for m in 0..=steps {
            let s = m as f64 / steps as f64;
            for i in 0..around {
                let a = TAU * i as f64 / around as f64;
                let u = 0.55 + 0.27 * a.cos();
                let q = lerp(hub(u), shroud(u), s);
                let theta = FRAC_PI_8 + 0.08 * a.sin() / q[1];
                points.push(Vec3::new(q[1] * theta.cos(), q[1] * theta.sin(), q[0]));
            }
        }
        let mut triangles = Vec::new();
        for m in 0..steps {
            for i in 0..around {
                let (p, q) = (m * around + i, m * around + (i + 1) % around);
                triangles.push([p, q, q + around]);
                triangles.push([p, q + around, p + around]);
            }
        }
        let line =
            |f: &dyn Fn(f64) -> P2| -> Vec<P2> { (0..=56).map(|k| f(k as f64 / 56.0)).collect() };
        let (hub_line, shroud_line) = (line(&hub), line(&shroud));
        let passage = Passage {
            origin: Vec3::ZERO,
            axis: Vec3::new(0.0, 0.0, 1.0),
            start: Vec3::new(1.0, 0.0, 0.0),
            pitch: FRAC_PI_4,
            hub: &hub_line,
            shroud: &shroud_line,
            vane_points: &points,
            vane_triangles: &triangles,
            cut_points: &[],
            cut_triangles: &[],
        };
        let s = stack(&passage, &StackOptions::default()).unwrap();
        assert_eq!(s.topology.blocks.len(), 16);
        // the sections at the hub and the shroud are whole: the leading
        // edge half way between the cut lines, the chord the vane's
        for plane in &s.planes {
            assert!(
                plane.section.len() > 90,
                "t {}: {}",
                plane.t,
                plane.section.len()
            );
            assert!(
                (plane.vertices[LE][1] - FRAC_PI_8).abs() < 1e-3,
                "t {}",
                plane.t
            );
            assert!(
                (plane.vertices[TE][1] - FRAC_PI_8).abs() < 1e-3,
                "t {}",
                plane.t
            );
        }
        // a vane that stops short of the shroud (its top row left out,
        // open at 0.9 of the span) is refused in words
        let short: Vec<[usize; 3]> = triangles[..2 * around * (steps - 1)].to_vec();
        let why = stack(
            &Passage {
                vane_triangles: &short,
                ..passage
            },
            &StackOptions::default(),
        )
        .unwrap_err();
        assert!(
            why.contains("stands on the hub (0) and on the shroud (1)"),
            "{why}"
        );
    }

    // Invariant: the ring's corners beside the nose and the tail stand
    // 45° from the nose's and the tail's direction, whichever point of a
    // faceted section the vane's corner fell on. A thin section (an
    // ellipse of half axes 0.5 and 0.02, 48 points) turns by more than
    // 45° from one point to the next at its nose, so the normal of the
    // point picked is 73° off the nose's direction, and how far depends
    // on the faceting; the ring's corner there lies out along the nose's
    // direction turned by 45° all the same. Breaks if the ring's corner
    // is laid out along the picked point's normal (the state before this
    // test: the block edges along the span of the radial wheel test part
    // zigzag from station to station). The round section's test above
    // has even facets of 5.6°, whose normals are within 3° of 45° either
    // way.
    #[test]
    fn the_ring_corners_of_a_thin_section_stand_45_degrees_from_its_nose() {
        let c: Vec<P2> = (0..48)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / 48.0;
                [1.0 + 0.5 * a.cos(), 0.5 + 0.02 * a.sin()]
            })
            .collect();
        let p = plane(0.5, c, 0.0, 2.0, 1.0, None).unwrap();
        let out = |v: usize| {
            let d = sub(p.vertices[O + v], p.vertices[v]);
            d[1].atan2(d[0]).to_degrees()
        };
        // the nose points up the passage (180°), the tail down it (0°)
        for (v, deg) in [
            (LE, 180.0),
            (LOW, 225.0),
            (TEL, 315.0),
            (TE, 0.0),
            (TEU, 45.0),
            (UP, 135.0),
        ] {
            let off = (out(v) - deg).rem_euclid(360.0);
            assert!(
                off.min(360.0 - off) < 1e-6,
                "vertex {v}: {} for {deg}",
                out(v)
            );
        }
    }
}
